"""Exercise the reviewed shell entry points on isolated synthetic inputs."""

import csv
import gzip
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile
import unittest


REPO = Path(__file__).resolve().parents[1]
TEMP_ROOT = Path("/home/codexuser/tmp")
FASTA_BASES = "A" * 99 + "ACG" + "A" * 898


class PipelineRegressions(unittest.TestCase):
    def setUp(self):
        TEMP_ROOT.mkdir(exist_ok=True)
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory(
            prefix="mutect-regression.", dir=TEMP_ROOT
        )))
        self.project = self.root / "project"
        self.project.mkdir()
        self.reference = self.root / "reference.fa"
        self.reference.write_text(f">chr1\n{FASTA_BASES}\n")
        self.run_command("samtools", "faidx", self.reference)
        self.run_command("samtools", "dict", "-o", self.reference.with_suffix(".dict"), self.reference)
        self.cds = self.root / "coding.bed"
        self.cds.write_text("chr1\t0\t150\n")
        self.cache = self.root / "vep-cache"
        cache_info = self.cache / "homo_sapiens/116_GRCh38/info.txt"
        cache_info.parent.mkdir(parents=True)
        cache_info.write_text("fixture\n")

        self.hisat_index = self.root / "hisat-index"
        for number in range(1, 9):
            Path(f"{self.hisat_index}.{number}.ht2").touch()
        self.write_config(
            self.project / "pipeline.env",
            DATASET_SETTINGS_VERSION=2, THREADS=1, REFERENCE_FASTA=self.reference,
            PON_VCF="fixture", GERMLINE_VCF="fixture", FUNCOTATOR_SOURCES="fixture",
            HISAT2_INDEX=self.hisat_index, HISAT2_INDEX_EXTENSION="ht2",
        )
        self.config = self.root / "host.env"
        self.write_config(
            self.config, dir_work=self.project, dir_out="", REFERENCE_FASTA=self.reference,
            CDS_BED=self.cds, RNA_EDITING_BED="", CALLABLE_DP=1, VEP_CACHE_DIR=self.cache,
            VEP_CACHE_VERSION=116, VEP_ASSEMBLY="GRCh38", VEP_GTF="", ensembl_vep="vep",
            stage2_hisat2_realign="YES", stage3_hisat2_realign="YES",
        )

        tools = self.root / "bin"
        tools.mkdir()
        for tool in ("bwa", "gatk", "hisat2", "vep"):
            launcher = tools / tool
            command = shlex.join([sys.executable, str(Path(__file__).resolve()), "--fixture-tool", tool])
            launcher.write_text(f'#!/bin/bash\nexec {command} "$@"\n')
            launcher.chmod(0o755)
        self.tool_env = {
            **os.environ,
            "PATH": f"{tools}:{os.environ['PATH']}",
            "MUTECT_REGRESSION_FIXTURE": str(self.root),
            "MUTECT_REGRESSION_FAIL_MARK_DUPLICATES": "0",
            "PYTHONDONTWRITEBYTECODE": "1",
        }

    @staticmethod
    def write_config(path, **settings):
        path.write_text("".join(f"{key}={shlex.quote(str(value))}\n" for key, value in settings.items()))

    def run_command(self, *args, expected=0, env=None, input_text=None):
        result = subprocess.run(
            args, cwd=self.root, env=env, input=input_text, text=True,
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=45,
        )
        self.assertEqual(result.returncode, expected, f"{shlex.join(map(str, args))}\n{result.stdout}")
        return result.stdout

    def run_pipeline(self, script, *args, expected=0, env=None):
        return self.run_command(
            "bash", REPO / script, "--env", self.config, *args,
            expected=expected, env=self.tool_env if env is None else env,
        )

    def make_bam(self, sample, start, path):
        path.parent.mkdir(parents=True, exist_ok=True)
        sequence = FASTA_BASES[start - 1:start + 49]
        sam = (
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n"
            f"@RG\tID:{sample}\tSM:{sample}\n"
            f"read\t0\tchr1\t{start}\t60\t50M\t*\t0\t0\t{sequence}\t{'I' * 50}\tRG:Z:{sample}\n"
        )
        self.run_command("samtools", "view", "-b", "-o", path, "-", input_text=sam)
        self.run_command("samtools", "index", path)
        return sam

    def prepare_stage1(self, sample, start):
        stage = self.project / sample / "stage1"
        bam = stage / f"{sample}.presplit.bam"
        sam = self.make_bam(sample, start, bam)
        (stage / f"{sample}.split.bam").symlink_to(bam)
        (stage / "complete").write_text(f"{sample}\n")
        return sam

    def make_calls(self, path, sample, rows):
        path.parent.mkdir(parents=True, exist_ok=True)
        header = (
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
            '##INFO=<ID=AS_FilterStatus,Number=A,Type=String,Description="Allele filters">\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depth">\n'
            '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fraction">\n'
            f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}\n"
        )
        records = "".join(
            f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tAS_FilterStatus={status}\tGT:DP:AD:AF\t{fmt}\n"
            for pos, ref, alt, status, fmt in rows
        )
        self.run_command("bcftools", "view", "-Oz", "-o", path, "-", input_text=header + records)
        self.run_command("bcftools", "index", "-t", path)
        Path(f"{path}.stats").write_text("fixture stats\n")

    def assert_alleles(self, path, expected):
        with path.open(newline="") as stream:
            found = [(row["chrom"], int(row["pos"]), row["ref"], row["alt"])
                     for row in csv.DictReader(stream, delimiter="\t")]
        self.assertCountEqual(found, expected)

    def test_multiallelic_filters_in_stages_4_and_6(self):
        rows = [
            (20, "A", "C,G", "SITE|SITE", "1/2:20:10,6,4:0.3,0.2"),
            (21, "A", "C,G", "SITE|weak_evidence", "1/2:20:10,6,4:0.3,0.2"),
            (22, "A", "C,G", "weak_evidence,strand_bias|SITE", "1/2:20:10,6,4:0.3,0.2"),
        ]
        expected = [("chr1", pos, "A", alt) for pos, alt in ((20, "C"), (20, "G"), (21, "C"), (22, "G"))]
        for sample in ("PRE", "POST"):
            self.prepare_stage1(sample, 1)
            stage = self.project / sample / "stage2"
            filtered = stage / "filtered.vcf.gz"
            self.make_calls(filtered, sample, rows)
            for suffix in ("", ".tbi", ".stats"):
                shutil.copyfile(f"{filtered}{suffix}", stage / f"final.vcf.gz{suffix}")
            (stage / "filtered.vcf.gz.filtering_stats.tsv").write_text("fixture filtering stats\n")
        pairs = self.root / "pairs.tsv"
        pairs.write_text("sample_id\tperson_id\tstatus\nPRE\tP1\tPRE\nPOST\tP1\tPOST\n")
        self.run_pipeline("4_run_tumor_paired.sh", "--pairs", pairs)
        self.assert_alleles(self.project / "stage4/cohort/pairs/P1/paired_variants.tsv", expected)
        self.run_pipeline("6_run_vep_extended.sh", "--scenario", "tumor-only", "--sample-id", "PRE")
        self.assert_alleles(self.project / "stage6/tumor-only/PRE/extended_variants.tsv", expected)

    def test_deletion_anchor_and_empty_normal_in_targeted_realignment(self):
        (self.root / "tumor.sam").write_text(self.prepare_stage1("T", 75))
        normal = self.root / "normal.bam"
        self.make_bam("N", 300, normal)
        self.make_calls(self.root / "discovery.vcf.gz", "T", [(100, "ACG", "A", "SITE", "0/1:10:5,5:0.5")])
        self.run_pipeline("2_run_rna_mutect.sh", "T")
        stage3_log = self.run_pipeline(
            "3_run_matched_normal.sh", "--normal-bam", normal, "--normal-sample-name", "N", "T",
        )
        self.assertIn("Using the original normal BAM for the targeted call", stage3_log)
        calls = [json.loads(line) for line in (self.root / "mutect2.jsonl").read_text().splitlines()]
        targeted = [call for call in calls if "-L" in call]
        self.assertEqual(len(targeted), 2)
        for stage, call in zip(("stage2", "stage3"), targeted):
            with self.subTest(stage=stage):
                output = self.project / "T" / stage
                intervals = output / "hisat2/variants.interval_list"
                self.assertEqual((output / "hisat2/variants.bed").read_text(), "chr1\t99\t102\n")
                self.assertEqual(intervals.read_text().splitlines()[-1], "chr1\t100\t102\t+\tdeletion")
                self.assertEqual(call[call.index("-L") + 1], str(intervals))
                self.assertEqual(self.run_command(
                    "bcftools", "query", "-f", r"%POS\t%REF\t%ALT\n", output / "final.vcf.gz"
                ), "100\tACG\tA\n")
        matched = targeted[1]
        inputs = [matched[index + 1] for index, arg in enumerate(matched) if arg == "-I"]
        self.assertEqual(inputs, [
            str(self.project / "T/stage3/hisat2/tumor.realigned.bam"), str(normal),
        ])
        self.assertEqual(matched[matched.index("-normal") + 1], "N")

    def test_failed_wes_retries_preserve_published_outputs(self):
        (self.root / "normal.sam").write_text(self.make_bam("N", 300, self.root / "fixture-normal.bam"))
        for suffix in ("amb", "ann", "bwt", "pac", "sa"):
            Path(f"{self.reference}.{suffix}").write_text("fixture index\n")
        for mate in ("R1.fq.gz", "R2.fq.gz"):
            with gzip.open(self.root / mate, "wt") as stream:
                stream.write("@read\nAAAA\n+\nIIII\n")
        wes_config = self.root / "wes.env"
        self.write_config(wes_config, WES_DIR_IN=self.root, WES_ALIGNER="bwa")
        args = ("--wes-env", wes_config, "N")
        self.run_pipeline("prepare_wes_bam.sh", *args, "R1.fq.gz", "R2.fq.gz")
        output = self.project / "N/wes"
        bam = output / "N.wes.bam"
        files = (bam, output / "N.wes.bam.bai", output / "complete")
        original = [path.read_bytes() for path in files]
        self.assertEqual(original[-1], b"N\n")
        for first_mate, failure, status, message in (
            ("typo.fq.gz", "0", 1, "typo.fq.gz"),
            ("R1.fq.gz", "1", 17, "Injected MarkDuplicates failure"),
        ):
            with self.subTest(first_mate=first_mate, mark_duplicates_failure=failure):
                env = {**self.tool_env, "MUTECT_REGRESSION_FAIL_MARK_DUPLICATES": failure}
                console = self.run_pipeline("prepare_wes_bam.sh", *args, first_mate, "R2.fq.gz",
                                            expected=status, env=env)
                match = re.search(r"^WES failure log: (.+)$", console, re.MULTILINE)
                if match:
                    log = Path(match[1])
                    self.assertEqual(log.parent, TEMP_ROOT)
                    self.assertTrue(log.name.startswith("wes-failed."), console)
                    self.addCleanup(log.unlink, missing_ok=True)
                for path in files:
                    self.assertTrue(path.is_file(), f"Published output was removed: {path.name}")
                self.assertEqual([path.read_bytes() for path in files], original)
                self.assertIsNotNone(match, console)
                self.assertIn(message, log.read_text())
                self.run_command("samtools", "quickcheck", bam)
                self.assertIn("read\t", self.run_command("samtools", "view", bam, "chr1:300-349"))


def fixture_tool(tool, args):
    """Replace the expensive external programs while retaining the real shell workflow."""
    root = Path(os.environ["MUTECT_REGRESSION_FIXTURE"])

    def option(name):
        return args[args.index(name) + 1]

    if tool == "bwa":
        print((root / "normal.sam").read_text(), end="")
        return
    if tool == "hisat2":
        Path(option("--summary-file")).write_text("fixture alignment\n")
        print((root / "tumor.sam").read_text(), end="")
        return
    if tool == "vep":
        fields = option("--fields").split(",")
        with Path(option("--output_file")).open("w") as output:
            print("#" + "\t".join(fields), file=output)
            for line in Path(option("--input_file")).read_text().splitlines():
                if line.startswith("#"):
                    continue
                _, _, identifier, _, alt, *_ = line.split("\t")
                row = {
                    "Uploaded_variation": identifier, "Allele": alt,
                    "Gene": "GENE1", "SYMBOL": "GENE1", "Feature": "T1",
                    "Feature_type": "Transcript", "Consequence": "missense_variant",
                    "BIOTYPE": "protein_coding", "CANONICAL": "YES",
                }
                print(*(row.get(field, "-") for field in fields), sep="\t", file=output)
        return

    operation = args[2]  # run_gatk prepends --java-options and its value.
    if operation == "Mutect2":
        with (root / "mutect2.jsonl").open("a") as log:
            print(json.dumps(args[3:]), file=log)
        for suffix in ("", ".tbi", ".stats"):
            shutil.copyfile(root / f"discovery.vcf.gz{suffix}", f"{option('-O')}{suffix}")
    elif operation == "Funcotator":
        # MAF starts after the VCF anchor for this deletion.
        Path(option("--output")).write_text(
            "Hugo_Symbol\tEntrez_Gene_Id\tCenter\tNCBI_Build\tChromosome\tStart_Position\tEnd_Position\n"
            "GENE1\t0\tfixture\tGRCh38\tchr1\t101\t102\n"
        )
    elif operation == "BedToIntervalList":
        with Path(option("-O")).open("w") as output:
            output.write(Path(option("-SD")).read_text())
            for line in Path(option("-I")).read_text().splitlines():
                chrom, start, end = line.split("\t")
                print(chrom, int(start) + 1, end, "+", "deletion", sep="\t", file=output)
    elif operation == "SamToFastq":
        for flag in ("-F", "-F2"):
            with gzip.open(option(flag), "wt") as stream:
                stream.write("@read\nAAAA\n+\nIIII\n")
    elif operation == "MarkDuplicates":
        if os.environ["MUTECT_REGRESSION_FAIL_MARK_DUPLICATES"] == "1":
            print("Injected MarkDuplicates failure", file=sys.stderr)
            raise SystemExit(17)
        shutil.copyfile(option("-I"), option("-O"))
        Path(option("-M")).write_text("fixture duplicate metrics\n")
    else:
        raise SystemExit(f"Unexpected fixture GATK operation: {operation}")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--fixture-tool"]:
        fixture_tool(sys.argv[2], sys.argv[3:])
    else:
        unittest.main(verbosity=2)
