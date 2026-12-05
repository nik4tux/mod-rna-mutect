"""Annotate and summarize Stage 4 SNVs with a single VEP run."""

import argparse
from collections import defaultdict
import csv
from pathlib import Path
import re


TRANSCRIPT_FIELDS = (
    "SYMBOL", "Gene", "Feature", "Feature_type", "BIOTYPE", "CANONICAL",
    "Consequence", "HGVSc", "HGVSp",
)
PROTEIN_CHANGING = {
    "missense_variant", "stop_gained", "stop_lost", "start_lost",
    "protein_altering_variant",
}
EVIDENCE_FIELDS = (
    "chrom", "pos", "ref", "alt", "pre_pass", "post_pass", "pre_callable",
    "post_callable", "status", "pre_dp", "pre_alt", "pre_af", "post_dp",
    "post_alt", "post_af",
)
SUMMARY_FIELDS = (
    "person_id", "pre_sample", "post_sample", "shared_callable_bases",
    "pre_nonsynonymous_snv_candidates", "post_nonsynonymous_snv_candidates",
    "pre_nonsynonymous_snv_per_mb", "post_nonsynonymous_snv_per_mb",
    "delta_nonsynonymous_snv_per_mb_post_minus_pre",
    "pre_no_coding_transcript", "post_no_coding_transcript",
)


def tsv_rows(path, required):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = set(required) - set(reader.fieldnames or ())
        if missing:
            raise ValueError(f"Missing columns in {path}: {', '.join(sorted(missing))}")
        yield from reader


def selected_pairs(stage4, selected):
    pairs = {}
    required = ("person_id", "pre_sample", "post_sample", "shared_callable_bases")
    for row in tsv_rows(stage4 / "paired_summary.tsv", required):
        person = row["person_id"]
        if selected and person != selected:
            continue
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", person) or person in pairs:
            raise ValueError(f"Invalid or duplicate Stage 4 person ID: {person}")
        pairs[person] = row
    if not pairs:
        raise ValueError("No selected patients in the Stage 4 summary")
    return pairs


def snv_rows(stage4, person):
    path = stage4 / "pairs" / person / "paired_variants.tsv"
    for row in tsv_rows(path, (*EVIDENCE_FIELDS, "type")):
        if row["type"] == "SNV":
            yield row


def variant_key(row):
    return row["chrom"], int(row["pos"]), row["ref"], row["alt"]


def write_input(stage4, selected, fai, output):
    with fai.open(encoding="utf-8") as handle:
        contigs = {fields[0]: int(fields[1]) for fields in map(str.split, handle)}
    order = {name: index for index, name in enumerate(contigs)}
    distinct = {variant_key(row) for person in selected_pairs(stage4, selected)
                for row in snv_rows(stage4, person)}
    for chrom, pos, ref, alt in distinct:
        if chrom not in order or not 1 <= pos <= contigs[chrom]:
            raise ValueError(f"Stage 4 SNV outside the reference: {chrom}:{pos}")
        if len(ref) != 1 or len(alt) != 1 or not set(ref + alt) <= set("ACGT") or ref == alt:
            raise ValueError(f"Invalid Stage 4 SNV at {chrom}:{pos}: {ref}>{alt}")
    with output.open("w", encoding="utf-8") as handle:
        print("##fileformat=VCFv4.2", file=handle)
        for name, length in contigs.items():
            print(f"##contig=<ID={name},length={length}>", file=handle)
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", sep="\t", file=handle)
        for index, allele in enumerate(sorted(distinct, key=lambda key: (order[key[0]], *key[1:])), 1):
            chrom, pos, ref, alt = allele
            print(chrom, pos, f"snv{index}", ref, alt, ".", "PASS", ".", sep="\t", file=handle)


def read_vep(path, ids):
    annotations = defaultdict(list)
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            header = line.lstrip("#").strip().replace("Uploaded variation", "Uploaded_variation").split("\t")
            break
        else:
            raise ValueError(f"Missing VEP table header: {path}")
        missing = {"Uploaded_variation", "Allele", *TRANSCRIPT_FIELDS} - set(header)
        if missing:
            raise ValueError(f"Missing VEP columns: {', '.join(sorted(missing))}")
        for row in csv.DictReader(handle, fieldnames=header, delimiter="\t"):
            name = row["Uploaded_variation"]
            if name not in ids or row["Allele"] != ids[name][3]:
                raise ValueError(f"Unexpected VEP allele or variant ID: {name}")
            annotations[ids[name]].append(row)
    if ids and not annotations:
        raise ValueError("VEP returned no annotations. Check the reference and transcript resource.")
    return annotations


def protein_coding(row):
    return row["Feature_type"] == "Transcript" and row["BIOTYPE"] == "protein_coding"


def protein_changing(row):
    return protein_coding(row) and bool(PROTEIN_CHANGING.intersection(row["Consequence"].split(",")))


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)
    if path.stat().st_size == 0:
        raise ValueError(f"Empty output table: {path}")


def report_pair(stage4, person, metadata, annotations, destination):
    destination.mkdir(parents=True)
    transcript_rows, variant_rows = [], []
    genes = defaultdict(lambda: (set(), set()))
    pre_count = post_count = pre_unannotated = post_unannotated = 0
    for row in snv_rows(stage4, person):
        allele = variant_key(row)
        consequences = annotations.get(allele, ())
        coding = any(map(protein_coding, consequences))
        nonsynonymous = any(map(protein_changing, consequences))
        evidence = tuple(row[field] for field in EVIDENCE_FIELDS)
        variant_rows.append((*evidence, int(coding), int(nonsynonymous), len(consequences)))
        shared = row["pre_callable"] == row["post_callable"] == "1"
        pre, post = row["pre_pass"] == "1", row["post_pass"] == "1"
        if shared:
            pre_count += pre and nonsynonymous
            post_count += post and nonsynonymous
            pre_unannotated += pre and not coding
            post_unannotated += post and not coding
        for consequence in consequences:
            alters_protein = protein_changing(consequence)
            transcript_rows.append((*evidence, *(consequence[k] for k in TRANSCRIPT_FIELDS), int(alters_protein)))
            if shared and alters_protein and consequence["Gene"] not in ("", "-"):
                pre_gene, post_gene = genes[(consequence["Gene"], consequence["SYMBOL"])]
                if pre:
                    pre_gene.add(allele)
                if post:
                    post_gene.add(allele)

    write_table(destination / "annotated_snvs.tsv",
                (*EVIDENCE_FIELDS, "protein_coding_transcript", "nonsynonymous", "annotation_rows"),
                variant_rows)
    write_table(destination / "transcript_consequences.tsv",
                (*EVIDENCE_FIELDS, *TRANSCRIPT_FIELDS, "nonsynonymous"), transcript_rows)
    write_table(destination / "gene_summary.tsv",
                ("gene_id", "gene_symbol", "pre_nonsynonymous_snvs", "post_nonsynonymous_snvs",
                 "shared_nonsynonymous_snvs"),
                ((gene, symbol, len(pre), len(post), len(pre & post))
                 for (gene, symbol), (pre, post) in sorted(genes.items())))
    bases = int(metadata["shared_callable_bases"])
    density = [f"{value * 1_000_000 / bases:.6f}" if bases else "NA"
               for value in (pre_count, post_count, post_count - pre_count)]
    return (person, metadata["pre_sample"], metadata["post_sample"], bases, pre_count, post_count,
            *density, pre_unannotated, post_unannotated)


def write_reports(stage4, selected, vcf, annotation, output):
    ids = {}
    with vcf.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#"):
                chrom, pos, name, ref, alt, *_ = line.rstrip("\n").split("\t")
                ids[name] = (chrom, int(pos), ref, alt)
    annotations = read_vep(annotation, ids)
    rows = [report_pair(stage4, person, metadata, annotations, output / "pairs" / person)
            for person, metadata in selected_pairs(stage4, selected).items()]
    write_table(output / "paired_nonsynonymous_summary.tsv", SUMMARY_FIELDS, rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    prepare = commands.add_parser("prepare")
    report = commands.add_parser("report")
    for command in (prepare, report):
        command.add_argument("stage4", type=Path)
        command.add_argument("person")
    for field in ("fai", "vcf"):
        prepare.add_argument(field, type=Path)
    for field in ("vcf", "annotation", "output"):
        report.add_argument(field, type=Path)
    args = parser.parse_args()
    try:
        if args.mode == "prepare":
            write_input(args.stage4, args.person, args.fai, args.vcf)
        else:
            write_reports(args.stage4, args.person, args.vcf, args.annotation, args.output)
    except (OSError, ValueError) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
