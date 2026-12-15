#!/usr/bin/env python3
"""Annotate paired RNA candidates and measure predefined GRCh38 hotspots."""

import argparse
from collections import Counter, defaultdict
from contextlib import closing
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
from urllib.parse import unquote

from rna_paired import DNA, ID, allele_key, command_lines, evidence, paired_pileup
from rna_vep_report import EVIDENCE_FIELDS, selected_pairs, tsv_rows, write_table


LOCUS = EVIDENCE_FIELDS[:4]
IDENTITY = ("person_id", "pre_sample", "post_sample")
SUMMARY = (*IDENTITY, "civic_release", "civic_matches", "hotspots", "gene_only_genes")
EVIDENCE_DETAILS = ("evidence_type", "evidence_level", "evidence_direction", "significance",
                    "therapies", "variant_origin", "citation", "citation_id", "source_type", "evidence_id")
MATCHES = (*IDENTITY, "variant_id", *EVIDENCE_FIELDS, "gene", "civic_variant",
           "civic_variant_id", "match_method", "matched_hgvsc", "molecular_profile",
           "molecular_profile_id", "disease", "doid", "disease_match", *EVIDENCE_DETAILS)
HOTSPOTS = (*IDENTITY, "label", *LOCUS, "type", "pre_pass", "post_pass", "min_depth",
            "pre_dp", "pre_alt", "pre_af", "pre_status",
            "post_dp", "post_alt", "post_af", "post_status")
GENES = (*IDENTITY, "gene", "candidates_without_allele_match")
CIVIC_VARIANTS = ("variant_id", "variant", "gene", "feature_type", "is_flagged", "hgvs_descriptions",
                  "chromosome", "start", "stop", "reference_bases", "variant_bases", "reference_build",
                  "single_variant_molecular_profile_id")
CIVIC_PROFILES = ("molecular_profile_id", "variant_ids", "is_flagged")
CIVIC_EVIDENCE = ("molecular_profile", "molecular_profile_id", "disease", "doid",
                  "evidence_type", "evidence_level", "evidence_direction", "significance",
                  "therapies", "variant_origin", "citation", "citation_id", "source_type",
                  "evidence_id", "evidence_status", "is_flagged")
CIVIC_FILES = ("VariantSummaries.tsv", "MolecularProfileSummaries.tsv", "ClinicalEvidenceSummaries.tsv")
# GRCh38 primary chromosome RefSeq accession versions (NCBI GCF_000001405).
ACCESSIONS = dict(zip(
    (f"NC_{i:06d}.{v}" for i, v in enumerate(
        (11, 12, 12, 12, 10, 12, 14, 11, 12, 11, 10, 12,
         11, 9, 10, 10, 11, 10, 10, 11, 9, 11, 11, 10), 1)),
    (*map(str, range(1, 23)), "X", "Y"),
))
ACCESSIONS["NC_012920.1"] = "M"
POSITION = r"[1-9][0-9]*"
GENOMIC = re.compile(
    rf"(NC_[0-9]+\.[0-9]+):g\.({POSITION})(?:_({POSITION}))?"
    r"(?:(?P<ref>[ACGT]+)>(?P<alt>[ACGT]+)|(?P<edit>delins|del|ins|dup)(?P<bases>[ACGT]*))"
)
CODING = re.compile(
    r"(ENST[0-9]+\.[0-9]+):c\.[*0-9_+-]+"
    r"(?:[ACGT]+>[ACGT]+|(?:delins|ins)[ACGT]+|(?:del|dup)[ACGT]*)"
)


def key(row):
    return row["chrom"], int(row["pos"]), row["ref"], row["alt"]


def identity(row):
    return tuple(row[field] for field in IDENTITY)


def sequence_allele(ref, alt):
    return ref and alt and ref != alt and set(ref + alt) <= DNA


class Reference:
    def __init__(self, path):
        self.path = path
        with Path(f"{path}.fai").open(encoding="utf-8") as index:
            self.index = {row[0]: tuple(map(int, row[1:5])) for row in map(str.split, index)}
        for chrom in ("chr1", "1"):
            if self.index.get(chrom, (None,))[0] == 248956422:
                self.prefix = "chr" if chrom.startswith("chr") else ""
                break
        else:
            raise ValueError("Expected a GRCh38 FASTA and its .fai index")
        self.fasta = path.open("rb")
        if self.fasta.read(1) != b">":
            self.fasta.close()
            raise ValueError("Expected an uncompressed GRCh38 FASTA")

    def bases(self, chrom, start, stop):
        length, offset, width, stride = self.index[chrom]
        if not 1 <= start <= stop <= length:
            raise ValueError(f"Position outside GRCh38 reference: {chrom}:{start}-{stop}")
        first, last = start - 1, stop - 1
        first = first // width * stride + first % width
        last = last // width * stride + last % width
        self.fasta.seek(offset + first)
        return self.fasta.read(last - first + 1).replace(b"\r", b"").replace(b"\n", b"").decode().upper()

    def chrom(self, name):
        name = name.removeprefix("chr")
        if name in ("M", "MT"):
            return "chrM" if self.prefix else "MT"
        return self.prefix + name


def genomic_allele(ref, chrom, start, stop, operation, bases):
    """Convert a concrete genomic HGVS edit to its anchored VCF representation."""
    if chrom not in ref.index or not 1 <= start <= stop <= ref.index[chrom][0]:
        return None
    if stop - start > 1000:
        return None
    observed = ref.bases(chrom, start, stop)
    if operation == "delins" and bases:
        return chrom, start, observed, bases
    if operation == "del" and start > 1 and bases in ("", observed):
        return chrom, start - 1, ref.bases(chrom, start - 1, stop), ref.bases(chrom, start - 1, start - 1)
    if operation == "ins" and stop == start + 1 and bases:
        anchor = observed[0]
        return chrom, start, anchor, anchor + bases
    if operation == "dup" and bases in ("", observed):
        anchor = observed[-1]
        return chrom, stop, anchor, anchor + observed
    return None


def civic_coordinates(row, descriptions, ref):
    alleles = set()
    for description in descriptions:
        match = GENOMIC.fullmatch(description)
        if not match or match[1] not in ACCESSIONS:
            continue
        chrom = ref.chrom(ACCESSIONS[match[1]])
        start, stop = int(match[2]), int(match[3] or match[2])
        if match["edit"]:
            allele = genomic_allele(ref, chrom, start, stop, match["edit"], match["bases"])
        elif stop - start + 1 == len(match["ref"]):
            allele = chrom, start, match["ref"], match["alt"]
        else:
            allele = None
        if allele:
            alleles.add(allele)
    if row["reference_build"] == "GRCh38" and row["start"].isdigit() and row["stop"].isdigit():
        chrom = ref.chrom(row["chromosome"])
        start, stop = int(row["start"]), int(row["stop"])
        source, alt = row["reference_bases"], row["variant_bases"]
        if alt in ("", "-") and source and set(source) <= DNA:
            allele = genomic_allele(ref, chrom, start, stop, "del", source)
            if allele:
                alleles.add(allele)
        elif stop - start + 1 == len(source) and sequence_allele(source, alt):
            alleles.add((chrom, start, source, alt))
    return alleles


def normalize(alleles, ref, scratch, strict):
    valid = []
    rejected = set()
    for allele in sorted(set(alleles)):
        chrom, pos, source, alt = allele
        stop = pos + len(source) - 1
        if (chrom not in ref.index or not sequence_allele(source, alt)
                or not 1 <= pos <= stop <= ref.index[chrom][0]
                or ref.bases(chrom, pos, stop) != source):
            if strict:
                raise ValueError(f"Invalid hotspot allele for GRCh38: {allele}")
            rejected.add(allele)
        else:
            valid.append(allele)
    if not valid:
        return {}, rejected
    path = scratch / "normalize.vcf"
    with path.open("w", encoding="utf-8") as file:
        print("##fileformat=VCFv4.2", file=file)
        for chrom in sorted({item[0] for item in valid}):
            print(f"##contig=<ID={chrom},length={ref.index[chrom][0]}>", file=file)
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", sep="\t", file=file)
        for index, (chrom, pos, source, alt) in enumerate(valid):
            print(chrom, pos, index, source, alt, ".", ".", ".", sep="\t", file=file)
    result = {}
    with command_lines(["bcftools", "norm", "-f", ref.path, "-c", "e", "-Ov", path]) as lines:
        for line in lines:
            if not line.startswith("#"):
                chrom, pos, identifier, source, alt, *_ = line.split("\t")
                result[valid[int(identifier)]] = chrom, int(pos), source, alt
    if len(result) != len(valid):
        raise ValueError("bcftools normalization did not return all validated alleles")
    return result, rejected


def validate_civic_export(folder):
    for name, columns in zip(CIVIC_FILES, (CIVIC_VARIANTS, CIVIC_PROFILES, CIVIC_EVIDENCE), strict=True):
        with closing(tsv_rows(folder / name, columns)) as rows:
            if next(rows, None) is None:
                raise ValueError(f"No data rows in {folder / name}")


def load_civic(folder, ref, scratch):
    variants = {}
    raw = defaultdict(set)
    transcript = defaultdict(set)
    genes = set()
    for row in tsv_rows(folder / CIVIC_FILES[0], CIVIC_VARIANTS):
        if row["feature_type"] != "Gene" or row["is_flagged"] != "false" or not row["gene"]:
            continue
        identifier = str(int(row["variant_id"]))
        if identifier in variants:
            raise ValueError(f"Duplicate CIViC variant ID {identifier}")
        variants[identifier] = row
        genes.add(row["gene"])
        descriptions = row["hgvs_descriptions"].split(",")
        raw[identifier] = civic_coordinates(row, descriptions, ref)
        for description in descriptions:
            if CODING.fullmatch(description):
                transcript[description].add(identifier)
    normalized, rejected = normalize((allele for alleles in raw.values() for allele in alleles),
                                     ref, scratch, strict=False)
    genomic = defaultdict(set)
    for identifier, alleles in raw.items():
        for allele in alleles:
            if allele in normalized:
                genomic[normalized[allele]].add(identifier)

    profiles = {}
    for row in tsv_rows(folder / CIVIC_FILES[1], CIVIC_PROFILES):
        ids = row["variant_ids"].split(",")
        identifier = ids[0].strip()
        if (len(ids) == 1 and identifier in variants and row["is_flagged"] == "false"
                and row["molecular_profile_id"] == variants[identifier]["single_variant_molecular_profile_id"]):
            profiles[row["molecular_profile_id"]] = identifier
    items = defaultdict(list)
    seen = set()
    for row in tsv_rows(folder / CIVIC_FILES[2], CIVIC_EVIDENCE):
        identifier = profiles.get(row["molecular_profile_id"])
        if identifier and row["evidence_status"] == "accepted" and row["is_flagged"] == "false":
            eid = str(int(row["evidence_id"]))
            if eid in seen:
                raise ValueError(f"Duplicate CIViC evidence ID {eid}")
            seen.add(eid)
            items[identifier].append(row)
    print(f"CIViC: {len(genomic)} normalized GRCh38 alleles, {len(transcript)} versioned coding HGVS "
          f"keys, {len(rejected)} genomic alleles rejected by reference validation.")
    return variants, genomic, transcript, raw, items, genes


def load_hotspots(path, ref, scratch):
    if path is None:
        return []
    rows = [(row["label"], key(row)) for row in tsv_rows(path, ("label", *LOCUS))]
    if not rows or any(not label.strip() for label, _ in rows):
        raise ValueError("Hotspot panel needs at least one row and nonempty labels")
    normalized, _ = normalize((allele for _, allele in rows), ref, scratch, strict=True)
    result = [(label, normalized[allele]) for label, allele in rows]
    if len({allele for _, allele in result}) != len(result):
        raise ValueError("Duplicate hotspot alleles after GRCh38 normalization")
    return result


def hotspot_status(dp, alt, depth):
    if dp == 0:
        return "NO_COVERAGE"
    if dp < depth:
        return "LOW_COVERAGE"
    if alt == "NA":
        return "UNCOUNTABLE"
    return "ALT_OBSERVED" if alt else "ALT_NOT_OBSERVED"


def hotspot_rows(patient, panel, original, args, scratch):
    positions = scratch / "hotspots.bed"
    with positions.open("w", encoding="utf-8") as file:
        for chrom, pos in sorted({allele[:2] for _, allele in panel}):
            print(chrom, pos - 1, pos, sep="\t", file=file)
    bams = []
    for sample in identity(patient)[1:]:
        if not ID.fullmatch(sample):
            raise ValueError(f"Invalid sample ID: {sample!r}")
        bam = args.bam_root / sample / "stage1" / f"{sample}.presplit.bam"
        subset = scratch / f"{sample}.hotspots.bam"
        subprocess.run(["samtools", "view", "-M", "-L", positions, "-b", "-o", subset, bam], check=True)
        bams.append(subset)
    pileup = paired_pileup(bams, args.reference, positions, patient["min_mapq"], patient["min_baseq"])
    min_depth = int(patient["min_depth"])
    for label, allele in panel:
        row = original.get(allele)
        kind, token = allele_key(*allele[2:])
        support = []
        for counts in pileup.get(allele[:2], (Counter(), Counter())):
            dp, alt, af = evidence(counts, token)
            support.extend((dp, alt, af, hotspot_status(dp, alt, min_depth)))
        yield (*identity(patient), label, *allele, kind,
               row["pre_pass"] if row else "NA", row["post_pass"] if row else "NA", min_depth, *support)


def match_transcripts(path, aliases, genomic_candidates, raw_coordinates):
    hits = defaultdict(set)
    if not aliases:
        return hits
    for row in tsv_rows(path, ("variant_id", *LOCUS, "Feature", "HGVSc")):
        hgvs = unquote(row["HGVSc"])
        match = CODING.fullmatch(hgvs)
        if not match or row["Feature"] not in (match[1], match[1].split(".")[0]):
            continue
        expected = genomic_candidates.get(row["variant_id"])
        if expected is None:
            continue
        for identifier in aliases.get(hgvs, ()):
            if expected != key(row):
                raise ValueError(f"Stage 6 transcript and variant coordinates disagree for {row['variant_id']}")
            # Explicit GRCh38 coordinates take precedence, including a failed REF check.
            if not raw_coordinates[identifier]:
                hits[row["variant_id"]].add((identifier, hgvs))
    return hits


def disease_id(value):
    return str(int(value.removeprefix("DOID:"))) if value else ""


def collect(args, patients, civic, panel, civic_release, scratch):
    variants, genomic, aliases, raw_coordinates, items, civic_genes = civic
    disease = {}
    if args.diseases:
        for row in tsv_rows(args.diseases, ("person_id", "doid")):
            if row["person_id"] in disease or row["person_id"] not in patients:
                raise ValueError(f"Duplicate or unknown disease patient: {row['person_id']}")
            disease[row["person_id"]] = disease_id(row["doid"])
    source = args.stage6_dir / "extended_variants.tsv"
    cohort = {person: {} for person in patients}
    ids = {}
    for row in tsv_rows(source, (*IDENTITY, "variant_id", *EVIDENCE_FIELDS, "SYMBOL")):
        person = row["person_id"]
        allele = key(row)
        if person not in cohort or identity(row) != identity(patients[person]) or allele in cohort[person]:
            raise ValueError(f"Unexpected, inconsistent, or duplicate Stage 6 row for {person}")
        if ids.setdefault(row["variant_id"], allele) != allele:
            raise ValueError(f"Conflicting coordinate for Stage 6 variant {row['variant_id']}")
        cohort[person][allele] = row
    transcripts = match_transcripts(args.stage6_dir / "transcript_annotations.tsv", aliases, ids, raw_coordinates)

    matches, hotspots, genes, summaries = [], [], [], []
    for person, patient in patients.items():
        rows = cohort[person]
        stage4_path = args.stage4_dir / "pairs" / person / "paired_variants.tsv"
        stage4_count = 0
        for stage4_row in tsv_rows(stage4_path, EVIDENCE_FIELDS):
            stage4_count += 1
            stage6_row = rows.get(key(stage4_row))
            if stage6_row is None or any(stage6_row[name] != stage4_row[name] for name in EVIDENCE_FIELDS):
                raise ValueError(f"Stage 4 and 6 evidence differs for {person}: {key(stage4_row)}")
        if stage4_count != len(rows):
            raise ValueError(f"Stage 4 and 6 candidate counts differ for {person}")
        markers = 0
        counts = Counter()
        for allele, row in rows.items():
            exact = dict.fromkeys(genomic.get(allele, ()), "")
            for identifier, hgvs in sorted(transcripts.get(row["variant_id"], ())):
                exact.setdefault(identifier, hgvs)
            if not exact:
                counts.update(set(row["SYMBOL"].split("|")) & civic_genes)
                continue
            markers += 1
            for identifier, hgvs in sorted(exact.items()):
                variant = variants[identifier]
                for item in items.get(identifier) or [{}]:
                    item_disease = disease_id(item.get("doid", ""))
                    disease_match = "UNKNOWN"
                    if disease.get(person) and item_disease:
                        disease_match = "MATCH" if item_disease == disease[person] else "OTHER_DISEASE"
                    matches.append((*identity(row), row["variant_id"], *(row[x] for x in EVIDENCE_FIELDS),
                                    variant["gene"], variant["variant"], identifier,
                                    "TRANSCRIPT_HGVSC" if hgvs else "GRCH38_ALLELE", hgvs,
                                    *(item.get(x, "") for x in ("molecular_profile", "molecular_profile_id", "disease", "doid")),
                                    disease_match, *(item.get(x, "") for x in EVIDENCE_DETAILS)))
        if panel:
            hotspots.extend(hotspot_rows(patient, panel, rows, args, scratch))
        genes.extend((*identity(patient), gene, total) for gene, total in sorted(counts.items()))
        summaries.append((*identity(patient), civic_release, markers, len(panel), len(counts)))
    return ((SUMMARY, summaries), (MATCHES, matches), (HOTSPOTS, hotspots), (GENES, genes))


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, epilog="Read CIVIC_DIR and CIVIC_RELEASE from the environment.",
        allow_abbrev=False,
    )
    for name in ("stage4-dir", "stage6-dir", "reference", "output-dir"):
        parser.add_argument(f"--{name}", required=True, type=Path)
    parser.add_argument("--diseases", type=Path, help="Optional TSV with person_id and doid")
    parser.add_argument("--hotspots", type=Path, help="Optional GRCh38 TSV with label, chrom, pos, ref, alt")
    parser.add_argument("--bam-root", type=Path, help="Work root with indexed sample/stage1/*.presplit.bam")
    args = parser.parse_args()
    if args.hotspots and not args.bam_root:
        parser.error("--hotspots requires --bam-root")
    civic_dir = os.environ.get("CIVIC_DIR")
    if not civic_dir:
        parser.error("Set CIVIC_DIR in rna-mutect-local.env and source it before running Stage 7.")
    output = args.output_dir
    if output.exists() or output.is_symlink():
        parser.error(f"Output directory already exists: {output}")
    try:
        civic_dir = Path(civic_dir).resolve(strict=True)
        civic_release = os.environ.get("CIVIC_RELEASE") or civic_dir.name
        patients = selected_pairs(args.stage4_dir, "")
        ref = Reference(args.reference)
        try:
            with TemporaryDirectory(prefix="rna-stage7.", dir=Path.home() / "tmp") as temporary:
                scratch = Path(temporary)
                civic = load_civic(civic_dir, ref, scratch)
                panel = load_hotspots(args.hotspots, ref, scratch)
                results = collect(args, patients, civic, panel, civic_release, scratch)
        finally:
            ref.fasta.close()
        output.mkdir(parents=True)
        try:
            names = ("stage7_summary.tsv", "civic_matches.tsv", "hotspot_coverage.tsv", "gene_only.tsv")
            for name, (fields, rows) in zip(names, results):
                write_table(output / name, fields, rows)
            metadata = {"assembly": "GRCh38", "civic_release": civic_release,
                        "reference": str(args.reference.resolve()),
                        "civic_sha256": {name: hashlib.sha256((civic_dir / name).read_bytes()).hexdigest()
                                         for name in CIVIC_FILES}}
            (output / "run_info.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
        except BaseException:
            shutil.rmtree(output)
            raise
    except (OSError, ValueError, TypeError, KeyError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"ERROR: {error}\n")
    print(f"Stage 7 complete: {len(patients)} pairs, {sum(r[4] for r in results[0][1])} matched pair-allele rows.")
    print(f"Output: {output}")


if __name__ == "__main__":
    main()
