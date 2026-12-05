"""Prepare Stage 6 VEP input and join cache annotations to candidate evidence."""

import argparse
from collections import defaultdict
import csv
import gzip
from pathlib import Path
import re
import sys

from rna_vep_report import EVIDENCE_FIELDS, TRANSCRIPT_FIELDS, selected_pairs, tsv_rows, write_table


VEP_FIELDS = (
    "Uploaded_variation", "Allele", *TRANSCRIPT_FIELDS, "MANE_SELECT", "MANE_PLUS_CLINICAL",
    "Existing_variation", "CLIN_SIG", "SOMATIC", "PHENO", "AF", "gnomADe_AF", "gnomADg_AF",
    "MAX_AF", "MAX_AF_POPS", "PUBMED", "SIFT", "PolyPhen", "DOMAINS",
)
SUMMARY_FIELDS = (
    "SYMBOL", "Consequence", "Existing_variation", "CLIN_SIG", "gnomADe_AF", "gnomADg_AF", "MAX_AF",
)
LOCUS_FIELDS = ("chrom", "pos", "ref", "alt")
SEQUENCE = re.compile("[ACGT]+")


def cache_columns():
    return ",".join(VEP_FIELDS)


def sample_candidates(sample):
    for line in sys.stdin:
        chrom, pos, ref, alt, allele_filter, *evidence = line.rstrip("\n").split("\t")
        if allele_filter in ("SITE", "PASS", "."):
            yield (chrom, int(pos), ref, alt), (sample, ";".join(evidence))


def paired_candidates(stage4, person):
    for patient, meta in selected_pairs(stage4, person).items():
        for row in tsv_rows(stage4 / "pairs" / patient / "paired_variants.tsv", EVIDENCE_FIELDS):
            key = row["chrom"], int(row["pos"]), row["ref"], row["alt"]
            yield key, (patient, meta["pre_sample"], meta["post_sample"],
                        *(row[field] for field in EVIDENCE_FIELDS[4:]))


def check_reference_alleles(reference, contigs, keys):
    opener = gzip.open if reference.suffix in (".gz", ".bgz", ".bgzf") else open
    with opener(reference, "rb") as fasta:
        for chrom, pos, ref, alt in keys:
            _, offset, bases_per_line, line_width = contigs[chrom]
            start = pos - 1
            end = start + len(ref) - 1
            first = offset + (start // bases_per_line) * line_width + start % bases_per_line
            last = offset + (end // bases_per_line) * line_width + end % bases_per_line
            fasta.seek(first)
            observed = fasta.read(last - first + 1).replace(b"\n", b"").replace(b"\r", b"").upper()
            if observed != ref.encode():
                found = observed.decode("ascii", errors="replace") or "missing sequence"
                raise ValueError(f"REF mismatch at {chrom}:{pos} ({ref}>{alt}): FASTA has {found}")


def write_candidates(candidates, reference, vcf, evidence, context_fields):
    with open(f"{reference}.fai", encoding="utf-8") as handle:
        contigs = {fields[0]: tuple(map(int, fields[1:5])) for fields in map(str.split, handle)}
    order = {name: index for index, name in enumerate(contigs)}
    grouped = defaultdict(set)
    for key, context in candidates:
        chrom, pos, ref, alt = key
        if chrom not in order or not 1 <= pos <= pos + len(ref) - 1 <= contigs[chrom][0]:
            raise ValueError(f"Candidate outside the reference: {chrom}:{pos}")
        if ref != alt and SEQUENCE.fullmatch(ref) and SEQUENCE.fullmatch(alt):
            grouped[key].add(context)
    sorted_keys = sorted(grouped, key=lambda item: (order[item[0]], *item[1:]))
    check_reference_alleles(reference, contigs, sorted_keys)
    with vcf.open("w", encoding="utf-8") as handle:
        print("##fileformat=VCFv4.2", file=handle)
        for name, (length, _, _, _) in contigs.items():
            print(f"##contig=<ID={name},length={length}>", file=handle)
        print("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", sep="\t", file=handle)
        for index, (chrom, pos, ref, alt) in enumerate(sorted_keys, 1):
            print(chrom, pos, f"variant{index}", ref, alt, ".", "PASS", ".", sep="\t", file=handle)
    write_table(evidence, ("variant_id", *LOCUS_FIELDS, *context_fields),
                ((f"variant{index}", *key, *context)
                 for index, key in enumerate(sorted_keys, 1) for context in sorted(grouped[key])))


def annotations(path):
    with path.open(encoding="utf-8", newline="") as handle:
        for line in handle:
            if not line.startswith("##"):
                header = line.lstrip("#").rstrip("\r\n").replace("Uploaded variation", "Uploaded_variation")
                break
        else:
            raise ValueError(f"Missing VEP table header: {path}")
        header = header.split("\t")
        missing = set(VEP_FIELDS) - set(header)
        if missing:
            raise ValueError(f"Missing VEP columns: {', '.join(sorted(missing))}")
        yield from csv.DictReader(handle, fieldnames=header, delimiter="\t")


def write_reports(evidence, annotation, output):
    with evidence.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames
        loci = {row["variant_id"]: tuple(row[field] for field in LOCUS_FIELDS) for row in reader}
    summaries = {}
    counts = defaultdict(int)
    with (output / "transcript_annotations.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("variant_id", *LOCUS_FIELDS, *VEP_FIELDS[1:]))
        for row in annotations(annotation):
            variant = row["Uploaded_variation"]
            if variant not in loci:
                raise ValueError(f"Unexpected VEP variant ID: {variant}")
            writer.writerow((variant, *loci[variant], *(row[key] for key in VEP_FIELDS[1:])))
            counts[variant] += 1
            observed = summaries.setdefault(variant, defaultdict(set))
            for key in SUMMARY_FIELDS:
                if row[key] not in (None, "", ".", "-"):
                    observed[key].add(row[key])
    if loci and not counts:
        raise ValueError("VEP did not annotate any candidate. Check the cache and reference.")
    with evidence.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        write_table(output / "extended_variants.tsv", (*fields, "annotation_rows", *SUMMARY_FIELDS),
                    ((*(row[key] for key in fields), counts.get(row["variant_id"], 0),
                      *("|".join(sorted(summaries.get(row["variant_id"], {}).get(key, ())))
                        for key in SUMMARY_FIELDS))
                     for row in reader))
    if len(counts) < len(loci):
        print(f"VEP returned no rows for {len(loci) - len(counts)} candidate alleles. "
              "They remain in extended_variants.tsv with annotation_rows=0.", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="mode", required=True)
    commands.add_parser("fields")
    sample = commands.add_parser("sample")
    sample.add_argument("sample")
    paired = commands.add_parser("paired")
    paired.add_argument("stage4", type=Path)
    paired.add_argument("person")
    for command in (sample, paired):
        for field in ("reference", "vcf", "evidence"):
            command.add_argument(field, type=Path)
    report = commands.add_parser("report")
    for field in ("evidence", "annotation", "output"):
        report.add_argument(field, type=Path)
    args = parser.parse_args()
    try:
        if args.mode == "fields":
            print(cache_columns())
        elif args.mode == "sample":
            write_candidates(sample_candidates(args.sample), args.reference, args.vcf, args.evidence,
                             ("tumor_sample", "vcf_sample_dp_ad_af"))
        elif args.mode == "paired":
            write_candidates(paired_candidates(args.stage4, args.person), args.reference, args.vcf, args.evidence,
                             ("person_id", "pre_sample", "post_sample", *EVIDENCE_FIELDS[4:]))
        else:
            write_reports(args.evidence, args.annotation, args.output)
    except (OSError, ValueError) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
