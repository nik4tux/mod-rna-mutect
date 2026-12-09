#!/usr/bin/env python3
"""Compare coding RNA variant candidates on a shared callable territory."""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from contextlib import contextmanager
import csv
import gzip
from pathlib import Path
import re
import subprocess
import sys


ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")
DNA = frozenset("ACGT")
EXCLUDED = "UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY"


def read_pairs(filename, selected):
    pairs = {}
    seen_samples = set()
    with open(filename, newline="", encoding="utf-8-sig") as handle:
        rows = csv.reader(handle, delimiter="\t")
        if next(rows, None) != ["sample_id", "person_id", "status"]:
            raise ValueError("Expected TSV header: sample_id, person_id, status")
        for row in rows:
            if not row or all(not value.strip() for value in row):
                continue
            if len(row) != 3:
                raise ValueError(f"Expected 3 fields on pairs TSV line {rows.line_num}")
            sample, person, status = row
            if selected and person != selected:
                continue
            if not ID.fullmatch(sample) or not ID.fullmatch(person) or status not in ("PRE", "POST"):
                raise ValueError(f"Invalid sample, person or status on pairs TSV line {rows.line_num}")
            pair = pairs.setdefault(person, {})
            if status in pair or sample in seen_samples:
                raise ValueError(f"Duplicate sample or time point on pairs TSV line {rows.line_num}")
            pair[status] = sample
            seen_samples.add(sample)
    if not pairs:
        if selected:
            raise ValueError(f"--person-id {selected!r} was not found in --pairs file {filename!r}")
        raise ValueError(f"No pair records in --pairs file {filename!r}")
    incomplete = [person for person, pair in pairs.items() if len(pair) != 2]
    if incomplete:
        raise ValueError(f"Expected exactly one PRE and one POST for: {', '.join(incomplete)}")
    return pairs


def list_pairs(filename, selected):
    for person, pair in read_pairs(filename, selected).items():
        print(person, pair["PRE"], pair["POST"], sep="\t")


class Regions:
    """Merged half-open intervals with fast containment and overlap queries."""

    def __init__(self, ranges):
        self.ranges = {}
        self.starts = {}
        for contig, intervals in ranges.items():
            merged = []
            for start, end in sorted(intervals):
                if merged and start <= merged[-1][1]:
                    old_start, old_end = merged[-1]
                    merged[-1] = (old_start, max(end, old_end))
                else:
                    merged.append((start, end))
            self.ranges[contig] = merged
            self.starts[contig] = [start for start, _ in merged]

    @classmethod
    def read(cls, filename, lengths):
        ranges = defaultdict(list)
        opener = gzip.open if str(filename).endswith(".gz") else open
        with opener(filename, "rt", encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, 1):
                if not line.strip() or line.startswith(("#", "track ", "browser ")):
                    continue
                fields = line.split()
                if len(fields) < 3 or fields[0] not in lengths:
                    raise ValueError(f"Invalid BED contig or row in {filename}:{line_number}")
                contig = fields[0]
                start, end = map(int, fields[1:3])
                if not 0 <= start < end <= lengths[contig]:
                    raise ValueError(f"Invalid BED coordinates in {filename}:{line_number}")
                ranges[contig].append((start, end))
        return cls(ranges)

    def contains(self, contig, start, end):
        index = bisect_right(self.starts.get(contig, []), start) - 1
        return index >= 0 and end <= self.ranges[contig][index][1]

    def subtract(self, mask):
        result = defaultdict(list)
        for contig, intervals in self.ranges.items():
            masked = mask.ranges.get(contig, [])
            index = 0
            for start, end in intervals:
                while index < len(masked) and masked[index][1] <= start:
                    index += 1
                while index < len(masked) and masked[index][0] < end:
                    left, right = masked[index]
                    if start < left:
                        result[contig].append((start, left))
                    start = max(start, right)
                    if start >= end:
                        break
                    index += 1
                if start < end:
                    result[contig].append((start, end))
        return Regions(result)

    def write(self, filename, contigs):
        with open(filename, "w", encoding="utf-8") as handle:
            for contig in contigs:
                for start, end in self.ranges.get(contig, []):
                    print(contig, start, end, sep="\t", file=handle)

    def size(self):
        return sum(end - start for intervals in self.ranges.values() for start, end in intervals)


@contextmanager
def command_lines(args):
    with subprocess.Popen(args, stdout=subprocess.PIPE, text=True) as process:
        with process.stdout as lines:
            yield lines
        if process.wait():
            raise ValueError(f"{' '.join(map(str, args[:2]))} failed with exit status {process.returncode}")


def callable_regions(bams, coding_bed, min_depth, mapq, baseq):
    ranges = [defaultdict(list) for _ in range(3)]
    cmd = ["samtools", "depth", "-b", coding_bed, "-s", "-G", EXCLUDED,
           "-q", baseq, "-Q", mapq, *bams]
    with command_lines(cmd) as lines:
        for line in lines:
            contig, pos, pre, post = line.rstrip("\n").split("\t")
            start = int(pos) - 1
            pre_ok, post_ok = int(pre) >= min_depth, int(post) >= min_depth
            for result, usable in zip(ranges, (pre_ok, post_ok, pre_ok and post_ok)):
                if usable:
                    intervals = result[contig]
                    if intervals and intervals[-1][1] == start:
                        intervals[-1] = (intervals[-1][0], start + 1)
                    else:
                        intervals.append((start, start + 1))
    return tuple(Regions(result) for result in ranges)


def candidates(filename, coding):
    result = set()
    with filename.open(encoding="utf-8") as handle:
        for line in handle:
            contig, position, ref, alt = line.rstrip("\n").split("\t")
            pos = int(position)
            if not set(ref + alt) <= DNA or ref == alt:
                continue  # Exclude symbolic, spanning and ambiguous alleles.
            if coding.contains(contig, pos - 1, pos - 1 + len(ref)):
                result.add((contig, pos, ref, alt))
    return result


def pileup_alleles(bases, ref):
    """Count anchor bases and exact +/- sequence tokens from samtools mpileup."""
    counts = Counter()
    offset = 0
    while offset < len(bases):
        base = bases[offset]
        offset += 1
        if base == "^":
            offset += 1  # The following character encodes mapping quality.
            continue
        if base == "$":
            continue
        base = ref if base in ".," else base.upper()
        indel = ""
        while offset < len(bases) and bases[offset] in "+-":
            sign = bases[offset]
            offset += 1
            start = offset
            while offset < len(bases) and bases[offset].isdigit():
                offset += 1
            size = int(bases[start:offset])
            indel += sign + bases[offset:offset + size].upper()
            offset += size
        if base in DNA:
            counts[base + indel] += 1
    return counts


def paired_pileup(bams, reference, positions, mapq, baseq):
    result = {}
    cmd = ["samtools", "mpileup", "-A", "-B", "-d", "0", "--ff", EXCLUDED,
           "-q", mapq, "-Q", baseq, "-f", reference, "-l", positions, *bams]
    with command_lines(cmd) as lines:
        for line in lines:
            contig, pos, ref, pre_dp, pre_bases, _, post_dp, post_bases, _ = line.rstrip("\n").split("\t")
            result[(contig, int(pos))] = (
                pileup_alleles(pre_bases, ref.upper()) if int(pre_dp) else Counter(),
                pileup_alleles(post_bases, ref.upper()) if int(post_dp) else Counter(),
            )
    return result


def allele_key(ref, alt):
    if len(ref) == len(alt) == 1:
        return "SNV", alt
    if len(ref) == 1 and alt.startswith(ref):
        return "INSERTION", ref + "+" + alt[1:]
    if len(alt) == 1 and ref.startswith(alt):
        return "DELETION", alt + "-" + ref[1:]
    return "COMPLEX", None


def evidence(counts, key):
    depth = sum(counts.values())
    if key is None:
        return depth, "NA", "NA"
    alt_count = counts[key]
    return depth, alt_count, f"{alt_count / depth:.6f}" if depth else "NA"


def analyze(args):
    with open(f"{args.reference}.fai", encoding="utf-8") as handle:
        lengths = {fields[0]: int(fields[1]) for fields in map(str.split, handle)}
    coding = Regions.read(args.cds, lengths)
    if not coding.size():
        raise ValueError("CDS_BED has no coding intervals")
    editing = Regions.read(args.editing, lengths) if args.editing else Regions({})
    coding = coding.subtract(editing)
    out = Path(args.output)
    scratch = Path(args.scratch)
    coding_bed = scratch / "coding.bed"
    coding.write(coding_bed, lengths)
    bams = (args.pre_bam, args.post_bam)
    # samtools traverses both BAMs position by position, so the BAM dictionaries
    # must agree across samples and use the same coordinate order as the reference.
    dictionaries = []
    for bam in bams:
        header = subprocess.check_output(["samtools", "view", "-H", bam], text=True)
        sq = [dict(tag.split(":", 1) for tag in line.split("\t")[1:]) for line in header.splitlines()
              if line.startswith("@SQ\t")]
        dictionaries.append([(entry["SN"], int(entry["LN"])) for entry in sq])
    if dictionaries[0] != dictionaries[1] or any(lengths.get(chrom) != size for chrom, size in dictionaries[0]):
        raise ValueError("PRE/POST BAM sequence dictionaries differ or conflict with the reference")
    if coding.size():
        pre_ranges, post_ranges, shared = callable_regions(bams, coding_bed, args.depth, args.mapq, args.baseq)
    else:
        pre_ranges = post_ranges = shared = Regions({})
    for label, regions in (("PRE", pre_ranges), ("POST", post_ranges), ("shared", shared)):
        regions.write(out / f"{label}.callable.cds.bed", lengths)

    pre = candidates(out / "PRE.candidates.tsv", coding)
    post = candidates(out / "POST.candidates.tsv", coding)
    order = {contig: rank for rank, contig in enumerate(lengths)}
    variants = sorted(pre | post, key=lambda allele: (order[allele[0]], *allele[1:]))
    pileup = {}
    if variants:
        positions = scratch / "candidate-positions.bed"
        with positions.open("w", encoding="utf-8") as handle:
            for contig, pos in dict.fromkeys((contig, pos) for contig, pos, _, _ in variants):
                print(contig, pos - 1, pos, sep="\t", file=handle)
        pileup = paired_pileup(bams, args.reference, positions, args.mapq, args.baseq)

    pre_snv = post_snv = 0
    with (out / "paired_variants.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("chrom", "pos", "ref", "alt", "type", "pre_pass", "post_pass",
                         "pre_callable", "post_callable", "status", "pre_dp", "pre_alt", "pre_af",
                         "post_dp", "post_alt", "post_af"))
        for variant in variants:
            contig, pos, ref, alt = variant
            start, end = pos - 1, pos - 1 + len(ref)
            pre_ok = pre_ranges.contains(contig, start, end)
            post_ok = post_ranges.contains(contig, start, end)
            pre_pass, post_pass = variant in pre, variant in post
            kind, key = allele_key(ref, alt)
            if pre_ok and post_ok:
                status = "PASS_BOTH" if pre_pass and post_pass else "PASS_PRE_ONLY" if pre_pass else "PASS_POST_ONLY"
                if kind == "SNV":
                    pre_snv += pre_pass
                    post_snv += post_pass
            else:
                status = "NOT_SHARED_CALLABLE"
            pre_counts, post_counts = pileup.get((contig, pos), (Counter(), Counter()))
            writer.writerow((*variant, kind, int(pre_pass), int(post_pass), int(pre_ok), int(post_ok),
                             status, *evidence(pre_counts, key), *evidence(post_counts, key)))

    shared_bases = shared.size()
    shared_mb = shared_bases / 1_000_000
    density = [f"{value / shared_mb:.6f}" if shared_bases else "NA"
               for value in (pre_snv, post_snv, post_snv - pre_snv)]
    with (out / "paired_summary.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(("person_id", "pre_sample", "post_sample", "pre_callable_bases", "post_callable_bases",
                         "shared_callable_bases", "pre_coding_snv_candidates", "post_coding_snv_candidates",
                         "pre_snv_per_mb", "post_snv_per_mb", "delta_snv_per_mb_post_minus_pre",
                         "min_depth", "min_mapq", "min_baseq", "rna_editing_mask"))
        writer.writerow((args.person, args.pre, args.post, pre_ranges.size(), post_ranges.size(), shared_bases,
                         pre_snv, post_snv, *density, args.depth, args.mapq, args.baseq, args.editing or "none"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    pairs = commands.add_parser("pairs")
    pairs.add_argument("filename")
    pairs.add_argument("selected")
    analysis = commands.add_parser("analyze")
    for field in ("reference", "cds", "editing", "pre_bam", "post_bam"):
        analysis.add_argument(field)
    analysis.add_argument("depth", type=int)
    analysis.add_argument("mapq")
    analysis.add_argument("baseq")
    for field in ("output", "scratch", "person", "pre", "post"):
        analysis.add_argument(field)
    args = parser.parse_args()
    try:
        if args.command == "pairs":
            list_pairs(args.filename, args.selected)
        else:
            analyze(args)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
