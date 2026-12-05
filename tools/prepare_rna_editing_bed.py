#!/usr/bin/env python3
"""Build a reference-checked coding RNA-editing mask from a REDIportal export."""

import argparse
from collections import defaultdict
import gzip
import mmap
from pathlib import Path
import sys

from rna_paired import Regions


def read_fasta_index(reference):
    contigs = {}
    with open(f"{reference}.fai", encoding="utf-8") as handle:
        for row in handle:
            name, length, offset, line_bases, line_width, *_ = row.split("\t")
            length, offset, line_bases, line_width = map(int, (length, offset, line_bases, line_width))
            if name in contigs or not (length > 0 and offset >= 0 and line_width >= line_bases > 0):
                raise ValueError(f"Invalid FASTA index entry for {name}")
            contigs[name] = (length, offset, line_bases, line_width)
    if not contigs:
        raise ValueError("The FASTA index is empty")
    return contigs


def read_catalog(catalog, reference, contigs, coding):
    ranges = defaultdict(list)
    # Use byte keys so a multi-gigabyte catalog needs no per-row text decoding.
    indexed = {name.encode(): (name, *record) for name, record in contigs.items()}
    opener = gzip.open if catalog.suffix == ".gz" else open
    rows = ref_mismatches = coding_mismatches = 0
    with (
        opener(catalog, "rb") as source,
        reference.open("rb") as fasta,
        mmap.mmap(fasta.fileno(), 0, access=mmap.ACCESS_READ) as sequence,
    ):
        header = source.readline().rstrip(b"\r\n").split(b"\t", 5)
        if header[:5] != [b"Accession", b"Region", b"Position", b"Ref", b"Ed"]:
            raise ValueError("Expected a REDIportal export starting with Accession, Region, Position, Ref, Ed")
        for line_number, row in enumerate(source, 2):
            fields = row.split(b"\t", 5)
            if len(fields) < 5:
                if not row.strip():
                    continue
                raise ValueError(f"Invalid REDIportal row on line {line_number}")
            _, contig, position, ref, *_ = fields
            if contig not in indexed:
                raise ValueError(f"Unknown FASTA contig on line {line_number}: {contig.decode(errors='replace')}")
            name, length, offset, line_bases, line_width = indexed[contig]
            ref = ref.upper()
            if not position.isdigit() or ref not in (b"A", b"C", b"G", b"T"):
                raise ValueError(f"Invalid Position or Ref on line {line_number}")
            start = int(position) - 1  # REDIportal is 1-based, BED is 0-based.
            if not 0 <= start < length:
                raise ValueError(f"Position is outside {name} on line {line_number}")
            rows += 1
            line, column = divmod(start, line_bases)
            coordinate = offset + line * line_width + column
            base = sequence[coordinate:coordinate + 1].upper()
            if not base or base in (b"\r", b"\n", b">"):
                raise ValueError(f"FASTA and its index disagree at {name}:{start + 1}")
            if base != ref:
                ref_mismatches += 1
                coding_mismatches += coding.contains(name, start, start + 1)
            elif coding.contains(name, start, start + 1):
                ranges[name].append((start, start + 1))
    if not rows:
        raise ValueError("The REDIportal catalog is empty")
    return Regions(ranges), rows, ref_mismatches, coding_mismatches


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog", type=Path, help="REDIportal .txt or .txt.gz export")
    parser.add_argument("--reference", required=True, type=Path, help="Reference FASTA with its adjacent .fai")
    parser.add_argument("--cds-bed", required=True, type=Path, help="Coding-region BED or BED.gz on that reference")
    parser.add_argument("--output", required=True, type=Path, help="New BED or BED.gz to write")
    args = parser.parse_args()
    if not args.output.name.endswith((".bed", ".bed.gz")):
        parser.error("--output must end with .bed or .bed.gz")
    try:
        if args.output.exists() or args.output.is_symlink():
            raise FileExistsError(f"Output already exists: {args.output}")
        contigs = read_fasta_index(args.reference)
        coding = Regions.read(args.cds_bed, {name: record[0] for name, record in contigs.items()})
        if not coding.size():
            raise ValueError("The CDS BED contains no intervals")
        mask, rows, ref_mismatches, coding_mismatches = read_catalog(
            args.catalog, args.reference, contigs, coding
        )
        if not mask.size():
            raise ValueError("No reference-matching REDIportal sites overlap the CDS BED")
        # FAI insertion order gives the output contig order. Regions merges
        # duplicate and adjacent positions, so the input need not be sorted.
        content = "".join(f"{name}\t{start}\t{end}\n"
                          for name in contigs for start, end in mask.ranges.get(name, ())).encode()
        if args.output.suffix == ".gz":
            content = gzip.compress(content, mtime=0)
        with args.output.open("xb") as handle:
            try:
                handle.write(content)
                handle.flush()
            except BaseException:
                args.output.unlink()
                raise
    except (OSError, ValueError) as error:
        parser.exit(1, f"ERROR: {error}\n")
    print(f"Catalog rows: {rows:,}", file=sys.stderr)
    print(f"Excluded REF mismatches: {ref_mismatches:,} ({coding_mismatches:,} in CDS)", file=sys.stderr)
    print(f"Mask: {mask.size():,} unique CDS positions across {len(mask.ranges)} contigs ({args.output})",
          file=sys.stderr)


if __name__ == "__main__":
    main()
