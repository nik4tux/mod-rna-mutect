"""Python helpers for the RNA-MuTect shell pipeline."""

import argparse
import gzip
import json


def fastq_read_lengths(filename):
    """Yield lengths from the first 100 records of one gzip FASTQ."""
    with gzip.open(filename, "rb") as fastq:
        for number in range(1, 101):
            header = fastq.readline()
            if not header:
                if number == 1:
                    raise ValueError(f"No reads in {filename}")
                break
            sequence = fastq.readline().rstrip(b"\r\n")
            separator = fastq.readline()
            quality = fastq.readline().rstrip(b"\r\n")
            if (not header.startswith(b"@") or not separator.startswith(b"+")
                    or not sequence or len(sequence) != len(quality)):
                raise ValueError(f"Malformed FASTQ record {number} in {filename}")
            yield len(sequence)


def umi_extraction_args(filename):
    """Return one validated CLI argument per line for Bash mapfile."""
    with open(filename, encoding="utf-8") as report:
        data = json.load(report)
    if not isinstance(data, dict) or "umi_tools_pattern" not in data:
        raise ValueError("Missing umi_tools_pattern in umi-detect report")
    pattern = data["umi_tools_pattern"]
    if pattern is None:
        return []

    args = pattern.get("umi_tools_args") if isinstance(pattern, dict) else None
    if (
        not isinstance(args, list)
        or len(args) not in (2, 3)
        or args[0] != "--extract-method=regex"
        or not all(isinstance(arg, str) and arg and not any(c in arg for c in "\r\n\0") for arg in args)
        or not all(arg.startswith(("--bc-pattern=", "--bc-pattern2=")) for arg in args[1:])
    ):
        raise ValueError("Invalid extraction arguments in umi-detect report")
    return args


def pysam_version():
    """Report the version of the optional dependency for full UMI analysis."""
    import pysam

    print("pysam", pysam.__version__)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    measure = commands.add_parser("read-length", help="Print the maximum representative read length")
    measure.add_argument("fastqs", nargs="+")
    extract = commands.add_parser("umi-args", help="Print the validated umi-tools extraction arguments")
    extract.add_argument("report")
    commands.add_parser("pysam-version", help="Print the installed pysam version")
    args = parser.parse_args()
    try:
        if args.command == "read-length":
            print(max(length for filename in args.fastqs for length in fastq_read_lengths(filename)))
        elif args.command == "umi-args":
            for option in umi_extraction_args(args.report):
                print(option)
        else:
            pysam_version()
    except (OSError, EOFError, ImportError, ValueError) as error:
        parser.exit(1, f"ERROR: {error}\n")


if __name__ == "__main__":
    main()
