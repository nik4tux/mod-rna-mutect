#!/usr/bin/env bash
set -Eeuo pipefail

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
# shellcheck source=pipeline_common.sh
source "$script_dir/pipeline_common.sh"

usage() {
    printf 'Usage: %s CONFIG_ENV READ_LENGTH [BUILD_DIR]\n' "$0"
}
if [[ "${1:-}" == -h || "${1:-}" == --help ]]; then
    usage
    exit 0
fi
if (($# < 2 || $# > 3)); then
    usage >&2
    exit 2
fi

load_pipeline_env "$1"
read_length=$2
threads=${THREADS:-8}
if [[ ! "$read_length" =~ ^0*[1-9][0-9]*$ || ! "$threads" =~ ^0*[1-9][0-9]*$ ]] ||
    ((10#$read_length <= 1)); then
    printf 'ERROR: READ_LENGTH must be greater than one and THREADS must be positive\n' >&2
    exit 2
fi
for name in REFERENCE_FASTA REFERENCE_GTF STAR_INDEX_PREFIX; do
    if [[ -z "${!name:-}" ]]; then
        printf 'ERROR: Set %s in the configuration file\n' "$name" >&2
        exit 2
    fi
done
for reference in "$REFERENCE_FASTA" "$REFERENCE_GTF"; do
    if [[ ! -f "$reference" || ! -r "$reference" || ! -s "$reference" ]]; then
        printf 'ERROR: Cannot read reference file: %s\n' "$reference" >&2
        exit 2
    fi
done
command -v STAR >/dev/null || { printf 'ERROR: STAR is not available on PATH\n' >&2; exit 2; }

# Stage 0 supplies an empty staging directory so it can publish the verified
# index atomically. Standalone runs use the read-length-specific directory.
index_dir=${3:-$STAR_INDEX_PREFIX$((10#$read_length))}
if [[ -e "$index_dir/Genome" ]]; then
    printf 'ERROR: A STAR genome file already exists in %s\n' "$index_dir" >&2
    exit 2
fi
ensure_writable_index_directory "$index_dir" ||
    cli_error 'Cannot create or write to the STAR index directory: %s' "$index_dir"
STAR --runMode genomeGenerate \
    --runThreadN "$((10#$threads))" \
    --genomeDir "$index_dir" \
    --genomeFastaFiles "$REFERENCE_FASTA" \
    --sjdbGTFfile "$REFERENCE_GTF" \
    --sjdbOverhang "$((10#$read_length - 1))" \
    --outFileNamePrefix "$index_dir/"
