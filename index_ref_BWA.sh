#!/usr/bin/env bash
set -Eeuo pipefail

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
# shellcheck source=pipeline_common.sh
source "$script_dir/pipeline_common.sh"

usage() {
    cat <<'USAGE'
Usage: index_ref_BWA.sh [--wes-env FILE] CONFIG_ENV

Read REFERENCE_FASTA from CONFIG_ENV and DNA settings from --wes-env FILE
(default: wes.env next to the script). WES_ALIGNER defaults to bwa-mem2.
The supplied wes.env uses ${ref_base}/BWA_index. Leave WES_BWA_INDEX
empty to use REFERENCE_FASTA as the index prefix.
USAGE
}

env_file=""
wes_env_file="$script_dir/wes.env"
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --wes-env)
            [[ -n "${2:-}" && "$2" != --* ]] || { usage >&2; exit 2; }
            wes_env_file=$2
            shift
            ;;
        -*) printf 'ERROR: Unknown option: %s\n' "$1" >&2; exit 2 ;;
        *)
            [[ -z "$env_file" ]] || { usage >&2; exit 2; }
            env_file=$1
            ;;
    esac
    shift
done
[[ -n "$env_file" ]] || { usage >&2; exit 2; }

load_pipeline_env "$env_file"
load_pipeline_env "$wes_env_file"
configure_wes_aligner
for tool in "$aligner" flock; do
    command -v "$tool" >/dev/null || { printf 'ERROR: %s is not available on PATH\n' "$tool" >&2; exit 2; }
done
reference=${REFERENCE_FASTA:-}
if [[ ! -f "$reference" || ! -r "$reference" || ! -s "$reference" ]]; then
    printf 'ERROR: Set REFERENCE_FASTA to a readable, nonempty FASTA file: %s\n' "$reference" >&2
    exit 2
fi
[[ "$reference" == /* ]] || reference="$PWD/$reference"
index_prefix=${WES_BWA_INDEX:-$reference}
[[ "$index_prefix" == /* ]] || index_prefix="$PWD/$index_prefix"
if [[ "$index_prefix" == */ || -d "$index_prefix" ]]; then
    printf 'ERROR: WES_BWA_INDEX must be a file prefix: %s\n' "$index_prefix" >&2
    exit 2
fi

index_dir=$(dirname -- "$index_prefix")
if [[ ! -d "$index_dir" ]]; then
    ensure_writable_index_directory "$index_dir" ||
        cli_error 'Cannot create or write to the BWA index directory: %s' "$index_dir"
fi
# Serialize builds in the same directory without leaving a lock file.
exec {index_lock}<"$index_dir"
flock "$index_lock"
existing=0
complete=0
for suffix in "${index_suffixes[@]}"; do
    file="$index_prefix$suffix"
    if [[ -e "$file" || -L "$file" ]]; then
        existing=$((existing + 1))
    fi
    if [[ -f "$file" && -r "$file" && -s "$file" ]]; then
        complete=$((complete + 1))
    fi
done
if ((complete == ${#index_suffixes[@]})); then
    printf 'Using existing %s index: %s\n' "$aligner" "$index_prefix"
    exit 0
fi
if ((existing > 0)); then
    printf 'ERROR: Incomplete %s index at %s. Choose a new WES_BWA_INDEX prefix or remove the incomplete index before retrying.\n' \
        "$aligner" "$index_prefix" >&2
    exit 1
fi
ensure_writable_index_directory "$index_dir" ||
    cli_error 'Cannot create or write to the BWA index directory: %s' "$index_dir"

mkdir -p -- "$HOME/tmp"
build_dir=$(mktemp -d "$HOME/tmp/bwa-index.XXXXXXXX")
stage_prefix="$build_dir/index"
published=()
cleanup() {
    local status=$?
    if ((status != 0 && ${#published[@]} > 0)); then
        rm -f -- "${published[@]}"
    fi
    rm -rf -- "$build_dir"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

printf 'Building %s index from %s\n' "$aligner" "$reference"
if ! "$aligner" index -p "$stage_prefix" "$reference"; then
    printf 'ERROR: %s index build failed\n' "$aligner" >&2
    exit 1
fi
for suffix in "${index_suffixes[@]}"; do
    if [[ ! -f "$stage_prefix$suffix" || ! -r "$stage_prefix$suffix" || ! -s "$stage_prefix$suffix" ]]; then
        printf 'ERROR: Missing or empty %s index component: %s\n' "$aligner" "$suffix" >&2
        exit 1
    fi
done
for suffix in "${index_suffixes[@]}"; do
    file="$index_prefix$suffix"
    mv -nT -- "$stage_prefix$suffix" "$file"
    if [[ -e "$stage_prefix$suffix" ]]; then
        printf 'ERROR: Index component already exists: %s\n' "$file" >&2
        exit 1
    fi
    published+=("$file")
done
printf 'Complete. %s index: %s\n' "$aligner" "$index_prefix"
