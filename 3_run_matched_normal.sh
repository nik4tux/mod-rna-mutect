#!/usr/bin/env bash
set -Eeuo pipefail

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
# shellcheck source=pipeline_common.sh
source "$script_dir/pipeline_common.sh"
# shellcheck source=variant_calling.sh
source "$script_dir/variant_calling.sh"

usage() {
    cat <<'USAGE'
Usage: 3_run_matched_normal.sh [--env FILE] [--threads N]
       --normal-bam BAM --normal-sample-name NAME TEST_SAMPLE_ID

Stage 3 uses the test sample's stage 1 BAMs and an indexed matched-normal BAM.
Use the exact normal sample SM name from the BAM header.
Set stage3_hisat2_realign=YES in the env file to enable targeted HISAT2 realignment
and a second Mutect2 call.
USAGE
}

env_file="$script_dir/rna-mutect.env"
sample="" threads_override="" normal_bam="" normal_sample=""
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --env|--threads|--normal-bam|--normal-sample-name)
            require_option_value "$1" "${2-}"
            case "$1" in
                --env) env_file=$2 ;;
                --threads)
                    require_cli_threads "$1" "$2"
                    threads_override=$2
                    ;;
                --normal-bam) normal_bam=$2 ;;
                --normal-sample-name) normal_sample=$2 ;;
            esac
            shift
            ;;
        -*) cli_error 'Unknown option %q. See --help.' "$1" ;;
        *)
            [[ -z "$sample" ]] || cli_error 'Extra positional argument %q. Expected only TEST_SAMPLE_ID (%q).' "$1" "$sample"
            [[ -n "$1" ]] || cli_error 'TEST_SAMPLE_ID must not be empty.'
            sample=$1
            ;;
    esac
    shift
done
[[ -n "$normal_bam" ]] || cli_error 'Missing required option --normal-bam BAM.'
[[ -n "$normal_sample" ]] || cli_error 'Missing required option --normal-sample-name NAME.'
[[ -n "$sample" ]] || cli_error 'Missing TEST_SAMPLE_ID.'
[[ "$sample" != "$normal_sample" ]] ||
    cli_error 'TEST_SAMPLE_ID and --normal-sample-name must differ. Both are %q.' "$sample"
require_cli_input_file --normal-bam "$normal_bam"

load_sample_directory "$env_file" "$sample" TEST_SAMPLE_ID
realign=${stage3_hisat2_realign-NO}
require_yes_no stage3_hisat2_realign "$realign"
require_yes_no SAM2FASTQ_check_unbalanced_pairs "${SAM2FASTQ_check_unbalanced_pairs-NO}"
load_stage1_outputs
threads=${threads_override:-${THREADS:-}}
[[ -n "$threads" ]] || cli_error 'Set THREADS in the dataset settings or pass --threads N.'
require_cli_threads THREADS "$threads"
if [[ "$normal_bam" != /* ]]; then normal_bam="$PWD/$normal_bam"; fi
[[ ! "$normal_bam" -ef "$split_bam" && ! "$normal_bam" -ef "$presplit_bam" ]] ||
    cli_error '--normal-bam %q points to a Stage 1 BAM for TEST_SAMPLE_ID %q. Supply a separate matched-normal BAM.' "$normal_bam" "$sample"
output_dir="$sample_dir/stage3"
start_log "$output_dir" stage3 restart

begin_step "Validate the matched-normal BAM for this pair"
require_tools samtools
check_bam "$normal_bam" || fail "Invalid --normal-bam '$normal_bam': samtools quickcheck failed"
require_bam_index "$normal_bam"
normal_names=$(samtools view -H -- "$normal_bam" | awk -F '\t' '
    $1 == "@RG" { for (i = 2; i <= NF; i++) if ($i ~ /^SM:/) print substr($i, 4) }
' | LC_ALL=C sort -u)
[[ "$normal_names" == "$normal_sample" ]] ||
    fail "--normal-sample-name '$normal_sample' must match the sole SM in --normal-bam '$normal_bam'. Found: ${normal_names:-no SM entries}"
log "Matched normal: $normal_sample ($normal_bam)"

run_variant_workflow "$normal_bam" "$normal_sample"
finish_variant_stage stage3
