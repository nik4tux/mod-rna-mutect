#!/usr/bin/env bash
set -Eeuo pipefail

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
# shellcheck source=pipeline_common.sh
source "$script_dir/pipeline_common.sh"
# shellcheck source=variant_calling.sh
source "$script_dir/variant_calling.sh"

usage() {
    cat <<'USAGE'
Usage: 2_run_rna_mutect.sh [--env FILE] [--threads N] [--filter] SAMPLE_ID

Call tumor-only variants using the BAMs from dir_work/SAMPLE_ID/stage1 after stage 1 completes.
Set stage2_hisat2_realign=YES in the env file to enable targeted HISAT2 realignment
and a second Mutect2 call.
--filter also writes filtered.vcf.gz using FilterMutectCalls.
USAGE
}

env_file="$script_dir/rna-mutect.env"
sample="" threads_override=""
filter=false
while (($#)); do
    case "$1" in
        -h|-H|--help) usage; exit 0 ;;
        --filter) filter=true ;;
        --env|-t|--threads)
            case "${2-}" in
                -t|-h|-H) cli_error 'Option %s requires a value before %q.' "$1" "$2" ;;
            esac
            require_option_value "$1" "${2-}"
            if [[ "$1" == --env ]]; then
                env_file=$2
            else
                require_cli_threads "$1" "$2"
                threads_override=$2
            fi
            shift
            ;;
        -*) cli_error 'Unknown option %q. See --help.' "$1" ;;
        *)
            [[ -z "$sample" ]] || cli_error 'Extra positional argument %q. Expected only SAMPLE_ID (%q).' "$1" "$sample"
            [[ -n "$1" ]] || cli_error 'SAMPLE_ID must not be empty.'
            sample=$1
            ;;
    esac
    shift
done

load_sample_directory "$env_file" "$sample"
realign=${stage2_hisat2_realign-NO}
require_yes_no stage2_hisat2_realign "$realign"
require_yes_no SAM2FASTQ_check_unbalanced_pairs "${SAM2FASTQ_check_unbalanced_pairs-NO}"
load_stage1_outputs
threads=${threads_override:-${THREADS:-}}
[[ -n "$threads" ]] || cli_error 'Set THREADS in the dataset settings or pass --threads N.'
require_cli_threads THREADS "$threads"
output_dir="$sample_dir/stage2"
start_log "$output_dir" stage2 restart

run_variant_workflow
if [[ "$filter" == true ]]; then
    begin_step "Filter the final Mutect2 VCF"
    filter_mutect_calls "$output_dir/final.vcf.gz" "$output_dir/filtered.vcf.gz"
fi
finish_variant_stage stage2 "$filter"
