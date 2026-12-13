#!/usr/bin/env bash
set -Eeuo pipefail

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
# shellcheck source=pipeline_common.sh
source "$script_dir/pipeline_common.sh"

usage() {
    cat <<'USAGE'
Usage: prepare_wes_bam.sh [--env FILE] [--wes-env FILE] [--threads N] [--bqsr]
                          SAMPLE_ID R1.fastq.gz R2.fastq.gz

Prepare an indexed normal DNA BAM for stage 3. Pass FASTQ filenames relative to
WES_DIR_IN (or dir_in when WES_DIR_IN is empty). The output is written to
dir_work/SAMPLE_ID/wes/SAMPLE_ID.wes.bam with SAMPLE_ID as its read-group SM.
Duplicate reads are removed from the BAM. Duplicate metrics are saved separately.
--wes-env selects the DNA configuration (default: wes.env next to the script).
--bqsr uses the indexed VCFs listed in the WES_KNOWN_SITES configuration array.
USAGE
}

env_file="$script_dir/rna-mutect.env"
wes_env_file="$script_dir/wes.env"
threads_override=""
bqsr=false
args=()
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --bqsr) bqsr=true ;;
        --env|--wes-env|--threads)
            [[ -n "${2:-}" && "$2" != --* ]] || { usage >&2; exit 2; }
            case "$1" in
                --env) env_file=$2 ;;
                --wes-env) wes_env_file=$2 ;;
                --threads) threads_override=$2 ;;
            esac
            shift
            ;;
        -*) printf 'ERROR: Unknown option: %s\n' "$1" >&2; exit 2 ;;
        *) args+=("$1") ;;
    esac
    shift
done

((${#args[@]} == 3)) || { usage >&2; exit 2; }
sample=${args[0]}
load_sample_directory "$env_file" "$sample"
load_pipeline_env "$wes_env_file"
output_dir="$sample_dir/wes"
mkdir -p -- "$HOME/tmp" "$sample_dir"
# Keep the published BAM intact while processing and serialize attempts per sample.
exec {wes_lock}>"$sample_dir/.wes.lock"
flock -n "$wes_lock" || cli_error 'WES preparation is already running for %q' "$sample"
scratch=$(mktemp -d "$HOME/tmp/wes.XXXXXXXX")
attempt_dir="$scratch/result"
attempt_log="$attempt_dir/prepare_wes_bam.log"
exec {original_stderr}>&2
cleanup() {
    local status=$? failed_log
    if ((status != 0)) && [[ -f "$attempt_log" ]]; then
        if failed_log=$(mktemp "$HOME/tmp/wes-failed.XXXXXXXX.log") &&
            mv -- "$attempt_log" "$failed_log"; then
            printf 'WES failure log: %s\n' "$failed_log" >&"$original_stderr"
        else
            printf 'WES failure log: %s\n' "$attempt_log" >&"$original_stderr"
            return
        fi
    fi
    rm -rf -- "$scratch"
}
trap cleanup EXIT
start_log "$attempt_dir" prepare_wes_bam "" "$scratch"

begin_step "Validate the reference, aligner and paired DNA FASTQs"
threads=${threads_override:-${THREADS:-1}}
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || fail "--threads must be a positive integer"
configure_wes_aligner || fail "Invalid WES_ALIGNER in the configuration file"
require_tools "$aligner" samtools gatk

[[ -n "${REFERENCE_FASTA:-}" ]] || fail "Set REFERENCE_FASTA in the configuration file"
[[ "$REFERENCE_FASTA" == /* ]] || REFERENCE_FASTA="$PWD/$REFERENCE_FASTA"
check_reference "$REFERENCE_FASTA"
bwa_index=${WES_BWA_INDEX:-$REFERENCE_FASTA}
for suffix in "${index_suffixes[@]}"; do
    require_files "$bwa_index$suffix"
done

input_dir=${WES_DIR_IN:-${dir_in:-}}
[[ -n "$input_dir" ]] || fail "Set WES_DIR_IN or dir_in in the configuration file"
check_fastq_filename "${args[1]}"
check_fastq_filename "${args[2]}"
r1="$input_dir/${args[1]}"
r2="$input_dir/${args[2]}"
require_files "$r1" "$r2"
[[ ! "$r1" -ef "$r2" ]] || fail "R1 and R2 must be different FASTQ files"

known_sites_options=()
if [[ "$bqsr" == true ]]; then
    begin_step "Validate the BQSR known-sites resources"
    for vcf in "${WES_KNOWN_SITES[@]}"; do
        [[ "$vcf" == /* ]] || vcf="$PWD/$vcf"
        check_resource_vcf "$vcf"
        known_sites_options+=(--known-sites "$vcf")
    done
    ((${#known_sites_options[@]} > 0)) || fail "Set WES_KNOWN_SITES before using --bqsr"
fi

begin_step "Align genomic DNA with $aligner and sort by coordinate"
printf -v read_group '@RG\\tID:%s\\tSM:%s\\tPL:ILLUMINA' "$sample" "$sample"
sorted_bam="$scratch/sorted.bam"
# Map reads to the full reference. A capture BED limits downstream analysis.
"$aligner" mem -t "$threads" -R "$read_group" "$bwa_index" "$r1" "$r2" |
    samtools sort -T "$scratch/sort" -o "$sorted_bam" -
check_bam "$sorted_bam"

begin_step "Check the alignment sequence dictionary against the reference"
samtools view -H "$sorted_bam" | awk -F '\t' '
    BEGIN { OFS = "\t" }
    $1 == "@SQ" {
        for (i = 2; i <= NF; i++) {
            if ($i ~ /^SN:/) name = substr($i, 4)
            if ($i ~ /^LN:/) contig_length = substr($i, 4)
        }
        print name, contig_length
        name = contig_length = ""
    }
' > "$scratch/dictionary.tsv"
cut -f1,2 "$REFERENCE_FASTA.fai" | diff - "$scratch/dictionary.tsv" ||
    fail "BWA index sequence names, lengths or order differ from REFERENCE_FASTA"

begin_step "Remove duplicate DNA fragments"
deduplicated_bam="$scratch/deduplicated.bam"
metrics="$attempt_dir/$sample.duplicate_metrics.txt"
run_gatk MarkDuplicates -I "$sorted_bam" -O "$deduplicated_bam" -M "$metrics" \
    --REMOVE_DUPLICATES true --CREATE_INDEX false
check_bam "$deduplicated_bam"
require_files "$metrics"

processed_bam="$deduplicated_bam"
if [[ "$bqsr" == true ]]; then
    begin_step "Index the deduplicated BAM for base-quality recalibration"
    index_bam "$deduplicated_bam" "$threads"

    begin_step "Estimate base-quality recalibration from the normal DNA"
    recalibration="$output_dir/$sample.recalibration.table"
    run_gatk BaseRecalibrator -R "$REFERENCE_FASTA" -I "$deduplicated_bam" \
        "${known_sites_options[@]}" -O "$recalibration"
    require_files "$recalibration"

    begin_step "Apply base-quality recalibration"
    processed_bam="$scratch/recalibrated.bam"
    run_gatk ApplyBQSR -R "$REFERENCE_FASTA" -I "$deduplicated_bam" \
        --bqsr-recal-file "$recalibration" --create-output-bam-index false -O "$processed_bam"
    check_bam "$processed_bam"
fi

begin_step "Index the normal DNA BAM and check mapped reads"
index_bam "$processed_bam" "$threads"
samtools idxstats "$processed_bam" | awk '{ mapped += $3 } END { exit (mapped == 0) }' ||
    fail "No mapped reads found in the normal DNA BAM"

begin_step "Publish the indexed normal DNA BAM for stage 3"
final_bam="$attempt_dir/$sample.wes.bam"
mv -- "$processed_bam" "$final_bam"
mv -- "$processed_bam.bai" "$final_bam.bai"
check_bam "$final_bam"
require_bam_index "$final_bam"
printf '%s\n' "$sample" > "$attempt_dir/complete"
permission_source="$attempt_dir"
if [[ -d "$output_dir" ]]; then permission_source="$output_dir"; fi
output_mode=$(stat -c %a -- "$permission_source")
publish_stage_outputs "$output_dir" "$output_mode" "$final_bam" "$final_bam.bai" "$metrics" \
    "$attempt_dir/complete" "$attempt_log"
exec 4>>"$output_dir/prepare_wes_bam.log"
log "Complete. Normal BAM: $output_dir/$sample.wes.bam (SM=$sample)"
