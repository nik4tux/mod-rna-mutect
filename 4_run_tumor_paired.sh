#!/usr/bin/env bash
set -Eeuo pipefail

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
source "$script_dir/pipeline_common.sh"
source "$script_dir/variant_calling.sh"

usage() {
    cat <<'USAGE'
Usage: 4_run_tumor_paired.sh --pairs FILE [--env FILE] [--person-id ID]

Compare Stage 1 BAMs and Stage 2 tumor-only calls for each PRE/POST pair.
FILE is a TSV with columns sample_id, person_id, status (PRE or POST).
Use --person-id to analyze one pair. Results go under dir_work/stage4/.
USAGE
}

env_file="$script_dir/rna-mutect.env"
pairs_file=""
person=""
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --env|--pairs|--person-id)
            require_option_value "$1" "${2-}"
            case "$1" in
                --env) env_file=$2 ;;
                --pairs) pairs_file=$2 ;;
                --person-id)
                    require_cli_id 'value for --person-id' "$2"
                    person=$2
                    ;;
            esac
            shift
            ;;
        -*) cli_error 'Unknown option %q. See --help.' "$1" ;;
        *) cli_error 'Unexpected positional argument %q. Use --pairs FILE and optionally --person-id ID.' "$1" ;;
    esac
    shift
done
[[ -n "$pairs_file" ]] || cli_error 'Missing required option --pairs FILE.'
require_cli_input_file --pairs "$pairs_file"

load_work_directory "$env_file"
load_dataset_settings
output_dir="$dir_work/stage4/cohort"
if [[ -n "$person" ]]; then output_dir="$dir_work/stage4/selected/$person"; fi
mkdir -p -- "$HOME/tmp"
scratch=$(mktemp -d "$HOME/tmp/rna-paired.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
command -v python3 >/dev/null || cli_error 'Required program not found in PATH: python3'
helper="$script_dir/rna_paired.py"
python3 "$helper" pairs -- "$pairs_file" "$person" > "$scratch/pairs.tsv" || exit 2
start_log "$output_dir" stage4 "" "$scratch"

begin_step "Validate pair metadata and shared resources"
require_tools samtools bcftools gatk
[[ -n "${CDS_BED:-}" ]] || fail "Set CDS_BED in the host configuration"
REFERENCE_FASTA=$(realpath -m -- "$REFERENCE_FASTA")
check_reference "$REFERENCE_FASTA"
require_files "$CDS_BED"
editing_bed=${RNA_EDITING_BED:-}
if [[ -n "$editing_bed" ]]; then
    require_files "$editing_bed"
else
    log "RNA_EDITING_BED is unset. Candidate counts include possible RNA-editing sites."
fi
callable_dp=${CALLABLE_DP:-20}
min_mapq=${MIN_MAPQ:-30}
min_baseq=${MIN_BASEQ:-20}
[[ "$callable_dp" =~ ^[1-9][0-9]*$ && "$min_baseq" =~ ^[1-9][0-9]*$ &&
   "$min_mapq" =~ ^(0|[1-9][0-9]*)$ ]] || fail "Set valid depth, mapping-quality and base-quality thresholds"
require_files "$scratch/pairs.tsv"

validate_sample_inputs() {
    local id=$1 stage1="$dir_work/$1/stage1" stage2="$dir_work/$1/stage2"
    require_files "$stage1/complete"
    check_bam "$stage1/$id.presplit.bam"
    require_bam_index "$stage1/$id.presplit.bam"
    raw_vcf="$stage2/final.vcf.gz"
    # Realignment searches sample-specific intervals. Use the unrestricted
    # discovery VCF for both time points so the search space is comparable.
    if [[ -e "$stage2/initial.vcf.gz" ]]; then raw_vcf="$stage2/initial.vcf.gz"; fi
    check_mutect_output "$raw_vcf"
    [[ $(bcftools query -l "$raw_vcf") == "$id" ]] ||
        fail "Expected one tumor-only VCF sample named $id: $raw_vcf"
}

prepare_candidates() {
    local id=$1 label=$2 vcf
    validate_sample_inputs "$id"
    vcf="$pair_dir/$label.filtered.vcf.gz"
    if [[ "$raw_vcf" == */final.vcf.gz && -s "${raw_vcf%/*}/filtered.vcf.gz" &&
          -s "${raw_vcf%/*}/filtered.vcf.gz.tbi" && -s "${raw_vcf%/*}/filtered.vcf.gz.filtering_stats.tsv" ]]; then
        vcf="${raw_vcf%/*}/filtered.vcf.gz"
        log "Reuse filtered Stage 2 calls: $vcf"
    else
        filter_mutect_calls "$raw_vcf" "$vcf"
    fi
    # Normalize alleles against the same reference before comparing keys.
    bcftools view -f PASS -Ou "$vcf" |
        bcftools norm -f "$REFERENCE_FASTA" -m -any -Ou |
        bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AS_FilterStatus\n' |
        awk 'BEGIN {FS = OFS = "\t"} $5 == "SITE" || $5 == "PASS" || $5 == "." {print $1, $2, $3, $4}' \
        > "$pair_dir/$label.candidates.tsv"
    [[ -f "$pair_dir/$label.candidates.tsv" ]] || fail "Missing candidate list for $id"
}

begin_step "Check Stage 1 and Stage 2 inputs for every selected sample"
while IFS=$'\t' read -r patient pre post; do
    validate_sample_inputs "$pre"
    validate_sample_inputs "$post"
done < "$scratch/pairs.tsv"

summary="$scratch/paired_summary.tsv"
mkdir -- "$output_dir/pairs"
while IFS=$'\t' read -r patient pre post; do
    pair_dir="$output_dir/pairs/$patient"
    mkdir -- "$pair_dir"
    begin_step "Prepare filtered PRE candidates for $patient ($pre)"
    prepare_candidates "$pre" PRE
    begin_step "Prepare filtered POST candidates for $patient ($post)"
    prepare_candidates "$post" POST
    begin_step "Measure shared CDS coverage and candidate read support for $patient"
    python3 "$helper" analyze "$REFERENCE_FASTA" "$CDS_BED" "$editing_bed" \
        "$dir_work/$pre/stage1/$pre.presplit.bam" "$dir_work/$post/stage1/$post.presplit.bam" \
        "$callable_dp" "$min_mapq" "$min_baseq" "$pair_dir" "$scratch" "$patient" "$pre" "$post"
    require_files "$pair_dir/paired_variants.tsv" "$pair_dir/paired_summary.tsv"
    for bed in PRE.callable.cds.bed POST.callable.cds.bed shared.callable.cds.bed; do
        [[ -f "$pair_dir/$bed" ]] || fail "Missing coverage output: $pair_dir/$bed"
    done
    if [[ -f "$summary" ]]; then
        sed -n '2p' "$pair_dir/paired_summary.tsv" >> "$summary"
    else
        cp -- "$pair_dir/paired_summary.tsv" "$summary"
    fi
done < "$scratch/pairs.tsv"

begin_step "Publish the summary for all selected pairs"
cp -- "$summary" "$output_dir/paired_summary.tsv"
require_files "$output_dir/paired_summary.tsv"
log "Complete. Paired summary: $output_dir/paired_summary.tsv"
