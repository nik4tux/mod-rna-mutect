#!/usr/bin/env bash
set -Eeuo pipefail

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
source "$script_dir/pipeline_common.sh"

usage() {
    cat <<'USAGE'
Usage: 5_run_rna_vep.sh [--env FILE] [--person-id ID] [--stage4-dir DIR] [--threads N]

Annotate Stage 4 SNVs with offline VEP and compare nonsynonymous candidates.
Select a Stage 4 cohort or a single patient. --stage4-dir can point to an
existing Stage 4 run in another working directory.
USAGE
}

env_file="$script_dir/rna-mutect.env"
stage4_dir=""
person=""
threads_override=""
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --env|--person-id|--stage4-dir|--threads)
            require_option_value "$1" "${2-}"
            case "$1" in
                --env) env_file=$2 ;;
                --person-id) require_cli_id "person ID" "$2"; person=$2 ;;
                --stage4-dir) stage4_dir=$2 ;;
                --threads) require_cli_threads --threads "$2"; threads_override=$2 ;;
            esac
            shift ;;
        *) cli_error 'Unknown argument %q. See --help.' "$1" ;;
    esac
    shift
done

load_work_directory "$env_file"
run_name=cohort
if [[ -n "$person" ]]; then run_name="selected/$person"; fi
stage4_dir=${stage4_dir:-$dir_work/stage4/$run_name}
require_cli_input_file "Stage 4 summary" "$stage4_dir/paired_summary.tsv"
output_dir="$dir_work/stage5/$run_name"
mkdir -p -- "$HOME/tmp"
scratch=$(mktemp -d "$HOME/tmp/rna-vep.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
start_log "$output_dir" stage5 "" "$scratch"

begin_step "Validate VEP and reference resources"
require_tools python3
threads=${threads_override:-${THREADS:-1}}
require_cli_threads --threads "$threads"
reference=${REFERENCE_FASTA:-}
require_files "$reference" "$reference.fai"
vep_command=()
read -r -a vep_command <<< "${ensembl_vep:-vep}"
require_tools "${vep_command[0]}"
vep_source=()
if [[ -n "${VEP_GTF:-}" ]]; then
    require_files "$VEP_GTF" "$VEP_GTF.tbi"
    vep_source=(--gtf "$VEP_GTF")
else
    [[ -d "${VEP_CACHE_DIR:-}" ]] || fail "Set VEP_CACHE_DIR for offline VEP or set VEP_GTF"
    vep_source=(--offline --cache --dir_cache "$VEP_CACHE_DIR")
fi

begin_step "Collect unique Stage 4 SNVs for annotation"
helper="$script_dir/rna_vep_report.py"
input_vcf="$scratch/snvs.vcf"
annotation="$output_dir/vep_annotations.tsv"
python3 "$helper" prepare "$stage4_dir" "$person" "$reference.fai" "$input_vcf"
require_files "$input_vcf"

begin_step "Annotate SNVs with offline Ensembl VEP"
fields=Uploaded_variation,Allele,Gene,Feature,Feature_type,Consequence,SYMBOL,BIOTYPE,CANONICAL,HGVSc,HGVSp
if grep -qv '^#' "$input_vcf"; then
    run_configured_vep "${vep_source[@]}" --species homo_sapiens \
        --assembly "${VEP_ASSEMBLY:-GRCh38}" --fasta "$reference" \
        --format vcf --input_file "$input_vcf" --output_file "$annotation" \
        --tab --fields "$fields" --symbol --biotype --canonical --hgvs --no_stats --fork "$threads"
else
    printf '#%s\n' "${fields//,/$'\t'}" > "$annotation"
    log "Stage 4 contains no SNV candidates"
fi
require_files "$annotation"

begin_step "Summarize transcript consequences and paired nonsynonymous SNVs"
python3 "$helper" report "$stage4_dir" "$person" "$input_vcf" "$annotation" "$output_dir"
require_files "$output_dir/paired_nonsynonymous_summary.tsv"
log "Complete. Paired summary: $output_dir/paired_nonsynonymous_summary.tsv"
