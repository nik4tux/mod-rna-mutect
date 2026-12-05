#!/usr/bin/env bash
set -Eeuo pipefail

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
source "$script_dir/pipeline_common.sh"
source "$script_dir/variant_calling.sh"

usage() {
    cat <<'USAGE'
Usage: 6_run_vep_extended.sh --scenario tumor-only|matched-normal --sample-id ID
                            [--env FILE] [--threads N]
       6_run_vep_extended.sh --scenario tumor-paired-pre-post [--person-id ID]
                            [--stage4-dir DIR] [--env FILE] [--threads N]

Annotate candidates from Stage 2, 3, or 4 with the local Ensembl VEP cache.
Paired mode retains evidence for both biopsies. Outputs are written to
dir_work/stage6/SCENARIO/ID (or SCENARIO/cohort for a paired cohort).
USAGE
}

env_file="$script_dir/rna-mutect.env"
scenario="" sample="" person="" stage4_dir="" threads_override=""
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --env|--scenario|--sample-id|--person-id|--stage4-dir|--threads)
            require_option_value "$1" "${2-}"
            case "$1" in
                --env) env_file=$2 ;;
                --scenario) scenario=$2 ;;
                --sample-id) require_cli_id "sample ID" "$2"; sample=$2 ;;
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
case "$scenario" in
    tumor-only|matched-normal)
        require_cli_id "sample ID" "$sample"
        [[ -z "$person" && -z "$stage4_dir" ]] ||
            cli_error '%s only accepts --sample-id.' "$scenario"
        stage=stage2
        if [[ "$scenario" == matched-normal ]]; then stage=stage3; fi
        raw="$dir_work/$sample/$stage/final.vcf.gz"
        require_cli_input_file "$stage VCF" "$raw"
        run_id="$sample" ;;
    tumor-paired-pre-post)
        [[ -z "$sample" ]] || cli_error 'Use --person-id for tumor-paired-pre-post.'
        run_id=${person:-cohort}
        # Keep cohort and selected output names distinct, even for ID "cohort".
        default_stage4=cohort
        if [[ -n "$person" ]]; then
            run_id="selected/$person"
            default_stage4="selected/$person"
        fi
        stage4_dir=${stage4_dir:-$dir_work/stage4/$default_stage4}
        require_cli_input_file "Stage 4 summary" "$stage4_dir/paired_summary.tsv" ;;
    *) cli_error 'Set --scenario to tumor-only, matched-normal, or tumor-paired-pre-post.' ;;
esac

cache=${VEP_CACHE_DIR:-}
cache_version=${VEP_CACHE_VERSION:-116}
assembly=${VEP_ASSEMBLY:-GRCh38}
[[ -n "$cache" ]] || cli_error 'Set VEP_CACHE_DIR to the root of the installed Ensembl cache.'
[[ "$cache_version" =~ ^[0-9]+$ && "$assembly" =~ ^[A-Za-z0-9._-]+$ ]] ||
    cli_error 'Invalid VEP_CACHE_VERSION or VEP_ASSEMBLY.'
require_cli_input_file "unpacked VEP cache" "$cache/homo_sapiens/${cache_version}_$assembly/info.txt"

output_dir="$dir_work/stage6/$scenario/$run_id"
mkdir -p -- "$HOME/tmp"
scratch=$(mktemp -d "$HOME/tmp/rna-vep-extended.XXXXXXXX")
trap 'rm -rf -- "$scratch"' EXIT
start_log "$output_dir" stage6 "" "$scratch"

begin_step "Validate the reference and VEP"
require_tools python3
threads=${threads_override:-${THREADS:-1}}
require_cli_threads --threads "$threads"
reference=${REFERENCE_FASTA:-}
require_files "$reference" "$reference.fai"
REFERENCE_FASTA=$(realpath -e -- "$reference")
vep_command=()
read -r -a vep_command <<< "${ensembl_vep:-vep}"
require_tools "${vep_command[0]}"

begin_step "Collect candidate alleles and sample evidence"
helper="$script_dir/rna_vep_extended.py"
input_vcf="$scratch/candidates.vcf"
evidence="$output_dir/candidate_evidence.tsv"
if [[ "$scenario" == tumor-paired-pre-post ]]; then
    python3 "$helper" paired "$stage4_dir" "$person" "$reference" "$input_vcf" "$evidence"
else
    require_tools bcftools
    bcftools query -l "$raw" > "$scratch/samples.txt"
    mapfile -t expected_samples < "$scratch/samples.txt"
    [[ " ${expected_samples[*]} " == *" $sample "* ]] ||
        fail "VCF sample list does not contain $sample"
    expected_count=1
    if [[ "$scenario" == matched-normal ]]; then expected_count=2; fi
    ((${#expected_samples[@]} == expected_count)) ||
        fail "Expected $expected_count sample(s) in the $scenario VCF"
    filtered="${raw%/*}/filtered.vcf.gz"
    if [[ -s "$filtered" && -s "$filtered.tbi" && -s "$filtered.filtering_stats.tsv" ]]; then
        log "Reuse filtered calls: $filtered"
    else
        require_tools gatk
        filtered="$output_dir/filtered.vcf.gz"
        filter_mutect_calls "$raw" "$filtered"
    fi
    bcftools view -f PASS -Ou "$filtered" |
        bcftools norm -f "$REFERENCE_FASTA" -m -any -Ou |
        bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AS_FilterStatus[\t%SAMPLE:%DP:%AD:%AF]\n' |
        python3 "$helper" sample "$sample" "$reference" "$input_vcf" "$evidence"
fi
require_files "$input_vcf" "$evidence"

begin_step "Annotate alleles with the offline Ensembl VEP cache"
annotation="$output_dir/vep_extended.tsv"
fields=$(python3 "$helper" fields)
if grep -qv '^#' "$input_vcf"; then
    # The input helper checks REF. In VEP 116.3, --check_ref can suppress
    # transcript consequences for matching SNVs with the offline cache.
    run_configured_vep --offline --cache --dir_cache "$cache" --cache_version "$cache_version" \
        --species homo_sapiens --assembly "$assembly" --fasta "$REFERENCE_FASTA" \
        --format vcf --input_file "$input_vcf" --output_file "$annotation" \
        --tab --fields "$fields" --symbol --biotype --canonical --hgvs --mane \
        --check_existing --af --af_gnomade --af_gnomadg --max_af --pubmed \
        --sift b --polyphen b --domains --no_stats --fork "$threads"
else
    printf '#%s\n' "${fields//,/$'\t'}" > "$annotation"
    log "No candidate alleles passed the input filters"
fi
require_files "$annotation"

begin_step "Join annotations with stage evidence"
python3 "$helper" report "$evidence" "$annotation" "$output_dir"
require_files "$output_dir/extended_variants.tsv" "$output_dir/transcript_annotations.tsv"
log "Complete. Extended variant report: $output_dir/extended_variants.tsv"
