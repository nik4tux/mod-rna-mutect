#!/usr/bin/env bash
set -Eeuo pipefail

src_path=$(realpath -- "${BASH_SOURCE[0]}")
pipeline_dir=$(cd -- "$(dirname -- "${src_path}")" && pwd -P)
unset src_path
source "$pipeline_dir/pipeline_common.sh"
source "$pipeline_dir/variant_calling.sh"

usage() {
    cat <<'USAGE'
Usage: run_pre_post_batch.sh DIR_WORK PAIRS_TSV [--env FILE] [--threads N] [--dry-run]

Run paired Stages 4, 5 and 6 for patients with usable Stage 1 and 2 inputs.
PAIRS_TSV must have columns sample_id, person_id, status (PRE or POST).
--threads sets the VEP worker count. --dry-run lists eligible and skipped pairs.
Set CIVIC_DIR and CIVIC_RELEASE in rna-mutect-local.env to add Stage 7.
Run from the mutect Conda environment with Matplotlib installed.
Each run writes cohort and patient HTML reports under DIR_WORK/pre-post-runs/.
USAGE
}

if [[ "${1:-}" == -h || "${1:-}" == --help ]]; then usage; exit 0; fi
(($# >= 2)) || { usage >&2; exit 2; }
[[ -d "$1" ]] || cli_error 'Project directory does not exist: %q' "$1"
project_dir=$(realpath -e -- "$1")
require_cli_input_file PAIRS_TSV "$2"
pairs_file=$(realpath -e -- "$2")
shift 2

env_file="$pipeline_dir/rna-mutect.env"
threads=()
dry_run=false
while (($#)); do
    case "$1" in
        --env)
            require_option_value "$1" "${2-}"
            env_file=$2
            shift
            ;;
        --threads)
            require_option_value "$1" "${2-}"
            require_cli_threads "$1" "$2"
            threads=(--threads "$2")
            shift
            ;;
        --dry-run) dry_run=true ;;
        -h|--help) usage; exit 0 ;;
        *) cli_error 'Unknown argument %q. See --help.' "$1" ;;
    esac
    shift
done

fail() { cli_error '%s' "$*"; }

require_cli_input_file --env "$env_file"
env_file=$(realpath -e -- "$env_file")
export RNA_MUTECT_BASE="${RNA_MUTECT_BASE:-$pipeline_dir}"
export dir_work="$project_dir"
load_pipeline_env "$env_file" --env
dir_work="$project_dir"

civic_dir=${CIVIC_DIR:-}
if [[ -n "$civic_dir" ]]; then
    [[ -d "$civic_dir" ]] || cli_error 'CIViC export directory does not exist: %q' "$civic_dir"
    civic_dir=$(realpath -e -- "$civic_dir")
    for civic_file in VariantSummaries.tsv MolecularProfileSummaries.tsv ClinicalEvidenceSummaries.tsv; do
        require_cli_input_file CIVIC_DIR "$civic_dir/$civic_file"
    done
elif [[ -n "${CIVIC_RELEASE:-}" ]]; then
    fail 'CIVIC_RELEASE requires CIVIC_DIR'
fi

load_dataset_settings
require_tools python3 samtools bcftools

scratch=$(mktemp -d /home/codexuser/tmp/pre-post-batch.XXXXXXXX)
trap 'rm -rf -- "$scratch"' EXIT

# Keep incomplete patients in the selection list so they can be reported.
python3 -B - "$pipeline_dir" "$pairs_file" > "$scratch/pairs.tsv" <<'PY'
import csv
import sys

sys.path.insert(0, sys.argv[1])
from rna_paired import ID

pairs = {}
samples = set()
try:
    with open(sys.argv[2], encoding="utf-8-sig", newline="") as source:
        rows = csv.reader(source, delimiter="\t")
        if next(rows, None) != ["sample_id", "person_id", "status"]:
            raise ValueError("Expected TSV header: sample_id, person_id, status")
        for row in rows:
            if not any(value.strip() for value in row):
                continue
            if len(row) != 3:
                raise ValueError(f"Expected 3 fields on line {rows.line_num}")
            sample, person, status = row
            if not ID.fullmatch(sample) or not ID.fullmatch(person) or status not in ("PRE", "POST"):
                raise ValueError(f"Invalid sample, person or status on line {rows.line_num}")
            pair = pairs.setdefault(person, {})
            if status in pair or sample in samples:
                raise ValueError(f"Duplicate sample or time point on line {rows.line_num}")
            pair[status] = sample
            samples.add(sample)
    if not pairs:
        raise ValueError("No pair records in the TSV")
except (OSError, UnicodeError, ValueError, csv.Error) as error:
    sys.exit(f"ERROR: {error}")

for person, pair in pairs.items():
    # '-' cannot be a valid sample ID and keeps Bash TSV fields nonempty.
    print(person, pair.get("PRE", "-"), pair.get("POST", "-"), sep="\t")
PY

check_sample() (
    local id=$1 sample_dir="$project_dir/$1" bam vcf vcf_sample
    bam="$sample_dir/stage1/$id.presplit.bam"
    vcf="$sample_dir/stage2/final.vcf.gz"
    if [[ -e "$sample_dir/stage2/initial.vcf.gz" ]]; then
        vcf="$sample_dir/stage2/initial.vcf.gz"
    fi
    require_files "$sample_dir/stage1/complete"
    check_bam "$bam" || fail "BAM failed samtools quickcheck: $bam"
    require_bam_index "$bam"
    check_mutect_output "$vcf"
    vcf_sample=$(bcftools query -l "$vcf") || fail "Cannot read VCF header: $vcf"
    [[ "$vcf_sample" == "$id" ]] || fail "Expected one tumor-only VCF sample named $id: $vcf"
)

printf 'sample_id\tperson_id\tstatus\n' > "$scratch/ready.tsv"
people=()
samples=()
skipped=0
while IFS=$'\t' read -r person pre post; do
    if [[ "$pre" == - || "$post" == - ]]; then
        missing=POST
        if [[ "$pre" == - ]]; then missing=PRE; fi
        printf 'SKIP %s: missing %s sample in TSV\n' "$person" "$missing"
    elif ! reason=$(check_sample "$pre" 2>&1); then
        printf 'SKIP %s (PRE %s): %s\n' "$person" "$pre" "$reason"
    elif ! reason=$(check_sample "$post" 2>&1); then
        printf 'SKIP %s (POST %s): %s\n' "$person" "$post" "$reason"
    else
        printf 'READY %s (PRE %s, POST %s)\n' "$person" "$pre" "$post"
        printf '%s\t%s\tPRE\n%s\t%s\tPOST\n' "$pre" "$person" "$post" "$person" >> "$scratch/ready.tsv"
        people+=("$person")
        samples+=("$pre" "$post")
        continue
    fi
    skipped=$((skipped + 1))
done < "$scratch/pairs.tsv"
printf 'Ready: %d. Skipped: %d.\n' "${#people[@]}" "$skipped"
if "$dry_run"; then exit 0; fi
(("${#people[@]}")) || { printf 'No eligible pairs.\n'; exit 0; }

require_tools gatk
read -r -a vep_command <<< "${ensembl_vep:-vep}"
require_tools "${vep_command[0]}"
export TMPDIR="$scratch" MPLCONFIGDIR="$scratch/matplotlib" PYTHONDONTWRITEBYTECODE=1
python3 -c 'import matplotlib.pyplot' || fail 'Install Matplotlib in the active mutect Conda environment'
reference=$(absolute_reference_path "${REFERENCE_FASTA:?Set REFERENCE_FASTA}")
check_reference "$reference"
require_files "${CDS_BED:-}"
if [[ -n "${RNA_EDITING_BED:-}" ]]; then require_files "$RNA_EDITING_BED"; fi
if [[ -n "${VEP_GTF:-}" ]]; then require_files "$VEP_GTF" "$VEP_GTF.tbi"; fi
[[ -n "${VEP_CACHE_DIR:-}" ]] || fail 'Set VEP_CACHE_DIR for Stage 6'
require_files "$VEP_CACHE_DIR/homo_sapiens/${VEP_CACHE_VERSION:-116}_${VEP_ASSEMBLY:-GRCh38}/info.txt"

mkdir -p -- "$project_dir/pre-post-runs"
run_dir=$(mktemp -d "$project_dir/pre-post-runs/run.XXXXXXXX")
printf 'Run directory: %s\n' "$run_dir"
work_dir="$run_dir/work"
mkdir -- "$work_dir" "$run_dir/report-by-patient"
cp -- "$scratch/ready.tsv" "$run_dir/pairs.tsv"
ln -s -- "$project_dir/pipeline.env" "$work_dir/pipeline.env"
for sample in "${samples[@]}"; do
    mkdir -- "$work_dir/$sample"
    ln -s -- "$project_dir/$sample/stage1" "$project_dir/$sample/stage2" "$work_dir/$sample/"
done

# Use the existing cohort entry points with a separate work directory for each run.
stage_env="$scratch/batch.env"
printf 'source %q || return $?\ndir_work=%q\nREFERENCE_FASTA=%q\n' \
    "$env_file" "$work_dir" "$reference" > "$stage_env"

bash "$pipeline_dir/4_run_tumor_paired.sh" --env "$stage_env" --pairs "$run_dir/pairs.tsv"
bash "$pipeline_dir/5_run_rna_vep.sh" --env "$stage_env" "${threads[@]}"
bash "$pipeline_dir/6_run_vep_extended.sh" --env "$stage_env" "${threads[@]}" \
    --scenario tumor-paired-pre-post

report_args=(
    --pairs "$run_dir/pairs.tsv"
    --stage4-dir "$work_dir/stage4/cohort"
    --stage5-dir "$work_dir/stage5/cohort"
    --stage6-dir "$work_dir/stage6/tumor-paired-pre-post/cohort"
)
if [[ -n "$civic_dir" ]]; then
    stage7_dir="$work_dir/stage7/cohort"
    CIVIC_DIR="$civic_dir" CIVIC_RELEASE="${CIVIC_RELEASE:-}" python3 "$pipeline_dir/7_run_onco_markers.py" \
        --stage4-dir "$work_dir/stage4/cohort" \
        --stage6-dir "$work_dir/stage6/tumor-paired-pre-post/cohort" \
        --reference "$reference" \
        --output-dir "$stage7_dir"
    report_args+=(--stage7-dir "$stage7_dir")
fi

python3 "$pipeline_dir/report_pre_post.py" "${report_args[@]}" --output-dir "$run_dir/report"
for person in "${people[@]}"; do
    python3 "$pipeline_dir/report_pre_post.py" "${report_args[@]}" \
        --person-id "$person" --output-dir "$run_dir/report-by-patient/$person"
done
