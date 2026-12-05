#!/usr/bin/env bash
set -Eeuo pipefail

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
index_script=$(realpath -m -- "$script_dir/index_ref_STAR.sh")
# shellcheck source=pipeline_common.sh
source "$script_dir/pipeline_common.sh"
python_helpers="$script_dir/pipeline_common.py"

usage() {
    cat <<'USAGE'
Usage: 0_prepare_pipeline.sh [--env FILE] [--umi-mode off|fast|full]
       [--dedup-mode auto|mark|umi] R1.fastq.gz [R2.fastq.gz]

Run once per dataset with a representative FASTQ from dir_in. Omit the sample ID.
Include R2 when UMI analysis is enabled. Dataset settings go in dir_work.
The script builds the matching STAR index automatically when needed.
USAGE
}

env_file="$script_dir/rna-mutect.env"
umi_override="" dedup_override=""
args=()
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --env|--umi-mode|--dedup-mode)
            require_option_value "$1" "${2-}"
            case "$1" in
                --env) env_file=$2 ;;
                --umi-mode)
                    [[ "$2" =~ ^(off|fast|full)$ ]] ||
                        cli_error 'Invalid value %q for --umi-mode. Expected off, fast or full.' "$2"
                    umi_override=$2
                    ;;
                --dedup-mode)
                    [[ "$2" =~ ^(auto|mark|umi)$ ]] ||
                        cli_error 'Invalid value %q for --dedup-mode. Expected auto, mark or umi.' "$2"
                    dedup_override=$2
                    ;;
            esac
            shift
            ;;
        -*) cli_error 'Unknown option %q. See --help.' "$1" ;;
        *) args+=("$1") ;;
    esac
    shift
done
if ((${#args[@]} == 0)); then
    cli_error 'Missing R1 FASTQ filename. Pass R1.fastq.gz [R2.fastq.gz].'
fi
for name in "${args[@]}"; do
    is_fastq_filename "$name" ||
        cli_error 'Unexpected positional argument %q. Pass only gzip FASTQ filenames from dir_in (R1 and optional R2). Omit the sample ID.' "$name"
done
if ((${#args[@]} > 2)); then
    printf -v extra_args ' %q' "${args[@]:2}"
    cli_error 'Unexpected positional arguments after R2:%s. Pass one or two FASTQ filenames.' "$extra_args"
fi
if [[ "$umi_override" == fast || "$umi_override" == full ]]; then
    ((${#args[@]} == 2)) || cli_error 'Missing R2 FASTQ filename for --umi-mode %s.' "$umi_override"
fi
if [[ "$umi_override" == off && "$dedup_override" == umi ]]; then
    cli_error '--dedup-mode umi requires --umi-mode fast or full. Received --umi-mode off.'
fi
[[ "${args[0]}" != "${args[1]-}" ]] ||
    cli_error 'R1 and R2 must be different FASTQ files. Both are %q.' "${args[0]}"
load_work_directory "$env_file"

stage_dir="$dir_work/.stage0"
start_log "$stage_dir" stage0 append

save_umi_reports() {
    local source_dir=$1 target="$stage_dir/umi-detect"
    require_files "$source_dir/report.json" "$source_dir/report.txt"
    mkdir -p -- "$target"
    cp -- "$source_dir/report.json" "$source_dir/report.txt" "$target/"
    require_files "$target/report.json" "$target/report.txt"
}

clean_stage0() {
    begin_step "Clean stage 0 temporary files"
    rm -rf -- "$stage_dir"/attempt.?????? "$stage_dir/tmp"
    rm -f -- "$stage_dir/pipeline.env.previous"
}

retain_previous_umi_reports() {
    local settings="$dir_work/pipeline.env" previous_report stage_path updated line
    previous_report=$(
        # shellcheck source=/dev/null
        source "$settings"
        printf '%s' "${UMI_REPORT:-}"
    )
    [[ -n "$previous_report" ]] || return 0
    stage_path=$(realpath -e -- "$stage_dir")
    previous_report=$(realpath -m -- "$previous_report")
    [[ "$previous_report" == "$stage_path"/attempt.??????/umi-detect/report.json ]] || return 0

    # Older runs referenced the report inside an attempt directory.
    save_umi_reports "${previous_report%/*}"
    updated=$(mktemp "$stage_dir/.pipeline.env.XXXXXX")
    while IFS= read -r line || [[ -n "$line" ]]; do
        if [[ "$line" == UMI_REPORT=* ]]; then
            printf 'UMI_REPORT=%q\n' "$stage_dir/umi-detect/report.json"
        else
            printf '%s\n' "$line"
        fi
    done < "$settings" > "$updated"
    mv -fT -- "$updated" "$settings"
}

star_index_ready() {
    local index=$1 length=$2 file
    [[ -n "$index" && "$length" =~ ^[1-9][0-9]*$ ]] || return 1
    for file in Genome SA SAindex genomeParameters.txt chrName.txt chrLength.txt chrNameLength.txt chrStart.txt; do
        [[ -s "$index/$file" && -r "$index/$file" ]] || return 1
    done
    awk -v overhang="$((length - 1))" '
        $1 == "sjdbOverhang" && $2 == overhang { found = 1 }
        END { exit !found }
    ' "$index/genomeParameters.txt"
}

begin_step "Check for prepared dataset settings"
# Lock the directory itself so concurrent runs share one lock and no lock file is left.
exec 5<"$stage_dir"
flock 5
if [[ -f "$dir_work/pipeline.env" ]] &&
    grep -qx 'DATASET_SETTINGS_VERSION=2' "$dir_work/pipeline.env"; then
    if (
        source "$dir_work/pipeline.env"
        star_index_ready "${STAR_INDEX:-}" "${ReadLength:-}"
    ); then
        retain_previous_umi_reports
        clean_stage0
        log "Stage 0 already completed for this dataset: $dir_work"
        exit 0
    fi
    log "The STAR index recorded in pipeline.env is missing or incomplete. Preparing the dataset again."
fi

attempt_dir=$(mktemp -d "$stage_dir/attempt.XXXXXX")
check_environment "$attempt_dir/versions.txt"

begin_step "Check representative FASTQs"
[[ -n "${dir_in:-}" ]] || fail "Set dir_in in the configuration file"
if [[ "$umi_mode" != off ]]; then
    (("${#args[@]}" == 2)) || fail "Missing R2 FASTQ filename for UMI_MODE=$umi_mode"
fi
input_r1="$dir_in/${args[0]}"
input_r2=""
if (("${#args[@]}" == 2)); then
    input_r2="$dir_in/${args[1]}"
    [[ ! "$input_r1" -ef "$input_r2" ]] || fail "R1 '$input_r1' and R2 '$input_r2' refer to the same FASTQ file"
fi
r1="$attempt_dir/R1.fastq.gz"
r2=""
link_fastq "$input_r1" "$r1"
read_files=("$r1")
if [[ -n "$input_r2" ]]; then
    r2="$attempt_dir/R2.fastq.gz"
    link_fastq "$input_r2" "$r2"
    read_files+=("$r2")
fi
if [[ -n "$dir_out" ]]; then mkdir -p -- "$dir_out"; fi

begin_step "Measure read length from the first 100 records in each representative FASTQ"
read_length=$(python3 "$python_helpers" read-length "${read_files[@]}")
log "ReadLength: $read_length"

star_bin=$(command -v STAR)
star_path=$(dirname -- "$star_bin")
if [[ "$star_path" != /* ]]; then star_path="$PWD/$star_path"; fi
star_index="$STAR_INDEX_PREFIX$read_length"

write_setting() {
    printf '%s=%q\n' "$1" "$2"
}

publish_root_file() {
    local source_file=$1 name=$2 temporary
    temporary=$(mktemp "$dir_work/.$name.XXXXXX")
    cp -- "$source_file" "$temporary"
    require_files "$temporary"
    mv -fT -- "$temporary" "$dir_work/$name"
    require_files "$dir_work/$name"
}

# Set ReadLength before sourcing the UMI template because it may use the
# variable to construct paths. Override its reference settings afterwards.
begin_step "Write the umi-detect configuration"
detector_env="$attempt_dir/umi-detect.env"
{
    write_setting ReadLength "$read_length"
    if [[ "$umi_mode" != off ]]; then
        printf 'source %q\n' "$UMI_DETECT_ENV"
        write_setting ReadLength "$read_length"
    fi
    write_setting NThreads "$threads"
    write_setting STAR_PATH "$star_path"
    write_setting ref_STAR_index "$star_index"
    write_setting ref_genome_fa "$REFERENCE_FASTA"
    write_setting ref_genome_gtf "${REFERENCE_GTF:-}"
} > "$detector_env"
require_files "$detector_env"

begin_step "Find the STAR index for ReadLength=$read_length"
if ! star_index_ready "$star_index" "$read_length"; then
    [[ "$read_length" -gt 1 ]] || fail "STAR index generation requires reads longer than one base"
    [[ -n "${REFERENCE_GTF:-}" ]] || fail "Set REFERENCE_GTF to generate the STAR index: $star_index"
    require_files "$index_script"
    begin_step "Generate the STAR index"
    index_parent=$(dirname -- "$star_index")
    ensure_writable_index_directory "$index_parent" ||
        fail "Cannot create or write to the STAR index directory: $index_parent"
    # Separate datasets can share the reference index directory.
    exec 6<"$index_parent"
    if [[ ! "$index_parent" -ef "$stage_dir" ]]; then flock 6; fi
    if ! star_index_ready "$star_index" "$read_length"; then
        # Build beside the destination and publish only a complete index.
        build_dir=$(mktemp -d "$star_index.build.XXXXXX")
        bash "$index_script" "$env_file" "$read_length" "$build_dir"
        star_index_ready "$build_dir" "$read_length" || fail "STAR did not produce a complete index: $build_dir"
        if [[ -e "$star_index" || -L "$star_index" ]]; then
            # Retain a previous incomplete index for troubleshooting.
            mv -T -- "$star_index" "$build_dir.previous"
        fi
        mv -T -- "$build_dir" "$star_index"
        star_index_ready "$star_index" "$read_length" || fail "Cannot read the generated STAR index: $star_index"
    fi
    exec 6>&-
fi

report=""
extraction_options=""
if [[ "$umi_mode" != off ]]; then
    begin_step "Diagnose inline UMIs ($umi_mode)"
    report_dir="$attempt_dir/umi-detect"
    python3 "$UMI_DETECT" --env "$detector_env" --mode "$umi_mode" --r1 "$r1" --r2 "$r2" --out "$report_dir"
    require_files "$report_dir/report.json" "$report_dir/report.txt"

    report="$report_dir/report.json"
    extraction_options=$(python3 "$python_helpers" umi-args "$report")
else
    log "UMI analysis disabled"
fi

begin_step "Select duplicate handling"
extract_args=()
if [[ "$dedup_mode" != mark && -n "$extraction_options" ]]; then
    if [[ "$dedup_mode" == auto ]]; then
        check_umi_tools >> "$attempt_dir/versions.txt" 2>&1
    fi
    dedup_mode=umi
    mapfile -t extract_args <<< "$extraction_options"
elif [[ "$dedup_mode" == umi ]]; then
    fail "umi-detect supplied no supported extraction pattern. See $report_dir/report.txt"
else
    dedup_mode=mark
fi
log "Duplicate handling for this dataset: $dedup_mode"

begin_step "Publish the dataset configuration"
if [[ -n "$report" ]]; then
    save_umi_reports "$report_dir"
    report="$stage_dir/umi-detect/report.json"
fi
settings="$attempt_dir/pipeline.env"
{
    write_setting DATASET_SETTINGS_VERSION 2
    write_setting DIR_IN "$dir_in"
    write_setting ReadLength "$read_length"
    write_setting DEDUP_MODE "$dedup_mode"
    write_setting UMI_REPORT "$report"
    printf 'UMI_EXTRACT_ARGS=('
    if ((${#extract_args[@]})); then printf '%q ' "${extract_args[@]}"; fi
    printf ')\n'
    write_setting THREADS "$threads"
    write_setting STAR_INDEX "$star_index"
    write_setting REFERENCE_FASTA "$REFERENCE_FASTA"
    write_setting PON_VCF "$PON_VCF"
    write_setting GERMLINE_VCF "$GERMLINE_VCF"
    write_setting FUNCOTATOR_SOURCES "${FUNCOTATOR_SOURCES:-}"
    write_setting HISAT2_INDEX "${HISAT2_INDEX:-}"
    write_setting HISAT2_INDEX_EXTENSION "$hisat_extension"
} > "$settings"
require_files "$settings"
publish_root_file "$detector_env" umi-detect.env
publish_root_file "$attempt_dir/versions.txt" versions.txt
# Publish the validated dataset settings last so stage 1 can start safely.
publish_root_file "$settings" pipeline.env
clean_stage0
log "Complete. Dataset settings: $dir_work/pipeline.env"
