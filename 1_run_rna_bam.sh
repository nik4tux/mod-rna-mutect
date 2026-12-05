#!/usr/bin/env bash
set -Eeuo pipefail

script_dir=$(dirname -- "${BASH_SOURCE[0]}")
# shellcheck source=pipeline_common.sh
source "$script_dir/pipeline_common.sh"

usage() {
    cat <<'USAGE'
Usage: 1_run_rna_bam.sh [--env FILE] [--threads N] SAMPLE_ID R1.fastq.gz R2.fastq.gz

Run stage 0 once for the dataset. Use FASTQ filenames from dir_in.
This stage reads the shared settings from dir_work/pipeline.env.
USAGE
}

env_file="$script_dir/rna-mutect.env"
threads_override=""
args=()
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --env|--threads)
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
        *) args+=("$1") ;;
    esac
    shift
done

labels=(SAMPLE_ID R1 R2)
for position in "${!labels[@]}"; do
    [[ -n "${args[position]-}" ]] ||
        cli_error 'Missing %s positional argument. Expected SAMPLE_ID R1.fastq.gz R2.fastq.gz.' "${labels[position]}"
done
for position in 1 2; do
    is_fastq_filename "${args[position]}" ||
        cli_error 'Invalid %s FASTQ filename %q. Pass a gzip FASTQ filename from dir_in without a directory.' "${labels[position]}" "${args[position]}"
done
if ((${#args[@]} > 3)); then
    cli_error 'Extra positional argument %q. Expected SAMPLE_ID R1.fastq.gz R2.fastq.gz.' "${args[3]}"
fi
[[ "${args[1]}" != "${args[2]}" ]] ||
    cli_error 'R1 and R2 must be different FASTQ files. Both are %q.' "${args[1]}"
sample=${args[0]}
load_sample_directory "$env_file" "$sample"
load_dataset_settings
threads=${threads_override:-${THREADS:-}}
[[ -n "$threads" ]] || cli_error 'Set THREADS in the dataset settings or pass --threads N.'
require_cli_threads THREADS "$threads"
input_dir=${DIR_IN:-${DIR_INPUT:-}}
[[ -n "$input_dir" ]] || cli_error 'Set DIR_IN in the dataset settings to locate R1 and R2.'
input_r1="$input_dir/${args[1]}"
input_r2="$input_dir/${args[2]}"
require_cli_input_file R1 "$input_r1"
require_cli_input_file R2 "$input_r2"
[[ ! "$input_r1" -ef "$input_r2" ]] ||
    cli_error 'R1 %q and R2 %q refer to the same FASTQ file.' "${args[1]}" "${args[2]}"
output_dir="$sample_dir/stage1"
start_log "$output_dir" stage1 restart

begin_step "Set up this sample's FASTQs"
r1="$output_dir/R1.fastq.gz"
r2="$output_dir/R2.fastq.gz"
link_fastq "$input_r1" "$r1"
link_fastq "$input_r2" "$r2"
log "Duplicate handling from stage 0: $DEDUP_MODE"

work_dir="$output_dir/work"
mkdir -- "$work_dir"
if [[ "$DEDUP_MODE" == umi ]]; then
    begin_step "Extract inline UMI sequences into read names"
    umi_r1="$work_dir/umi_R1.fastq.gz"
    umi_r2="$work_dir/umi_R2.fastq.gz"
    $UMI_TOOLS extract "${UMI_EXTRACT_ARGS[@]}" --stdin="$r1" --read2-in="$r2" \
        --stdout="$umi_r1" --read2-out="$umi_r2"
    require_files "$umi_r1" "$umi_r2"
    r1=$umi_r1
    r2=$umi_r2
fi

begin_step "Align paired RNA reads with STAR"
# Keep the fork's two-pass alignment, splice junction and mate overlap settings.
# zcat -f handles plain FASTQ and gzip input, including a mixture of the two.
STAR --runThreadN "$threads" --genomeDir "$STAR_INDEX" \
    --readFilesIn "$r1" "$r2" --readFilesCommand zcat -f \
    --outSAMattrRGline "ID:$sample" "SM:$sample" PL:Illumina \
    --outFileNamePrefix "$work_dir/star." --outSAMtype BAM SortedByCoordinate \
    --outSAMattributes Standard --outFilterMultimapNmax 50 --peOverlapNbasesMin 10 \
    --alignSplicedMateMapLminOverLmate 0.5 --alignSJstitchMismatchNmax 5 -1 5 5 \
    --twopassMode Basic
aligned_bam="$work_dir/star.Aligned.sortedByCoord.out.bam"
check_bam "$aligned_bam"
require_files "$work_dir/star.Log.final.out"

# Duplicate detection uses whole fragments. Retain this pre-split BAM so
# HISAT2 can recover the original read sequences and qualities when requested.
presplit_bam="$output_dir/$sample.presplit.bam"
if [[ "$DEDUP_MODE" == umi ]]; then
    begin_step "Deduplicate paired fragments by coordinate and UMI"
    $UMI_TOOLS dedup --stdin="$aligned_bam" --stdout="$presplit_bam" --paired --random-seed=100 --temp-dir="$TMPDIR"
    check_bam "$presplit_bam"
else
    begin_step "Mark duplicate fragments by alignment coordinates"
    metrics="$output_dir/$sample.duplicate_metrics.txt"
    run_gatk MarkDuplicates -I "$aligned_bam" -O "$presplit_bam" -M "$metrics"
    check_bam "$presplit_bam"
    require_files "$metrics"
fi

begin_step "Index the pre-split BAM for optional realignment"
index_bam "$presplit_bam" "$threads"

begin_step "Split RNA alignments at splice junctions for Mutect2"
split_bam="$output_dir/$sample.split.bam"
run_gatk SplitNCigarReads -R "$REFERENCE_FASTA" -I "$presplit_bam" -O "$split_bam" --create-output-bam-index false
check_bam "$split_bam"

begin_step "Index the split BAM for variant calling"
index_bam "$split_bam" "$threads"
printf '%s\n' "$sample" > "$output_dir/complete"
require_files "$output_dir/complete"
log "Complete. Mutect2 input: $split_bam"
log "HISAT2 input: $presplit_bam"
