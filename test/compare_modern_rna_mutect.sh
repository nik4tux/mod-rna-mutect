#!/usr/bin/env bash
set -Eeuo pipefail

usage() {
    cat <<'USAGE'
Usage: compare_modern_rna_mutect.sh [--data-dir DIR] [--output DIR] [--env FILE]
       [--jobs N] [--region CHR:START-END] [--case NAME ...]
       [--samtofastq-lenient]

Default input: ~/work/mutect_test_data. Default output: a new directory in ~/tmp.
Default scope: all 711 contigs in the configured hg38 reference.
Cases: rna-tumor-only, wes-tumor-only, rna-matched-rna, rna-matched-wes,
       wes-matched-wes. Select one or more with --case, or omit it to run all.
--region is for a targeted check. The same interval is used on both sides.
--jobs controls how many cases run concurrently (default: 1).
--env selects the shared reference config (default: rna-mutect.env in the fork).
--samtofastq-lenient uses LENIENT validation in both workflows so that Picard
can warn and continue when BAM-to-FASTQ conversion finds an incomplete pair.
USAGE
}

error() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 2
}

fork_dir=$(realpath -e -- "$(dirname -- "${BASH_SOURCE[0]}")/..")
upstream_dir="$fork_dir/../modern-rna-mutect"
data_dir="$HOME/work/mutect_test_data"
env_file="$fork_dir/rna-mutect.env"
output=""
region=""
jobs=1
samtofastq_validation=STRICT
cases=()
all_cases=(rna-tumor-only wes-tumor-only rna-matched-rna rna-matched-wes wes-matched-wes)
while (($#)); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --samtofastq-lenient) samtofastq_validation=LENIENT; shift ;;
        --data-dir|--output|--env|--region|--jobs|--case)
            [[ -n "${2:-}" && "$2" != --* ]] || error "$1 requires a value"
            case "$1" in
                --data-dir) data_dir=$2 ;;
                --output) output=$2 ;;
                --env) env_file=$2 ;;
                --region) region=$2 ;;
                --jobs) jobs=$2 ;;
                --case)
                    case "$2" in
                        rna-tumor-only|wes-tumor-only|rna-matched-rna|rna-matched-wes|wes-matched-wes) ;;
                        *) error "Unknown case: $2" ;;
                    esac
                    [[ " ${cases[*]} " != *" $2 "* ]] || error "Duplicate case: $2"
                    cases+=("$2")
                    ;;
            esac
            shift 2
            ;;
        *) error "Unknown option: $1" ;;
    esac
done
if (("${#cases[@]}" == 0)); then cases=("${all_cases[@]}"); fi
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || error "--jobs must be a positive integer: $jobs"
if [[ -n "$region" ]]; then
    [[ "$region" =~ ^[[:alnum:]_.-]+:[1-9][0-9]*-[1-9][0-9]*$ ]] ||
        error "Expected --region CHR:START-END, got $region"
fi

upstream="$upstream_dir/run_modern_rna_mutect.sh"
[[ -r "$upstream" ]] || error "Cannot read upstream script: $upstream"
data_dir=$(realpath -e -- "$data_dir")
mkdir -p -- "$HOME/tmp"
export TMPDIR="$HOME/tmp"
if [[ -n "$output" ]]; then
    output=$(realpath -m -- "$output")
    [[ "$output" != *[[:space:]]* ]] || error "Upstream requires an output path without whitespace"
    mkdir -- "$output"
else
    output=$(mktemp -d "$TMPDIR/mutect-comparison.XXXXXXXX")
fi
printf 'Results directory: %s\n' "$output"

# GATK is installed separately from the conda tools on this host.
source /home/Common/gatk4.env
source "$HOME/miniconda3/etc/profile.d/conda.sh"
conda activate mutect
env_file=$(realpath -e -- "$env_file")
source "$env_file"
export LC_ALL=C JAVA_TOOL_OPTIONS="-Djava.io.tmpdir=$TMPDIR -Xmx6g"
for tool in gatk samtools bcftools hisat2; do
    command -v "$tool" >/dev/null || error "Required program not found: $tool"
done
for path in "$REFERENCE_FASTA" "$PON_VCF" "$GERMLINE_VCF" "$FUNCOTATOR_SOURCES" "$HISAT2_INDEX"; do
    [[ "$path" != *[[:space:]]* ]] || error "Upstream requires a reference path without whitespace: $path"
done

declare -A input=(
    [SRR9134696]="$data_dir/local/SRR9134696/stage1/SRR9134696.presplit.dedup.bam"
    [SRR9134727]="$data_dir/local/SRR9134727/stage1/SRR9134727.presplit.dedup.bam"
    [SRR7890845]="$data_dir/local/SRR7890845/wes/SRR7890845.wes.dedup.bam"
    [SRR7890844]="$data_dir/local/SRR7890844/wes/SRR7890844.wes.dedup.bam"
)
declare -A tumor=(
    [rna-tumor-only]=SRR9134727 [rna-matched-rna]=SRR9134727 [rna-matched-wes]=SRR9134727
    [wes-tumor-only]=SRR7890844 [wes-matched-wes]=SRR7890844
)
declare -A normal=(
    [rna-matched-rna]=SRR9134696 [rna-matched-wes]=SRR7890845 [wes-matched-wes]=SRR7890845
)
declare -A required=() split_required=()
for scenario in "${cases[@]}"; do
    tumor_id=${tumor[$scenario]}
    split_required[$tumor_id]=1
    required[$tumor_id]=1
    if [[ -v "normal[$scenario]" ]]; then required[${normal[$scenario]}]=1; fi
done

hisat_extension=ht2
if [[ -s "$HISAT2_INDEX.1.ht2l" && ! -s "$HISAT2_INDEX.1.ht2" ]]; then hisat_extension=ht2l; fi
for path in "$REFERENCE_FASTA" "$REFERENCE_FASTA.fai" "${REFERENCE_FASTA%.*}.dict" \
    "$PON_VCF" "$GERMLINE_VCF" "$HISAT2_INDEX".{1..8}."$hisat_extension"; do
    [[ -s "$path" ]] || error "Missing reference resource: $path"
done
for vcf in "$PON_VCF" "$GERMLINE_VCF"; do
    [[ -s "$vcf.tbi" || -s "$vcf.csi" ]] || error "Missing VCF index: $vcf"
done
[[ -d "$FUNCOTATOR_SOURCES" ]] || error "Missing Funcotator sources: $FUNCOTATOR_SOURCES"

interval_name=discovery.interval_list
interval_file="$output/$interval_name"
{
    printf '@HD\tVN:1.6\tSO:coordinate\n'
    grep '^@SQ' "${REFERENCE_FASTA%.*}.dict"
    awk -v region="$region" 'BEGIN {OFS="\t"; split(region, r, /[:-]/)}
        region == "" {print $1, 1, $2, "+", $1; next}
        $1 == r[1] && r[2] <= r[3] && r[3] <= $2 {print $1, r[2], r[3], "+", region; found=1}
        END {exit (region!="" && !found)}' "$REFERENCE_FASTA.fai" ||
        error "Region is outside the reference: $region"
} > "$interval_file"

{
    printf 'Scope: %s\nReference settings: %s\nSamToFastq validation: %s\n' \
        "${region:-whole reference}" "$env_file" "$samtofastq_validation"
    printf 'Upstream commit: '; git -C "$upstream_dir" rev-parse HEAD
    printf 'Fork base commit: '; git -C "$fork_dir" rev-parse HEAD
    sha256sum "$upstream" "$fork_dir"/{2_run_rna_mutect.sh,3_run_matched_normal.sh,pipeline_common.sh,variant_calling.sh}
    printf 'Reference: %s\nPoN: %s\ngnomAD: %s\nFuncotator: %s\nHISAT2 index: %s\n' \
        "$REFERENCE_FASTA" "$PON_VCF" "$GERMLINE_VCF" "$FUNCOTATOR_SOURCES" "$HISAT2_INDEX"
    gatk --version
    samtools --version
    bcftools --version
    hisat2 --version
    for id in "${!required[@]}"; do stat -c '%s %y %n' "${input[$id]}"; done
} > "$output/provenance.txt" 2>&1

mkdir -- "$output/prepared"
cut -f1,2 "$REFERENCE_FASTA.fai" > "$output/prepared/reference-contigs.tsv"
for id in "${!required[@]}"; do
    bam=${input[$id]}
    bai="$bam.bai"
    if [[ ! -s "$bai" ]]; then bai="${bam%.bam}.bai"; fi
    [[ -s "$bai" ]] || error "Missing BAM index: $bam"
    samtools quickcheck -v "$bam"
    samtools view -H "$bam" > "$output/prepared/$id.header.sam"
    names=$(awk -F '\t' '$1 == "@RG" {
        for (i=2; i<=NF; ++i) if ($i ~ /^SM:/) print substr($i,4)
    }' "$output/prepared/$id.header.sam" | sort -u)
    [[ "$names" == "$id" ]] || error "Unexpected SM for $bam: $names"
    awk -F '\t' '$1 == "@SQ" {
        for (i=2; i<=NF; ++i) {
            if ($i ~ /^SN:/) name=substr($i,4)
            if ($i ~ /^LN:/) length_=substr($i,4)
        }
        print name "\t" length_
    }' "$output/prepared/$id.header.sam" | cmp - "$output/prepared/reference-contigs.tsv" ||
        error "BAM dictionary does not match the reference: $bam"
    # Use the exact same file for both implementations and retain the original @RG/SM.
    ln -s -- "$bam" "$output/prepared/$id.bam"
    ln -s -- "$bai" "$output/prepared/$id.bam.bai"
done

prepare_bam() {
    local sample=$1 bam="$output/prepared/$1.bam"
    printf 'Checking duplicate flags for %s\n' "$sample"
    local n
    n=$(samtools view -@ 2 -c -f 0x400 "$bam")
    [[ "$n" == 0 ]] || error "$sample still has $n alignments flagged as duplicates"
    if [[ -v "split_required[$sample]" ]]; then
        printf 'Preparing common SplitNCigarReads input for fork: %s\n' "$sample"
        gatk SplitNCigarReads -R "$REFERENCE_FASTA" -I "$bam" -L "$interval_file" \
            --create-output-bam-index false -O "$output/prepared/$sample.split.bam"
        samtools index -@ 2 "$output/prepared/$sample.split.bam"
    fi
}
prep_pids=()
for id in "${!required[@]}"; do
    prepare_bam "$id" > "$output/prepared/$id.log" 2>&1 &
    prep_pids+=("$!")
done
prep_failed=0
for pid in "${prep_pids[@]}"; do wait "$pid" || prep_failed=1; done
((prep_failed == 0)) || error "BAM preparation failed. See $output/prepared/*.log"

# Align GATK territory and PairHMM defaults. Upstream reads one full interval
# list instead of launching 711 jobs and gathering BAM shards in filesystem order.
export COMPARE_INTERVAL_FILE="$interval_file" COMPARE_REFERENCE_FAI="$REFERENCE_FASTA.fai"
export COMPARE_INTERVAL_NAME="$interval_name" COMPARE_SAMTOFASTQ_VALIDATION="$samtofastq_validation"
gatk() {
    if [[ "$1" == Mutect2 || "$1" == --java-options && "$3" == Mutect2 ]]; then
        local arg has_intervals=false has_threads=false
        for arg in "$@"; do
            case "$arg" in
                -L|--intervals) has_intervals=true ;;
                --native-pair-hmm-threads) has_threads=true ;;
            esac
        done
        if [[ "$has_intervals" == false ]]; then set -- "$@" -L "$COMPARE_INTERVAL_FILE"; fi
        if [[ "$has_threads" == false ]]; then set -- "$@" --native-pair-hmm-threads 4; fi
    elif [[ "$COMPARE_SAMTOFASTQ_VALIDATION" == LENIENT &&
            ( "$1" == SamToFastq || ( "$1" == --java-options && "$3" == SamToFastq ) ) ]]; then
        set -- "$@" --VALIDATION_STRINGENCY LENIENT
    fi
    command gatk "$@"
}
export -f gatk

run_upstream() (
    cut() {
        if [[ $# == 2 && $1 == -f1 && $2 == "$COMPARE_REFERENCE_FAI" ]]; then
            printf '%s\n' "$COMPARE_INTERVAL_NAME"
        else
            command cut "$@"
        fi
    }
    hisat2() { command hisat2 --temp-directory "$TMPDIR" "$@"; }
    export -f cut hisat2
    cd -- "$output"
    bash "$upstream" "$@"
)

compare_vcfs() {
    local prefix=$1 original=$2 fork=$3 label vcf
    local -a counts=()
    for label in original fork; do
        if [[ "$label" == original ]]; then vcf=$original; else vcf=$fork; fi
        bcftools view -H "$vcf" | sort > "$prefix.$label.records.tsv" || return
        bcftools norm -f "$REFERENCE_FASTA" -m -any -Ou "$vcf" 2> "$prefix.$label.norm.log" |
            bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' | sort -u > "$prefix.$label.sites.tsv" || return
        counts+=("$(wc -l < "$prefix.$label.records.tsv")" "$(wc -l < "$prefix.$label.sites.tsv")")
    done
    comm -23 "$prefix.original.sites.tsv" "$prefix.fork.sites.tsv" > "$prefix.original-only.sites.tsv" || return
    comm -13 "$prefix.original.sites.tsv" "$prefix.fork.sites.tsv" > "$prefix.fork-only.sites.tsv" || return
    local identical=no
    if cmp -s "$prefix.original.records.tsv" "$prefix.fork.records.tsv"; then identical=yes; fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "${counts[@]}" \
        "$(wc -l < "$prefix.original-only.sites.tsv")" "$(wc -l < "$prefix.fork-only.sites.tsv")" "$identical"
}

run_case() (
    local scenario=$1 case_dir="$output/$1"
    local tid=${tumor[$scenario]} nid=${normal[$scenario]:-}
    local work="$case_dir/fork" stage=2
    local stage1="$work/$tid/stage1"
    local -a normal_args=()
    if [[ -n "$nid" ]]; then
        stage=3
        normal_args=(--normal-bam "$output/prepared/$nid.bam" --normal-sample-name "$nid")
    fi
    mkdir -p -- "$stage1"
    local bam
    for bam in "$tid.bam" "$tid.bam.bai"; do
        ln -s -- "$output/prepared/$bam" "$stage1/${bam/$tid/$tid.presplit}"
    done
    ln -s -- "$output/prepared/$tid.split.bam" "$stage1/$tid.split.bam"
    ln -s -- "$output/prepared/$tid.split.bam.bai" "$stage1/$tid.split.bam.bai"
    printf '%s\n' "$tid" > "$stage1/complete"
    printf 'dir_work=%q\ndir_out=\nstage%s_hisat2_realign=YES\n' "$work" "$stage" > "$case_dir/host.env"
    {
        printf 'DATASET_SETTINGS_VERSION=2\nTHREADS=4\n'
        for setting in REFERENCE_FASTA PON_VCF GERMLINE_VCF FUNCOTATOR_SOURCES HISAT2_INDEX; do
            printf '%s=%q\n' "$setting" "${!setting}"
        done
        printf 'HISAT2_INDEX_EXTENSION=%q\n' "$hisat_extension"
    } > "$work/pipeline.env"

    printf 'Running %s, tumor=%s normal=%s\n' "$scenario" "$tid" "${nid:-none}"
    run_upstream --rna-bam "$output/prepared/$tid.bam" "${normal_args[@]}" \
        --genome-fasta "$REFERENCE_FASTA" --pon "$PON_VCF" --germline-resource "$GERMLINE_VCF" \
        --funcotator-sources "$FUNCOTATOR_SOURCES" --hisat2-index "$HISAT2_INDEX" \
        --output-dir "$case_dir/original" --threads 2 > "$case_dir/original.log" 2>&1 &
    local upstream_pid=$!
    local runner="$fork_dir/2_run_rna_mutect.sh"
    if [[ "$stage" == 3 ]]; then runner="$fork_dir/3_run_matched_normal.sh"; fi
    "$runner" --env "$case_dir/host.env" "${normal_args[@]}" "$tid" > "$case_dir/fork.log" 2>&1 &
    local fork_pid=$!
    local upstream_code=0 fork_code=0
    wait "$upstream_pid" || upstream_code=$?
    wait "$fork_pid" || fork_code=$?

    local stage_dir="$work/$tid/stage$stage"
    local step original_vcf fork_vcf result result_failed=0
    for step in initial final; do
        if [[ "$step" == initial ]]; then
            original_vcf="$case_dir/original/$tid.merged.vcf.gz"
            fork_vcf="$stage_dir/initial.vcf.gz"
        else
            original_vcf="$case_dir/original/hisat2/$tid.realigned.vcf.gz"
            fork_vcf="$stage_dir/final.vcf.gz"
        fi
        result=$'NA\tNA\tNA\tNA\tNA\tNA\tNA'
        if [[ -s "$original_vcf.tbi" && -s "$fork_vcf.tbi" ]]; then
            result=$(compare_vcfs "$case_dir/$step" "$original_vcf" "$fork_vcf") || {
                printf 'VCF comparison failed for %s %s\n' "$scenario" "$step" >&2
                result=$'NA\tNA\tNA\tNA\tNA\tNA\tNA'
                result_failed=1
            }
        else
            result_failed=1
        fi
        printf '%s\t%s\t%s\t%s\t%s\n' "$scenario" "$step" "$upstream_code" "$fork_code" "$result" >> "$case_dir/summary.tsv"
    done
    (( upstream_code == 0 && fork_code == 0 && result_failed == 0 ))
)

pids=()
failed=0
for scenario in "${cases[@]}"; do
    run_case "$scenario" &
    pids+=("$!")
    if (("${#pids[@]}" >= jobs)); then
        for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
        pids=()
    fi
done
for pid in "${pids[@]}"; do wait "$pid" || failed=1; done
{
    printf 'case\tcall\toriginal_exit\tfork_exit\toriginal_records\toriginal_sites\tfork_records\tfork_sites\toriginal_only\tfork_only\tidentical_vcf_records\n'
    for scenario in "${cases[@]}"; do
        if [[ -s "$output/$scenario/summary.tsv" ]]; then cat "$output/$scenario/summary.tsv"; fi
    done
} > "$output/summary.tsv"
cat "$output/summary.tsv"
exit "$failed"
