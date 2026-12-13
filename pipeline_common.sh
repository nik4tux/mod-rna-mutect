# Shared configuration, logging and file checks for the pipeline.

cli_error() {
    {
        printf 'ERROR: '
        printf -- "$@"
        printf '\n'
    } >&2
    exit 2
}

require_option_value() {
    local option=$1 value=$2
    [[ -n "$value" ]] || cli_error 'Option %s requires a value.' "$option"
    if [[ "$value" == --* ]]; then
        cli_error 'Option %s requires a value before %q.' "$option" "$value"
    fi
}

require_cli_threads() {
    [[ "$2" =~ ^[1-9][0-9]*$ ]] ||
        cli_error 'Invalid value %q for %s. Expected a positive integer.' "$2" "$1"
}

require_yes_no() {
    [[ "$2" == YES || "$2" == NO ]] ||
        cli_error 'Invalid value %q for %s. Expected YES or NO.' "$2" "$1"
}

require_cli_id() {
    [[ -n "$2" ]] || cli_error 'Missing %s.' "$1"
    [[ "$2" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ ]] ||
        cli_error 'Invalid %s %q. Start with a letter or digit and use only letters, digits, dots, underscores or hyphens.' "$1" "$2"
}

require_cli_input_file() {
    is_readable_input_file "$2" ||
        cli_error 'Invalid file for %s: %q. Expected a readable, nonempty file.' "$1" "$2"
}

is_readable_input_file() {
    [[ -f "$1" && -r "$1" && -s "$1" ]]
}

ensure_writable_index_directory() {
    local directory=$1
    # A new index can live in a directory that does not exist yet.
    mkdir -p -- "$directory" && [[ -d "$directory" && -w "$directory" && -x "$directory" ]]
}

run_configured_vep() {
    if [[ "${vep_command[0]##*/}" == conda && "${vep_command[1]:-}" == run ]]; then
        local conda_bin
        conda_bin=$(type -P -- "${vep_command[0]}")
        if [[ "$conda_bin" != /* ]]; then conda_bin="$PWD/$conda_bin"; fi
        # Use Perl and the libraries from the selected VEP environment.
        env -u CONDA_PREFIX -u CONDA_SHLVL -u CONDA_DEFAULT_ENV \
            -u LD_LIBRARY_PATH -u PERL5LIB -u PERLLIB -u PERL5OPT \
            PATH="$(dirname -- "$conda_bin"):/usr/local/bin:/usr/bin:/bin" \
            "$conda_bin" "${vep_command[@]:1}" "$@"
    else
        "${vep_command[@]}" "$@"
    fi
}

load_pipeline_env() {
    local config
    if ! config=$(realpath -eq -- "$1") || [[ ! -f "$config" || ! -r "$config" ]]; then
        cli_error 'Cannot read configuration file%s: %q' "${2:+ for $2}" "$1"
    fi

    # The configuration is Bash code so it can reuse variables for shared paths.
    # shellcheck source=/dev/null
    source "$config"
}

start_log() {
    local directory=$1 name=$2 mode=${3:-} reset=false stage_lock
    local logfile="$directory/$name.log"

    mkdir -p -- "$(dirname -- "$directory")"
    case "$mode" in
        append) mkdir -p -- "$directory" ;;
        restart)
            if mkdir -- "$directory" 2>/dev/null; then
                :
            elif [[ -d "$directory" && ! -L "$directory" ]]; then
                reset=true
            else
                cli_error 'Cannot use stage output directory %q. Expected a directory, not a symlink or file.' "$directory"
            fi
            # Keep the directory and its lock for the duration of the stage.
            exec {stage_lock}<"$directory"
            flock -n "$stage_lock" || cli_error 'Stage output directory is in use: %q' "$directory"
            if [[ "$reset" == true ]]; then
                rm -rf -- "$logfile"
            fi
            ;;
        *)
            mkdir -- "$directory" ||
                cli_error 'Stage directory already exists or cannot be created: %q' "$directory"
            ;;
    esac
    exec 3>&2 4>>"$logfile"
    exec >&4 2>&4
    step="Input validation"
    trap 'status=$?; log "ERROR [$step] command failed (exit $status, line $LINENO)"; exit "$status"' ERR
    if [[ "$reset" == true ]]; then
        step="Clear previous stage outputs"
        log "WARNING: Stage output directory already exists. Clearing previous run: $directory"
        rm -rf -- "$directory/complete"
        find "$directory" -mindepth 1 -maxdepth 1 ! -name "$name.log" -exec rm -rf -- {} + ||
            fail "Cannot clear previous stage outputs: $directory"
    fi
    log "Log: $logfile"
    export TMPDIR="${4:-$directory/tmp}"
    mkdir -p -- "$TMPDIR"
}

publish_stage_outputs() (
    local destination=$1 directory_mode=$2 parent publish_lock staging source
    shift 2
    parent=$(dirname -- "$destination")
    mkdir -p -- "$parent"
    staging=$(mktemp -d "$parent/.${destination##*/}.XXXXXX")
    # Keep a previous result available for recovery if publication is interrupted.
    trap 'if [[ ! -e "$staging/previous" ]]; then rm -rf -- "$staging"; fi' EXIT
    mkdir -m "$directory_mode" -- "$staging/new"
    cp -- "$@" "$staging/new/"
    for source in "$@"; do
        require_files "$staging/new/${source##*/}"
    done

    exec {publish_lock}<"$parent"
    flock "$publish_lock"
    if [[ -e "$destination" || -L "$destination" ]]; then
        [[ -d "$destination" && ! -L "$destination" ]] ||
            fail "Cannot replace result path because it is a file or symlink: $destination"
        log "WARNING: Replacing previous published results: $destination"
        mv -T -- "$destination" "$staging/previous"
    fi
    if ! mv -T -- "$staging/new" "$destination"; then
        if [[ -d "$staging/previous" ]]; then
            mv -T -- "$staging/previous" "$destination" ||
                fail "Cannot restore previous results. They are saved in $staging/previous"
        fi
        fail "Cannot publish results: $destination"
    fi
    rm -rf -- "$staging/previous"
)

# Keep Java and GATK scratch files in the sample's stage directory too.
# add java options to gatk command line: limit GC resources
run_gatk() (
    cd -- "$TMPDIR"
    gatk --java-options "-Djava.io.tmpdir=. ${gatk_java_options_additional:-}"  "$@"
)

load_work_directory() {
    load_pipeline_env "$1" --env
    if [[ -z "${dir_work:-}" ]]; then
        printf 'ERROR: Set dir_work in the configuration file\n' >&2
        exit 2
    fi
    if [[ "$dir_work" != /* ]]; then dir_work="$PWD/$dir_work"; fi
    dir_out=${dir_out:-}
    if [[ -n "$dir_out" && "$dir_out" != /* ]]; then dir_out="$PWD/$dir_out"; fi
}

load_sample_directory() {
    require_cli_id "${3:-SAMPLE_ID}" "$2"
    load_work_directory "$1"
    sample_dir="$dir_work/$2"
}

load_dataset_settings() {
    local settings="$dir_work/pipeline.env"
    if [[ ! -r "$settings" ]] || ! grep -Eqx 'DATASET_SETTINGS_VERSION=[12]' "$settings"; then
        printf 'ERROR: Run stage 0 successfully for this dataset first: %s\n' "$dir_work" >&2
        exit 2
    fi
    # shellcheck source=/dev/null
    source "$settings"
}

is_fastq_filename() {
    [[ "$1" != */* && "$1" == *.gz ]]
}

check_fastq_filename() {
    is_fastq_filename "$1" || fail "Pass gzip FASTQ filenames relative to dir_in: $1"
}

link_fastq() {
    ln -s -- "$1" "$2"
    [[ -f "$2" ]] || fail "FASTQ is missing or is not a regular file: $1"
    require_files "$2"
}

log() {
    local message
    printf -v message '[%(%Y-%m-%d %H:%M:%S%z)T] %s' -1 "$*"
    printf '%s\n' "$message" >&4
    printf '%s\n' "$message" >&3
}

begin_step() {
    step=$1
    log "$step"
}

fail() {
    log "ERROR [$step] $*"
    exit 1
}

require_files() {
    local file
    for file in "$@"; do
        is_readable_input_file "$file" || fail "Missing, unreadable or empty file: $file"
    done
}

require_tools() {
    local tool
    for tool in "$@"; do
        command -v "$tool" >/dev/null || fail "Required program not found in PATH: $tool"
    done
}

record_version() {
    printf '\n# %s\n' "$1"
    "$@"
}

# Find the existing directory that must accept the next path component.
# The standalone preflight never creates dataset or reference directories.
can_create_directory() {
    local directory=$1
    while [[ ! -e "$directory" && ! -L "$directory" ]]; do
        directory=$(dirname -- "$directory")
    done
    [[ -d "$directory" && -w "$directory" && -x "$directory" ]]
}

check_umi_tools() {
    [[ -n "${UMI_TOOLS:-}" ]] || fail "Set UMI_TOOLS to the umi-tools-rs executable"
    require_tools "$UMI_TOOLS"
    record_version "$UMI_TOOLS" --version
}

check_environment() {
    local versions_file=${1:-} name value path part fastqc="" index_parent
    local -a core_tools=(bash env flock mkdir mktemp cp mv rm ln dirname realpath cut grep sort gzip zcat)
    local -a vep_command=()

    begin_step "Check data paths and required programs"
    threads=${THREADS:-8}
    dedup_mode=${dedup_override:-${DEDUP_MODE:-auto}}
    umi_mode=${umi_override:-${UMI_MODE:-off}}
    [[ "$threads" =~ ^[1-9][0-9]*$ ]] || fail "THREADS must be a positive integer"
    [[ "$dedup_mode" =~ ^(auto|mark|umi)$ ]] || fail "DEDUP_MODE must be auto, mark or umi"
    [[ "$umi_mode" =~ ^(off|full|fast)$ ]] || fail "UMI_MODE must be off, full or fast"
    require_yes_no stage2_hisat2_realign "${stage2_hisat2_realign-NO}"
    require_yes_no stage3_hisat2_realign "${stage3_hisat2_realign-NO}"
    require_yes_no SAM2FASTQ_check_unbalanced_pairs "${SAM2FASTQ_check_unbalanced_pairs-NO}"
    if [[ "${stage2_hisat2_realign-NO}" == YES || "${stage3_hisat2_realign-NO}" == YES ]]; then
        for name in FUNCOTATOR_SOURCES HISAT2_INDEX; do
            [[ -n "${!name:-}" ]] || fail "Set $name to enable targeted HISAT2 realignment"
        done
    fi
    if [[ "$umi_mode" == off && "$dedup_mode" == umi ]]; then
        fail "DEDUP_MODE=umi requires UMI_MODE=fast or full"
    fi
    require_tools "${core_tools[@]}" python3 awk STAR gatk java samtools

    for name in REFERENCE_FASTA STAR_INDEX_PREFIX PON_VCF GERMLINE_VCF; do
        [[ -n "${!name:-}" ]] || fail "Set $name in the configuration file"
    done
    # Preserve symlinks and their sidecar files when making paths absolute.
    for name in dir_in dir_work dir_out REFERENCE_FASTA REFERENCE_GTF STAR_INDEX_PREFIX \
        PON_VCF GERMLINE_VCF CDS_BED RNA_EDITING_BED FUNCOTATOR_SOURCES HISAT2_INDEX \
        VEP_CACHE_DIR VEP_GTF UMI_DETECT UMI_DETECT_ENV; do
        value=${!name:-}
        if [[ -n "$value" && "$value" != /* ]]; then
            printf -v "$name" '%s/%s' "$PWD" "$value"
        fi
    done
    if [[ -n "${dir_in:-}" ]]; then
        [[ -d "$dir_in" && -r "$dir_in" && -x "$dir_in" ]] || fail "Cannot read FASTQ directory: $dir_in"
    fi
    for path in "${dir_work:-}" "${dir_out:-}"; do
        if [[ -n "$path" ]]; then
            can_create_directory "$path" || fail "Cannot create or write to the configured directory: $path"
        fi
    done
    check_reference "$REFERENCE_FASTA"
    check_resource_vcf "$PON_VCF"
    check_resource_vcf "$GERMLINE_VCF"
    for path in "${REFERENCE_GTF:-}" "${CDS_BED:-}" "${RNA_EDITING_BED:-}"; do
        if [[ -n "$path" ]]; then require_files "$path"; fi
    done
    if [[ -n "${VEP_GTF:-}" ]]; then require_files "$VEP_GTF" "$VEP_GTF.tbi"; fi
    for path in "${FUNCOTATOR_SOURCES:-}" "${VEP_CACHE_DIR:-}"; do
        if [[ -n "$path" ]]; then
            [[ -d "$path" && -r "$path" && -x "$path" ]] || fail "Cannot read data directory: $path"
        fi
    done
    if [[ -n "${ensembl_vep:-}" ]]; then
        read -r -a vep_command <<< "$ensembl_vep"
        ((${#vep_command[@]})) || fail "ensembl_vep must specify a command"
        require_tools "${vep_command[0]}"
    fi

    hisat_extension=ht2
    if [[ -n "${HISAT2_INDEX:-}" ]]; then
        require_tools hisat2
        if [[ ! -s "$HISAT2_INDEX.1.ht2" && -s "$HISAT2_INDEX.1.ht2l" ]]; then
            hisat_extension=ht2l
        fi
        for part in {1..8}; do require_files "$HISAT2_INDEX.$part.$hisat_extension"; done
    fi
    if [[ "$umi_mode" != off ]]; then
        require_tools sha256sum
        [[ -n "${UMI_DETECT:-}" && -n "${UMI_DETECT_ENV:-}" ]] ||
            fail "Set UMI_DETECT and UMI_DETECT_ENV for UMI mode $umi_mode"
        require_files "$UMI_DETECT" "$UMI_DETECT_ENV"
        fastqc=$(
            # Read the detector's FastQC setting without altering the host environment.
            source "$UMI_DETECT_ENV"
            if [[ "${RunFastQC:-no}" == yes ]]; then
                printf '%s/fastqc\n' "${FASTQC_PATH:?Set FASTQC_PATH when RunFastQC is enabled}"
            fi
        )
        if [[ -n "$fastqc" ]]; then
            [[ -f "$fastqc" && -x "$fastqc" ]] || fail "FastQC is not executable: $fastqc"
        fi
    fi

    if [[ -n "$versions_file" ]]; then log "Version details: $versions_file"; fi
    begin_step "Record software versions"
    (
        if [[ -n "$versions_file" ]]; then exec > "$versions_file"; fi
        exec 2>&1
        for path in "${core_tools[@]}" python3 STAR gatk samtools; do record_version "$path" --version; done
        record_version java -version
        record_version awk -W version
        if [[ -n "${HISAT2_INDEX:-}" ]]; then record_version hisat2 --version; fi
        if [[ -n "$fastqc" ]]; then record_version "$fastqc" --version; fi
        if ((${#vep_command[@]})); then
            printf '\n# Ensembl VEP\n'
            run_configured_vep --help | awk '
                /^[[:space:]]*ensembl-vep[[:space:]]*:/ { print; found = 1 }
                END { if (!found) print "VEP help did not report its version" > "/dev/stderr"; exit !found }
            '
        fi
        if [[ "$umi_mode" == full ]]; then
            record_version python3 "$(dirname -- "${BASH_SOURCE[0]}")/pipeline_common.py" pysam-version
        fi
        if [[ "$umi_mode" != off ]]; then
            printf '\n# umi-detect script checksum\n'
            sha256sum -- "$UMI_DETECT"
        fi
        if [[ "$dedup_mode" == umi ]]; then check_umi_tools; fi
    )
    if [[ -n "$versions_file" ]]; then
        require_files "$versions_file"
    else
        begin_step "Check the STAR index destination"
        index_parent=$(dirname -- "${STAR_INDEX_PREFIX}1")
        if can_create_directory "$index_parent"; then
            log "STAR index destination can be written: $index_parent"
        else
            log "WARNING: STAR index destination cannot be written: $index_parent. Stage 0 needs a readable prebuilt index for the measured read length."
        fi
    fi
}

absolute_reference_path() {
    local fasta=$1
    if [[ "$fasta" != /* ]]; then fasta="$PWD/$fasta"; fi
    printf '%s\n' "$fasta"
}

check_reference() {
    local fasta=$1
    require_files "$fasta" "$fasta.fai" "${fasta%.*}.dict"
}

configure_wes_aligner() {
    aligner=${WES_ALIGNER:-bwa-mem2}
    case "$aligner" in
        bwa-mem2) index_suffixes=(.0123 .amb .ann .bwt.2bit.64 .pac) ;;
        bwa) index_suffixes=(.amb .ann .bwt .pac .sa) ;;
        *) printf 'ERROR: Set WES_ALIGNER to bwa-mem2 or bwa\n' >&2; return 2 ;;
    esac
}

check_bam() {
    require_files "$1"
    samtools quickcheck -v -- "$1"
}

require_bam_index() {
    local bam=$1
    if [[ -s "${bam%.bam}.bai" ]]; then
        require_files "${bam%.bam}.bai"
    else
        require_files "$bam.bai"
    fi
}

check_resource_vcf() {
    local vcf=$1
    require_files "$vcf"
    if [[ "$vcf" == *.vcf.gz ]]; then
        require_files "$vcf.tbi"
    else
        require_files "$vcf.idx"
    fi
}

index_bam() {
    local bam=$1 threads=$2
    samtools index -@ "$((threads - 1))" "$bam" "$bam.bai"
    require_files "$bam.bai"
}
