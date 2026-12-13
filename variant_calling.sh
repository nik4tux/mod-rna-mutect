# Variant calling and optional targeted realignment for stages 2 and 3.

load_stage1_outputs() {
    if [[ ! -s "$sample_dir/stage1/complete" ]]; then
        printf 'ERROR: Run stage 1 successfully for this sample first: %s\n' "$sample_dir" >&2
        exit 2
    fi
    load_dataset_settings
    split_bam="$sample_dir/stage1/$sample.split.bam"
    presplit_bam="$sample_dir/stage1/$sample.presplit.bam"
}

check_mutect_output() {
    require_files "$1" "$1.tbi" "$1.stats"
}

filter_mutect_calls() {
    local raw_vcf=$1 filtered_vcf=$2
    check_mutect_output "$raw_vcf"
    run_gatk FilterMutectCalls -R "$REFERENCE_FASTA" -V "$raw_vcf" \
        --stats "$raw_vcf.stats" --filtering-stats "$filtered_vcf.filtering_stats.tsv" \
        --create-output-variant-index true -O "$filtered_vcf"
    require_files "$filtered_vcf" "$filtered_vcf.tbi" "$filtered_vcf.filtering_stats.tsv"
}

normalize_pass_mutect_alleles() {
    # GATK uses pipes between ALT statuses and commas within one status.
    # Convert INFO/AS_FilterStatus to Number=A VCF syntax before splitting ALT.
    bcftools view -f PASS -Ov "$1" |
        awk '
            BEGIN { FS = OFS = "\t" }
            /^#/ { print; next }
            {
                alt_count = split($5, alts, ",")
                field_count = split($8, info, ";")
                for (i = 1; i <= field_count; i++) {
                    if (info[i] !~ /^AS_FilterStatus=/) continue
                    value = substr(info[i], length("AS_FilterStatus=") + 1)
                    if (value == ".") continue
                    if (index(value, "|") || alt_count == 1) {
                        gsub(/,/, "\\&", value)
                        gsub(/\|/, ",", value)
                    }
                    if (split(value, statuses, ",") != alt_count) {
                        printf "Invalid AS_FilterStatus for %d ALT alleles at %s:%s: %s\n",
                            alt_count, $1, $2, info[i] > "/dev/stderr"
                        exit 1
                    }
                    info[i] = "AS_FilterStatus=" value
                }
                $8 = info[1]
                for (i = 2; i <= field_count; i++) $8 = $8 ";" info[i]
                print
            }
        ' |
        bcftools norm -f "$REFERENCE_FASTA" -m -any -Ou
}

call_mutect() {
    local rna_bam=$1 control_bam=$2 control_sample=$3 vcf=$4
    shift 4
    local -a control_options=()
    if [[ -n "$control_bam" ]]; then
        control_options=(-I "$control_bam" -normal "$control_sample")
    fi

    # Mutect2 traverses all target contigs in one process. PairHMM can use multiple threads.
    run_gatk Mutect2 -R "$REFERENCE_FASTA" -I "$rna_bam" "${control_options[@]}" \
        --panel-of-normals "$PON_VCF" --germline-resource "$GERMLINE_VCF" \
        --native-pair-hmm-threads "$threads" --create-output-variant-index true "$@" -O "$vcf"
    check_mutect_output "$vcf"
}

count_unbalanced_pairs() {
    # Match SamToFastq's default filters and pair records by read name.
    # Keep unmapped mates and count the names still pending at end of input.
    samtools view -f PAIRED -F SECONDARY,QCFAIL,SUPPLEMENTARY -- "$1" |
        awk -F '\t' '
            {
                name = "q:" $1
                if (name in pending) delete pending[name]
                else pending[name] = 1
            }
            END {
                for (name in pending) missing++
                print missing + 0
            }
        '
}

convert_realign_pairs_to_fastq() {
    local role=$1 sample=$2 bam=$3 r1=$4 r2=$5 missing
    local -a validation=()
    if [[ "${SAM2FASTQ_check_unbalanced_pairs-NO}" == YES ]]; then
        begin_step "Check $role read pairs before FASTQ conversion"
        missing=$(count_unbalanced_pairs "$bam") || fail "Cannot check read pairs for $role sample $sample"
        if ((missing > 0)); then
            log "WARNING: $role sample $sample has $missing paired reads without mates. SamToFastq will use LENIENT and omit these reads."
            validation=(--VALIDATION_STRINGENCY LENIENT)
        fi
    fi

    begin_step "Convert the selected $role pairs to FASTQ"
    run_gatk SamToFastq -I "$bam" -F "$r1" -F2 "$r2" "${validation[@]}"
    require_files "$r1" "$r2"
}

realign_reads() {
    local role=$1 input_bam=$2 sample=$3
    local -n result_bam=$4
    local prefix="$realign_dir/$role"
    local read_names="$prefix.read_names.txt"
    local filtered_bam="$prefix.filtered.bam"
    local r1="$prefix.R1.fastq.gz" r2="$prefix.R2.fastq.gz"
    local align_threads=$((threads > 2 ? threads - 2 : 1))

    # Match Mutect2's duplicate filter before BAM-to-FASTQ conversion drops the flag.
    begin_step "Find $role read names overlapping candidate sites"
    samtools view -@ "$((threads - 1))" -F 0x400 -M -L "$bed" "$input_bam" |
        cut -f1 | LC_ALL=C sort -u > "$read_names"
    if [[ "$role" == normal && ! -s "$read_names" ]]; then
        log "No normal reads overlap the candidate sites after duplicate filtering. Using the original normal BAM for the targeted call."
        result_bam=$input_bam
        return
    fi
    require_files "$read_names"

    begin_step "Recover both mates for the selected $role read names"
    samtools view -@ "$((threads - 1))" -F 0x400 -N "$read_names" \
        -b -o "$filtered_bam" "$input_bam"
    check_bam "$filtered_bam"

    convert_realign_pairs_to_fastq "$role" "$sample" "$filtered_bam" "$r1" "$r2"

    begin_step "Realign the selected $role pairs with HISAT2 and sort the BAM"
    # The HISAT2 wrapper invokes a shell internally. Give it simple relative
    # filenames and set the sample name through samtools instead.
    (
        cd -- "$realign_dir"
        hisat2 -p "$align_threads" -x ref -1 "$role.R1.fastq.gz" -2 "$role.R2.fastq.gz" \
            --summary-file "$role.hisat2.summary.txt" --temp-directory .
    ) | samtools addreplacerg -u -r "ID:$role" -r "SM:$sample" - |
        samtools sort -o "$prefix.realigned.bam"
    check_bam "$prefix.realigned.bam"
    require_files "$prefix.hisat2.summary.txt"

    begin_step "Index the realigned $role BAM"
    index_bam "$prefix.realigned.bam" "$threads"
    result_bam="$prefix.realigned.bam"
}

run_variant_workflow() {
    local normal_bam=${1:-} normal_sample=${2:-}

    # Give both branches the same final output names. Only realignment needs a
    # separate discovery VCF, annotation resources and the original RNA fragments.
    local final_vcf="$output_dir/final.vcf.gz"
    log "Targeted HISAT2 realignment: $realign"
    if [[ "$realign" == NO ]]; then
        begin_step "Call final variants with Mutect2"
        call_mutect "$split_bam" "$normal_bam" "$normal_sample" "$final_vcf"
        return
    fi

    [[ -n "$FUNCOTATOR_SOURCES" && -n "$HISAT2_INDEX" ]] ||
        fail "Targeted HISAT2 realignment requires FUNCOTATOR_SOURCES and HISAT2_INDEX in the dataset settings from Stage 0"

    begin_step "Discover candidate variants with Mutect2"
    local initial_vcf="$output_dir/initial.vcf.gz"
    call_mutect "$split_bam" "$normal_bam" "$normal_sample" "$initial_vcf"

    begin_step "Check the discovery VCF for candidate sites"
    local has_candidates
    has_candidates=$(gzip -cd -- "$initial_vcf" | awk '!/^#/ && NF { found = 1 } END { print found + 0 }')
    if [[ "$has_candidates" == 0 ]]; then
        log "No candidate sites to realign. Using the header-only discovery VCF as the final VCF."
        cp -- "$initial_vcf" "$final_vcf"
        cp -- "$initial_vcf.tbi" "$final_vcf.tbi"
        cp -- "$initial_vcf.stats" "$final_vcf.stats"
        check_mutect_output "$final_vcf"
        return
    fi

    begin_step "Annotate candidate variants with Funcotator"
    local maf="$output_dir/candidates.funcotated.maf"
    run_gatk Funcotator --variant "$initial_vcf" --reference "$REFERENCE_FASTA" --ref-version hg38 \
        --data-sources-path "$FUNCOTATOR_SOURCES" --output "$maf" --output-file-format MAF
    require_files "$maf"

    begin_step "Build candidate intervals from the discovery VCF"
    local realign_dir="$output_dir/hisat2"
    mkdir -- "$realign_dir"
    local bed="$realign_dir/variants.bed"
    local intervals="$realign_dir/variants.interval_list"

    # VCF POS includes the anchor base of an indel. The second call has to
    # include that base even when the MAF start is shifted past it.
    gzip -cd -- "$initial_vcf" |
        awk '
            BEGIN { FS = OFS = "\t" }
            NR == FNR { contigs[$1] = $2; next }
            /^#/ || NF == 0 { next }
            {
                start = $2 - 1
                end = start + length($4)
                if (!($1 in contigs) || $2 !~ /^[1-9][0-9]*$/ || $4 == "." ||
                    end <= start || end > contigs[$1]) {
                    printf "Invalid VCF interval at %s:%s (%s)\n", $1, $2, $4 > "/dev/stderr"
                    exit 1
                }
                print $1, start, end
            }
        ' "$REFERENCE_FASTA.fai" - > "$bed"
    require_files "$bed"

    begin_step "Build the GATK interval list for targeted re-calling"
    run_gatk BedToIntervalList -I "$bed" -O "$intervals" -SD "${REFERENCE_FASTA%.*}.dict"
    require_files "$intervals"

    begin_step "Prepare local links to the HISAT2 index"
    local part index_file index_link
    for part in {1..8}; do
        index_file="$HISAT2_INDEX.$part.$HISAT2_INDEX_EXTENSION"
        index_link="$realign_dir/ref.$part.$HISAT2_INDEX_EXTENSION"
        ln -s -- "$index_file" "$index_link"
        [[ -L "$index_link" ]] || fail "Cannot create HISAT2 index link: $index_link"
    done

    local realigned_tumor realigned_normal=""
    realign_reads tumor "$presplit_bam" "$sample" realigned_tumor
    if [[ -n "$normal_bam" ]]; then
        realign_reads normal "$normal_bam" "$normal_sample" realigned_normal
    fi

    begin_step "Re-call final variants on the realigned reads"
    call_mutect "$realigned_tumor" "$realigned_normal" "$normal_sample" "$final_vcf" -L "$intervals"
}

finish_variant_stage() {
    local stage=$1 vcf="$output_dir/final.vcf.gz"
    local destination="$dir_out/$sample/$stage"
    local -a outputs=("$vcf" "$vcf.tbi" "$vcf.stats")
    local filtered="$output_dir/filtered.vcf.gz"
    if [[ "${2:-false}" == true ]]; then
        outputs+=("$filtered" "$filtered.tbi" "$filtered.filtering_stats.tsv")
    fi

    if [[ -n "$dir_out" && ! "$destination" -ef "$output_dir" ]]; then
        begin_step "Publish final VCF, index and statistics"
        publish_stage_outputs "$destination" 700 "${outputs[@]}"
        vcf="$destination/final.vcf.gz"
        check_mutect_output "$vcf"
    fi
    log "Complete. Final VCF: $vcf"
}
