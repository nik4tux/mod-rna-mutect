# Modified RNA-MuTect Pipeline

Mod-RNA-MuTect is a modular fork of [modern-rna-mutect](https://github.com/seq2c/modern-rna-mutect) that automates paired-end RNA-seq processing from FASTQ through variant annotation, including STAR index selection, optional UMI detection, and duplicate handling. It retains tumor-only and matched-normal Mutect2 calling with optional targeted HISAT2 realignment, and adds preparation of matched-normal WES data, pre/post-treatment comparisons across coding regions callable in both samples, and extended Ensembl VEP annotation. Expanded per-stage logging and output checks help pinpoint failed operations and missing result files. The fork was tested on real and synthetic data. In targeted comparisons on real data, the initial and final VCF records matched the upstream results in both tumor-only RNA-seq and tumor-RNA/matched-normal-WES runs. The fork includes patches to the GRCh38 GENCODE annotation used by Funcotator to work around a crash when annotating certain deletions that overlap a 5′ UTR. [GATK issue #6345](https://github.com/broadinstitute/gatk/issues/6345)

Stage 0 checks the shared data and software once per dataset, selects a STAR index and optionally detects UMIs.

Stage 1 prepares paired-end RNA BAMs.

Stage 2 runs tumor-only Mutect2.

Stage 3 performs matched-normal Mutect2 for a test/normal pair. Both calling stages support optional targeted HISAT2 realignment.

Stage 4 compares a patient's tumor RNA-seq before and after treatment. It reports coding SNV candidates per megabase across the same adequately covered regions in both biopsies. [Stage 4 details](#stage-4--compare-tumor-rna-before-and-after-treatment)

Stage 5 annotates the paired SNVs with Ensembl VEP and summarizes nonsynonymous candidates by sample, gene, and transcript. [Stage 5 details](#stage-5--annotate-prepost-snvs-with-vep)

[modern-rna-mutect](https://github.com/seq2c/modern-rna-mutect)

[RNA-MuTect](https://github.com/broadinstitute/RNA_MUTECT_1.0-1)

[Yizhak et al. (2019)](https://www.science.org/doi/10.1126/science.aaw0726)

## Analysis scenarios

| Scenario | Purpose | Inputs | Stage outputs | Clinical interpretation |
| --- | --- | --- | --- | --- |
| **Tumor-only** | Identify expressed variant candidates in one tumor sample. | Paired-end tumor RNA-seq FASTQs, reference genome, panel of normals, and population germline resource. | **Stage 1** produces indexed pre-split and split RNA BAMs and alignment and duplicate-handling QC. **Stage 2** produces a raw Mutect2 VCF, index, and statistics, with optional targeted HISAT2 realignment and re-calling. | Provides candidates for follow-up. Without matched normal DNA, some calls may be inherited variants or RNA-specific artifacts. |
| **Matched-normal** | Identify expressed somatic variant candidates using normal DNA from the same patient. | Tumor-only inputs plus an indexed matched-normal DNA BAM aligned to the same reference and its sample name. | **Stage 1** produces indexed tumor RNA BAMs and QC. **Stage 3** produces a raw tumor–normal Mutect2 VCF, index, and statistics, with optional targeted realignment and re-calling. Stage 3 runs independently of Stage 2. | Normal DNA helps distinguish somatic from inherited variants detectable in the sampled tumor transcriptome. |
| **Tumor-paired-pre-post** | Measure the change in expressed variant burden between biopsies taken before and after treatment. | Paired-end tumor RNA-seq FASTQs at both time points, a patient/sample mapping with PRE and POST labels, and a shared coding-region annotation. | **Stage 1** produces RNA BAMs and QC for both biopsies. **Stage 2** produces the tumor-only Mutect2 calls. **Stage 4** filters the calls as needed and reports shared callable coding territory, read support in both samples, and the change in coding SNV candidate density per callable megabase. | Measures molecular change in the sampled tissue. Assess clinical response with imaging or pathology. |

## Tools

- All stages use Common conda environment `mutect`. See instruction how to setup this environment below. Activate the `mutect` Conda environment on this host before running the pipeline. It already provides `bcftools`, which Stage 4 and the tumor-only and matched-normal modes of Stage 6 use.
- Use Bash on Linux with Python 3, GNU coreutils, GNU gzip, flock, STAR, Java, GATK4 and samtools available on `PATH`. Run the core pipeline in the same software environment.
- Stage 0 uses the [umi-detect](https://github.com/nik4tux/umi-detect) Python package and its configuration template. Full diagnosis requires package `pysam`. The UMI branch uses umi-tools-rs for extraction and deduplication. [umi-tools-rs](https://github.com/vertti/umi-tools-rs)
- Optional realignment uses HISAT2 and Funcotator, which is part of GATK4.

## Reference preparation

This pipeline requires several reference files. It is easier that all files are based on the same reference genome. Mixing different builds (e.g., UCSC vs. Ensembl) would cause contig naming errors.

Here we use GRCh38 as an example.

Prepare the resources for the stages you plan to run.
* Reference genome fasta
* Reference gene annotation
* For optional realignment, [Funcotator](https://gatk.broadinstitute.org/hc/en-us/articles/360035889931-Funcotator-Information-and-Tutorial#1.1.2) somatic data source from gatk
* Germline variant source (gnomad) from gatk
* Panel of normal (1000 genome project) from gatk


**Download reference files**

```bash
cd /path/to/reference
# reference genome
wget https://hgdownload.cse.ucsc.edu/goldenpath/hg38/bigZips/latest/hg38.fa.gz
# gtf
wget https://hgdownload.cse.ucsc.edu/goldenpath/hg38/bigZips/genes/hg38.ensGene.gtf.gz
```

If downloading via ssl (https) fails due to a certificate error, use the unencrypted version and verify the checksums:
```text
796ce881f78fc061bda76140c70b9ec6 hg38.ensGene.gtf.gz
efb4edf237dd3594e94610ed803c8a44 hg38.fa.gz
```

```bash
cd /path/to/reference
# reference genome
wget http://hgdownload.cse.ucsc.edu/goldenpath/hg38/bigZips/latest/hg38.fa.gz
# gtf
wget http://hgdownload.cse.ucsc.edu/goldenpath/hg38/bigZips/genes/hg38.ensGene.gtf.gz
```

For data from gatk we can simply use google cloud sdk, but you gotta set up a google cloud account first (usually with free trial)

Replace project_id with the Google ID of your active personal or corporate project.

```bash
# add account to gsutil
gcloud init
gcloud auth login --no-launch-browser

gsutil -u project_id cp gs://broad-public-datasets/funcotator/funcotator_dataSources.v1.8.hg38.20230908s.tar.gz .

gsutil -u project_id cp gs://gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz .

gsutil -u project_id cp gs://gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz .

```

**Prepare and index files**

```bash
gunzip hg38.fa.gz
samtools faidx hg38.fa
gatk CreateSequenceDictionary -R hg38.fa
gunzip hg38.ensGene.gtf.gz

tabix -p vcf af-only-gnomad.hg38.vcf.gz
tabix -p vcf 1000g_pon.hg38.vcf.gz

tar -zxvf funcotator_dataSources.v1.8.hg38.20230908s.tar.gz

# Build the HISAT2 index if you plan to enable realignment
mkdir -p hisat2_index
# 1. extract splice sites and exons from the GTF
hisat2_extract_splice_sites.py hg38.ensGene.gtf > hg38.ss
hisat2_extract_exons.py hg38.ensGene.gtf > hg38.exon

# 2. build the index
hisat2-build -p 16 --ss hg38.ss --exon hg38.exon hg38.fa ./hisat2_index/hg38
```

## Configure and run

Set executable paths and the reference base directory in `rna-mutect-local.env`. The main `rna-mutect.env` reads that file from the project directory. When launching from another directory, export `RNA_MUTECT_BASE` with the absolute path to the project. For scripts that accept `--env FILE`, use it to select a different configuration. Export `dir_in` (input FASTQs), `dir_work` (one working root per dataset) and, optionally, `dir_out` (final VCFs). Samples sharing a working root use the same reference, read-length setting, and duplicate-handling configuration.

From the project directory, run the standalone environment check without arguments:

```bash
conda activate mutect
./rna-mutect-check.sh
```

The checker and Stage 0 use the same checks for configured data paths, runtime options and software versions. The checker prints the version report and can run before dataset directories are set. It does not create output directories or build indexes. Stage 0 additionally validates representative FASTQs, measures read length and builds the matching STAR index when needed.

Set `STAR_INDEX_PREFIX` to the part of the index path before the read length. For example, `/ref/STAR_index_` selects `/ref/STAR_index_150` for 150-base reads. Specify the reference FASTA and its adjacent `.fai` and `.dict`, and the indexed `PON_VCF` and `GERMLINE_VCF`. `REFERENCE_GTF` is required when building a STAR index. Targeted HISAT2 realignment requires `FUNCOTATOR_SOURCES` and `HISAT2_INDEX`. Leave unused optional resources empty.

The optional `ensembl_vep` command can invoke a separate Conda environment, for example `conda run --name vep vep`. Stage 0 invokes the configured command with `--help` to check it and record its release in `versions.txt`. Stage 5 uses it to annotate Stage 4 SNVs. [Ensembl VEP options](https://static.ensembl.org/info/docs/tools/vep/script/vep_options.html)

```bash
export dir_in=/data/fastq dir_work=/data/work dir_out=/data/results

# Once per dataset. Supply R2 here if UMI analysis is enabled.
./0_prepare_pipeline.sh --env rna-mutect.env sample01_R1.fastq.gz sample01_R2.fastq.gz

# Repeat these two commands for every sample.
./1_run_rna_bam.sh --env rna-mutect.env SAMPLE01 sample01_R1.fastq.gz sample01_R2.fastq.gz
./2_run_rna_mutect.sh --env rna-mutect.env SAMPLE01
./1_run_rna_bam.sh --env rna-mutect.env SAMPLE02 sample02_R1.fastq.gz sample02_R2.fastq.gz
./2_run_rna_mutect.sh --env rna-mutect.env SAMPLE02
```

### Stage 0 · Prepare the dataset

- Pass a representative gzip FASTQ filename from `dir_in`. `ReadLength` is the maximum among the first 100 records in each supplied FASTQ, or all available records for a shorter file.
- Stage 0 validates the host configuration, representative FASTQs, shared reference resources and the programs needed by the configured RNA workflow. It reuses a complete STAR index with `sjdbOverhang=ReadLength-1`. If the index is missing or incomplete, Stage 0 checks that it can write to the parent directory of `STAR_INDEX_PREFIX` and builds the index automatically. The index builder can also run directly as `./index_ref_STAR.sh rna-mutect.env 150`.
- UMI analysis defaults to `off`. To enable it, configure `UMI_DETECT` and `UMI_DETECT_ENV` once and pass `--umi-mode fast` or `--umi-mode full` with both representative mates. `--dedup-mode auto` uses UMI deduplication when the report provides a supported pattern and otherwise uses MarkDuplicates. `mark` always selects MarkDuplicates. `umi` requires an enabled analysis and a supported pattern. The two options override the host defaults for the dataset.
- Stage 0 publishes `umi-detect.env`, `pipeline.env`, and `versions.txt` in `dir_work`. After success, it removes temporary files and keeps its log and any UMI reports under `dir_work/.stage0/`. Failed attempts keep their files for troubleshooting until a successful run. A repeat invocation checks `pipeline.env` and cleans up without recalculating the dataset settings. Directory locks serialize concurrent preparation and index builds and are released when their work finishes.

### Stage 1 · Prepare the RNA BAMs

For every sample, pass its ID and both gzip FASTQ filenames relative to `dir_in`. Stage 1 reads the shared `dir_work/pipeline.env`, aligns the paired reads with STAR, handles duplicates on intact fragments, and runs SplitNCigarReads. It writes indexed `SAMPLE_ID.split.bam` and `SAMPLE_ID.presplit.bam` under `dir_work/SAMPLE_ID/stage1/`.

### Stage 2 · Call tumor-only variants

Stage 2 calls tumor-only variants. It takes the same sample ID, reads the BAMs from the sample's `stage1/` directory, and uses the shared `dir_work/pipeline.env`. Set `stage2_hisat2_realign=YES` in `rna-mutect.env` to realign tumor reads at candidate sites and run Mutect2 again. The default is `NO`. Add `--filter` to write a separate `filtered.vcf.gz` with its index and filtering statistics.

### Stage 3 · Call variants with a matched normal

Supply the test sample's ID from stage 1 and an indexed normal BAM on the same reference. `--normal-sample-name` is the exact `SM` in the normal BAM's read group. Set `stage3_hisat2_realign=YES` in `rna-mutect.env` to realign tumor and normal reads at candidate sites and run Mutect2 again. The default is `NO`. When realignment is enabled, use a normal BAM with intact reads for FASTQ recovery.

```bash
./3_run_matched_normal.sh --env rna-mutect.env \
    --normal-bam /data/normal.bam --normal-sample-name NORMAL SAMPLE01
```

Stage 3 validates the normal BAM and writes the pair's calls to its own `stage3/` directory. It uses the test sample's stage 1 BAMs and the shared `dir_work/pipeline.env`. Stage 3 can run independently of stage 2.

#### Prepare a matched-normal WES BAM

Use `prepare_wes_bam.sh` for paired-end normal DNA FASTQs. It runs independently of RNA stages 0–2. Put BWA-MEM2, samtools, and GATK on `PATH`. Keep the shared reference and working directory in `rna-mutect.env`. Configure normal DNA preparation in `wes.env`, which both tools load from their script directory by default. Use `--wes-env FILE` to select a different DNA config. Build the DNA index once from the same `REFERENCE_FASTA` used for RNA:

```bash
./index_ref_BWA.sh --wes-env wes.env rna-mutect.env
```

The index builder and WES preparation use the same `WES_BWA_INDEX` prefix, which defaults to `REFERENCE_FASTA`. The builder checks write access to the directory containing that prefix before building. Set `WES_ALIGNER=bwa` for BWA-MEM instead of BWA-MEM2. Use a separate prefix for each aligner or reference. A repeat build reuses a complete index.

Set `WES_DIR_IN` to the directory containing the normal DNA FASTQs, or leave it empty to use `dir_in`.

```bash
./prepare_wes_bam.sh --env rna-mutect.env --wes-env wes.env --threads 12 \
    NORMAL normal_R1.fastq.gz normal_R2.fastq.gz
```

The utility sorts alignments by coordinate, removes DNA duplicates, and writes `dir_work/NORMAL/wes/NORMAL.wes.bam` with its index, duplicate metrics, and a log. Use that BAM with `--normal-bam` and pass `--normal-sample-name NORMAL` to stage 3. During realignment, stage 3 excludes flagged duplicates in both inputs before FASTQ conversion, including in older normal BAMs. For optional base-quality recalibration, configure one or more indexed known-sites VCFs in the Bash array `WES_KNOWN_SITES` and use `--bqsr`. The WES utility aligns to the full reference. When interpreting stage 3 calls, use the capture targets and measured normal DNA coverage to identify positions with adequate matched-normal evidence.

### When to use targeted HISAT2 realignment

Enable realignment to reproduce the original workflow or to check candidates whose support may depend on alignment, such as indels near splice junctions. After the first Mutect2 call, HISAT2 realigns read pairs that overlap candidate sites. A second Mutect2 call re-evaluates the candidate intervals. Stage 2 realigns tumor reads. Stage 3 realigns tumor and matched-normal reads. Start with the default `NO` for exploratory calling, and use `FilterMutectCalls` before interpreting either call set. [Original modern-rna-mutect workflow](https://github.com/seq2c/modern-rna-mutect)

`SAM2FASTQ_check_unbalanced_pairs=YES` checks each selected BAM for reads with missing mates before `SamToFastq`. If any are found, the stage logs the sample and number of affected reads, then uses `LENIENT` for that conversion. Picard omits those reads from the paired FASTQs. With `NO`, `SamToFastq` runs with its default validation and the precheck is skipped.

#### Test results

- Both `YES` and `NO` completed in Stages 2 and 3 on real BAMs in a targeted chr17 test. In a separate Stage 3 comparison on GRCh38 `chr17:7,000,000–9,500,000`, the fork and the original produced identical VCF records for tumor RNA and matched-normal WGS, with 393 records before and 55 after realignment.
- In a broader chr17 comparison of HCC1395 tumor RNA and HCC1395BL normal WGS, 358,360 bases within SEQC2 high-confidence regions had at least 20× depth in both samples (MAPQ ≥30, base quality ≥20). Both modes recovered the two benchmark SNVs. Realignment reduced `PASS` alleles absent from the benchmark from 82 to 35, driven by a reduction in unmatched indels from 58 to 4. Unmatched SNVs increased from 24 to 30. The evaluated regions contained zero benchmark indels, so indel sensitivity remains unmeasured. The test used `LENIENT` for the normal BAM conversion after Picard reported three reads without mates. [SEQC2 benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532138/)

### Stage 4 · Compare tumor RNA before and after treatment

Run Stage 1 and tumor-only Stage 2 for each biopsy. Stage 4 uses the indexed pre-split BAMs and the Stage 2 VCFs with their Mutect2 statistics. Set `CDS_BED` to a merged coding-region BED on the same reference and make `bcftools` available in the active environment. The tab-separated pair table associates each patient with exactly one `PRE` and one `POST` sample.

```tsv
sample_id	person_id	status
SAMPLE_PRE	PATIENT01	PRE
SAMPLE_POST	PATIENT01	POST
```

```bash
./4_run_tumor_paired.sh --env rna-mutect.env --pairs pairs.tsv --person-id PATIENT01
```

Omit `--person-id` to analyze all complete pairs in the table. Results are under `dir_work/stage4/selected/PATIENT01/` for a single patient or `dir_work/stage4/cohort/` for the cohort. Each run contains `paired_summary.tsv` and the per-patient results under `pairs/`.

- Stage 4 reuses Stage 2 filtered calls when available and otherwise runs FilterMutectCalls from the raw VCF and its matching `.stats`. When Stage 2 realigned reads, Stage 4 filters the discovery VCF so that sample-specific HISAT2 intervals do not determine which sites can be compared.
- For each pair, Stage 4 writes PRE, POST, and shared callable CDS BEDs from the pre-split BAMs. `CALLABLE_DP` is the minimum depth in each sample at a coding position. `MIN_MAPQ` and `MIN_BASEQ` set the minimum mapping and base qualities for coverage and allele support. Stage 5 and the paired mode of Stage 6 use the resulting Stage 4 reports. Set `RNA_EDITING_BED` to an optional catalog of known RNA-editing positions in BED format on the same reference. Masking starts in Stage 4, which removes these positions from the candidate set and callable territory of both samples. [REDIportal](https://rediportal.cloud.ba.infn.it/atlas/download.html)
- `paired_variants.tsv` contains the union of coding candidates passing filters in either sample, with PASS flags, coverage eligibility, depth, alternate-read count, and allele fraction in both samples. Use `PASS_PRE_ONLY`, `PASS_POST_ONLY`, and `PASS_BOTH` to compare detection within shared callable territory. `NOT_SHARED_CALLABLE` marks candidates outside that territory. Pileup reports exact anchor support for SNVs and simple indels. Indels shifted within repeats and complex alleles can require local review. A one-sided PASS call describes detection in the two samples and does not establish acquisition or loss of the mutation.
- `paired_summary.tsv` reports coding SNV candidate density in each biopsy and its POST-minus-PRE difference using the same callable denominator. Density is `NA` if the shared territory is empty. These are RNA-derived tumor-only candidates. Clinical response and the tumor-cell fraction require separate measurements.

To build the optional mask from a REDIportal export, use the same FASTA and coding BED as Stage 4:

```bash
./tools/prepare_rna_editing_bed.py /path/to/REDIportal_mask_hg38_v3.txt \
    --reference /path/to/hg38.fa \
    --cds-bed /path/to/coding_regions.bed \
    --output /path/to/REDIportal_mask_hg38_v3.cds.bed.gz
```

The converter excludes sites whose reported reference base disagrees with the FASTA and reports how many were excluded. It converts the remaining coding positions to zero-based BED intervals and writes them in FASTA index order. Set `RNA_EDITING_BED` to the resulting file.

### Stage 5 · Annotate PRE/POST SNVs with VEP

Stage 5 takes the Stage 4 `paired_summary.tsv` and each selected patient's `paired_variants.tsv`. It annotates each distinct SNV allele once with VEP and joins the transcript consequences back to the PRE/POST evidence. The paired summary counts only candidates that pass filters in the sample being counted and fall in the shared callable territory.

Stage 5 uses `VEP_GTF` when set. Use a coordinate-sorted, bgzip-compressed GTF with a tabix `.tbi` index and prefer the GENCODE release corresponding to `CDS_BED`. With an empty `VEP_GTF`, Stage 5 uses `VEP_CACHE_DIR`, with a cache compatible with the installed VEP release and `VEP_ASSEMBLY`. Both modes use the pipeline's indexed FASTA.

```bash
./5_run_rna_vep.sh --env rna-mutect.env --person-id PATIENT01
```

Omit `--person-id` for the Stage 4 cohort. Use `--stage4-dir DIR` to select an existing Stage 4 result directory in another working root. Results go under `dir_work/stage5/selected/PATIENT01/` or `dir_work/stage5/cohort/`.

| Output | Contents |
| --- | --- |
| `paired_nonsynonymous_summary.tsv` | PRE and POST counts and densities per shared callable megabase, plus the POST-minus-PRE difference. |
| `vep_annotations.tsv` | Raw VEP annotations for the distinct input SNVs. |
| `pairs/PATIENT01/annotated_snvs.tsv` | One row per candidate allele with paired read evidence and flags for protein-coding and nonsynonymous annotations. |
| `pairs/PATIENT01/transcript_consequences.tsv` | VEP consequence rows with transcript identifiers and paired read evidence. |
| `pairs/PATIENT01/gene_summary.tsv` | Per-gene counts of nonsynonymous candidate alleles in PRE, POST, and both. |

A candidate counts as nonsynonymous if VEP reports a missense, stop-gain, stop-loss, start-loss, or protein-altering consequence in at least one protein-coding transcript. Stage 5 counts each qualifying SNV once per sample in the paired summary and once per affected gene in the gene table. It reuses the shared callable coding territory from Stage 4 and reports candidates without a protein-coding transcript annotation separately. The transcript table retains Stage 4 PASS flags and read support for both time points. A VEP consequence describes predicted molecular impact. Clinical significance depends on evidence for the specific variant, tumor type, and treatment.

### Stage 6 · Extended VEP cache annotation

Unpack the Ensembl human cache under `VEP_CACHE_DIR` so that `homo_sapiens/116_GRCh38/info.txt` exists. `VEP_CACHE_VERSION` defaults to `116` and must match the installed version of VEP. Stage 6 always uses the cache offline with the shared reference FASTA. You can set both `VEP_GTF` and `VEP_CACHE_DIR` in one `rna-mutect.env`. Stage 5 then uses the GTF and Stage 6 uses the cache.

| Scenario | Stage 6 input | Command |
| --- | --- | --- |
| Tumor-only | Stage 2 calls for one sample | `./6_run_vep_extended.sh --env rna-mutect.env --scenario tumor-only --sample-id SAMPLE01` |
| Matched-normal | Stage 3 calls for one tumor and its matched normal | `./6_run_vep_extended.sh --env rna-mutect.env --scenario matched-normal --sample-id SAMPLE01` |
| Tumor-paired-pre-post | Stage 4 candidate alleles with PRE and POST evidence | `./6_run_vep_extended.sh --env rna-mutect.env --scenario tumor-paired-pre-post --person-id PATIENT01` |

Paired mode accepts `--stage4-dir DIR` for an existing Stage 4 result and uses the cohort by default when `--person-id` is omitted. It can run directly from Stage 4. For Stage 2 or 3, Stage 6 reuses a filtered VCF when available or uses FilterMutectCalls with the raw VCF and its matching statistics. It annotates passing sequence alleles, including SNVs and indels.

Stage 6 writes `extended_variants.tsv`, `transcript_annotations.tsv`, and the raw `vep_extended.tsv` under `dir_work/stage6/`. The variant table retains per-sample VCF depth, allele depth and allele fraction for Stage 2 or 3. For Stage 4 it retains PASS, coverage eligibility and read support for both time points. Join the variant and transcript tables by `variant_id` within the same run.

The report includes cache entries for known variants, ClinVar significance where available, population frequencies, MANE transcript tags, HGVS, protein domains, and SIFT and PolyPhen predictions. These fields summarize available cache annotations. Interpret them in the context of the disease, the specific allele and the strength of the evidence. [Ensembl VEP cache](https://static.ensembl.org/info/docs/tools/vep/script/vep_cache.html)

### Generate a PRE/POST HTML report

Run the postprocessor with Python 3 and Matplotlib after completing paired Stages 4, 5, and 6. Use the same pair list and matching outputs from all three stages. For one patient, add `--person-id PATIENT01` and pass the corresponding `selected/PATIENT01` directories. The report reads the paired output tables, so Stages 1 and 2 can remain archived.

```bash
python3 report_pre_post.py \
    --pairs pairs.tsv \
    --stage4-dir "$dir_work/stage4/cohort" \
    --stage5-dir "$dir_work/stage5/cohort" \
    --stage6-dir "$dir_work/stage6/tumor-paired-pre-post/cohort" \
    --output-dir pre-post-report
```

Use a new output directory whose parent already exists. Open `pre-post-report/index.html` and keep `pre-post-report/png/` alongside it. The cohort panels show absolute and paired changes in coding and nonsynonymous SNV candidate density, shared callable coding territory, detection status counts, and a gene-by-patient heatmap. The per-patient panels show PRE versus POST RNA allele fractions and a matrix and table of selected variants with Stage 6 annotations. Use `--top-genes` and `--max-variants` to change the default display limits of 20 genes and 20 detailed variants per patient. The allele-fraction scatter and detection counts use all Stage 4 candidates. The difference is POST minus PRE. Densities are shown as `NA` when the pair has no shared callable territory.

### Variant outputs

- Each Mutect2 call uses one process across the requested territory. `--threads` sets the native PairHMM thread count and is also used for HISAT2 and BAM I/O where applicable.
- With realignment enabled, Funcotator annotates discovery calls and defines candidate sites using the fork's hg38 settings. HISAT2 realigns both mates from the pre-split RNA BAM and, if supplied, from the matched-normal BAM. The second Mutect2 call is restricted to the candidate intervals. A discovery VCF with zero variants completes successfully and becomes the final VCF.
- `final.vcf.gz`, `final.vcf.gz.tbi`, and `final.vcf.gz.stats` are written in either mode. The final VCF contains raw Mutect2 calls for downstream filtering, as in the upstream workflow. Stages 2 and 3 retain discovery and realignment files when those steps run. If `dir_out` is set, each stage publishes the three final files under `dir_out/SAMPLE_ID/stage2/` or `dir_out/SAMPLE_ID/stage3/`.

Stages 1–3 keep their logs and work files in separate subdirectories under `dir_work/SAMPLE_ID/`. Stage 0 can be retried after a failure. Stages 1–3 check the files they produce and record operation failures in their logs. BQSR is omitted, following the fork's original RNA-seq workflow.
Re-running WES preparation or stages 1–3 warns on stderr and in the new log, then clears that sample's stage directory before processing. Stages 2 and 3 replace previously published results in `dir_out` after the new outputs have been validated.
