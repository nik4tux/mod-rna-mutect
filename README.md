# Modified RNA-MuTect Pipeline

Mod-RNA-MuTect is a fork of modern-rna-mutect, which adapts the RNA-MuTect workflow for GATK4. The fork detects and analyzes somatic variant candidates in RNA-seq data. [modern-rna-mutect](https://github.com/seq2c/modern-rna-mutect) · [RNA-MuTect](https://github.com/broadinstitute/RNA_MUTECT_1.0-1)

RNA-MuTect v1 used a STAR-aligned tumor RNA BAM, a matched-normal DNA BAM, and initial MuTect calls annotated in MAF format on GRCh37/hg19. Modern-rna-mutect integrated discovery, annotation, realignment, and re-calling with GATK4 and HISAT2. It added tumor-only mode and documented a GRCh38/hg38 setup. [RNA-MuTect v1 inputs](https://github.com/broadinstitute/RNA_MUTECT_1.0-1) · [modern-rna-mutect](https://github.com/seq2c/modern-rna-mutect) · [Yizhak et al. (2019)](https://www.science.org/doi/10.1126/science.aaw0726)

Mod-RNA-MuTect automates processing from paired-end RNA-seq FASTQ to variant annotation. It includes STAR index selection, optional UMI detection, duplicate handling, and detailed stage logs. It retains tumor-only and matched-normal calling with optional targeted HISAT2 realignment, adds WGS and WES BAM preparation for matched normals, and compares RNA-derived variant candidates before and after treatment in shared callable coding regions. Ensembl VEP annotation is available in all three analysis modes. [Ensembl VEP](https://www.ensembl.org/tools/vep)

The fork was tested on real and synthetic data. In targeted comparisons on real data, initial and final VCF records matched the upstream results for tumor-only RNA-seq and for tumor RNA with matched-normal WES or WGS. The fork includes a patch to the GENCODE annotation bundled with Funcotator to work around an error when annotating certain deletions overlapping a 5′ UTR. [Test results](#test-results) · [GATK issue #6345](https://github.com/broadinstitute/gatk/issues/6345)

## References
[modern-rna-mutect](https://github.com/seq2c/modern-rna-mutect)

[RNA-MuTect v.1](https://github.com/broadinstitute/RNA_MUTECT_1.0-1)

[Yizhak et al. (2019)](https://www.science.org/doi/10.1126/science.aaw0726)

[Mutect2](https://gatk.broadinstitute.org/hc/en-us/articles/360037593851-Mutect2)
[Mutect2 publication](https://www.biorxiv.org/content/10.1101/861054v1.full.pdf)

## Stages
Stage 0 checks the shared data and software once per dataset, selects a STAR index and optionally detects UMIs.

Stage 1 prepares paired-end RNA BAMs.

Stage 2 runs tumor-only Mutect2.

Stage 3 performs matched-normal Mutect2 for a test/normal pair. Both calling stages support optional targeted HISAT2 realignment.

Stage 4 compares a patient's tumor RNA-seq before and after treatment. It reports coding SNV candidates per megabase across the same adequately covered regions in both biopsies. [Stage 4 details](#stage-4--compare-tumor-rna-before-and-after-treatment)

Stage 5 annotates the paired SNVs with Ensembl VEP and summarizes nonsynonymous candidates by sample, gene, and transcript. [Stage 5 details](#stage-5--annotate-prepost-snvs-with-vep)

Stage 6 adds extended VEP cache annotation for tumor-only, matched-normal, and paired PRE/POST results. [Stage 6 details](#stage-6--extended-vep-cache-annotation)

## Analysis scenarios

| Scenario | Purpose | Inputs | Stage outputs | Clinical interpretation |
| --- | --- | --- | --- | --- |
| **Tumor-only** | Identify expressed variant candidates in one tumor sample. | Paired-end tumor RNA-seq FASTQs, reference genome, panel of normals, and population germline resource. | **Stage 1** produces indexed pre-split and split RNA BAMs and alignment and duplicate-handling QC. **Stage 2** produces a raw Mutect2 VCF, index, and statistics, with optional targeted HISAT2 realignment and re-calling. | Provides candidates for follow-up. Without matched normal DNA, some calls may be inherited variants or RNA-specific artifacts. |
| **Matched-normal** | Identify expressed somatic variant candidates using normal DNA from the same patient. | Tumor-only inputs plus an indexed matched-normal DNA BAM aligned to the same reference and its sample name. | **Stage 1** produces indexed tumor RNA BAMs and QC. **Stage 3** produces a raw tumor–normal Mutect2 VCF, index, and statistics, with optional targeted realignment and re-calling. Stage 3 runs independently of Stage 2. | Normal DNA helps distinguish somatic from inherited variants detectable in the sampled tumor transcriptome. |
| **Tumor-paired-pre-post** | Measure the change in expressed variant burden between biopsies taken before and after treatment. | Paired-end tumor RNA-seq FASTQs at both time points, a patient/sample mapping with PRE and POST labels, and a shared coding-region annotation. | **Stage 1** produces RNA BAMs and QC for both biopsies. **Stage 2** produces the tumor-only Mutect2 calls. **Stage 4** filters the calls as needed and reports shared callable coding territory, read support in both samples, and the change in coding SNV candidate density per callable megabase. | Measures molecular change in the sampled tissue. Assess clinical response with imaging or pathology. |

## Software tools used
[STAR](https://github.com/alexdobin/STAR)

[samtools](https://github.com/samtools)

[bcftools](https://github.com/samtools/bcftools)

[umi-tools-rs](https://github.com/vertti/umi-tools-rs) (UMI deduplication)

[OpenJDK Java runtime JRE](https://www.openlogic.com/openjdk-downloads)

[GATK4](https://github.com/broadinstitute/gatk)

[Ensembl VEP](https://github.com/ensembl/ensembl-vep) (Stages 5 and 6)

[HISAT2](https://github.com/daehwankimlab/hisat2) (optional targeted realignment in Stages 2 and 3)

[BWA-MEM2](https://github.com/bwa-mem2/bwa-mem2) (optional matched-normal DNA BAM preparation)


## System requirements
The package is written in Bash for Linux and utilizes Python modules as well as third-party software.
It has been tested on Linux (x86_64 architecture) using the Conda environment and its package manager. Functionality on other Unix-compatible systems has not been verified and is not guaranteed.

*Hardware system requirements*:

Memory: 64 GB minimum, 128 GB recommended.
Number of cores: at least 6; 12 or more recommended.
Disk space for reference databases and alignment software indices: at least 100 GB. Available disk workspace: at least 3 times the size of the input FASTQ files.

The optional human HISAT2 graph index build has higher memory requirements. See [Build alignment indexes](#build-alignment-indexes).

## Installation Overview
The process of preparing the software package for use can be briefly divided into the following stages:

1) Installing Conda, creating Conda environments, and installing the required software;

2) Downloading reference databases;

3) Generating indices for alignment tools;

4) Configuring paths to the software and resources within an environment variable configuration file.

## Installation process

Here and throughout, we assume that the reference data files are installed in the (`~/ref/hg38_ensembl`) folder,
while the programs and working files are installed in the (`~/work`) folder.

```bash
mkdir -p "$HOME/ref/hg38_ensembl" "$HOME/work"
```

### Clone the pipeline

```bash
cd ~/work
git clone https://github.com/nik4tux/mod-rna-mutect.git
```

For optional UMI detection, clone `umi-detect` into `~/work` as well. With that checkout, set `UMI_DETECT` to `~/work/umi-detect/detect_umi.py` and `UMI_DETECT_ENV` to `~/work/umi-detect/umi-detect-fast.env`, using absolute paths or `$HOME` in `rna-mutect-local.env`. If the checkout is nested one level deeper as on the development host, include that extra directory in both paths. For UMI deduplication, install `umi-tools-rs` and set `UMI_TOOLS` to its executable. [umi-detect](https://github.com/nik4tux/umi-detect) · [umi-tools-rs](https://github.com/vertti/umi-tools-rs)

`rna-mutect-local.env` holds host-specific settings such as the reference directory (`ref_base`) and executable paths. `rna-mutect.env` loads it and sets pipeline defaults and individual reference filenames. Set `dir_in`, `dir_work`, and optionally `dir_out` for each dataset.


### Install external software tools

Tested versions include STAR 2.7.11b, GATK 4.6.2.0, samtools 1.24, HISAT2 2.2.3, and Ensembl VEP 116.3.

There are several ways to install these packages.

*recommended way*

Use `mutect` for the main workflow. Create the separate `vep` environment if you plan to run Stages 5 or 6.

Launch all stages from the `mutect` environment. The supplied configuration runs VEP from the dedicated `vep` environment for Stages 5 and 6. Stage 0 also checks the configured VEP command and records its version.

*more difficult way*

Install and configure the necessary software directly on the system (natively), and add the paths to these tools to the `PATH` environment variable.
Set `ensembl_vep` to the VEP command and `UMI_TOOLS` and `UMI_DETECT` to the paths for `umi-tools-rs` and `detect_umi.py`, respectively, in `rna-mutect-local.env` if you use those tools.

### Install and configure Conda package manager
Installing "Conda" does not require superuser privileges.

```bash
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh
```

Accept the terms of the User Agreement and confirm the application of changes to the user environment configuration file, `~/.bashrc`.

Close the terminal and open it again for the changes to the user environment to take effect.

add additional repositories
```bash
# configure the necessary channels 
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority strict
```

### Prepare the `mutect` Conda environment
```bash
# create a new environment
conda create -n mutect python=3.13 -y
conda activate mutect

# install
conda install samtools bcftools htslib google-cloud-sdk -y

# Matplotlib for PRE/POST HTML reports.
conda install conda-forge::matplotlib-base -y

conda install star gatk4 -y
# gatk4 installs its Java runtime dependency.

# Install these optional tools for the features you plan to use:
# conda install hisat2       # targeted realignment
# conda install bwa-mem2     # normal DNA alignment
# conda install pysam fastqc # full UMI analysis

conda deactivate
```

In the event of conflicts between versions of the software being installed, identify the package(s) causing the issue and install them directly onto your system, following the method recommended by the manufacturer. Typically, this simply involves downloading and extracting the executable files, then adding the path to them to an environment variable `PATH`

### Prepare the optional `vep` Conda environment

```bash
# create a new environment
conda create -n vep -y
conda activate vep

# install
conda install 'ensembl-vep=116.3' -y

conda deactivate
```

## Reference preparation

Use the same reference assembly, contig names, and coordinate system across the FASTA, BAMs, and annotation files. UCSC and Ensembl resources can use different contig names for the same assembly.

Here we use human genome GRCh38/hg38. For this version of the genome, we provide all the necessary links to the data files.

Prepare the resources for the stages you plan to run. The environment checker and Stage 0 validate optional paths whenever the corresponding variables are set. See the [tumor-only walkthrough](#tumor-only-from-fastq-to-vcf) for the minimal configuration.

**Download reference files**

Some reference data is stored in a Google Cloud bucket. You can access it using the Google Cloud SDK; however, you will first need to [create a Google Cloud account](https://docs.cloud.google.com/docs/get-started). A free trial is typically available. Registration may require identity verification and/or a bank card check.
If you do not have an accessible Google Cloud account, ask someone else who has an active account to download the files listed below and provide them to you.

Replace `project_id` with the identifier of your active personal or corporate Google Cloud project.

See [official documentation here](https://docs.cloud.google.com/sdk/gcloud/reference/auth/login) and third-party step-by-step guide [here](https://gethandback.com/guides/gcloud-auth-login-no-browser/).

```bash
# add account to gsutil
gcloud init
gcloud auth login --no-launch-browser
```

Download the following files.
* Reference genome fasta
* Reference gene annotation (GTF)

```bash
cd ~/ref/hg38_ensembl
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

Use utility gsutil from Google Cloud SDK to download:
* For optional realignment, somatic data source from gatk's tool `Funcotator`
* Germline variant source (gnomad) from gatk
* Panel of normals from GATK (1000 Genomes Project)

```bash
gsutil -u project_id cp gs://broad-public-datasets/funcotator/funcotator_dataSources.v1.8.hg38.20230908s.tar.gz .

gsutil -u project_id cp gs://gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz .

gsutil -u project_id cp gs://gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz .

```

**Prepare and index files**

```bash
conda activate mutect
cd ~/ref/hg38_ensembl

gunzip hg38.fa.gz
samtools faidx hg38.fa
gatk CreateSequenceDictionary -R hg38.fa
gunzip hg38.ensGene.gtf.gz

tabix -p vcf af-only-gnomad.hg38.vcf.gz
tabix -p vcf 1000g_pon.hg38.vcf.gz
```

### Patch the Funcotator data sources for HISAT2 realignment

Use the GRCh38 somatic bundle `funcotator_dataSources.v1.8.hg38.20230908s.tar.gz` downloaded above. The patch removes the affected `GABARAP-204` and `APOL3-215` transcripts from the bundle's GENCODE v43 GTF to work around the 5′ UTR annotation error. The script keeps the original bundle, creates a separate `.PATCHED` copy under `ref_base`, rebuilds the GTF index, and offers to update `FUNCOTATOR_SOURCES` in `rna-mutect.env`. Allow space for the copy under `~/tmp` and for the resulting bundle under `ref_base`. Run this before preparing the dataset with Stage 0. If the bundle is already unpacked, skip `tar`. If the `.PATCHED` directory already exists, check the configured path and reuse it. [GATK issue #6345](https://github.com/broadinstitute/gatk/issues/6345)

```bash
conda activate mutect
cd "$HOME/work/mod-rna-mutect"
source ./rna-mutect.env
tar -xzf "$ref_base/funcotator_dataSources.v1.8.hg38.20230908s.tar.gz" -C "$ref_base"
./tools/apply_funcotator_gencode_v43_patch.sh "$ref_base/funcotator_dataSources.v1.8.hg38.20230908s"
```

Confirm that `FUNCOTATOR_SOURCES` points to the resulting `.PATCHED` directory. Stage 0 records the path in `pipeline.env` for Stages 2 and 3.

### Prepare GENCODE v50 for the coding BED and VEP GTF

Download the comprehensive **CHR** GTF for GRCh38. Use the same source file to prepare the indexed `VEP_GTF` for Stage 5 and the merged `CDS_BED` for Stage 4. The BED recipe uses CDS records from protein-coding genes on chr1–chr22, chrX and chrY. It converts GTF coordinates to zero-based BED and merges overlaps so each coding base is counted once. Run this with `bedtools`, `bgzip`, and `tabix` available. To add BEDTools to the active `mutect` environment, run `conda install bedtools`. [GENCODE Human Release 50](https://www.gencodegenes.org/human/release_50.html)

```bash
(
    set -euo pipefail
    cd "$HOME/ref/hg38_ensembl"
    mkdir -p "$HOME/tmp"
    wget -c https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/gencode.v50.annotation.gtf.gz

    gzip -dc gencode.v50.annotation.gtf.gz |
        awk '!/^#/' |
        LC_ALL=C sort -T "$HOME/tmp" -t $'\t' -k1,1 -k4,4n -k5,5n |
        bgzip -c > gencode.v50.gtf.gz
    tabix -p gff gencode.v50.gtf.gz

    gzip -dc gencode.v50.annotation.gtf.gz |
        awk -F '\t' 'BEGIN { OFS="\t" }
            $3 == "CDS" && $9 ~ /gene_type "protein_coding"/ &&
            $1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/ { print $1, $4-1, $5 }' |
        LC_ALL=C sort -T "$HOME/tmp" -k1,1V -k2,2n |
        bedtools merge -i - > gencode.v50.GRCh38.protein_coding.CDS.merged.bed
)
```

Set `VEP_GTF` to `gencode.v50.gtf.gz` and keep its `.tbi` alongside it. Set `CDS_BED` to the merged BED. These are the filenames in the supplied env.

### Download the optional REDIportal RNA-editing catalog

On the download page, select **Annotated positions**, **Homo sapiens**, **hg38**, and **v3.0**. Use **Get Link** or **Direct Download** and save the gzip export as `REDIportal_mask_hg38_v3.txt.gz` in the reference directory. The converter accepts the compressed table directly. To inspect an unpacked copy, run `gzip -dk REDIportal_mask_hg38_v3.txt.gz`. Use the converter command in the Stage 4 section to produce `REDIportal_mask_hg38_v3.cds.bed.gz` for `RNA_EDITING_BED`. [REDIportal downloads](https://rediportal.cloud.ba.infn.it/atlas/download.html) · [Stage 4 mask conversion](#stage-4--compare-tumor-rna-before-and-after-treatment)

### Download and unpack the Ensembl VEP cache

Stage 6 requires the indexed GRCh38 cache. Stage 5 can also use it when `VEP_GTF` is empty. The commands below match `VEP_CACHE_VERSION=116` and VEP 116.x. Allow space for both the archive and its extracted files. [Ensembl cache documentation](https://static.ensembl.org/info/docs/tools/vep/script/vep_cache.html)

```bash
cd "$HOME/ref/hg38_ensembl"
mkdir -p vep_cache
wget -c https://ftp.ensembl.org/pub/release-116/variation/indexed_vep_cache/homo_sapiens_vep_116_GRCh38.tar.gz
tar -xzf homo_sapiens_vep_116_GRCh38.tar.gz -C vep_cache
test -s vep_cache/homo_sapiens/116_GRCh38/info.txt
```

Set `VEP_CACHE_DIR` to the `vep_cache` directory that contains `homo_sapiens/`.

### Build alignment indexes

The human HISAT2 index build below uses `--ss` and `--exon`. The HISAT2 manual estimates about 200 GB of RAM for this graph index build. You can build it on another host and transfer the finished index. Running with an existing index has separate memory requirements. Set `HISAT2_INDEX` to the resulting prefix, such as `$ref_base/hisat2_index/hg38`. [HISAT2 manual](https://github.com/DaehwanKimLab/hisat2/blob/master/MANUAL.markdown)

```bash
# Build the HISAT2 index if you plan to enable realignment
conda activate mutect
cd "$HOME/ref/hg38_ensembl"
mkdir -p hisat2_index
# 1. extract splice sites and exons from the GTF
hisat2_extract_splice_sites.py hg38.ensGene.gtf > hg38.ss
hisat2_extract_exons.py hg38.ensGene.gtf > hg38.exon

# 2. Build the index
# (replace "-p 8" with the number of processor cores available on your host)
hisat2-build -p 8 --ss hg38.ss --exon hg38.exon hg38.fa ./hisat2_index/hg38
```

Stage 0 builds the STAR index if needed. To align normal DNA FASTQs, build a BWA index for the chosen aligner. [Prepare a matched-normal DNA BAM](#prepare-a-matched-normal-dna-bam)


## Configure and run

Set executable paths and the reference base directory in `rna-mutect-local.env`. The main `rna-mutect.env` reads that file from the project directory. When launching from another directory, export `RNA_MUTECT_BASE` with the absolute path to the project. For scripts that accept `--env FILE`, use it to select a different configuration. Export `dir_in` (input FASTQs), `dir_work` (one working root per dataset) and, optionally, `dir_out` (final VCFs). Samples sharing a working root use the same reference, read-length setting, and duplicate-handling configuration.

The standalone `rna-mutect-check.sh` takes no arguments. The checker and Stage 0 use the same checks for configured data paths, runtime options and software versions. The checker prints the version report and can run before dataset directories are set. Stage 0 also validates representative FASTQs, measures read length, and builds the matching STAR index when needed.

The optional `ensembl_vep` command can invoke a separate Conda environment, for example `conda run --name vep vep`. Stage 0 invokes the configured command with `--help` to check it and record its release in `versions.txt`. Stages 5 and 6 use this command for VEP annotation. [Ensembl VEP options](https://static.ensembl.org/info/docs/tools/vep/script/vep_options.html)

### Tumor-only from FASTQ to VCF

1. In `rna-mutect-local.env`, set `ref_base` to the directory containing your GRCh38 files. Activate the `mutect` Conda environment for the commands below. Set `ensembl_vep=""` for this run.
2. In `rna-mutect.env`, verify `REFERENCE_FASTA`, `REFERENCE_GTF`, `STAR_INDEX_PREFIX`, `PON_VCF`, and `GERMLINE_VCF`. The default filenames use `hg38.fa`, `hg38.ensGene.gtf`, `1000g_pon.hg38.vcf.gz`, and `af-only-gnomad.hg38.vcf.gz`. Keep `hg38.fa.fai`, `hg38.dict`, and the two VCF `.tbi` indexes alongside the corresponding files. The reference preparation section shows how to create them. `STAR_INDEX_PREFIX` is the path before the read length, such as `$ref_base/STAR_index_`. Stage 0 needs a readable index for the measured length or a readable `REFERENCE_GTF` and write access to the index parent directory so it can build one.
3. For a first run using MarkDuplicates without realignment, keep `UMI_MODE=off` and both `stage2_hisat2_realign=NO` and `stage3_hisat2_realign=NO`. The default `DEDUP_MODE=auto` then selects MarkDuplicates. Set `FUNCOTATOR_SOURCES`, `HISAT2_INDEX`, `CDS_BED`, `RNA_EDITING_BED`, `VEP_GTF`, and `VEP_CACHE_DIR` to `""` for this run. Supply one pair of gzip-compressed tumor RNA FASTQs with matching read names and order.

Replace the example paths and filenames below with yours. Use a fresh `dir_work` for the dataset. The input directory must already exist. Stages 0–2 can create the working and output directories if the parent path is writable. Leave `dir_out` empty to keep the call files under `dir_work`.

```bash
(
    set -eo pipefail
    cd "$HOME/work/mod-rna-mutect"
    conda activate mutect
    export RNA_MUTECT_BASE="$PWD"
    export dir_in=/data/fastq dir_work=/data/work/tumor-only dir_out=/data/results/tumor-only
    sample=SAMPLE01
    r1=sample01_R1.fastq.gz
    r2=sample01_R2.fastq.gz

    ./rna-mutect-check.sh
    # Stage 0 runs once per dataset and takes FASTQ names without a sample ID.
    ./0_prepare_pipeline.sh --env rna-mutect.env "$r1" "$r2"
    ./1_run_rna_bam.sh --env rna-mutect.env "$sample" "$r1" "$r2"
    ./2_run_rna_mutect.sh --env rna-mutect.env --filter "$sample"

    calls="${dir_out:-$dir_work}/$sample/stage2"
    bcftools query -l "$calls/final.vcf.gz"
    bcftools view -H "$calls/final.vcf.gz" | wc -l
    bcftools view -H -f PASS "$calls/filtered.vcf.gz" | wc -l
)
```

Stage 0 writes `pipeline.env` and `versions.txt` in `dir_work`. Check the Stage 1 BAMs under `dir_work/SAMPLE01/stage1/`. Stage 2 writes `final.vcf.gz`, its `.tbi` index, and its `.stats` file. The `--filter` option also writes `filtered.vcf.gz` and its index and filtering statistics. The last three commands print the VCF sample name, raw record count, and `PASS` record count. A successful run can have zero calls. Repeat Stages 1 and 2 for each additional tumor sample that shares the dataset settings.

### Stage 0 · Prepare the dataset

- Pass a representative gzip FASTQ filename from `dir_in`. `ReadLength` is the maximum among the first 100 records in each supplied FASTQ, or all available records for a shorter file.
- Stage 0 validates the host configuration, representative FASTQs, shared reference resources and the programs needed by the configured RNA workflow. It reuses a complete STAR index with `sjdbOverhang=ReadLength-1`. If the index is missing or incomplete, Stage 0 checks that it can write to the parent directory of `STAR_INDEX_PREFIX` and builds the index automatically. The index builder can also run directly as `./index_ref_STAR.sh rna-mutect.env 150`.
- UMI analysis defaults to `off`. To enable it, configure `UMI_DETECT` and `UMI_DETECT_ENV` once and pass `--umi-mode fast` or `--umi-mode full` with both representative mates. `--dedup-mode auto` uses UMI deduplication when the report provides a supported pattern and otherwise uses MarkDuplicates. `mark` always selects MarkDuplicates. `umi` requires an enabled analysis and a supported pattern. The two options override the host defaults for the dataset.
- Stage 0 publishes `umi-detect.env`, `pipeline.env`, and `versions.txt` in `dir_work`. After success, it removes temporary files and keeps its log and any UMI reports under `dir_work/.stage0/`. Failed attempts keep their files for troubleshooting until a successful run. A repeat invocation reuses `pipeline.env` if the recorded STAR index is complete. Use a fresh `dir_work` to prepare the dataset with different shared reference or deduplication settings. Directory locks serialize concurrent preparation and index builds and are released when their work finishes.

### Stage 1 · Prepare the RNA BAMs

For every sample, pass its ID and both gzip FASTQ filenames relative to `dir_in`. Stage 1 reads the shared `dir_work/pipeline.env` and aligns the paired reads with STAR. It then flags duplicate fragments with MarkDuplicates or deduplicates by position and UMI with `umi-tools-rs`, before running SplitNCigarReads. It writes indexed `SAMPLE_ID.split.bam` and `SAMPLE_ID.presplit.bam` under `dir_work/SAMPLE_ID/stage1/`.

### Stage 2 · Call tumor-only variants

Stage 2 calls tumor-only variants. It takes the same sample ID, reads the BAMs from the sample's `stage1/` directory, and uses the shared `dir_work/pipeline.env`. Set `stage2_hisat2_realign=YES` in `rna-mutect.env` to realign tumor reads at candidate sites and run Mutect2 again. The default is `NO`. Add `--filter` to write a separate `filtered.vcf.gz` with its index and filtering statistics.

### Stage 3 · Call variants with a matched normal

Supply the test sample's ID from Stage 1 and a coordinate-sorted, indexed matched-normal DNA BAM (WES or WGS) aligned to the same reference. `--normal-sample-name` must match the only distinct read-group `SM` value in that BAM. Set `stage3_hisat2_realign=YES` in `rna-mutect.env` to realign tumor and normal reads at candidate sites and run Mutect2 again. The default is `NO`. When realignment is enabled, use a normal BAM with intact paired reads for FASTQ recovery.

```bash
./3_run_matched_normal.sh --env rna-mutect.env \
    --normal-bam /data/normal.bam --normal-sample-name NORMAL SAMPLE01
```

Stage 3 validates the normal BAM and writes the pair's calls to its own `stage3/` directory. It uses the test sample's stage 1 BAMs and the shared `dir_work/pipeline.env`. Stage 3 can run independently of stage 2.

#### Prepare a matched-normal DNA BAM

Use `prepare_wes_bam.sh` for paired-end normal DNA FASTQs from WES or WGS. It runs independently of RNA Stages 0–2. Make BWA-MEM2, samtools, and GATK available on `PATH`. Keep the shared reference and working directory in `rna-mutect.env`. Configure normal DNA preparation in `wes.env`, which both tools load from their script directory by default. Use `--wes-env FILE` to select a different DNA config. Build the DNA index once from the same `REFERENCE_FASTA` used for RNA.

```bash
./index_ref_BWA.sh --wes-env wes.env rna-mutect.env
```

The index builder and WES preparation use the same `WES_BWA_INDEX` prefix, which is `${ref_base}/BWA_index` in the supplied `wes.env`. Leave `WES_BWA_INDEX` empty to use `REFERENCE_FASTA`. The builder checks write access to the directory containing that prefix before building. Set `WES_ALIGNER=bwa` for BWA-MEM instead of BWA-MEM2. Use a separate prefix for each aligner or reference. A repeat build reuses a complete index.

Set `WES_DIR_IN` to the directory containing the normal DNA FASTQs, or leave it empty to use `dir_in`.

```bash
./prepare_wes_bam.sh --env rna-mutect.env --wes-env wes.env --threads 12 \
    NORMAL normal_R1.fastq.gz normal_R2.fastq.gz
```

The utility aligns to the full reference, sorts by coordinate, removes DNA duplicates, and writes `dir_work/NORMAL/wes/NORMAL.wes.bam` with its index, duplicate metrics, and a log. Use that BAM with `--normal-bam` and pass `--normal-sample-name NORMAL` to Stage 3. During realignment, Stage 3 excludes flagged duplicates in both inputs before FASTQ conversion. For optional base-quality recalibration, configure one or more indexed known-sites VCFs in the Bash array `WES_KNOWN_SITES` and use `--bqsr`. When interpreting Stage 3 calls with a WES normal, consider both the capture targets and measured normal DNA coverage.

### When to use targeted HISAT2 realignment

Enable realignment to reproduce the original workflow or to check candidates whose support may depend on alignment, such as indels near splice junctions. After the first Mutect2 call, HISAT2 realigns read pairs that overlap candidate intervals built from the discovery VCF. Those intervals include the VCF anchor base for indels. A second Mutect2 call re-evaluates the candidate intervals. Stage 2 realigns tumor reads. Stage 3 realigns tumor and matched-normal reads. If the normal has no reads overlapping the candidate intervals after duplicate filtering, the targeted call uses the original normal BAM. Start with the default `NO` for exploratory calling, and use `FilterMutectCalls` before interpreting either call set. [Original modern-rna-mutect workflow](https://github.com/seq2c/modern-rna-mutect)

`SAM2FASTQ_check_unbalanced_pairs=YES` checks each selected BAM for reads with missing mates before `SamToFastq`. If any are found, the stage logs the sample and number of affected reads, then uses `LENIENT` for that conversion. Picard omits those reads from the paired FASTQs. With `NO`, `SamToFastq` runs with its default validation and the precheck is skipped.

#### Test results

- Both `YES` and `NO` completed in Stages 2 and 3 on real BAMs in a targeted chr17 test. In a separate Stage 3 comparison on GRCh38 `chr17:7,000,000–9,500,000`, the fork and the original produced identical VCF records for tumor RNA and matched-normal WGS, with 393 records before and 55 after realignment.
- In a broader chr17 comparison of HCC1395 tumor RNA and HCC1395BL normal WGS, 358,360 bases within SEQC2 high-confidence regions had at least 20× depth in both samples (MAPQ ≥30, base quality ≥20). Both modes recovered the two benchmark SNVs. Using discovery-VCF intervals, realignment reduced `PASS` alleles absent from the benchmark from 82 to 31. Unmatched indels went from 58 to 2, SNVs from 24 to 28, and MNVs from 0 to 1. The evaluated regions contained zero benchmark indels, so indel sensitivity remains unmeasured. The rerun reused the original discovery VCF and no-realignment baseline, and used `LENIENT` for three normal reads without mates. [SEQC2 benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532138/)

### Stage 4 · Compare tumor RNA before and after treatment

Run Stage 1 and tumor-only Stage 2 for each biopsy. Set `dir_work` to the existing dataset directory containing `pipeline.env` and the sample subdirectories. For each sample, keep `stage1/complete`, the indexed `stage1/SAMPLE_ID.presplit.bam`, and the Stage 2 VCF with its `.tbi` index and `.stats` file. Stage 4 reads those files from `dir_work`, including when Stage 2 also published copies to `dir_out`. Stage 2 `--filter` is optional.

In `rna-mutect.env`, set `CDS_BED` to the merged coding-region BED for the same reference. If you cleared it for the minimal tumor-only walkthrough, restore it before running Stage 4. Set `RNA_EDITING_BED` to the prepared mask if you want to exclude catalogued RNA-editing sites. [Prepare the coding BED](#prepare-gencode-v50-for-the-coding-bed-and-vep-gtf) · [Get the REDIportal catalog](#download-the-optional-rediportal-rna-editing-catalog)

Save the pair list as a tab-separated `pairs.tsv` with the following header. Use the exact sample IDs from Stages 1 and 2. Each patient needs one `PRE` and one `POST` sample.

```tsv
sample_id	person_id	status
SAMPLE_PRE	PATIENT01	PRE
SAMPLE_POST	PATIENT01	POST
```

```bash
cd "$HOME/work/mod-rna-mutect"
conda activate mutect
export RNA_MUTECT_BASE="$PWD"
export dir_work=/data/work/your-dataset
./4_run_tumor_paired.sh --env rna-mutect.env --pairs pairs.tsv --person-id PATIENT01
```

Replace `/data/work/your-dataset` with the path used for Stages 0–2. Run from the project directory with Python 3, `samtools`, `bcftools`, and GATK available. Use an absolute path for `--pairs` if the TSV is elsewhere. Omit `--person-id` to analyze the cohort. Leave it in place to process only that patient's two samples.

Results are under `dir_work/stage4/selected/PATIENT01/` for a single patient or `dir_work/stage4/cohort/` for the cohort. Each run contains `paired_summary.tsv` and the per-patient results under `pairs/`. Stages 4–6 stop if their target output directory already exists. Before retrying, move the previous output directory to a new name to retain its log and results.

- Stage 4 reuses Stage 2 filtered calls when available and otherwise runs FilterMutectCalls from the raw VCF and its matching `.stats`. When Stage 2 realigned reads, Stage 4 filters the discovery VCF so that sample-specific HISAT2 intervals do not determine which sites can be compared.
- For each pair, Stage 4 writes PRE, POST, and shared callable CDS BEDs from the pre-split BAMs. `CALLABLE_DP` is the minimum depth in each sample at a coding position. `MIN_MAPQ` and `MIN_BASEQ` set the minimum mapping and base qualities for coverage and allele support. Stage 5 and the paired mode of Stage 6 use the resulting Stage 4 reports. Set `RNA_EDITING_BED` to an optional catalog of known RNA-editing positions in BED format on the same reference. Masking starts in Stage 4, which removes these positions from the candidate set and callable territory of both samples. [REDIportal](https://rediportal.cloud.ba.infn.it/atlas/download.html)
- `paired_variants.tsv` contains the union of coding candidates passing filters in either sample, with PASS flags, coverage eligibility, depth, alternate-read count, and allele fraction in both samples. Use `PASS_PRE_ONLY`, `PASS_POST_ONLY`, and `PASS_BOTH` to compare detection within shared callable territory. `NOT_SHARED_CALLABLE` marks candidates outside that territory. Pileup reports exact anchor support for SNVs and simple indels. Indels shifted within repeats and complex alleles can require local review. A one-sided PASS call describes detection in the two samples and does not establish acquisition or loss of the mutation.
- `paired_summary.tsv` reports coding SNV candidate density in each biopsy and its POST-minus-PRE difference using the same callable denominator. Density is `NA` if the shared territory is empty. These are RNA-derived tumor-only candidates. Clinical response and the tumor-cell fraction require separate measurements.

To build the optional mask from a REDIportal export, run from the project directory with the same FASTA and coding BED as Stage 4. The shell wrapper `tools/prepare_rna_editing_bed.sh` accepts the same arguments as the Python module.

```bash
python3 -m tools.prepare_rna_editing_bed /path/to/REDIportal_mask_hg38_v3.txt.gz \
    --reference /path/to/hg38.fa \
    --cds-bed /path/to/coding_regions.bed \
    --output /path/to/REDIportal_mask_hg38_v3.cds.bed.gz
```

The converter excludes sites whose reported reference base disagrees with the FASTA and reports how many were excluded. It converts the remaining coding positions to zero-based BED intervals and writes them in FASTA index order. Set `RNA_EDITING_BED` to the resulting file.

### Stage 5 · Annotate PRE/POST SNVs with VEP

Stage 5 takes the Stage 4 `paired_summary.tsv` and each selected patient's `paired_variants.tsv`. It annotates each distinct SNV allele once with VEP and joins the transcript consequences back to the PRE/POST evidence. The paired summary counts only candidates that pass filters in the sample being counted and fall in the shared callable territory.

For Stages 5 and 6, run from the project directory in the `mutect` environment and keep `dir_work` set to the intended results directory. Install VEP in the `vep` environment and set `ensembl_vep="conda run --name vep vep"` in `rna-mutect-local.env`. Restore this setting if you cleared it for the minimal tumor-only walkthrough. Both stages use `REFERENCE_FASTA` and its `.fai` from the main configuration. Use the same FASTA as the upstream analysis.

Stage 5 uses `VEP_GTF` when set. Use a coordinate-sorted, bgzip-compressed GTF with a tabix `.tbi` index and prefer the GENCODE release corresponding to `CDS_BED`. With an empty `VEP_GTF`, Stage 5 uses `VEP_CACHE_DIR` and the cache release selected by the installed VEP for `VEP_ASSEMBLY`. [Prepare the VEP GTF](#prepare-gencode-v50-for-the-coding-bed-and-vep-gtf) · [Install the VEP cache](#download-and-unpack-the-ensembl-vep-cache)

```bash
./5_run_rna_vep.sh --env rna-mutect.env --person-id PATIENT01
```

With `--person-id`, the default input is `dir_work/stage4/selected/PATIENT01/`. Omit it to read `dir_work/stage4/cohort/`. To annotate one patient from a Stage 4 cohort, pass `--person-id PATIENT01 --stage4-dir "$dir_work/stage4/cohort"`. `--stage4-dir` must point to the run directory containing `paired_summary.tsv` and `pairs/`. It can point to a different working root. Results still go under the current `dir_work/stage5/selected/PATIENT01/` or `dir_work/stage5/cohort/`. Use `--threads N` to set the number of VEP workers.

With VEP 116.3 and the GENCODE v50 GTF, `vep_annotations.tsv_warnings.txt` may list ignored `UTR` and `start_codon` features. Check `stage5.log` for the completion message and `paired_nonsynonymous_summary.tsv` for the result.

| Output | Contents |
| --- | --- |
| `paired_nonsynonymous_summary.tsv` | PRE and POST counts and densities per shared callable megabase, plus the POST-minus-PRE difference. |
| `vep_annotations.tsv` | Raw VEP annotations for the distinct input SNVs. |
| `pairs/PATIENT01/annotated_snvs.tsv` | One row per candidate allele with paired read evidence and flags for protein-coding and nonsynonymous annotations. |
| `pairs/PATIENT01/transcript_consequences.tsv` | VEP consequence rows with transcript identifiers and paired read evidence. |
| `pairs/PATIENT01/gene_summary.tsv` | Per-gene counts of nonsynonymous candidate alleles in PRE, POST, and both. |

A candidate counts as nonsynonymous if VEP reports a missense, stop-gain, stop-loss, start-loss, or protein-altering consequence in at least one protein-coding transcript. Stage 5 counts each qualifying SNV once per sample in the paired summary and once per affected gene in the gene table. It reuses the shared callable coding territory from Stage 4 and reports candidates without a protein-coding transcript annotation separately. The transcript table retains Stage 4 PASS flags and read support for both time points. A VEP consequence describes predicted molecular impact. Clinical significance depends on evidence for the specific variant, tumor type, and treatment.

### Stage 6 · Extended VEP cache annotation

Use the VEP command configured for Stage 5. Unpack the Ensembl human cache under `VEP_CACHE_DIR` so that `homo_sapiens/116_GRCh38/info.txt` exists. `VEP_CACHE_VERSION` defaults to `116` and must match the installed VEP release, such as VEP 116.3 with cache 116. Stage 6 always uses the cache offline with the shared reference FASTA. You can set both `VEP_GTF` and `VEP_CACHE_DIR` in one `rna-mutect.env`. Stage 5 then uses the GTF and Stage 6 uses the cache. [Install the VEP cache](#download-and-unpack-the-ensembl-vep-cache)

| Scenario | Stage 6 input | Command |
| --- | --- | --- |
| Tumor-only | Stage 2 calls for one sample | `./6_run_vep_extended.sh --env rna-mutect.env --scenario tumor-only --sample-id SAMPLE01` |
| Matched-normal | Stage 3 calls for one tumor and its matched normal | `./6_run_vep_extended.sh --env rna-mutect.env --scenario matched-normal --sample-id SAMPLE01` |
| Tumor-paired-pre-post | Stage 4 candidate alleles with PRE and POST evidence | `./6_run_vep_extended.sh --env rna-mutect.env --scenario tumor-paired-pre-post --person-id PATIENT01` |

The paired mode runs directly from Stage 4. It resolves `--person-id` and `--stage4-dir` in the same way as Stage 5. For the VCF modes, `--sample-id` is the tumor sample ID. Stage 6 reads `dir_work/SAMPLE01/stage2/final.vcf.gz` or `dir_work/SAMPLE01/stage3/final.vcf.gz`. It reuses a complete filtered VCF from that directory or runs FilterMutectCalls using the raw VCF, its index, and its matching `.stats` file. These modes require `bcftools` and use GATK if filtering is needed. Stage 6 annotates sequence alleles, including SNVs and indels. Use `--threads N` to set the number of VEP workers.

Stage 6 writes `extended_variants.tsv`, `transcript_annotations.tsv`, and the raw `vep_extended.tsv`. Find VCF-mode reports under `dir_work/stage6/SCENARIO/SAMPLE01/` and paired reports under `dir_work/stage6/tumor-paired-pre-post/selected/PATIENT01/` or `dir_work/stage6/tumor-paired-pre-post/cohort/`. The variant table retains per-sample VCF depth, allele depth and allele fraction for Stage 2 or 3. For Stage 4 it retains PASS, coverage eligibility and read support for both time points. Join the variant and transcript tables by `variant_id` within the same run.

The report includes cache entries for known variants, ClinVar significance where available, population frequencies, MANE transcript tags, HGVS, protein domains, and SIFT and PolyPhen predictions. These fields summarize available cache annotations. Interpret them in the context of the disease, the specific allele and the strength of the evidence. [Ensembl VEP cache](https://static.ensembl.org/info/docs/tools/vep/script/vep_cache.html)

### Run paired Stages 4–6 in batch and generate HTML reports

Run [`run_pre_post_batch.sh`](run_pre_post_batch.sh) from the `mutect` environment. [Install Matplotlib](#prepare-the-mutect-conda-environment) and configure the Stage 4 coding BED and the Stage 6 VEP cache before the full run.

Pass the dataset work directory containing Stage 0's `pipeline.env` and the results of Stages 1 and 2, followed by a TSV with columns `sample_id`, `person_id`, and `status`. A ready pair has one `PRE` and one `POST` sample with a Stage 1 completion marker, a readable pre-split BAM and its index, and a Stage 2 Mutect2 VCF with its index and statistics for each sample. The batch prints the reason it skips each incomplete pair.

```bash
conda activate mutect
./run_pre_post_batch.sh /data/work/your-dataset pairs.tsv --dry-run
./run_pre_post_batch.sh /data/work/your-dataset pairs.tsv
```

Use `--dry-run` to check pair readiness without starting analysis. `--env FILE` selects the pipeline configuration, and `--threads N` sets the VEP worker count.

Each run creates a new directory under `DIR_WORK/pre-post-runs/` with these outputs.

- `report/index.html` is the cohort report.
- `report-by-patient/PERSON_ID/index.html` is the individual report.
- `pairs.tsv` records the pairs included in the run.
- `work/stage4/`, `work/stage5/`, and `work/stage6/` contain the stage outputs and logs.

Keep each report's `png/` directory beside its HTML file.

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
- With realignment enabled, Funcotator annotates discovery calls using the fork's hg38 settings. The discovery VCF defines the candidate intervals. HISAT2 realigns both mates from the pre-split RNA BAM and, if supplied, from the matched-normal BAM. The second Mutect2 call is restricted to the candidate intervals. A discovery VCF with zero variants completes successfully and becomes the final VCF.
- `final.vcf.gz`, `final.vcf.gz.tbi`, and `final.vcf.gz.stats` are written in either mode. The final VCF contains raw Mutect2 calls for downstream filtering, as in the upstream workflow. Stages 2 and 3 retain discovery and realignment files when those steps run. If `dir_out` is set, each stage publishes the three final files under `dir_out/SAMPLE_ID/stage2/` or `dir_out/SAMPLE_ID/stage3/`. Stage 2 also publishes the filtered VCF, its index, and filtering statistics when run with `--filter`.

Stages 1–3 keep their logs and work files in separate subdirectories under `dir_work/SAMPLE_ID/`. Stage 0 can be retried after a failure. Stages 1–3 check the files they produce and record operation failures in their logs. RNA BAM preparation omits BQSR, following modern-rna-mutect. The current variant-calling workflow also omits Mutect2 contamination estimation and read-orientation modeling.
Re-running stages 1–3 warns on stderr and in the new log, then clears that sample's stage directory before processing. WES preparation replaces the previous results only after the new BAM, index, and metrics have been validated. Stages 2 and 3 replace previously published results in `dir_out` after the new outputs have been validated.
