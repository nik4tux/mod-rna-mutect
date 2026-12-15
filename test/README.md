# Test results

[Pipeline README](../README.md) · [Targeted HISAT2 realignment](../README.md#when-to-use-targeted-hisat2-realignment)

## Test environments

Recorded test versions include STAR 2.7.11b, GATK 4.6.2.0, samtools 1.24, HISAT2 2.2.3, and Ensembl VEP 116.3. The fork has also been exercised on synthetic inputs.

## Run the synthetic regressions

From the repository root, activate the project's Conda environment. The suite uses Python 3.11 or newer, samtools, and bcftools. It supplies test doubles for BWA, GATK, HISAT2, and VEP.

```bash
conda activate mutect2
python3 test/test_regressions.py
```

The suite creates synthetic reference, BAM, VCF, and FASTQ inputs in temporary directories under `/home/codexuser/tmp`. It checks multiallelic filtering in Stages 4 and 6, deletion anchors in Stages 2 and 3, the Stage 3 fallback when normal reads do not overlap the candidates, and WES BAM preservation after a mistyped FASTQ or a failed MarkDuplicates invocation.

## Historical upstream comparisons

Targeted comparisons on real data reported matching initial and final VCF records for tumor-only RNA-seq and for tumor RNA with matched-normal WES or WGS.

Both `YES` and `NO` completed in Stages 2 and 3 on real BAMs in a targeted chr17 test. In a separate Stage 3 comparison on GRCh38 `chr17:7,000,000–9,500,000`, the fork and the original produced identical VCF records for tumor RNA and matched-normal WGS, with 393 records before and 55 after realignment.

These comparisons used the earlier realignment implementation. The current fork builds intervals from the discovery VCF, including indel anchors. [Current interval handling](../README.md#when-to-use-targeted-hisat2-realignment)

## SEQC2 chr17 benchmark

In a separate chr17 comparison of HCC1395 tumor RNA and HCC1395BL normal WGS, 358,360 bases within SEQC2 high-confidence regions had at least 20× depth in both samples (MAPQ ≥30, base quality ≥20). Both modes recovered both benchmark SNVs.

| PASS calls absent from the benchmark | Without realignment | With realignment and discovery-VCF intervals |
| --- | ---: | ---: |
| All | 82 | 31 |
| SNVs | 24 | 28 |
| Indels | 58 | 2 |
| MNVs | 0 | 1 |

The evaluated regions contained zero benchmark indels, so this comparison does not measure indel sensitivity. The rerun reused the original discovery VCF and no-realignment baseline. Three normal reads without mates were handled with `LENIENT` validation. [SEQC2 benchmark](https://pmc.ncbi.nlm.nih.gov/articles/PMC8532138/)

## Run the upstream comparison

The [comparison script](compare_modern_rna_mutect.sh) expects the upstream checkout in a sibling directory named `modern-rna-mutect` and prepared BAMs in the layout defined in the script. It uses host-specific defaults. It sources `/home/Common/gatk4.env` and `$HOME/miniconda3/etc/profile.d/conda.sh` and activates `mutect` internally.

From the fork's root, inspect the options before starting. To limit a comparison to one region and case, pass `--region` and `--case`. By default the script uses the full configured reference and all supported cases.

```bash
./test/compare_modern_rna_mutect.sh --help
./test/compare_modern_rna_mutect.sh \
    --data-dir "$HOME/work/mutect_test_data" \
    --case rna-matched-wes --region chr17:7000000-9500000
```

The script writes logs and summaries that compare sorted VCF records and normalized allele keys at the initial and final calling steps. Use `--samtofastq-lenient` to apply LENIENT validation in both workflows if incomplete read pairs prevent conversion. The upstream comparison and the SEQC2 benchmark use different baselines.
