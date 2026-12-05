#!/bin/bash
source ../rna-mutect.env

./prepare_rna_editing_bed.py \
  /home/Common/ref/hg38_ensembl/REDIportal_mask_hg38_v3.txt \
  --reference "$REFERENCE_FASTA" \
  --cds-bed "$CDS_BED" \
  --output /home/Common/ref/hg38_ensembl/REDIportal_mask_hg38_v3.cds.bed.gz
