#!/bin/bash -l
# Subset SCO table to the common OG set (from R: common_ogs_vcf) and
# build per-lineage A-vs-B gene ID pair tables for codeml.

WORKDIR=/nesi/nobackup/ga02470/rnaseq_map/codeml
SCO=/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv
OGLIST="$WORKDIR/common_ogs_vcf_filtOG.txt"   # from writeLines(common_ogs_vcf, "ogs_common.txt") in R #6528

mkdir -p "$WORKDIR/pairs"
cd "$WORKDIR"

# ---- Step 1: subset SCO table to common OGs (keep header) ----

# FNR keeps the file number of records separate (aka it numbers both file from 1, 2, ..., x separately)
awk -v OFS='\t' 'NR==FNR{ogs[$1]; next} FNR==1 || ($1 in ogs)' "$OGLIST" "$SCO" > SCO_common.tsv
wc -l
# 6529 = 6528 ogs + 1 header


# ---- Step 2: extract A-vs-B gene ID pairs per lineage ----

cut -f1,2,3 SCO_common.tsv > AXG_SCO.tsv
cut -f1,4,5 SCO_common.tsv > AXP_SCO.tsv
cut -f1,6,7 SCO_common.tsv > AXI_WB_SCO.tsv

#head AXG_SCO.tsv
#Orthogroup      axg_A1  axg_A3_B
#OG0002866       chr01_A1-g2053.t1       chr04_B-g526.t1
#OG0002889       chr01_A1-g6611.t1       chr07_B-g9.t1
