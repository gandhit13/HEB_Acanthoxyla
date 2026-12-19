#!/bin/bash -e
#SBATCH -J featurecounts_eagleVCF
#SBATCH -t 00:20:00
#SBATCH --mem=1G
#SBATCH --cpus-per-task 4
#SBATCH --output log/%x.%j.out
#SBATCH --error  log/%x.%j.err
#SBATCH -A ga02470

module purge && ml Subread/2.0.7-GCC-12.3.0

ANNOT_DIR="/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs"
EAGLE_DIR="/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf"
OUT_DIR="/nesi/nobackup/ga02470/rnaseq_map/counts_eagleVCF/raw_counts"

mkdir -p ${OUT_DIR} log

# axg — A1, B
echo "Counting axg"
for HAP in A1 B; do
    featureCounts -p -T 4 -s 2 \
        -a ${ANNOT_DIR}/axg_${HAP}_AGcombined_NoUnloc.gtf \
        -t exon -g gene_id -B -C \
        -o ${OUT_DIR}/axg_${HAP}_eagleVCF_gene_counts.txt \
        ${EAGLE_DIR}/axg/eagle_out/*.${HAP}.ref.ref.bam
done

# axp — A1, B
echo "Counting axp"
for HAP in A1 B; do
    featureCounts -p -T 4 -s 2 \
        -a ${ANNOT_DIR}/axp_${HAP}_AGcombined_NoUnloc.gtf \
        -t exon -g gene_id -B -C \
        -o ${OUT_DIR}/axp_${HAP}_eagleVCF_gene_counts.txt \
        ${EAGLE_DIR}/axp/eagle_out/*.${HAP}.ref.ref.bam
done

# axi_WB — A, B1
echo "Counting axi_WB"
for HAP in A B1; do
    featureCounts -p -T 4 -s 2 \
        -a ${ANNOT_DIR}/axi_${HAP}_AGcombined_NoUnloc.gtf \
        -t exon -g gene_id -B -C \
        -o ${OUT_DIR}/axi_WB_${HAP}_eagleVCF_gene_counts.txt \
        ${EAGLE_DIR}/axi_WB/eagle_out/*.${HAP}.ref.ref.bam
done

# axi_PG — A, B1
echo "Counting axi_PG"
for HAP in A B1; do
    featureCounts -p -T 4 -s 2 \
        -a ${ANNOT_DIR}/axi_${HAP}_AGcombined_NoUnloc.gtf \
        -t exon -g gene_id -B -C \
        -o ${OUT_DIR}/axi_PG_${HAP}_eagleVCF_gene_counts.txt \
        ${EAGLE_DIR}/axi_PG/eagle_out/*.${HAP}.ref.ref.bam
done

