FASTA_DIR=/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/promoters_2000bp/cleaned
OUTDIR=/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_2000bp

ml SAMtools

declare -A HAPA=( [AXG]=axg_A1_2000bp.promoters.fa    [AXP]=axp_A1_2000bp.promoters.fa [AXI]=axi_A_2000bp.promoters.fa )
declare -A HAPB=( [AXG]=axg_B_2000bp.promoters.fa  [AXP]=axp_B_2000bp.promoters.fa  [AXI]=axi_B1_2000bp.promoters.fa )

for LIN in AXG AXP AXI; do
    # index promoter fasta 
    samtools faidx "${FASTA_DIR}/${HAPA[$LIN]}"
    samtools faidx "${FASTA_DIR}/${HAPB[$LIN]}"

    # extract SCO from promoter fasta
    samtools faidx "${FASTA_DIR}/${HAPA[$LIN]}" -r "${OUTDIR}/../${LIN}_promoter_geneA_ids.txt" > "${OUTDIR}/${LIN}_A_2000bp_promoter_extracted.fa"
    samtools faidx "${FASTA_DIR}/${HAPB[$LIN]}" -r "${OUTDIR}/../${LIN}_promoter_geneB_ids.txt" > "${OUTDIR}/${LIN}_B_2000bp_promoter_extracted.fa"
done

# Note: Extracted 6,528 promoters across lineage x haps 
