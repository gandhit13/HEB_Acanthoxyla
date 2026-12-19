ml SAMtools/1.23.1-GCC-12.3.0
cd /nesi/nobackup/ga02470/rnaseq_map/codeml

declare -A HAPA=(
  [AXG]=/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axg_A1_AGcombined_NoUnloc.cds.fa
  [AXP]=/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axp_A1_AGcombined_NoUnloc.cds.fa
  [AXI]=/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axi_A_AGcombined_NoUnloc.cds.fa
)

declare -A HAPB=(
  [AXG]=/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axg_A3_B_AGcombined_NoUnloc.cds.fa
  [AXP]=/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axp_B_AGcombined_NoUnloc.cds.fa
  [AXI]=/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axi_B1_AGcombined_NoUnloc.cds.fa
)

declare -A SCO=(
  [AXG]=AXG_SCO.tsv
  [AXP]=AXP_SCO.tsv
  [AXI]=AXI_WB_SCO.tsv
)

for LIN in AXG AXP AXI; do
    echo "=== $LIN ==="
    hapA="${HAPA[$LIN]}"
    hapB="${HAPB[$LIN]}"
    sco="${SCO[$LIN]}"

    samtools faidx "$hapA"
    samtools faidx "$hapB"

    # pull the gene ID lists straight from your SCO table (skip header)
    tail -n +2 "$sco" | cut -f2 > "${LIN}_geneA_ids.txt"
    tail -n +2 "$sco" | cut -f3 > "${LIN}_geneB_ids.txt"

    # gives CDS for the orthogroups
    samtools faidx "$hapA" -r "${LIN}_geneA_ids.txt" > "${LIN}_A_extracted.fa"
    samtools faidx "$hapB" -r "${LIN}_geneB_ids.txt" > "${LIN}_B_extracted.fa"
done
