cd /nesi/nobackup/ga02470/methylation/5_deeptools
ANNOT="/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs"

for f in *_genes_A.txt; do
  cat=${f%_genes_A.txt}
  grep -Fwf ${cat}_genes_A.txt "$ANNOT/axi_A_AGcombined_NoUnloc.genes.bed"  > ${cat}_A.bed
  grep -Fwf ${cat}_genes_B.txt "$ANNOT/axi_B1_AGcombined_NoUnloc.genes.bed" > ${cat}_B.bed
  echo "$cat:"; wc -l ${cat}_genes_A.txt ${cat}_A.bed ${cat}_genes_B.txt ${cat}_B.bed
done

# Output:
##head A_dominant_genes_A.txt
##chr01_A-g4738
##chr01_A-g525
