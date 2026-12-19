cd /nesi/nobackup/ga02470/methylation/5_deeptools
module purge && module load Python/3.11.6-foss-2023a
source /nesi/project/ga02470/software/deeptools_env/bin/activate
export PYTHONNOUSERSITE=1

computeMatrix scale-regions -S axi_A.bw \
  -R A_dominant_A.bed B1_dominant_A.bed Nondominant_A.bed \
  -b 2000 -a 2000 --startLabel "5'" --endLabel "3'" \
  -o axi_A_allcat_matrix.gz --outFileNameMatrix axi_A_allcat_matrix.tab -p 4

computeMatrix scale-regions -S axi_B1.bw \
  -R A_dominant_B.bed B1_dominant_B.bed Nondominant_B.bed \
  -b 2000 -a 2000 --startLabel "5'" --endLabel "3'" \
  -o axi_B_allcat_matrix.gz --outFileNameMatrix axi_B_allcat_matrix.tab -p 4

plotProfile -m axi_A_allcat_matrix.gz -o axi_A_allcat_profile.png \
  --plotTitle "A haplotype mean methylation" \
  --startLabel "5'" --endLabel "3'" \
  --regionsLabel "A-dominant" "B-dominant" "Nondominant" --yMax 100

plotProfile -m axi_B_allcat_matrix.gz -o axi_B_allcat_profile.png \
  --plotTitle "B haplotype mean methylation" \
  --startLabel "5'" --endLabel "3'" \
  --regionsLabel "A-dominant" "B-dominant" "Nondominant" --yMax 100
 
