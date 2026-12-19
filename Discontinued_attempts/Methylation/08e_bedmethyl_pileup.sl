#!/bin/bash -e

#SBATCH --job-name=pileup
#SBATCH --output=log/%x.%j.out
#SBATCH --error=log/%x.%j.err
#SBATCH --time=05:00:00
#SBATCH --mem=20G
#SBATCH --account=ga02470
#SBATCH --cpus-per-task=8
#SBATCH --mail-user gandhit@landcareresearch.co.nz
#SBATCH --mail-type=ALL

module purge && ml modkit/0.5.0-GCC-12.3.0 SAMtools/1.23.1-GCC-12.3.0

refA="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/haps/axi_A_softmasked.fa"
refB1="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/haps/axi_B1_softmasked.fa"

inbam1="/nesi/nobackup/ga02470/methylation/3_remap_to_haploid/axi_A_remap.nosupp.sorted.bam"
inbam2="/nesi/nobackup/ga02470/methylation/3_remap_to_haploid/axi_B1_remap.nosupp.sorted.bam"

pre1="axi_A_remap"
pre2="axi_B1_remap"

cd /nesi/nobackup/ga02470/methylation/4_bedmethyl

# index modBAMs
samtools index -@ 16 -c ${inbam1}
samtools index -@ 16 -c ${inbam2}

# modkit pileup to get bedMethyl
modkit pileup ${inbam1} ${pre1}.CG.bed --cpg --only-tabs --ref ${refA} -t 8
awk '$4 == "m"' ${pre1}.CG.bed > ${pre1}.CG.methyl.bed

modkit pileup ${inbam2} ${pre2}.CG.bed --cpg --only-tabs --ref ${refB1} -t 8
awk '$4 == "m"' ${pre2}.CG.bed > ${pre2}.CG.methyl.bed

# Global methylation
awk '{mod+=$12; can+=$13} END {print "Global methylation = " 100*mod/(mod+can) "%"}' ${pre1}.CG.methyl.bed
awk '{mod+=$12; can+=$13} END {print "Global methylation = " 100*mod/(mod+can) "%"}' ${pre2}.CG.methyl.bed


#---------- FILTER BEDMETHYL FOR COVERAGE PER CpG SITE AND DELETIONS AT CpG SITES ---------------------

cd /nesi/nobackup/ga02470/methylation/4_bedmethyl

#------ Min cov 5, max cov 30, Ndel < 0.60

awk '$10 >= 5 && $10 <= 30 && ($15 / ($10+$15+$16+$17+$18)) < 0.6' \
  axi_A_remap.CG.methyl.bed > axi_A_remap.CG.methyl.mincov5.maxcov30.ndel60.bed

awk '$10 >= 5 && $10 <= 30 && ($15 / ($10+$15+$16+$17+$18)) < 0.6' \
  axi_B1_remap.CG.methyl.bed > axi_B1_remap.CG.methyl.mincov5.maxcov30.ndel60.bed

wc -l axi_A_remap.CG.methyl.bed axi_A_remap.CG.methyl.mincov5.maxcov30.ndel60.bed
wc -l axi_B1_remap.CG.methyl.bed axi_B1_remap.CG.methyl.mincov5.maxcov30.ndel60.bed

#  185,801,495 axi_A_remap.CG.methyl.bed
#   49,466,570 axi_A_remap.CG.methyl.mincov5.maxcov30.ndel60.bed
#  177,318,571 axi_B1_remap.CG.methyl.bed
#  123,549,793 axi_B1_remap.CG.methyl.mincov5.maxcov30.ndel60.bed


#------ Min cov 3, max cov 30, Ndel < 0.60

awk '$10 >= 3 && $10 <= 30 && ($15 / ($10+$15+$16+$17+$18)) < 0.6' \
  axi_A_remap.CG.methyl.bed > axi_A_remap.CG.methyl.mincov3.maxcov30.ndel60.bed

awk '$10 >= 3 && $10 <= 30 && ($15 / ($10+$15+$16+$17+$18)) < 0.6' \
  axi_B1_remap.CG.methyl.bed > axi_B1_remap.CG.methyl.mincov3.maxcov30.ndel60.bed

wc -l axi_A_remap.CG.methyl.bed axi_A_remap.CG.methyl.mincov3.maxcov30.ndel60.bed
wc -l axi_B1_remap.CG.methyl.bed axi_B1_remap.CG.methyl.mincov3.maxcov30.ndel60.bed

#  185,801,495 axi_A_remap.CG.methyl.bed
#  121,768,078 axi_A_remap.CG.methyl.mincov3.maxcov30.ndel60.bed
#  177,318,571 axi_B1_remap.CG.methyl.bed
#  159,688,013 axi_B1_remap.CG.methyl.mincov3.maxcov30.ndel60.bed

 
#------------ GLOBAL METHYLATION FROM FILTERED BEDMETHYL ------------------------

for f in *mincov5*
do
  echo -n "$f: "
  awk '{mod+=$12; can+=$13} END {print "Global methylation = " 100*mod/(mod+can) "%"}' $f
done

# axi_A_remap.CG.methyl.mincov5.maxcov30.ndel60.bed: Global methylation = 16.7549%
# axi_B1_remap.CG.methyl.mincov5.maxcov30.ndel60.bed: Global methylation = 17.4585%

 
for f in *mincov3*
do
  echo -n "$f: "
  awk '{mod+=$12; can+=$13} END {print "Global methylation = " 100*mod/(mod+can) "%"}' $f
done

# axi_A_remap.CG.methyl.mincov3.maxcov30.ndel60.bed: Global methylation = 17.1014%
# axi_B1_remap.CG.methyl.mincov3.maxcov30.ndel60.bed: Global methylation = 17.5625%

