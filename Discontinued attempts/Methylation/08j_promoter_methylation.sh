cd /nesi/nobackup/ga02470/methylation/5_gene_methylation
module purge && ml BEDTools/2.31.1-GCC-12.3.0

PROMDIR="/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/promoters_2000bp"
INDIR="/nesi/nobackup/ga02470/methylation/4_bedmethyl"

# sort bedmethyl file by chr (col1) and start coordinate (col2)
sort -k1,1 -k2,2n "$PROMDIR/axi_A_AGcombined_NoUnloc.2000bp.promoters.bed"  > axi.promoterA.sorted.bed
sort -k1,1 -k2,2n "$PROMDIR/axi_B1_AGcombined_NoUnloc.2000bp.promoters.bed" > axi.promoterB1.sorted.bed


# sum Nmod = total methylated C calls across all CpG sites overlapping the genes
# sum Ncan = total unmethylated C calls across those same sites
# n_sites = how many CpG sites overlap the gene --> this will be used as QC filter to drop genes with few CpGs for the weighted methylation calculation later
# -null 0 option will preserve every gene from -a, even with zero overlapping CpGs
bedtools map -a axi.promoterA.sorted.bed \
  -b "$INDIR/axi_A_remap.CG.methyl.mincov3.maxcov30.ndel60.sorted.bed" \
  -c 12,13,12 -o sum,sum,count -null 0 > axi_A_promoter_methyl.mincov3.maxcov30.ndel60.bed

bedtools map -a axi.promoterB1.sorted.bed \
  -b "$INDIR/axi_B1_remap.CG.methyl.mincov3.maxcov30.ndel60.sorted.bed" \
  -c 12,13,12 -o sum,sum,count -null 0 > axi_B1_promoter_methyl.mincov3.maxcov30.ndel60.bed

wc -l axi_A_promoter_methyl.mincov3.maxcov30.ndel60.bed axi_B1_promoter_methyl.mincov3.maxcov30.ndel60.bed
 # 33403 axi_A_promoter_methyl.mincov3.maxcov30.ndel60.bed
 # 29754 axi_B1_promoter_methyl.mincov3.maxcov30.ndel60.bed
 # 63157 total
