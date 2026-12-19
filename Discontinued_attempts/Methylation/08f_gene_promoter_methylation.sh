cd /nesi/nobackup/ga02470/methylation/5_gene_methylation
module purge && ml BEDTools/2.31.1-GCC-12.3.0

INDIR="/nesi/nobackup/ga02470/methylation/4_bedmethyl"
genesA="/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axi_A_AGcombined_NoUnloc.genes.bed"
genesB1="/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axi_B1_AGcombined_NoUnloc.genes.bed"

# sort bedmethyl file by chr (col1) and start coordinate (col2)
sort -k1,1 -k2,2n "$INDIR/axi_A_remap.CG.methyl.mincov3.maxcov30.ndel60.bed" > axi_A_remap.CG.methyl.mincov3.maxcov30.ndel60.sorted.bed
sort -k1,1 -k2,2n "$INDIR/axi_B1_remap.CG.methyl.mincov3.maxcov30.ndel60.bed" > axi_B1_remap.CG.methyl.mincov3.maxcov30.ndel60.sorted.bed
sort -k1,1 -k2,2n "$genesA" > axi.genesA.sorted.bed
sort -k1,1 -k2,2n "$genesB1" > axi.genesB1.sorted.bed

# sum Nmod = total methylated C calls across all CpG sites overlapping the genes
# sum Ncan = total unmethylated C calls across those same sites
# n_sites = how many CpG sites overlap the gene --> this will be used as QC filter to drop genes with few CpGs for the weighted methylation calculation later
# -null 0 option will preserve every gene from -a, even with zero overlapping CpGs
bedtools map -a axi.genesA.sorted.bed -b axi_A_remap.CG.methyl.mincov3.maxcov30.ndel60.sorted.bed -c 12,13,12 -o sum,sum,count -null 0 > axi_A_gene_methyl.mincov3.maxcov30.ndel60.bed
bedtools map -a axi.genesB1.sorted.bed -b axi_B1_remap.CG.methyl.mincov3.maxcov30.ndel60.sorted.bed -c 12,13,12 -o sum,sum,count -null 0 > axi_B1_gene_methyl.mincov3.maxcov30.ndel60.bed

wc -l axi_A_gene_methyl.bed axi_B1_gene_methyl.bed
head axi_A_gene_methyl.bed 
