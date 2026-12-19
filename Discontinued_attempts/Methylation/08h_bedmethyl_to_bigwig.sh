# takes ~10 min

module purge && ml modkit/0.5.0-GCC-12.3.0
cd /nesi/nobackup/ga02470/methylation/5_deeptools

INDIR="/nesi/nobackup/ga02470/methylation/4_bedmethyl"
chromsizes_A="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/haps/axi_A.genome" # from cut -f1,2 $fai | sort -k1,1
chromsizes_B="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/haps/axi_B1.genome"

modkit bedmethyl tobigwig \
  "$INDIR/axi_A_remap.CG.methyl.mincov3.maxcov30.ndel60.sorted.bed" \
  axi_A.bw --mod-code m -g "$chromsizes_A" --log axi_A_tobigwig.log

modkit bedmethyl tobigwig \
  "$INDIR/axi_B1_remap.CG.methyl.mincov3.maxcov30.ndel60.sorted.bed" \
  axi_B1.bw --mod-code m -g "$chromsizes_B" --log axi_B1_tobigwig.log

ls -lh axi_A.bw axi_B1.bw 
