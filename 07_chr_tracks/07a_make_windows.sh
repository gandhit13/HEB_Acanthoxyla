module purge && ml BEDTools/2.31.1-GCC-12.3.0
cd /nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/tracks/chr

for fai in ../../haps/*.fai
do
    base=$(basename "$fai" .fasta.fai)

    cut -f1,2 "$fai" > ${base}.sizes

    bedtools makewindows -g ${base}.sizes -w 1000000 > ${base}.1Mb.bed
done
 
# Outputs:
## axg_A1_softmasked.1Mb.bed

    #head axg_A1_softmasked.1Mb.bed
    #chr01_A1        0       1000000
    #chr01_A1        1000000 2000000
    #chr01_A1        2000000 3000000

## axg_A1_softmasked.sizes

    #head axg_A1_softmasked.sizes
    #chr01_A1        911732619
    #chr03_A1        373598253
    #chr05_A1        166068470
 
