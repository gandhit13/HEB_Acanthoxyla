cd /nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/tracks/gene_density

for gff in /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/*.gff
do
    hap=$(basename "$gff" | sed 's/_AGcombined_NoUnloc.*//')

    echo "$hap"

    awk '$3=="gene"' "$gff" > ${hap}.tmp.genes.gff3

    bedtools intersect \
        -a ../chr/${hap}_softmasked.1Mb.bed \
        -b ${hap}.tmp.genes.gff3 \
        -c \
        > ${hap}.gene_density.tsv

    rm ${hap}.tmp.genes.gff3
done

# Ouptuts:

## axg_A1.gene_density.tsv

    ##chr01_A1        0       1000000 18
    ##chr01_A1        1000000 2000000 21
    ##chr01_A1        2000000 3000000 17
