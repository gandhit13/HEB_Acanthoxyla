cd /nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/tracks/repeat_density

for fa in ../../haps/*_softmasked.fasta ../../haps/*_softmasked.fa
do
    base=$(basename "$fa" | sed -E 's/_softmasked\.(fasta|fa)$//')

    # For axp: only process the nounloc versions, skip unloc entirely
    if [[ "$base" == axp_* && "$base" != *_nounloc ]]; then
        continue
    fi

    # chr/ 1Mb window beds are named without the _nounloc suffix
    chr_base=$(echo "$base" | sed 's/_nounloc$//')

    # Run python script to make bed3 of softmasked repeat sequences
    python softmask_to_bed_fixed.py "$fa" > ${base}.repeats.bed

    # calculates repeat density in 1Mb windows (chr windows made previously from .fasta.fai)
    bedtools coverage -a ../chr/${chr_base}_softmasked.1Mb.bed -b ${base}.repeats.bed > ${base}.repeat_density.tsv
done

# Outputs:

# axg_A1.repeat_density.tsv - summary per 1Mb windows
# cols are: chr win_start win_end no_of_repeat_intervals_in_win bp_repeats win_size percent_of_win_masked

    ##chr01_A1        0       1000000 840     706221  1000000 0.7062210
    ##chr01_A1        1000000 2000000 1569    601557  1000000 0.6015570
    ##chr01_A1        2000000 3000000 1082    510844  1000000 0.5108440

# axg_A1.repeats.bed - contains the repeat intervals from the softmasked file
    
    ##chr01_A1        0       16468
    ##chr01_A1        16477   17152
    ##chr01_A1        17323   40317
