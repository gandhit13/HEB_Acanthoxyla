#!/bin/bash -e
#SBATCH --job-name=mafft
#SBATCH --account=ga02470
#SBATCH --mem=8G
#SBATCH --time=1-12:00:00
#SBATCH --output=log/%x.%j.out
#SBATCH --error=log/%x.%j.err

OUTDIR=/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_2000bp
module purge && ml MAFFT/7.505-gimkl-2022a-with-extensions

for LIN in AXG AXP AXI; do
    mkdir -p "$OUTDIR/aligned/$LIN"

    for pair_fasta in "$OUTDIR/pairs_fasta/$LIN"/*.fasta; do
        og=$(basename "$pair_fasta" .fasta)
        out="$OUTDIR/aligned/$LIN/${og}_aligned.fasta"

        mafft --auto --thread 1 "$pair_fasta" > "$out" 2>/dev/null
    done

    n_pairs=$(ls "$OUTDIR/pairs_fasta/$LIN"/*.fasta | wc -l)
    n_aligned=$(ls "$OUTDIR/aligned/$LIN"/*.fasta 2>/dev/null | wc -l)
    echo "$LIN: $n_pairs pairs -> $n_aligned aligned"
done
