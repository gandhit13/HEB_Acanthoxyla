#-------------- I ran below script for 500 bp, 1000 bp, 2000 bp promoters --------------- 


#!/bin/bash -e
#SBATCH --job-name=gblocks_promoter
#SBATCH --account=ga02470
#SBATCH --array=1-3
#SBATCH --cpus-per-task=4
#SBATCH --mem=2G
#SBATCH --time=01:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=gandhit@landcareresearch.co.nz
#SBATCH --output=log/%x.%j.%a.out
#SBATCH --error=log/%x.%j.%a.err

# One array task per lineage: task 1 = AXG, task 2 = AXP, task 3 = AXI

set -uo pipefail 

LINEAGES=(AXG AXP AXI)
LINEAGE="${LINEAGES[$((SLURM_ARRAY_TASK_ID - 1))]}"

module purge && module load Miniforge3/25.3.1-0
export PYTHONNOUSERSITE=1
source $(conda info --base)/etc/profile.d/conda.sh
conda activate /nesi/project/ga02470/software/conda_envs/phylo 

WORKDIR=/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_1000bp
ALIGNED_DIR="$WORKDIR/aligned/$LINEAGE"
GBLOCKS_DIR="$WORKDIR/gblocks/$LINEAGE"
FAILED_LOG="$WORKDIR/gblocks/${LINEAGE}_gblocks_failed.log"

mkdir -p "$GBLOCKS_DIR" "$WORKDIR/log"

process_og () {
    local aln_fasta="$1"
    local og
    og=$(basename "$aln_fasta" _aligned.fasta)

    local final_gb="$GBLOCKS_DIR/${og}_promoter_gb.fas"
    if [[ -s "$final_gb" ]]; then
        return 0 
    fi

    # Gblocks on non-coding pairwise DNA alignment:
    # -t=d      : DNA, not codon — no reading frame to respect
    # -b1=2 -b2=2: both sequences must be non-gap at conserved/flank positions
    #              (with N=2 this is the only sensible value — there's no
    #              majority to require less than "both")
    # -b3=8     : allow up to 8 contiguous nonconserved positions (default;
    #             promoters have less block structure than coding regions,
    #             so no need to tighten this)
    # -b4=5     : shorter minimum block length than the codon version's b4=10
    #             — promoters don't have codon-length blocks to preserve
    # -b5=h     : allow half-gapped columns (i.e. 1 of 2 seqs gapped is kept)
    #             — this is the actual gap-tolerance lever; the old script's
    #             "-d=y" is not a real Gblocks flag and did nothing, so it's
    #             dropped here in favour of -b5=h
    # -e=-gb1   : output file suffix

    Gblocks "$aln_fasta" -t=d -b1=2 -b2=2 -b3=8 -b4=5 -b5=h -e=-gb1 >/dev/null 2>&1 || true

    local gblocks_out="${aln_fasta}-gb1.fa"
    if [[ -s "$gblocks_out" ]]; then
        sed '/^>/! s/ //g' "$gblocks_out" > "$final_gb"
        rm -f "${aln_fasta}-gb1.fa" "${aln_fasta}-gb1.html"
    else
        echo "  $og: Gblocks produced no output" >> "$FAILED_LOG"
        return 1
    fi
}

export -f process_og
export GBLOCKS_DIR FAILED_LOG

ls "$ALIGNED_DIR"/*_aligned.fasta | xargs -P "${SLURM_CPUS_PER_TASK:-8}" -I{} bash -c 'process_og "$@"' _ {}

n_done=$(ls "$GBLOCKS_DIR"/*_promoter_gb.fas 2>/dev/null | wc -l)
n_failed=$( [[ -f "$FAILED_LOG" ]] && wc -l < "$FAILED_LOG" || echo 0)
echo "Lineage $LINEAGE done: $n_done completed, $n_failed failed (see $FAILED_LOG)"






