#!/bin/bash -e

#SBATCH --job-name=codeml_AvB
#SBATCH --account=ga02470
#SBATCH --array=1-3
#SBATCH --cpus-per-task=8
#SBATCH --mem=4G
#SBATCH --time=1:00:00
#SBATCH --output=/nesi/nobackup/ga02470/rnaseq_map/codeml/log/%x.%j.%a.out
#SBATCH --error=/nesi/nobackup/ga02470/rnaseq_map/codeml/log/%x.%j.%a.err

# One array task per lineage: task 1 = AXG, task 2 = AXP, task 3 = AXI.
# Within each task, OGs are processed in parallel across --cpus-per-task using xargs.
# Usage: sbatch 02_codeml_array.sh

set -uo pipefail   # not -e here: individual OG failures must not kill the whole task

LINEAGES=(AXG AXP AXI)
LINEAGE="${LINEAGES[$((SLURM_ARRAY_TASK_ID - 1))]}"

module purge && module load Miniforge3/25.3.1-0
export PYTHONNOUSERSITE=1
#conda create --prefix /nesi/project/ga02470/software/conda_envs/phylo -c bioconda -c conda-forge pal2nal gblocks -y
source $(conda info --base)/etc/profile.d/conda.sh
conda activate /nesi/project/ga02470/software/conda_envs/phylo
ml EMBOSS/6.6.0-gimkl-2020a MAFFT/7.487-gimkl-2020a-with-extensions PAML/4.10.7-GCC-12.3.0

WORKDIR=/nesi/nobackup/ga02470/rnaseq_map/codeml
PAIRS_DIR="$WORKDIR/pairs_fasta/$LINEAGE"
TRANSLATED_DIR="$WORKDIR/translated/$LINEAGE"
ALIGNED_DIR="$WORKDIR/aligned/$LINEAGE"
PAL2NAL_DIR="$WORKDIR/pal2nal/$LINEAGE"
GBLOCKS_DIR="$WORKDIR/gblocks/$LINEAGE"
CODEML_DIR="$WORKDIR/codeml_output/$LINEAGE"
CODEML_TEMPLATE="$WORKDIR/codeml.ctl"
FAILED_LOG="$WORKDIR/${LINEAGE}_failed.log"

mkdir -p "$TRANSLATED_DIR" "$ALIGNED_DIR" "$PAL2NAL_DIR" "$GBLOCKS_DIR" "$CODEML_DIR" "$WORKDIR/log"

# ---- function to process a single OG through the full chain ----
process_og () {
    # variables taken by the function: OG fasta files, OG name
    local pair_fasta="$1"
    local og
    og=$(basename "$pair_fasta" .fasta) 

    # create output file for each OG 
    local final_codeml_out="$CODEML_DIR/${og}_codeml_output.txt"
    if [[ -s "$final_codeml_out" ]]; then
        return 0   # already done, resume-safe
    fi

    # Translate sequences to protein using transeq
    local translated="$TRANSLATED_DIR/${og}_translated.fasta"
    # -trim Y removes all the 'X' and '*' characters during translation
    # -clean changes all STOP codongs to 'X' (unknown residue)
    transeq -sequence "$pair_fasta" -outseq "$translated" -trim Y -clean Y 2>/dev/null

    # Align translated sequences using MAFFT
    local aligned="$ALIGNED_DIR/${og}_translated_aligned.fasta"
    mafft --auto --thread 1 "$translated" > "$aligned" 2>/dev/null

    # Back-translate protein alignments to codon alignments using PAL2NAL
    # -gap removes cols with gaps and inframe stop codons
    local codon_aln="$PAL2NAL_DIR/${og}_codon_aligned.fasta"
    if ! pal2nal.pl "$aligned" "$pair_fasta" -output fasta -nogap > "$codon_aln" 2>/dev/null; then
        echo "  $og: pal2nal failed" >> "$FAILED_LOG"
        return 1
    fi

    # Refine MAFFT alignments with Gblocks using codon alignment files
    # -t=c: takes input codon alignment
    # -e=gb1: append -gb1 to output files
    # -b4=10: max length of conserved block = 10
    # -d=y: allows gaps in selected blocks
    # -b1=2: min seq for conserved position = 2
    # -b2=2: min seq for flank position = 2

    local gblocks_out="${codon_aln}-gb1.fa"
    local final_gb="$GBLOCKS_DIR/${og}_codon_aligned_gb.fas"
    Gblocks "$codon_aln" -t=c -e=-gb1 -b4=10 -d=y -b1=2 -b2=2 >/dev/null 2>&1 || true
    if [[ -s "$gblocks_out" ]]; then
        sed '/^>/! s/ //g' "$gblocks_out" > "$final_gb"
        rm -f "${codon_aln}-gb1.fa" "${codon_aln}-gb1.html" "${codon_aln}-gb1.ps"
    else
        echo "  $og: Gblocks produced no output" >> "$FAILED_LOG"
        return 1
    fi

    local ctl_file="$CODEML_DIR/${og}_codeml.ctl"
    cp "$CODEML_TEMPLATE" "$ctl_file"
    # adds codon alignment file to config
    sed -i "s|seqfile = .*|seqfile = $final_gb|" "$ctl_file"
    # adds outfile file name
    sed -i "s|outfile = .*|outfile = $final_codeml_out|" "$ctl_file"
    # one-ratio model to calculate dN/dS for the one branch connecting two sequences in the pairwise comparison
    sed -i "s|model = .*|model = 0  * pairwise, no tree needed|" "$ctl_file"

    if ! codeml "$ctl_file" >/dev/null 2>&1; then
        echo "$og: codeml failed" >> "$FAILED_LOG"
        return 1
    fi
}

export -f process_og
export CODEML_DIR TRANSLATED_DIR ALIGNED_DIR PAL2NAL_DIR GBLOCKS_DIR CODEML_TEMPLATE FAILED_LOG

# ---- fan out across OGs using all allocated CPUs ----
ls "$PAIRS_DIR"/*.fasta | xargs -P "${SLURM_CPUS_PER_TASK:-8}" -I{} bash -c 'process_og "$@"' _ {}

n_done=$(ls "$CODEML_DIR"/*_codeml_output.txt 2>/dev/null | wc -l)
n_failed=$( [[ -f "$FAILED_LOG" ]] && wc -l < "$FAILED_LOG" || echo 0)
echo "Lineage $LINEAGE done: $n_done completed, $n_failed failed (see $FAILED_LOG)" 
