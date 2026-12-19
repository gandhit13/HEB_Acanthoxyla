#!/bin/bash -e  
#SBATCH --job-name=orthofinder
#SBATCH --time=1-00:00:00
#SBATCH --mem=20G
#SBATCH --account=ga02470
#SBATCH --cpus-per-task=8
#SBATCH --output=log/%x.%j.out
#SBATCH --error=log/%x.%j.err

module purge && ml OrthoFinder/2.5.5-gimkl-2022a-Python-3.11.3 SeqKit/2.12.0
scripts="/nesi/project/ga02470/software/OrthoFinder/tools"
# input = protein fasta files for each hap

# Run Orthofinder 
cd /nesi/nobackup/ga02470/rnaseq_map/orthofinder
orthofinder -t ${SLURM_CPUS_PER_TASK} -f ./inputs/primary_transcripts_min50aa -o results
