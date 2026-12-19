#!/bin/bash -e

#SBATCH --job-name=tidk_haps
#SBATCH --account=ga02470
#SBATCH --cpus-per-task=4
#SBATCH --mem=2G
#SBATCH --time=1:00:00

module purge && module load Miniconda3
export PYTHONNOUSERSITE=1
source $(conda info --base)/etc/profile.d/conda.sh
conda activate /nesi/nobackup/ga02470/CondaEnv/tidk

FASTA_DIR="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps"
OUTDIR="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/windows1Mb/tidk"

mkdir -p "${OUTDIR}"

for FASTA in ${FASTA_DIR}/*softmasked.fasta
do
    PREFIX=$(basename "$FASTA" _softmasked.fasta)
    echo "Processing ${PREFIX}"

    tidk search \
        --string TTAGG \
        --window=1000000 \
        --output "${PREFIX}" \
        --dir "${OUTDIR}/${PREFIX}" \
        "$FASTA"
done

# Output:

#head axg_A1_telomeric_repeat_windows.tsv
#id      window  forward_repeat_number   reverse_repeat_number   telomeric_repeat
#chr01_A1        1000000 688     3875    TTAGG
#chr01_A1        2000000 558     675     TTAGG
#chr01_A1        3000000 508     520     TTAGG
#chr01_A1        4000000 585     698     TTAGG
