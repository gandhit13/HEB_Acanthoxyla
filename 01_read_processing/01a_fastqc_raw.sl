sbatch <<EOF
#!/bin/bash -e

#SBATCH -J fastqc
#SBATCH -t 04:00:00
#SBATCH --mem 30G
#SBATCH --cpus-per-task 8
#SBATCH --mail-user=gandhit@landcareresearch.co.nz
#SBATCH --mail-type=ALL
#SBATCH --output log/%x.%j.out
#SBATCH --error log/%x.%j.err
#SBATCH -A ga02470
#SBATCH --array=0-7

module purge && module load FastQC/0.12.1

DIRS=(
"/nesi/nobackup/ga02470/acanthoxyla/RNA_data/Lincoln_Genomics_Gemma_10_03_2025/L01/Demultiplex/L01"
"/nesi/nobackup/ga02470/acanthoxyla/RNA_data/Lincoln_Genomics_Gemma_10_03_2025/L02/Demultiplex/L02"
"/nesi/nobackup/ga02470/acanthoxyla/RNA_data/Lincoln_Genomics_Gemma_21_03_2025/V350313931/L01/Demultiplex/L01_Pool_3"
"/nesi/nobackup/ga02470/acanthoxyla/RNA_data/Lincoln_Genomics_Gemma_21_03_2025/V350313931/L02/Demultiplex/L02_Pool_4"
"/nesi/nobackup/ga02470/acanthoxyla/RNA_data/Lincoln_Genomics_Gemma_21_03_2025/V350313931/L03/Demultiplex/L03_Pool_5/"
"/nesi/nobackup/ga02470/acanthoxyla/RNA_data/Lincoln_Genomics_Gemma_21_03_2025/V350313931/L04/Demultiplex/L04_Pool_6"
"/nesi/nobackup/ga02470/acanthoxyla/RNA_data/Lincoln_Genomics_Gemma_11_04_2025/L02/Demultiplex/L02"
"/nesi/nobackup/ga02470/acanthoxyla/RNA_data/Lincoln_Genomics_Gemma_11_04_2025/L03/Demultiplex/L03"
)

READSDIR=${DIRS[$SLURM_ARRAY_TASK_ID]}
OUTDIR="/nesi/nobackup/ga02470/acanthoxyla/RNA_data/QC"
cd ${READSDIR}

fastqc -o ${OUTDIR} -t 8 *.fq.gz
EOF
