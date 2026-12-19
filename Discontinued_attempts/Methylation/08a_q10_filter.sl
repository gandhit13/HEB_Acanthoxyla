#!/bin/bash -e

#SBATCH -J q10_ont
#SBATCH -t 1-12:00:00
#SBATCH --mem 30G
#SBATCH --cpus-per-task 4
#SBATCH --output log/%x.%A_%a.out
#SBATCH --error log/%x.%A_%a.err
#SBATCH -A ga02470
#SBATCH --array=0-2
#SBATCH --mail-user gandhit@landcareresearch.co.nz
#SBATCH --mail-type=ALL

module purge && module load nanofilt/2.6.0-gimkl-2020a-Python-3.8.2

cd /nesi/nobackup/ga02470/methylation/data

samples=(axg axi axp)
sample=${samples[$SLURM_ARRAY_TASK_ID]}

NanoFilt -l 1000 -q 10 "${sample}_modcalls_5mCG.fastq" | gzip > "${sample}_modcalls_5mCG_Q10.fastq.gz"



# ---- NANOSTATS ON FILTERED READS ----


#!/bin/bash -e

#SBATCH -J nanoplot
#SBATCH -t 1-00:00:00
#SBATCH -A ga02470
#SBATCH --mem 30G
#SBATCH --cpus-per-task 4
#SBATCH --output log/%x.%j.out
#SBATCH --error log/%x.%j.err
#SBATCH --mail-user gandhit@landcareresearch.co.nz
#SBATCH --mail-type=ALL

module purge
ml NanoPlot/1.43.0-foss-2023a-Python-3.11.6

OUTDIR="/nesi/nobackup/ga02470/methylation_trial/inputs"
cd ${OUTDIR}
mkdir -p ${OUTDIR}/nanoplot/raw
mkdir -p ${OUTDIR}/nanoplot/q10

NanoPlot --fastq axp_modcalls_5mCG.fastq -t ${SLURM_CPUS_PER_TASK} -o ${OUTDIR}/nanoplot/raw --N50
NanoPlot --fastq axp_modcalls_5mCG_Q10.fastq.gz -t ${SLURM_CPUS_PER_TASK} -o ${OUTDIR}/nanoplot/q10 --N50
