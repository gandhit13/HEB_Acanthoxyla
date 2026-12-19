sbatch <<EOF
#!/bin/bash -e

#SBATCH -J trim
#SBATCH -t 12:00:00
#SBATCH --mem 30G
#SBATCH --cpus-per-task 4
#SBATCH --mail-user=gandhit@landcareresearch.co.nz
#SBATCH --mail-type=ALL
#SBATCH --output log/%x.%j.out
#SBATCH --error log/%x.%j.err
#SBATCH -A ga02470
#SBATCH --array=0-7

module purge && ml TrimGalore/0.6.10-gimkl-2022a-Python-3.11.3-Perl-5.34.1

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

DIR=${DIRS[$SLURM_ARRAY_TASK_ID]}
OUTDIR="/nesi/nobackup/ga02470/acanthoxyla/RNA_data/filtered_reads"

echo "processing $DIR"
for r1 in ${DIR}/*_1.fq.gz; do
    filename=$(basename $r1 _1.fq.gz)
    r2=${DIR}/${filename}_2.fq.gz
    if [[ -f $r2 ]]; then
        echo "Running trim_galore on $filename in $DIR"
        trim_galore --phred33 -q 30 --clip_R1 10 --clip_R2 10 --length 100 \
        --paired ${r1} ${r2} --output_dir ${OUTDIR}
    else
        echo "Missing pair for $r1, skipping."
    fi
done

mkdir -p ${OUTDIR}/reports
mv *report.txt ${OUTDIR}/reports

module purge && module load FastQC/0.12.1
mkdir -p ${OUTDIR}/fastqc
fastqc -o ${OUTDIR}/fastqc -t 8 ${OUTDIR}/*.fq.gz
EOF 
