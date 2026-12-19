#--------------------------------------------------------------------------------
# NOTES:
## Template script shown for AXP, but the same script was applied for AXI and AXG
## for AXG: mapped all reads to A1 B haps
## for AXI: mapped all reads to A B2 haps
#--------------------------------------------------------------------------------

#!/bin/bash -e
#SBATCH -J axp.star
#SBATCH -t 2-00:00:00
#SBATCH --mem=50G
#SBATCH --cpus-per-task 8
#SBATCH --output log/%x.%j.out
#SBATCH --error log/%x.%j.err
#SBATCH -A ga02470 

module purge && ml STAR/2.7.10b-GCC-11.3.0-alpha SAMtools/1.22-GCC-12.3.0
FQ_DIR="/nesi/nobackup/ga02470/acanthoxyla/RNA_data/filtered_reads"
FA_DIR="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps"
ANNOT_DIR="/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined"
INDEX_BASE="/nesi/nobackup/ga02470/rnaseq_map/star_index"

# modified below for each lineage
LINEAGE="axp" 
LINEAGE2="AXP" #in caps because RNA-seq files have lineage names in caps
HAPS="A1 A2 B"
MAP_BASE="/nesi/nobackup/ga02470/rnaseq_map/${LINEAGE}"
mkdir -p ${MAP_BASE}

# Index genome

cd ${INDEX_BASE}
for HAP in ${HAPS}; do
    STAR --runMode genomeGenerate --genomeDir ${LINEAGE}_${HAP} --genomeFastaFiles ${FA_DIR}/${LINEAGE}_${HAP}_softmasked.fasta \
        --sjdbGTFfile ${ANNOT_DIR}/${LINEAGE}/${LINEAGE}_${HAP}_annevo_gemoma_combined.gtf \
        --runThreadN ${SLURM_CPUS_PER_TASK} --limitGenomeGenerateRAM 45000000000
done

# Map RNA-seq reads with STAR
# note: some of the files are named *-AX*_1.fq.gz and some are *_AX*_1.fq.gz 

cd ${MAP_BASE}
for R1 in ${FQ_DIR}/*${LINEAGE2}-*_1_val_1.fq.gz; do
    BASE=$(basename ${R1} _1_val_1.fq.gz)
    R2=${FQ_DIR}/${BASE}_2_val_2.fq.gz

    for HAP in ${HAPS}; do
        echo "Mapping ${BASE} to ${LINEAGE}_${HAP}"

        # Skip if BAM already exists
        if [[ ! -f ${BASE}_to_${LINEAGE}_${HAP}_Aligned.sortedByCoord.out.bam ]]; then
            STAR --genomeDir ${INDEX_BASE}/${LINEAGE}_${HAP} \
                 --runMode alignReads \
                 --readFilesCommand zcat \
                 --readFilesIn ${R1} ${R2} \
                 --runThreadN ${SLURM_CPUS_PER_TASK} \
                 --outSAMtype BAM SortedByCoordinate \
                 --outFileNamePrefix ${BASE}_to_${LINEAGE}_${HAP}_ \
                 --limitBAMsortRAM 55119791709

            samtools index -c ${BASE}_to_${LINEAGE}_${HAP}_Aligned.sortedByCoord.out.bam
        else
            echo "BAM for ${BASE}_${HAP} already exists. Skipping."
        fi
    done
done


