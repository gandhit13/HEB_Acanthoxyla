#!/bin/bash -e
#SBATCH -J star_axxA1
#SBATCH -t 5-00:00:00
#SBATCH --mem=100G
#SBATCH --cpus-per-task 8
#SBATCH --output log/%x.%j.out
#SBATCH --error  log/%x.%j.err
#SBATCH -A ga02470

module purge && ml STAR/2.7.10b-GCC-11.3.0-alpha SAMtools/1.22-GCC-12.3.0 picard/3.4.0-Java-21.0.5

FQ_DIR="/nesi/nobackup/ga02470/acanthoxyla/RNA_data/filtered_reads"
REF="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axx_A1_softmasked.fasta"
ANNOT="/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/axx/axx_A1_annevo_gemoma_combined.gtf"
INDEX_DIR="/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/star_index/axx_A1"
OUT_DIR="/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1"
BAM_DIR="${OUT_DIR}/bam"
VCF_DIR="${OUT_DIR}/vcf"

mkdir -p ${INDEX_DIR} ${BAM_DIR} ${VCF_DIR} ${OUT_DIR}/tmp log

# ── Step 1: Build STAR index for axx_A1 ──────────────────────────────────────
#echo "Building STAR index for axx_A1"
#STAR --runMode genomeGenerate \
 #    --genomeDir              ${INDEX_DIR} \
  #   --genomeFastaFiles       ${REF} \
  #   --sjdbGTFfile            ${ANNOT} \
  #   --runThreadN             ${SLURM_CPUS_PER_TASK} \
  #   --limitGenomeGenerateRAM 45000000000

# ── Step 2: Map + filter all samples ─────────────────────────────────────────
for R1 in ${FQ_DIR}/*_1_combined.fq.gz ${FQ_DIR}/*_1_val_1.fq.gz; do
    [ -f "${R1}" ] || continue

    if [[ "${R1}" == *"_1_combined.fq.gz" ]]; then
        R2="${R1/_1_combined.fq.gz/_2_combined.fq.gz}"
        SAMPLE=$(basename "${R1}" _1_combined.fq.gz)
    else
        R2="${R1/_1_val_1.fq.gz/_2_val_2.fq.gz}"
        SAMPLE=$(basename "${R1}" _1_val_1.fq.gz)
    fi

    [ -f "${R2}" ] || { echo "WARNING: R2 not found for ${SAMPLE}, skipping"; continue; }

    echo "=== Processing ${SAMPLE} ==="

    # (1) STAR mapping
    STAR --runThreadN            ${SLURM_CPUS_PER_TASK} \
         --genomeDir             ${INDEX_DIR} \
         --readFilesIn           ${R1} ${R2} \
         --readFilesCommand      zcat \
         --outSAMtype            BAM SortedByCoordinate \
         --outSAMattributes      NH HI AS NM MD \
         --outSAMstrandField     intronMotif \
         --outFilterIntronMotifs RemoveNoncanonical \
         --outFileNamePrefix     ${BAM_DIR}/${SAMPLE}_to_axxA1_ \
         --twopassMode           Basic \
         --outSAMattrRGline      ID:${SAMPLE} SM:${SAMPLE} PL:MGI

    BAM="${BAM_DIR}/${SAMPLE}_to_axxA1_Aligned.sortedByCoord.out.bam"

    # flagstat on raw BAM before filtering
    samtools flagstat ${BAM} > ${BAM_DIR}/${SAMPLE}.raw.flagstat.txt

    # (2) Keep uniquely mapped reads only (MAPQ 255 in STAR)
    samtools view -b -q 255 ${BAM} \
        -o ${BAM_DIR}/${SAMPLE}.uniq.bam

    samtools index -c ${BAM_DIR}/${SAMPLE}.uniq.bam

    # (3) Mark and remove duplicates with Picard — no CREATE_INDEX, use CSI instead
    picard MarkDuplicates \
        -I  ${BAM_DIR}/${SAMPLE}.uniq.bam \
        -O  ${BAM_DIR}/${SAMPLE}.final.bam \
        -M  ${BAM_DIR}/${SAMPLE}.dup_metrics.txt \
        --REMOVE_DUPLICATES true \
        --TMP_DIR ${OUT_DIR}/tmp

    # Index final BAM with CSI for large chromosomes
    samtools index -c ${BAM_DIR}/${SAMPLE}.final.bam

    # flagstat on final BAM
    samtools flagstat ${BAM_DIR}/${SAMPLE}.final.bam > ${BAM_DIR}/${SAMPLE}.final.flagstat.txt

    # (4) Remove intermediates
    rm ${BAM_DIR}/${SAMPLE}.uniq.bam \
       ${BAM_DIR}/${SAMPLE}.uniq.bam.csi \
       ${BAM_DIR}/${SAMPLE}_to_axxA1_Aligned.sortedByCoord.out.bam

    echo "Done ${SAMPLE}"
done

echo "All samples complete"
