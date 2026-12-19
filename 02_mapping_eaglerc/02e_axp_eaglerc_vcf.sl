#!/bin/bash -e
#SBATCH -J axp_eagle
#SBATCH -t 1-00:00:00
#SBATCH --mem 12G
#SBATCH --cpus-per-task 8
#SBATCH --output log/%x.%j.out
#SBATCH --error  log/%x.%j.err
#SBATCH -A ga02470
#SBATCH --partition genoa

module purge && ml SAMtools/1.22-GCC-12.3.0 Python/3.11.6-foss-2023a
export PATH=/nesi/project/ga02470/software/eagle:/nesi/project/ga02470/software/eagle/scripts:$PATH

VCF_DIR="/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axp"
STAR_DIR="/nesi/nobackup/ga02470/rnaseq_map/axp/1_star"
OUT_DIR="/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axp/eagle_out"
A_REF="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axp_A1_softmasked.fasta"
B_REF="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axp_B_softmasked.fasta"

mkdir -p "${OUT_DIR}" log
 
for A_BAM in ${STAR_DIR}/*_to_axp_A1_Aligned.sortedByCoord.out.bam; do

    SAMPLE=$(basename "${A_BAM}" _to_axp_A1_Aligned.sortedByCoord.out.bam)
    B_BAM="${STAR_DIR}/${SAMPLE}_to_axp_B_Aligned.sortedByCoord.out.bam"

    echo "Processing sample ${SAMPLE}"

    # Reindex BAMs with CSI
    samtools index -c ${A_BAM}
    samtools index -c ${B_BAM}

    # (1) A1 classification
    eagle -t 8 -a ${A_BAM} -r ${A_REF} -v ${VCF_DIR}/A1.vs.B.gtf.vcf --splice --rc 1> ${OUT_DIR}/${SAMPLE}.A1.vs.B.txt 2> ${OUT_DIR}/${SAMPLE}.A1.vs.B.readinfo.txt

    eagle-rc --listonly -a ${A_BAM} -o ${OUT_DIR}/${SAMPLE}.A1.vs.B -v ${OUT_DIR}/${SAMPLE}.A1.vs.B.txt ${OUT_DIR}/${SAMPLE}.A1.vs.B.readinfo.txt > ${OUT_DIR}/${SAMPLE}.A1.vs.B.list

    # (2) B classification
    eagle -t 8 -a ${B_BAM} -r ${B_REF} -v ${VCF_DIR}/B.vs.A1.gtf.vcf --splice --rc 1> ${OUT_DIR}/${SAMPLE}.B.vs.A1.txt 2> ${OUT_DIR}/${SAMPLE}.B.vs.A1.readinfo.txt

    eagle-rc --listonly -a ${B_BAM} -o ${OUT_DIR}/${SAMPLE}.B.vs.A1 -v ${OUT_DIR}/${SAMPLE}.B.vs.A1.txt ${OUT_DIR}/${SAMPLE}.B.vs.A1.readinfo.txt > ${OUT_DIR}/${SAMPLE}.B.vs.A1.list

    # (3) Consensus classification
    python /nesi/project/ga02470/software/eagle/scripts/ref2_consensus.py --pe -u \
        -o ${OUT_DIR}/${SAMPLE} \
        -A ${OUT_DIR}/${SAMPLE}.A1.vs.B.list \
        -B ${OUT_DIR}/${SAMPLE}.B.vs.A1.list

    # (4) Subgenome-specific BAMs
    eagle-rc --refonly --readlist -a ${A_BAM} -o ${OUT_DIR}/${SAMPLE}.A1.ref ${OUT_DIR}/${SAMPLE}.chrA.list

    eagle-rc --refonly --readlist -a ${B_BAM} -o ${OUT_DIR}/${SAMPLE}.B.ref  ${OUT_DIR}/${SAMPLE}.chrB.list

    # (5) QC
    samtools flagstat ${OUT_DIR}/${SAMPLE}.A1.ref.ref.bam > ${OUT_DIR}/flagstat.${SAMPLE}.A1.ref.txt
    samtools stats    ${OUT_DIR}/${SAMPLE}.A1.ref.ref.bam > ${OUT_DIR}/stats.${SAMPLE}.A1.ref.txt
    samtools flagstat ${OUT_DIR}/${SAMPLE}.B.ref.ref.bam  > ${OUT_DIR}/flagstat.${SAMPLE}.B.ref.txt
    samtools stats    ${OUT_DIR}/${SAMPLE}.B.ref.ref.bam  > ${OUT_DIR}/stats.${SAMPLE}.B.ref.txt

done

echo "Done"
