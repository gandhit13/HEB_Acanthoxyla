#!/bin/bash -e
#SBATCH -J eagle_axi_pg
#SBATCH -t 1-00:00:00
#SBATCH --mem 12G
#SBATCH --cpus-per-task 8
#SBATCH --output log/%x.%j.out
#SBATCH --error  log/%x.%j.err
#SBATCH -A ga02470
#SBATCH --partition genoa

module purge && ml SAMtools/1.22-GCC-12.3.0 Python/3.11.6-foss-2023a
export PATH=/nesi/project/ga02470/software/eagle:/nesi/project/ga02470/software/eagle/scripts:$PATH

VCF_DIR="/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axi_PG"
STAR_DIR="/nesi/nobackup/ga02470/rnaseq_map/axi/axi_PG_1_star"
OUT_DIR="/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axi_PG/eagle_out_2"
A_REF="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axi_A_softmasked.fasta"
B1_REF="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axi_B1_softmasked.fasta"

mkdir -p "${OUT_DIR}" log

for A_BAM in ${STAR_DIR}/*_to_axi_A_Aligned.sortedByCoord.out.bam; do

    SAMPLE=$(basename "${A_BAM}" _to_axi_A_Aligned.sortedByCoord.out.bam)
    B1_BAM="${STAR_DIR}/${SAMPLE}_to_axi_B1_Aligned.sortedByCoord.out.bam"

    echo "Processing sample ${SAMPLE}"

    # Reindex BAMs with CSI
    samtools index -c ${A_BAM}
    samtools index -c ${B1_BAM}

    # (1) A classification
    eagle -t 8 -a ${A_BAM} -r ${A_REF} -v ${VCF_DIR}/A.vs.B1.gtf.vcf --splice --rc 1> ${OUT_DIR}/${SAMPLE}.A.vs.B1.txt 2> ${OUT_DIR}/${SAMPLE}.A.vs.B1.readinfo.txt

    eagle-rc --listonly -a ${A_BAM} -o ${OUT_DIR}/${SAMPLE}.A.vs.B1 -v ${OUT_DIR}/${SAMPLE}.A.vs.B1.txt ${OUT_DIR}/${SAMPLE}.A.vs.B1.readinfo.txt > ${OUT_DIR}/${SAMPLE}.A.vs.B1.list

    # (2) B1 classification
    eagle -t 8 -a ${B1_BAM} -r ${B1_REF} -v ${VCF_DIR}/B1.vs.A.gtf.vcf --splice --rc 1> ${OUT_DIR}/${SAMPLE}.B1.vs.A.txt 2> ${OUT_DIR}/${SAMPLE}.B1.vs.A.readinfo.txt

    eagle-rc --listonly -a ${B1_BAM} -o ${OUT_DIR}/${SAMPLE}.B1.vs.A -v ${OUT_DIR}/${SAMPLE}.B1.vs.A.txt ${OUT_DIR}/${SAMPLE}.B1.vs.A.readinfo.txt > ${OUT_DIR}/${SAMPLE}.B1.vs.A.list

    # (3) Consensus classification
    python /nesi/project/ga02470/software/eagle/scripts/ref2_consensus.py --pe -u \
        -o ${OUT_DIR}/${SAMPLE} \
        -A ${OUT_DIR}/${SAMPLE}.A.vs.B1.list \
        -B ${OUT_DIR}/${SAMPLE}.B1.vs.A.list

    # (4) Subgenome-specific BAMs
    eagle-rc --refonly --readlist -a ${A_BAM}  -o ${OUT_DIR}/${SAMPLE}.A.ref  ${OUT_DIR}/${SAMPLE}.chrA.list

    eagle-rc --refonly --readlist -a ${B1_BAM} -o ${OUT_DIR}/${SAMPLE}.B1.ref ${OUT_DIR}/${SAMPLE}.chrB.list

    # (5) QC
    samtools flagstat ${OUT_DIR}/${SAMPLE}.A.ref.ref.bam  > ${OUT_DIR}/flagstat.${SAMPLE}.A.ref.txt
    samtools stats    ${OUT_DIR}/${SAMPLE}.A.ref.ref.bam  > ${OUT_DIR}/stats.${SAMPLE}.A.ref.txt
    samtools flagstat ${OUT_DIR}/${SAMPLE}.B1.ref.ref.bam > ${OUT_DIR}/flagstat.${SAMPLE}.B1.ref.txt
    samtools stats    ${OUT_DIR}/${SAMPLE}.B1.ref.ref.bam > ${OUT_DIR}/stats.${SAMPLE}.B1.ref.txt

done

echo "Done"
