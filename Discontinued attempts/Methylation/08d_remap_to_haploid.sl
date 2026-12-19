#!/bin/bash -e

#SBATCH --job-name=axi_remap
#SBATCH --output=log/%x.%j.%a.out
#SBATCH --error=log/%x.%j.%a.err
#SBATCH --time=1-00:00:00
#SBATCH --mem=100G
#SBATCH --account=ga02470
#SBATCH --cpus-per-task=32
#SBATCH --array=0-1

module purge && ml minimap2/2.28-GCC-12.3.0 SAMtools/1.22-GCC-12.3.0 modkit/0.4.1-GCC-12.3.0

# array index 0 -> A reads mapped to A haplotype genome
# array index 1 -> B reads mapped to B1 haplotype genome
REF_FILES=(/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/haps/axi_A_softmasked.fa /nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/haps/axi_B1_softmasked.fa)
READ_FILES=(/nesi/nobackup/ga02470/methylation/2_split_by_sg/axi_A_reads_Q10.fastq /nesi/nobackup/ga02470/methylation/2_split_by_sg/axi_B_reads_Q10.fastq)
REF_PRES=(axi_A_remap axi_B1_remap)

ref="${REF_FILES[$SLURM_ARRAY_TASK_ID]}"
inreads="${READ_FILES[$SLURM_ARRAY_TASK_ID]}"
ref_pre="${REF_PRES[$SLURM_ARRAY_TASK_ID]}"

cd /nesi/nobackup/ga02470/methylation/3_remap_to_haploid

# Mapping reads to ref
minimap2 -ax map-ont --secondary=no -y -t ${SLURM_CPUS_PER_TASK} ${ref} ${inreads} | samtools sort -@8 -o ${ref_pre}.sorted.bam
samtools index -c ${ref_pre}.sorted.bam

# Filter supplementary aln
samtools view -@ 8 -h -F 2048 ${ref_pre}.sorted.bam | samtools sort -@ 8 -o ${ref_pre}.nosupp.sorted.bam

# Qualimap
/nesi/project/ga02470/software/QualiMap/qualimap_v2.3/qualimap bamqc -bam ${ref_pre}.sorted.bam -outdir qualimap_${ref_pre} -c --java-mem-size=100G
/nesi/project/ga02470/software/QualiMap/qualimap_v2.3/qualimap bamqc -bam ${ref_pre}.nosupp.sorted.bam -outdir qualimap_${ref_pre}.nosupp -c --java-mem-size=100G

# Modkit methylation summary
modkit summary ${ref_pre}.sorted.bam > modkit_${ref_pre}.sorted.txt
modkit summary ${ref_pre}.nosupp.sorted.bam > modkit_${ref_pre}.nosupp.sorted.txt


