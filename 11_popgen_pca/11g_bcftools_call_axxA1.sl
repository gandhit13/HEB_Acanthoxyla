#!/bin/bash -e
#SBATCH -J bcftools_axxAref
#SBATCH -t 3-00:00:00
#SBATCH --mem=40G
#SBATCH --cpus-per-task=8
#SBATCH --output log/%x.%j.out
#SBATCH --error  log/%x.%j.err
#SBATCH -A ga02470

module purge && ml BCFtools/1.22-GCC-12.3.0 SAMtools/1.22-GCC-12.3.0

REF="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axx_A1_softmasked.fasta"
BAM_DIR="/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/bam"
OUT_DIR="/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1"
LINEAGE="all_samples"

mkdir -p ${OUT_DIR}/bcf ${OUT_DIR}/vcf log

# Check BAMs
ls ${BAM_DIR}/*.final.bam 2>/dev/null || { echo "No BAMs found"; exit 1; }
BAM_LIST=$(ls ${BAM_DIR}/*.final.bam)
N_BAMS=$(echo "${BAM_LIST}" | wc -l)
echo "BAMs found: ${N_BAMS}"

# Step 1: mpileup
## annotate the vcf - here we add allelic depth (AD), genotype depth (DP) and strand bias (SP)
bcftools mpileup -O b -o ${OUT_DIR}/bcf/${LINEAGE}_raw.bcf -f ${REF} --annotate AD,DP,SP --min-BQ 20 --threads ${SLURM_CPUS_PER_TASK} ${BAM_LIST}

# Step 2: call
## calling with ploidy 2
## -f -  adds per-sample genotype quality and probability fields, helpful when filtering before PCA
bcftools call --multiallelic-caller --variants-only --ploidy 2 -f GQ,GP -O z -o ${OUT_DIR}/vcf/${LINEAGE}_raw.vcf.gz ${OUT_DIR}/bcf/${LINEAGE}_raw.bcf
bcftools index -c ${OUT_DIR}/vcf/${LINEAGE}_raw.vcf.gz

# Count the n of raw variants called
RAW=$(bcftools view -H ${OUT_DIR}/vcf/${LINEAGE}_raw.vcf.gz | wc -l) 
echo "Raw variants: ${RAW}" #44,652,182 SNPs

# Step 3: stats
bcftools stats ${OUT_DIR}/vcf/${LINEAGE}_raw.vcf.gz > ${OUT_DIR}/vcf/${LINEAGE}_raw_stats.txt
grep "^SN" ${OUT_DIR}/vcf/${LINEAGE}_raw_stats.txt #pulls the summary numbers lnies
grep "TSTV"  ${OUT_DIR}/vcf/${LINEAGE}_raw_stats.txt #pulls the transition/transversion ratio line
