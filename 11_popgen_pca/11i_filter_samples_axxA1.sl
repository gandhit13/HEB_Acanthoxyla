#!/bin/bash -e
#SBATCH -J vcf_filter_samples
#SBATCH -t 1-00:00:00
#SBATCH --mem=20G
#SBATCH --cpus-per-task=4
#SBATCH -A ga02470

module purge && ml BCFtools/1.22-GCC-12.3.0 
VCF="/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/all_samples_raw.vcf.gz"
OUT="/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/"

# Get sample list from VCF
bcftools query -l ${VCF} > ${OUT}/all_samples.txt

# Identify samples to keep, and exclude CLM and any -O- (ovary) samples
grep -v "CLM" ${OUT}/all_samples.txt | grep -v "\-O\-" > ${OUT}/samples_keep.txt

echo "Total samples: $(wc -l < ${OUT}/all_samples.txt)"
echo "Samples to keep: $(wc -l < ${OUT}/samples_keep.txt)"
cat ${OUT}/samples_keep.txt

# Subset VCF to kept samples
bcftools view \
    --samples-file ${OUT}/samples_keep.txt \
    --threads ${SLURM_CPUS_PER_TASK} \
    -O z -o ${OUT}/all_samples_legs_noCLM.vcf.gz \
    ${VCF}

bcftools index -c ${OUT}/all_samples_legs_noCLM.vcf.gz

echo "No of variants: $(bcftools view -H ${OUT}/all_samples_legs_noCLM.vcf.gz | wc -l)"
