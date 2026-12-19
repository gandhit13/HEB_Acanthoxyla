#!/bin/bash -e
#SBATCH -J vcf_stats
#SBATCH -t 1-00:00:00
#SBATCH --mem=20G
#SBATCH --cpus-per-task=4
#SBATCH -A ga02470

module purge && ml VCFtools/0.1.17-GCC-12.3.0-Perl-5.38.2 BCFtools/1.22-GCC-12.3.0 vcflib/1.0.14-GCC-12.3.0

VCF="/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/all_samples_raw.vcf.gz"
OUT_DIR="/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/vcf_stats"
mkdir -p ${OUT_DIR}

# Random subsample ~100k variants for stats
# about ~44M variants in the VCF, so 44M x 0.003 ~ 132k variants which is enough for stats plots
bcftools view ${VCF} | vcfrandomsample -r 0.003 > ${OUT_DIR}/subset.vcf
bgzip ${OUT_DIR}/subset.vcf
bcftools index -c ${OUT_DIR}/subset.vcf.gz

SUBSET="${OUT_DIR}/subset.vcf.gz"
OUT="${OUT_DIR}/subset"

# Variant-level stats
## allele frequency for each variant
vcftools --gzvcf ${SUBSET} --freq2 --out ${OUT} --max-alleles 2
## mean depth per site
vcftools --gzvcf ${SUBSET} --site-mean-depth --out ${OUT}
## mean quality score per site
vcftools --gzvcf ${SUBSET} --site-quality --out ${OUT}
## proportion of missing data per site
vcftools --gzvcf ${SUBSET} --missing-site --out ${OUT}

# Individual-level stats
## mean coverage per individual
vcftools --gzvcf ${SUBSET} --depth --out ${OUT}
## missing data per individual
vcftools --gzvcf ${SUBSET} --missing-indv --out ${OUT}
## heterozygosity and inbreeding coefficient per individual
vcftools --gzvcf ${SUBSET} --het --out ${OUT}
