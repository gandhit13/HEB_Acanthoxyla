#!/bin/bash -e
#SBATCH -J axxA1_vcf_filter
#SBATCH -t 2-00:00:00
#SBATCH --mem=20G
#SBATCH --cpus-per-task=4
#SBATCH -A ga02470

module purge && ml VCFtools/0.1.15-GCC-9.2.0-Perl-5.30.1 BCFtools/1.19-GCC-11.3.0

VCF="/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/all_samples_legs_noCLM.vcf.gz"
OUT="/nesi/nobackup/ga02470/rnaseq_map/bcftools_axxA1/vcf/filtered"
mkdir -p ${OUT}/stats

PRE1="all_samples_legs_noCLM_minDP10_maxDP200_miss80"
vcftools --gzvcf ${VCF} --remove-indels --min-alleles 2 --max-alleles 2 --minDP 10 --maxDP 200 --max-missing 0.2 --minQ 30 --recode --recode-INFO-all --out ${OUT}/${PRE1} && bgzip ${OUT}/${PRE1}.recode.vcf 
bcftools index -c ${OUT}/${PRE1}.recode.vcf.gz 
echo "Filter 1: $(bcftools view -H ${OUT}/${PRE1}.recode.vcf.gz | wc -l) variants" 
bcftools stats ${OUT}/${PRE1}.recode.vcf.gz > ${OUT}/stats/${PRE1}_stats.txt 
# 166,246 SNPs

PRE2="all_samples_legs_noCLM_minDP10_maxDP200_miss90"
vcftools --gzvcf ${VCF} --remove-indels --min-alleles 2 --max-alleles 2 --minDP 10 --maxDP 200 --max-missing 0.1 --minQ 30 --recode --recode-INFO-all --out ${OUT}/${PRE2} && bgzip ${OUT}/${PRE2}.recode.vcf 
bcftools index -c ${OUT}/${PRE2}.recode.vcf.gz 
echo "Filter 2: $(bcftools view -H ${OUT}/${PRE2}.recode.vcf.gz | wc -l) variants" 
bcftools stats ${OUT}/${PRE2}.recode.vcf.gz > ${OUT}/stats/${PRE2}_stats.txt 
grep "^SN" ${OUT}/stats/${PRE2}_stats.txt
# 285,896 SNPs

PRE3="all_samples_legs_noCLM_minDP5_maxDP200"
vcftools --gzvcf ${VCF} --remove-indels --min-alleles 2 --max-alleles 2 --minDP 5 --maxDP 200 --minQ 30 --recode --recode-INFO-all --out ${OUT}/${PRE3} && bgzip ${OUT}/${PRE3}.recode.vcf 
bcftools index -c ${OUT}/${PRE3}.recode.vcf.gz 
echo "Filter 3: $(bcftools view -H ${OUT}/${PRE3}.recode.vcf.gz | wc -l) variants" 
bcftools stats ${OUT}/${PRE3}.recode.vcf.gz > ${OUT}/stats/${PRE3}_stats.txt 
grep "^SN" ${OUT}/stats/${PRE3}_stats.txt
# 25,059,727 SNPs

PRE3="all_samples_legs_noCLM_minDP3_maxDP200_miss50"
vcftools --gzvcf ${VCF} --remove-indels --min-alleles 2 --max-alleles 2 --minDP 3 --maxDP 200 --minQ 30 --max-missing 0.5 --recode --recode-INFO-all --out ${OUT}/${PRE3} && bgzip ${OUT}/${PRE3}.recode.vcf 
bcftools index -c ${OUT}/${PRE3}.recode.vcf.gz 
echo "Filter 3: $(bcftools view -H ${OUT}/${PRE3}.recode.vcf.gz | wc -l) variants" 
bcftools stats ${OUT}/${PRE3}.recode.vcf.gz > ${OUT}/stats/${PRE3}_stats.txt 
grep "^SN" ${OUT}/stats/${PRE3}_stats.txt
# 248,160 SNPs
