#  Extract exon sequences

module purge 
export PATH=/nesi/project/ga02470/software/last/bin:$PATH
module load gffread/0.12.7-GCC-12.3.0

# Convert GFF3 to GTF if needed
cd /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs
gffread -T -o axp_A1_AGcombined_NoUnloc.gtf axp_A1_AGcombined_NoUnloc.gff
gffread -T -o axp_B_AGcombined_NoUnloc.gtf axp_B_AGcombined_NoUnloc.gff

# Extract exon sequences per subgenome
gffread -g /nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axp_A1_softmasked.fasta -w axp.A1.exon.fa axp_A1_AGcombined_NoUnloc.gtf
gffread -g /nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axp_B_softmasked.fasta -w axp.B.exon.fa axp_B_AGcombined_NoUnloc.gtf

cd /nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axp/axp_db
# Build LAST databases
lastdb -uNEAR -R01 A1_db /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axp.A1.exon.fa
lastdb -uNEAR -R01 B_db /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axp.B.exon.fa

# Reciprocal alignments
CPU=8
lastal ./axp_db/A1_db -P$CPU -D10000000000 /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axp.B.exon.fa | last-map-probs -m 0.49 > A1.B.maf
lastal ./axp_db/B_db -P$CPU -D10000000000 /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axp.A1.exon.fa  | last-map-probs -m 0.49 > B.A1.maf
grep -c '^a' A1.B.maf # 24956
grep -c '^a' B.A1.maf # 26951

# Generate VCF file using EAGLE-RC scripts
module purge && ml Python
export PATH=/nesi/project/ga02470/software/eagle:/nesi/project/ga02470/software/eagle/scripts:$PATH

# Generate VCF in A coordinates (for reads mapped to A)
python /nesi/project/ga02470/software/eagle/scripts/homeolog_genotypes.py \
    -o A1.vs.B \
    -f exon \
    -g /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axp_A1_AGcombined_NoUnloc.gtf \
    A1.B.maf B.A1.maf

# Generate VCF in B1 coordinates (for reads mapped to B1)
python /nesi/project/ga02470/software/eagle/scripts/homeolog_genotypes.py \
    -o B.vs.A1 \
    -f exon \
    -g /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axp_B_AGcombined_NoUnloc.gtf \
    B.A1.maf A1.B.maf
