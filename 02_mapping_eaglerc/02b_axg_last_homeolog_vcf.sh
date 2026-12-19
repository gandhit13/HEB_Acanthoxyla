#  Extract exon sequences

module purge 
export PATH=/nesi/project/ga02470/software/last/bin:$PATH
module load gffread/0.12.7-GCC-12.3.0

# Convert GFF3 to GTF if needed
cd /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs
gffread -T -o axg_A1_AGcombined_NoUnloc.gtf axg_A1_AGcombined_NoUnloc.gff
gffread -T -o axg_B_AGcombined_NoUnloc.gtf axg_B_AGcombined_NoUnloc.gff

# Extract exon sequences per subgenome
gffread -g /nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axg_A1_softmasked.fasta -w axg.A1.exon.fa axg_A1_AGcombined_NoUnloc.gtf
gffread -g /nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axg_B_softmasked.fasta -w axg.B.exon.fa axg_B_AGcombined_NoUnloc.gtf

cd /nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/axg/axg_db
# Build LAST databases
lastdb -uNEAR -R01 A1_db /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axg.A1.exon.fa
lastdb -uNEAR -R01 B_db /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axg.B.exon.fa

# Reciprocal alignments
CPU=8
lastal ./axg_db/A1_db -P$CPU -D10000000000 /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axg.B.exon.fa | last-map-probs -m 0.49 > A1.B.maf
lastal ./axg_db/B_db -P$CPU -D10000000000 /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axg.A1.exon.fa  | last-map-probs -m 0.49 > B.A1.maf
grep -c '^a' A1.B.maf
grep -c '^a' B.A1.maf

# Generate VCF file using EAGLE-RC scripts
module purge && ml Python
export PATH=/nesi/project/ga02470/software/eagle:/nesi/project/ga02470/software/eagle/scripts:$PATH

# Generate VCF in A coordinates (for reads mapped to A)
python /nesi/project/ga02470/software/eagle/scripts/homeolog_genotypes.py \
    -o A1.vs.B \
    -f exon \
    -g /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axg_A1_AGcombined_NoUnloc.gtf \
    A1.B.maf B.A1.maf

# Generate VCF in B1 coordinates (for reads mapped to B1)
python /nesi/project/ga02470/software/eagle/scripts/homeolog_genotypes.py \
    -o B.vs.A1 \
    -f exon \
    -g /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axg_B_AGcombined_NoUnloc.gtf \
    B.A1.maf A1.B.maf
