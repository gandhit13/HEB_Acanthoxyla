#  Extract exon sequences

module purge 
export PATH=/nesi/project/ga02470/software/last/bin:$PATH
module load gffread/0.12.7-GCC-12.3.0

# Convert GFF3 to GTF if needed
cd /nesi/nobackup/ga02470/rnaseq_map/eagle_vcf
gffread -T -o axi_A_AGcombined_NoUnloc.gtf axi_A_AGcombined_NoUnloc.gff
gffread -T -o axi_B1_AGcombined_NoUnloc.gtf axi_B1_AGcombined_NoUnloc.gff

# Extract exon sequences per subgenome
gffread -g /nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axi_A_softmasked.fasta -w axi.A.exon.fa axi_A_AGcombined_NoUnloc.gtf
gffread -g /nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/axi_B1_softmasked.fasta -w axi.B1.exon.fa axi_B1_AGcombined_NoUnloc.gtf

cd /nesi/nobackup/ga02470/rnaseq_map/eagle_vcf

# Build LAST databases
lastdb -uNEAR -R01 A_db  axi.A.exon.fa
lastdb -uNEAR -R01 B1_db axi.B1.exon.fa

# Reciprocal alignments
CPU=8
lastal A_db  -P$CPU -D10000000000 axi.B1.exon.fa | last-map-probs -m 0.49 > A.B1.maf
lastal B1_db -P$CPU -D10000000000 axi.A.exon.fa  | last-map-probs -m 0.49 > B1.A.maf
grep -c '^a' A.B1.maf
grep -c '^a' B1.A.maf


# Generate VCF file using EAGLE-RC scripts
module purge && ml Python
export PATH=/nesi/project/ga02470/software/eagle:/nesi/project/ga02470/software/eagle/scripts:$PATH

# Generate VCF in A coordinates (for reads mapped to A)
python homeolog_genotypes.py \
    -o A.vs.B1 \
    -f exon \
    -g axi_A_AGcombined_NoUnloc.gtf \
    A.B1.maf B1.A.maf

# Generate VCF in B1 coordinates (for reads mapped to B1)
python homeolog_genotypes.py \
    -o B1.vs.A \
    -f exon \
    -g axi_B1_AGcombined_NoUnloc.gtf \
    B1.A.maf A.B1.maf
