module purge && ml BEDTools/2.31.1-GCC-12.3.0
cd /nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs

# Get gene bed file: chrom, start-1, end, gene_id, ., strand
for gff in *_AGcombined_NoUnloc.gff; do
    base=$(basename "$gff" .gff)
    out="${base}.genes.bed"

    awk 'BEGIN{OFS="\t"} $3=="gene" {
        match($9, /ID=([^;]+)/, id)
        print $1, $4-1, $5, id[1], ".", $7
    }' "$gff" > "$out"

    n_genes=$(wc -l < "$out")
    echo "$gff -> $out ($n_genes genes)"
done

# Get chrSizes file: tab-delimited file where col1 is chrName and col2 is length

# Get promoter bed using bedtools flank: 2000 bp upstream, strand-aware
# -l 2000: 2000 bp upstream flank
# -r 0: no downstream flank
# -s: strand-aware (respects the strand column, so + and - genes both get their correct 5' upstream region, not just "everything to the left")

for genesbed in *_AGcombined_NoUnloc.genes.bed; do
    prefix=$(basename "$genesbed" _AGcombined_NoUnloc.genes.bed)
    sizes_file="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/windows1Mb/chr/${prefix}_softmasked.sizes"
    out="./promoters_2000bp/${prefix}_AGcombined_NoUnloc.2000bp.promoters.bed"

    if [[ ! -s "$sizes_file" ]]; then
        echo "MISSING sizes file for $prefix: $sizes_file - skipping"
        continue
    fi

    bedtools flank -i "$genesbed" -g "$sizes_file" -l 2000 -r 0 -s > "$out"

    n_genes=$(wc -l < "$genesbed")
    n_prom=$(wc -l < "$out")
    echo "$prefix: $n_genes genes -> $n_prom promoter regions"
done

# Get promoter fasta using bedtools getfasta for each haplotype
for promobed in *_AGcombined_NoUnloc.2000bp.promoters.bed; do
    prefix=$(basename "$promobed" _AGcombined_NoUnloc.2000bp.promoters.bed)
    genome_fa="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/haps/${prefix}_softmasked.fasta" 
    out="${prefix}_2000bp.promoters.fa"

    if [[ ! -s "$genome_fa" ]]; then
        echo "MISSING genome fasta for $prefix: $genome_fa - skipping"
        continue
    fi

    # -name: use the BED name column (gene ID) as the FASTA header
    # -s: strand-aware extraction (reverse-complements minus-strand promoters, so every extracted sequence reads 5'-> 3' relative to its own gene)
    bedtools getfasta -fi "$genome_fa" -bed "$promobed" -name -s -fo "$out"

    n_seqs=$(grep -c "^>" "$out")
    echo "$prefix: $n_seqs promoter sequences extracted -> $out"
done

# Clean the headers in promoter fasta.
## Change from >chr06_A3-g495::chr06_A3:83084-84084(-) to >chr06_A3-g495
mkdir -p cleaned
for f in *2000bp.promoters.fa; do
    awk '/^>/ { sub(/::.*/, "", $0) } { print }' "$f" > cleaned/"$f"
done
