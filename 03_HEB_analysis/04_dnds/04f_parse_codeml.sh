#!/bin/bash -e

#SBATCH --job-name=parse
#SBATCH --account=ga02470
#SBATCH --cpus-per-task=8
#SBATCH --mem=1G
#SBATCH --time=5:00:00
#SBATCH --output=/nesi/nobackup/ga02470/rnaseq_map/codeml/log/%x.%j.%a.out
#SBATCH --error=/nesi/nobackup/ga02470/rnaseq_map/codeml/log/%x.%j.%a.err

# Parse codeml pairwise outputs for AXG/AXP/AXI into one combined table
# pulls Gene_1/Gene_2 and t/S/N/dN/dS/dN/dS directly out of each codeml
# output file, then tags each row with its OG (from the filename) and
# Lineage (AXG/AXP/AXI) so everything can be analysed together in R.

WORKDIR=/nesi/nobackup/ga02470/rnaseq_map/codeml
LINEAGES=(AXG AXP AXI)
OUT_DIR="$WORKDIR/parsed_results"
MASTER_OUTPUT="$OUT_DIR/all_lineages_AvB_dNdS_combined.tsv"
mkdir -p "$OUT_DIR"

# header for the master combined table
echo -e "Lineage\tOG\tGene_1\tGene_2\tt\tS\tN\tdN_dS\tdN\tdS" > "$MASTER_OUTPUT"

for LIN in "${LINEAGES[@]}"; do
    CODEML_DIR="$WORKDIR/codeml_output/$LIN"

    lineage_output="$OUT_DIR/${LIN}_AvB_dNdS_combined.tsv"
    echo -e "OG\tGene_1\tGene_2\tt\tS\tN\tdN_dS\tdN\tdS" > "$lineage_output"

    n_files=0
    for file in "$CODEML_DIR"/*_codeml_output.txt; do
        [[ -e "$file" ]] || continue
        n_files=$((n_files + 1))
        og=$(basename "$file" "_codeml_output.txt")

        # Script will find the "pairwise comparison" section, pull Gene_1/Gene_2 from the "N (geneA) ... (geneB)" line, then t=/S=/N=/dN/dS=/dN=/dS= from the following "t=" line
        awk -v og="$og" -v lin="$LIN" '
        BEGIN { in_comparison = 0 }
        /pairwise comparison/ { in_comparison = 1; next }
        /tree length/ { in_comparison = 0 }
        in_comparison && /^[0-9]+ \(/ {
            match($0, /^[0-9]+ \(([^\)]+)\).* \(([^\)]+)\)/, genes)
            gene1 = genes[1]
            gene2 = genes[2]
        }
        /^t=/ {
            match($0, /t=\s*([0-9.]+).*S=\s*([0-9.]+).*N=\s*([0-9.]+).*dN\/dS=\s*([0-9.]+).*dN\s*=\s*([0-9.]+).*dS\s*=\s*([0-9.]+)/, values)
            t = values[1]; S = values[2]; N = values[3]
            dN_dS = values[4]; dN = values[5]; dS = values[6]
            print og "\t" gene1 "\t" gene2 "\t" t "\t" S "\t" N "\t" dN_dS "\t" dN "\t" dS
        }
        ' "$file" >> "$lineage_output"
    done

    n_parsed=$(($(wc -l < "$lineage_output") - 1))
    echo "$LIN: $n_files codeml output files found, $n_parsed rows parsed -> $lineage_output"

    # append to master table (skip header), tagging with lineage
    tail -n +2 "$lineage_output" | awk -v lin="$LIN" -F'\t' -v OFS='\t' '{print lin, $0}' >> "$MASTER_OUTPUT"
done

n_total=$(($(wc -l < "$MASTER_OUTPUT") - 1))
echo ""
echo "Combined all lineages: $n_total total rows -> $MASTER_OUTPUT"
