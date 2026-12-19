#!/bin/bash -e

#SBATCH --job-name=repeat_density_WG
#SBATCH --account=ga02470
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=/nesi/nobackup/ga02470/test/log/%x.%j.out
#SBATCH --error=/nesi/nobackup/ga02470/test/log/%x.%j.err

module purge && module load Python/3.11.3-gimkl-2022a BEDTools/2.31.1-GCC-12.3.0

MASKED_DIR="/nesi/nobackup/ga02470/acanthoxyla/repeats/masked_genomes/soft-masked"
GENOMES_DIR="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked"
OUT_DIR="/nesi/nobackup/ga02470/test"
SCRIPT="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked/windows1Mb/repeat_density/softmask_to_bed_fixed.py"

mkdir -p "${OUT_DIR}/log" "${OUT_DIR}/windows" "${OUT_DIR}/repeats" "${OUT_DIR}/density"

# prefix  FA  chr_pattern
# Using renamed fastas for AXI/AXP/AXX so chr names match haplotype files
# CLI uses scaffold_ naming
SAMPLES=(
    "axg       ${GENOMES_DIR}/AXG_soft_masked.fa                              ^chr[0-9]"
    "axp       ${MASKED_DIR}/AXP_whole_genome.softmasked.renamed.fasta        ^chr[0-9]"
    "axi       ${MASKED_DIR}/AXI_whole_genome.softmasked.renamed.fasta        ^chr[0-9]"
    "axx       ${MASKED_DIR}/AXX_gapclosed.softmasked.renamed.fasta           ^chr[0-9]"
    "axw2_hap1 ${GENOMES_DIR}/AXW2_hap1_soft_masked.fa                        ^chr[0-9]"
    "axw2_hap2 ${GENOMES_DIR}/AXW2_hap2_soft_masked.fa                        ^chr[0-9]"
    "cli       ${GENOMES_DIR}/CLI_soft_masked.fa                               ^scaffold_"
)

for entry in "${SAMPLES[@]}"
do
    prefix=$(echo "$entry"  | awk '{print $1}')
    FA=$(echo "$entry"      | awk '{print $2}')
    pattern=$(echo "$entry" | awk '{print $3}')

    echo "========================================"
    echo "Processing ${prefix}"
    echo "  FA:      ${FA}"
    echo "  Pattern: ${pattern}"

    # Check FA exists
    if [ ! -f "$FA" ]; then
        echo "ERROR: ${FA} not found — skipping"
        continue
    fi

    # Quick softmask check — warn but continue
    if grep -q '[acgt]' "$FA"; then
        echo "  Softmasking: OK"
    else
        echo "  WARNING: no lowercase acgt found — may be hardmasked"
    fi

    # Step 1: sizes file from .fai
    cut -f1,2 "${FA}.fai" \
        | grep "${pattern}" \
        > "${OUT_DIR}/windows/${prefix}_WG.sizes"
    echo "  Sequences: $(wc -l < ${OUT_DIR}/windows/${prefix}_WG.sizes)"

    if [ ! -s "${OUT_DIR}/windows/${prefix}_WG.sizes" ]; then
        echo "ERROR: sizes file is empty — chr pattern '${pattern}' matched nothing in ${FA}.fai"
        continue
    fi

    # Step 2: 1Mb windows
    bedtools makewindows \
        -g "${OUT_DIR}/windows/${prefix}_WG.sizes" \
        -w 1000000 \
        > "${OUT_DIR}/windows/${prefix}_WG.1Mb.bed"
    echo "  Windows: $(wc -l < ${OUT_DIR}/windows/${prefix}_WG.1Mb.bed)"

    # Step 3: extract softmasked repeat intervals
    python "$SCRIPT" "$FA" > "${OUT_DIR}/repeats/${prefix}_WG.repeats.bed"
    echo "  Repeat intervals: $(wc -l < ${OUT_DIR}/repeats/${prefix}_WG.repeats.bed)"

    # Step 4: repeat density in 1Mb windows
    bedtools coverage \
        -a "${OUT_DIR}/windows/${prefix}_WG.1Mb.bed" \
        -b "${OUT_DIR}/repeats/${prefix}_WG.repeats.bed" \
        > "${OUT_DIR}/density/${prefix}_WG.repeat_density.tsv"

    echo "  Mean repeat fraction: $(awk '{sum+=$7; n++} END {printf "%.3f\n", sum/n}' \
        ${OUT_DIR}/density/${prefix}_WG.repeat_density.tsv)"

    echo "  ${prefix} DONE"
done

echo "========================================"
echo "All done. Summary:"
for f in "${OUT_DIR}/density"/*.repeat_density.tsv
do
    echo -n "  $(basename $f .repeat_density.tsv): "
    awk '{sum+=$7; n++} END {printf "mean=%.3f\n", sum/n}' "$f"
done
