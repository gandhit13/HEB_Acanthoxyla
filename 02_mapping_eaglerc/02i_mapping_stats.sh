
# Extract mapping stats from all flagstat files

for DIR in axg axp axi_WB axi_PG axx; do
    for F in /nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/${DIR}/eagle_out/flagstat.*.txt; do
        SAMPLE=$(basename ${F} .txt)
        TOTAL=$(grep "^[0-9]* + 0 mapped ("     ${F} | head -1 | awk '{print $1}')
        PRIMARY=$(grep "primary mapped"          ${F} | awk '{print $1}')
        SECONDARY=$(grep "secondary"             ${F} | awk '{print $1}')
        echo -e "${DIR}\t${SAMPLE}\t${TOTAL}\t${PRIMARY}\t${SECONDARY}"
    done
done > /nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/mapping_stats_all.tsv

# Add header
sed -i '1s/^/lineage\tsample\ttotal_mapped\tprimary_mapped\tsecondary\n/' \
    /nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/mapping_stats_all.tsv

head /nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/mapping_stats_all.tsv


#----------------------------------------------------------------------------
# Extracting the unknown read counts too

#!/bin/bash -e
#SBATCH --job-name=eagle_vcf_classes
#SBATCH --account=ga02470
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G

module purge
module load SAMtools

BASE=/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf
OUT=$BASE/eagle_vcf_read_classes.tsv

# Count read pairs (primary, mapped, first mate only)
count_pairs () { samtools view -@ 8 -c -F 0x904 -f 0x40 "$1"; }

echo -e "lineage\tsample\thaplotype\tref\tunk" > $OUT

for DIR in axg axp axi_WB axi_PG; do
  for REF in $BASE/${DIR}/eagle_out/*.ref.ref.bam; do
    prefix=${REF%.ref.ref.bam}
    hap=${prefix##*.}
    sample=$(basename $REF | grep -oE '[A-Z]{3}-[A-Z]{2}-[LO]-[0-9]+')

    echo "Processing ${DIR} ${sample} ${hap}"
    echo -e "${DIR}\t${sample}\t${hap}\t$(count_pairs ${prefix}.ref.ref.bam)\t$(count_pairs ${prefix}.ref.unk.bam)" >> $OUT
  done
done

column -t $OUT | head


#-------------------------------------------------------------------------------
# Extracting total input read pairs using STAR log


#!/bin/bash -e
#SBATCH --job-name=eagle_vcf_classes
#SBATCH --account=ga02470
#SBATCH --time=03:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G

module purge
module load SAMtools

BASE=/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf
OUT=$BASE/eagle_vcf_read_classes.tsv

# Folder containing STAR Log.final.out files for each lineage -- CHECK THESE
declare -A LOG_BASE=(
  [axg]=/nesi/nobackup/ga02470/rnaseq_map/axg
  [axp]=/nesi/nobackup/ga02470/rnaseq_map/axp
  [axi_WB]=/nesi/nobackup/ga02470/rnaseq_map/axi
  [axi_PG]=/nesi/nobackup/ga02470/rnaseq_map/axi
)

count_pairs () { samtools view -@ 8 -c -F 0x904 -f 0x40 "$1"; }
star_val    () { grep "$2" "$1" | awk -F'|' '{gsub(/[ \t%]/,"",$2); print $2}'; }

echo -e "lineage\tsample\thaplotype\tinput_pairs\tref\tunk" > $OUT

for DIR in axg axp axi_WB axi_PG; do
  for REF in $BASE/${DIR}/eagle_out/*.ref.ref.bam; do
    prefix=${REF%.ref.ref.bam}
    hap=${prefix##*.}
    sample=$(basename $REF | grep -oE '[A-Z]{3}-[A-Z]{2}-[LO]-[0-9]+')
    [[ $sample == AXP-MK* ]] && continue

    # Any STAR log for this sample (input is the same for both haplotypes)
    log=$(find ${LOG_BASE[$DIR]} -name "*${sample}*Log.final.out" | head -1)
    input=$( [[ -n $log ]] && star_val $log "Number of input reads" || echo NA )

    echo "Processing ${DIR} ${sample} ${hap} (log: ${log:-none})"
    echo -e "${DIR}\t${sample}\t${hap}\t${input}\t$(count_pairs ${prefix}.ref.ref.bam)\t$(count_pairs ${prefix}.ref.unk.bam)" >> $OUT
  done
done

column -t $OUT | head


#----------------------------------------------------------------------------------
# Gather stats in R

# EAGLE-RC VCF read classes ----

eagle_cls <- read_tsv("/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/eagle_vcf_read_classes.tsv",
                      show_col_types = FALSE) %>%
  filter(!str_detect(sample, "^AXP-MK")) %>%                 # keep AXP-WB only
  mutate(hap_group = if_else(str_detect(haplotype, "^A"), "A", "B")) %>%
  select(lineage, sample, hap_group, ref, unk) %>%
  pivot_wider(names_from = hap_group, values_from = c(ref, unk)) %>%
  mutate(
    tissue           = if_else(str_detect(sample, "-L-"), "Legs", "Ovary"),
    unclassified     = unk_A,                                # A-side unk only
    total            = ref_A + ref_B + unclassified,
    pct_A            = 100 * ref_A        / total,
    pct_B            = 100 * ref_B        / total,
    pct_unclassified = 100 * unclassified / total
  )

## Median (range) per lineage and tissue ----

med_range_M   <- function(x) sprintf("%.2f (%.2f–%.2f)", median(x) / 1e6, min(x) / 1e6, max(x) / 1e6)
med_range_pct <- function(x) sprintf("%.1f (%.1f–%.1f)", median(x), min(x), max(x))

eagle_cls_summary <- eagle_cls %>%
  group_by(lineage, tissue) %>%
  summarise(
    n_samples        = n(),
    total_M          = med_range_M(total),
    assigned_A_M     = med_range_M(ref_A),
    assigned_B_M     = med_range_M(ref_B),
    unclassified_M   = med_range_M(unclassified),
    pct_A            = med_range_pct(pct_A),
    pct_B            = med_range_pct(pct_B),
    pct_unclassified = med_range_pct(pct_unclassified),
    .groups = "drop"
  )

eagle_cls_summary

## Save ----
write_csv(eagle_cls,         "/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/eagle_vcf_read_classes_per_sample.csv")
write_csv(eagle_cls_summary, "/nesi/nobackup/ga02470/rnaseq_map/eagle_vcf/eagle_vcf_read_classes_summary.csv")




