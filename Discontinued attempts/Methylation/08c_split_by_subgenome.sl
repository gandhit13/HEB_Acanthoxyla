#!/bin/bash -e  

#SBATCH --job-name=axi_reads
#SBATCH --output=log/%x.%j.out
#SBATCH --error=log/%x.%j.err
#SBATCH --time=02:00:00
#SBATCH --mem=50G 
#SBATCH --account=ga02470
#SBATCH --mail-user gandhit@landcareresearch.co.nz
#SBATCH --mail-type=ALL
#SBATCH --cpus-per-task=4

module purge && ml SAMtools/1.21-GCC-12.3.0 

hap1="/nesi/nobackup/ga02470/methylation/1_map_to_haploid/all_to_axi_A.nosupp.sorted.bam"
hap2="/nesi/nobackup/ga02470/methylation/1_map_to_haploid/all_to_axi_B1.nosupp.sorted.bam"
cd /nesi/nobackup/ga02470/methylation/2_split_by_sg

# Extract read ID, NM, and AS from each file
# Keep only primary alignments (easier than aggregating across split mappings etc)

samtools view -F 0x900 ${hap1} > hap1_primary.sam
samtools view -F 0x900 ${hap2} > hap2_primary.sam

# Write out the edit distance (nm) and alignment score (as) for (the primary alignment of) each read
# For Hap1 (axi_A)
awk '{
    read_id = $1;
    nm = "NA";
    as = "NA";
    for (i = 12; i <= NF; i++) {
        if ($i ~ /^NM:i:/) { split($i, a, ":"); nm = a[3]; }
        if ($i ~ /^AS:i:/) { split($i, a, ":"); as = a[3]; }
    }
    print read_id "\t" nm "\t" as;
}' hap1_primary.sam > hap1_scores.tsv

# For Hap2 (axi_B1)
awk '{
    read_id = $1;
    nm = "NA";
    as = "NA";
    for (i = 12; i <= NF; i++) {
        if ($i ~ /^NM:i:/) { split($i, a, ":"); nm = a[3]; }
        if ($i ~ /^AS:i:/) { split($i, a, ":"); as = a[3]; }
    }
    print read_id "\t" nm "\t" as;
}' hap2_primary.sam > hap2_scores.tsv


#---------------------------------------------------------- 


library(data.table)  
library(ggplot2)  

# Read TSVs
hap1 <- fread("hap1_scores.tsv", col.names = c("ReadID", "NM_hap1", "AS_hap1"))
hap2 <- fread("hap2_scores.tsv", col.names = c("ReadID", "NM_hap2", "AS_hap2"))

# Merge by ReadID
merged <- merge(hap1, hap2, by = "ReadID", all = TRUE)

# Classify best match
merged[, BestMatch := fifelse(
  is.na(AS_hap1) & !is.na(AS_hap2), "hap2",
  fifelse(!is.na(AS_hap1) & is.na(AS_hap2), "hap1",
    fifelse(AS_hap1 > AS_hap2, "hap1",
      fifelse(AS_hap2 > AS_hap1, "hap2", "equal")
    )
  )
)]

# Preview result
head(merged) 

# counts of hap1 vs hap2 vs equal
table(merged$BestMatch)

# Write out the ids for the partitions.
writeLines(na.omit(merged$ReadID[merged$BestMatch == "hap1"]), "hap1_reads.txt")
writeLines(na.omit(merged$ReadID[merged$BestMatch == "hap2"]), "hap2_reads.txt")
writeLines(na.omit(merged$ReadID[merged$BestMatch == "equal"]), "equal_reads.txt")


#----------------------------------------------------------------


#!/bin/bash -e 

#SBATCH --job-name=axi.nanoplot
#SBATCH --time=06:00:00
#SBATCH --mem=50G 
#SBATCH --account=ga02470
#SBATCH --cpus-per-task=4
#SBATCH --output=log/%x.%j.out
#SBATCH --error=log/%x.%j.err

# Filtering out Q10 ONT reads for B subgenome
module purge && ml seqtk/1.4-GCC-11.3.0
q10_ont="/nesi/nobackup/ga02470/methylation/data/axi_modcalls_5mCG_Q10.fastq.gz"
stats_dir="/nesi/nobackup/ga02470/methylation/2_split_by_sg/axi_split_read_stats"
mkdir -p ${stats_dir}

cd /nesi/nobackup/ga02470/methylation/2_split_by_sg

# Write fastq file for each partition  #you might want to pipe to pigz to write fastq.gz
seqtk subseq ${q10_ont} hap1_reads.txt > axi_A_reads_Q10.fastq
seqtk subseq ${q10_ont} hap2_reads.txt > axi_B_reads_Q10.fastq
seqtk subseq ${q10_ont} equal_reads.txt > axi_equal_reads_Q10.fastq

ml NanoPlot/1.43.0-foss-2023a-Python-3.11.6
NanoPlot --fastq axi_A_reads_Q10.fastq -t ${SLURM_CPUS_PER_TASK} -o ${OUTDIR}/nanoplot_b/ --N50
NanoPlot --fastq axi_B_reads_Q10.fastq -t ${SLURM_CPUS_PER_TASK} -o ${OUTDIR}/nanoplot_a/ --N50
NanoPlot --fastq axi_equal_reads_Q10.fastq -t ${SLURM_CPUS_PER_TASK} -o ${OUTDIR}/nanoplot_equal/ --N50


#-----------------------------------------------------------------------

  equal    hap1 (A)   hap2 (B)
  76,387  2,093,640   3,340,698 


