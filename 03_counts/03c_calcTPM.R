#!/usr/bin/env Rscript
### Script modified from: https://gist.github.com/slowkow/c6ab0348747f86e2748b#file-counts_to_tpm-r-L44

#setwd("~/00_nesi_projects/ga02470_nobackup/rnaseq_map/counts/2.eagle.acanthoxyla")
library(dplyr)
library(tidyr)
library(purrr)
library(stringr)

# TPM and RPKM functions
rpkm <- function(counts, lengths) {
  rate <- counts / lengths
  rate / sum(counts) * 1e9
}

tpm <- function(counts, lengths) {
  rate <- counts / lengths
  rate / sum(rate) * 1e6
}

# Files to process
files <- c(
  "axg_A1_eagleVCF_gene_counts.txt",
  "axg_B_eagleVCF_gene_counts.txt",
  "axi_PG_A_eagleVCF_gene_counts.txt",
  "axi_PG_B1_eagleVCF_gene_counts.txt",
  "axi_WB_A_eagleVCF_gene_counts.txt",
  "axi_WB_B1_eagleVCF_gene_counts.txt",
  "axp_A1_eagleVCF_gene_counts.txt",
  "axp_A1_eagleVCF_gene_counts.txt",
  "axp_B_eagleVCF_gene_counts.txt",
  "axx_A1_eagleVCF_gene_counts.txt",
  "axx_A3_eagleVCF_gene_counts.txt"
)

for (f in files) {
  tag <- tools::file_path_sans_ext(f)
  cat("Processing:", f, "\n")
  
  # Read featureCounts table
  ftr.cnt <- read.table(f, sep = "\t", stringsAsFactors = FALSE,
                        header = TRUE, comment.char = "#")
  ftr.cnt$Length <- as.numeric(ftr.cnt$Length)
  
  # Pivot to long format, clean sample names and Chr column
  long_df <- ftr.cnt %>%
    pivot_longer(cols = 7:ncol(ftr.cnt),
                 names_to  = "sample",
                 values_to = "cnt") %>%
    mutate(
      sample = gsub(".*_[0-9]+[._]([A-Z]+\\..+)\\.ref\\.bam", "\\1", sample),
      Chr    = map_chr(str_split(Chr, ";"), 1)
    )
  
  # RPKM
  ftr.rpkm <- long_df %>%
    group_by(sample) %>%
    mutate(rpkm = rpkm(cnt, Length)) %>%
    select(Geneid, Chr, Length, sample, rpkm) %>%
    pivot_wider(names_from = sample, values_from = rpkm)
  
  write.table(ftr.rpkm,
              file = paste0(tag, "_rpkm.txt"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  
  # TPM
  ftr.tpm <- long_df %>%
    group_by(sample) %>%
    mutate(tpm = tpm(cnt, Length)) %>%
    select(Geneid, Chr, Length, sample, tpm) %>%
    pivot_wider(names_from = sample, values_from = tpm)
  
  write.table(ftr.tpm,
              file = paste0(tag, "_tpm.txt"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  
  cat("  Written:", paste0(tag, "_rpkm.txt"), "and", paste0(tag, "_tpm.txt"), "\n")
}

cat("All done.\n")
