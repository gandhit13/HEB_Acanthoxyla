library(tidyverse)
library(glue)
library(patchwork)
library(ggstatsplot)

setwd("/nesi/nobackup/ga02470/rnaseq_map/codeml")

# 1. Load inputs -------------------------------------------------------------

# define lineages and input directories for this analysis
lineages <- c("AXG", "AXP", "AXI")
codeml_dir <- "/nesi/nobackup/ga02470/rnaseq_map/codeml/parsed_results"
deseq2_dir <- "/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/2_commonOrtho_paj0.5_min10counts"
common_og_path <- file.path("/nesi/nobackup/ga02470/rnaseq_map/codeml", "common_ogs_vcf_filtOG.txt")

# output directory for this analysis
out_dir <- file.path(codeml_dir, "2_dNdS_HEB_analysis")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Load common ortholog list
common_ogs <- readLines(common_og_path)
head(common_ogs)
length(common_ogs) #6,528

# Load codeml results
codeml_raw <- read_tsv(file.path(codeml_dir, "all_lineages_AvB_dNdS_combined.tsv"))
str(codeml_raw)


# 2. Filter codeml output ---------------------------------------------------------

# QC thresholds for pairwise dN/dS 
DS_MIN     <- 0   # drop dS == 0 (uninformative / no synonymous changes)
DS_MAX     <- 3   # drop saturated dS estimates (unreliable maximum likelihood fit)
MIN_SITES  <- 90  # drop alignments < 30 codons 
DNDS_MAX   <- 10  # drop nonsensical / non-converged omega estimates

# Inspect how many pass/fail QC
codeml_qc <- codeml_raw %>%
  mutate(
    passes_qc = dS > DS_MIN & dS < DS_MAX &
      (S + N) > MIN_SITES &
      dN_dS < DNDS_MAX
  )

# How many passed or failed QC
n_total  <- nrow(codeml_qc)
n_passed <- sum(codeml_qc$passes_qc)
message(glue("codeml QC: {n_passed}/{n_total} OG-lineage rows passed filtering ({round(100*n_passed/n_total,1)}%)"))

# Inspect the OGs that failed QC
codeml_qc %>% filter(passes_qc == FALSE) %>% View

# Filter to those OGs that passed QC
codeml_filtered <- codeml_qc %>% filter(passes_qc)
#write_tsv(codeml_filtered, file.path(out_dir, "codeml_filtered_dNdS.tsv"))

# How many OGs have dS<0.1 in each lineage
codeml_qc %>% filter(passes_qc == FALSE) %>% filter(dS < 0.1) %>% group_by(Lineage) %>% summarise(count = n())
