import pandas as pd
import os

os.chdir("/nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups")

# load orthogroup gene IDs and counts
ogs = pd.read_csv("Orthogroups.tsv", sep="\t")
counts = pd.read_csv("Orthogroups.GeneCount.tsv", sep="\t")

# renaming headers of counts and ogs df
ogs.columns = ogs.columns.str.replace("_AGcombined_wUnloc.proteins.min50aa", "", regex=False)
ogs.columns = ogs.columns.str.replace("_superscf_AGcombined.proteins.min50aa", "", regex=False) #cli
counts.columns = counts.columns.str.replace("_AGcombined_wUnloc.proteins.min50aa", "", regex=False)
counts.columns = counts.columns.str.replace("_superscf_AGcombined.proteins.min50aa", "", regex=False) #cli 

#--------------------------------------------------------------------------------------------------------
# FOR HEB ANALYSIS:
# Find 1:1 orthologs across all axg, axp and axi haps (axx and cli unconstrained)
single_counts_comparison_AvB = counts[
    (counts['axg_A1'] == 1) & (counts['axg_A2'] == 1) & (counts['axg_A3_B'] == 1) &
    (counts['axp_A1'] == 1) & (counts['axp_A2'] == 1) & (counts['axp_B'] == 1) &
    (counts['axi_A'] == 1) & (counts['axi_B1'] == 1) & (counts['axi_B2'] == 1)
]

# Subset to genomes of interest
comparison_cols_AvB = ['Orthogroup', 
                    'axg_A1', 'axg_A3_B',
                    'axp_A1', 'axp_B',
                    'axi_A', 'axi_B1']

# How many single-copy orthogroups across haplotypes
print(f"Number of single-copy orthogroups: {len(single_counts_comparison_AvB)}")

# Extract OG gene IDs and subset to columns of interest
ogs_comparison_AvB = ogs[ogs['Orthogroup'].isin(single_counts_comparison_AvB['Orthogroup'])]
ogs_comparison_AvB = ogs_comparison_AvB[comparison_cols_AvB]
ogs_comparison_AvB.head(2)

# save 
ogs_comparison_AvB.to_csv("SCO_axg_axp_axi_allhaps.tsv",
                             sep="\t", index = False)
#--------------------------------------------------------------------------------------------------------

