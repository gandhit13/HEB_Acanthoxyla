python3 check_monophyly.py fasta_7526commonOG_from_RNAseq_chr1A_filt.nex  \   
    --out-mono  monophyletic_trees.txt \    
    --out-non   non_monophyletic_trees.txt \    
    --out-missing missing_taxa_trees.txt #2407

head non_monophyletic_trees.txt
gene    rogue_target_taxa       displaced_A_taxa
gene_1  axp_B   axi_A
gene_2  axp_B   axi_A
gene_3  axp_B   axi_A

  Monophyletic      : 1800
  Non-monophyletic  : 247

# remove rows where cli is incorrectly classified as rogue
awk -F'\t' '!($2 == "cli" && $3 == "-")' non_monophyletic_trees.txt > non_monophyletic_trees_filtered.txt

# Manually check trees classified in these three text files

