# Get SCO used for RNA-seq analysis and their corresponding gene IDs per lineage

cd /nesi/nobackup/ga02470/rnaseq_map/promoter_divergence
# Below tsv files containing SCO (from RNAseq analysis with filtOG) per lineage were made for codeml 
# Need to strip t1 suffix from SCO table so they match the promoter headers

tail -n +2 /nesi/nobackup/ga02470/rnaseq_map/codeml/AXG_SCO.tsv | cut -f2 | sed 's/\.t1$//' > AXG_promoter_geneA_ids.txt
tail -n +2 /nesi/nobackup/ga02470/rnaseq_map/codeml/AXG_SCO.tsv | cut -f3 | sed 's/\.t1$//' > AXG_promoter_geneB_ids.txt

tail -n +2 /nesi/nobackup/ga02470/rnaseq_map/codeml/AXP_SCO.tsv | cut -f2 | sed 's/\.t1$//' > AXP_promoter_geneA_ids.txt
tail -n +2 /nesi/nobackup/ga02470/rnaseq_map/codeml/AXP_SCO.tsv | cut -f3 | sed 's/\.t1$//' > AXP_promoter_geneB_ids.txt

tail -n +2 /nesi/nobackup/ga02470/rnaseq_map/codeml/AXI_WB_SCO.tsv | cut -f2 | sed 's/\.t1$//' > AXI_promoter_geneA_ids.txt
tail -n +2 /nesi/nobackup/ga02470/rnaseq_map/codeml/AXI_WB_SCO.tsv | cut -f3 | sed 's/\.t1$//' > AXI_promoter_geneB_ids.txt
