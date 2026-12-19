# Run pair_by_og.py script to extract A and B sequences into one FASTA per OG
# This is what codeml needs i.e., one file per pairwise comparison
cd /nesi/nobackup/ga02470/rnaseq_map/codeml

python3 pair_by_og.py AXG_SCO.tsv    AXG_A_extracted.fa AXG_B_extracted.fa pairs_fasta/AXG
python3 pair_by_og.py AXP_SCO.tsv    AXP_A_extracted.fa AXP_B_extracted.fa pairs_fasta/AXP
python3 pair_by_og.py AXI_WB_SCO.tsv AXI_A_extracted.fa AXI_B_extracted.fa pairs_fasta/AXI

ls pairs_fasta/AXG | wc -l
ls pairs_fasta/AXP | wc -l
ls pairs_fasta/AXI | wc -l
