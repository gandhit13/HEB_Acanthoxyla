CODEML_DIR=/nesi/nobackup/ga02470/rnaseq_map/codeml
OUTDIR=/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_2000bp
SCRIPT_DIR="/nesi/nobackup/ga02470/rnaseq_map/promoter_divergence"

# create .t1-stripped versions of the SCO tables for matching against promoter headers
sed 's/\.t1//g' $CODEML_DIR/AXG_SCO.tsv > AXG_SCO_promoter.tsv
sed 's/\.t1//g' $CODEML_DIR/AXP_SCO.tsv > AXP_SCO_promoter.tsv
sed 's/\.t1//g' $CODEML_DIR/AXI_WB_SCO.tsv > AXI_WB_SCO_promoter.tsv

head -3 AXG_SCO_promoter.tsv   # confirm .t1 is gone

mkdir -p "$OUTDIR/pairs_fasta"

python3 ${SCRIPT_DIR}/pair_by_og.py ${SCRIPT_DIR}/AXG_SCO_promoter.tsv "$OUTDIR/AXG_A_2000bp_promoter_extracted.fa" "$OUTDIR/AXG_B_2000bp_promoter_extracted.fa" "$OUTDIR/pairs_fasta/AXG"
python3 ${SCRIPT_DIR}/pair_by_og.py ${SCRIPT_DIR}/AXP_SCO_promoter.tsv "$OUTDIR/AXP_A_2000bp_promoter_extracted.fa" "$OUTDIR/AXP_B_2000bp_promoter_extracted.fa" "$OUTDIR/pairs_fasta/AXP"
python3 ${SCRIPT_DIR}/pair_by_og.py ${SCRIPT_DIR}/AXI_WB_SCO_promoter.tsv "$OUTDIR/AXI_A_2000bp_promoter_extracted.fa" "$OUTDIR/AXI_B_2000bp_promoter_extracted.fa" "$OUTDIR/pairs_fasta/AXI"

ls "$OUTDIR/pairs_fasta/AXG" | wc -l #6528
ls "$OUTDIR/pairs_fasta/AXP" | wc -l #6528
ls "$OUTDIR/pairs_fasta/AXI" | wc -l #6528
