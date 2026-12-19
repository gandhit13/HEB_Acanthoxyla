# testing

module purge && module load Miniforge3/25.3.1-0
export PYTHONNOUSERSITE=1
cd /nesi/nobackup/ga02470/rnaseq_map/promoter_divergence/promoter_500bp
source $(conda info --base)/etc/profile.d/conda.sh
conda activate /nesi/project/ga02470/software/conda_envs/phylo
ml PAML/4.10.7-GCC-12.3.0

mkdir -p phylip/AXG baseml_output/AXG

# manually run the awk conversion on one file to eyeball it
awk '
    /^>/ { if (name!="") print name"  "seq; name=substr($0,2); sub(/ .*/,"",name); seq=""; next }
    { seq = seq $0 }
    END { print name"  "seq }
' gblocks/AXG/OG0002866_promoter_gb.fas > /tmp/test_seqs.tmp
cat /tmp/test_seqs.tmp   # check names/sequences look right

n_seqs=$(wc -l < /tmp/test_seqs.tmp)
n_len=$(awk '{print length($2)}' /tmp/test_seqs.tmp | head -1)
echo " $n_seqs $n_len" > phylip/AXG/OG0002866.phy
cat /tmp/test_seqs.tmp >> phylip/AXG/OG0002866.phy
cat phylip/AXG/OG0002866.phy   # eyeball the .phy file

cp baseml_promoter.ctl baseml_output/AXG/OG0002866_baseml.ctl
sed -i "s|seqfile = .*|seqfile = phylip/AXG/OG0002866.phy|" baseml_output/AXG/OG0002866_baseml.ctl
sed -i "s|outfile = .*|outfile = baseml_output/AXG/OG0002866_baseml_output.txt|" baseml_output/AXG/OG0002866_baseml.ctl

baseml baseml_output/AXG/OG0002866_baseml.ctl
cat baseml_output/AXG/OG0002866_baseml_output.txt   # check t, alpha, SE are there
