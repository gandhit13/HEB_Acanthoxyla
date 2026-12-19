#------------------------------------------------------------------------
# TEST RUN
#------------------------------------------------------------------------

module purge ml EMBOSS/6.6.0-gimkl-2020a MAFFT/7.487-gimkl-2020a-with-extensions PAML/4.10.7-GCC-12.3.0
module purge && module load Miniforge3/25.3.1-0
export PYTHONNOUSERSITE=1
#conda create --prefix /nesi/project/ga02470/software/conda_envs/phylo -c bioconda -c conda-forge pal2nal gblocks -y
source $(conda info --base)/etc/profile.d/conda.sh
conda activate /nesi/project/ga02470/software/conda_envs/phylo

cd /nesi/nobackup/ga02470/rnaseq_map/codeml

mkdir -p test_run
OG=OG0002866
pair_fasta=pairs_fasta/AXG/${OG}.fasta

# 1. translate CDS -> protein
transeq -sequence "$pair_fasta" -outseq test_run/${OG}_translated.fasta -trim Y -clean Y

# 2. align proteins
mafft --auto test_run/${OG}_translated.fasta > test_run/${OG}_aligned.fasta

# 3. back-translate protein alignment to codon alignment
pal2nal.pl test_run/${OG}_aligned.fasta "$pair_fasta" -output fasta -nogap > test_run/${OG}_codon_aligned.fasta

# 4. Gblocks refine (codon mode, relaxed settings for a 2-sequence alignment)
Gblocks test_run/${OG}_codon_aligned.fasta -t=c -e=-gb1 -b4=10 -d=y -b1=2 -b2=2
sed '/^>/! s/ //g' test_run/${OG}_codon_aligned.fasta-gb1.fa > test_run/${OG}_codon_aligned_gb.fas
rm -f test_run/${OG}_codon_aligned.fasta-gb1.fa test_run/${OG}_codon_aligned.fasta-gb1.html test_run/${OG}_codon_aligned.fasta-gb1.ps

# 5. build codeml control file from your template
ctl_file=test_run/${OG}_codeml.ctl
cp codeml.ctl "$ctl_file"
sed -i "s|seqfile = .*|seqfile = test_run/${OG}_codon_aligned_gb.fas|" "$ctl_file"
sed -i "s|outfile = .*|outfile = test_run/${OG}_codeml_output.txt|" "$ctl_file"
sed -i "s|model = .*|model = 0  * pairwise, no tree needed|" "$ctl_file"

# 6. run codeml
codeml "$ctl_file"

# 7. check the result
cat test_run/${OG}_codeml_output.txt | grep -A3 "^t="
