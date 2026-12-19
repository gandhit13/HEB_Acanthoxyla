module purge && ml OrthoFinder/2.5.5-gimkl-2022a-Python-3.11.3 SeqKit/2.12.0
scripts="/nesi/project/ga02470/software/OrthoFinder/tools"

#-----------------------------------------------------------------
# 1) Extract the longest transcript variant per gene  
#-----------------------------------------------------------------

## input folder contains protein fasta generated after eggNOG
cd /nesi/nobackup/ga02470/rnaseq_map/orthofinder/inputs/all_proteins
for f in *fa ; do python ${scripts}/primary_transcript.py $f ; done
mv primary_transcripts ..
# note: none filtered out as each gene has single transcript variant from annevo

#-----------------------------------------------------------------
# 2) Filter for proteins > minimum 50 aa
#-----------------------------------------------------------------

cd /nesi/nobackup/ga02470/rnaseq_map/orthofinder/inputs/primary_transcripts
for FA in *.fa; do
    OUT="${FA%.fa}.min50aa.fa"
    echo "Filtering ${FA} -> ${OUT}"
    seqkit seq -m 50 ${FA} > ${OUT}
done

# counting how many filtered in each genome
printf "%-50s %10s %10s %10s\n" "File" "Before" "After" "Removed"
printf "%-50s %10s %10s %10s\n" "----" "------" "-----" "-------"

for FA in *.proteins.fa; do
    OUT="${FA%.fa}.min50aa.fa"
    BEFORE=$(grep -c "^>" ${FA})
    AFTER=$(grep -c "^>" ${OUT})
    REMOVED=$((BEFORE - AFTER))
    printf "%-50s %10s %10s %10s\n" "${FA%.proteins.fa}" "${BEFORE}" "${AFTER}" "${REMOVED}"
done

# moving the filtered proteins to separate folder
mv primary_transcripts/*.min50aa* primary_transcripts_min50aa/
