cd /nesi/nobackup/ga02470/heb/mappingONT

#----- 1. Extract AXP A1 and B gene IDs for flagged OGs
# NOTE: cols 4, 5 in SCO table are axp_A1 and axp_B

grep -Ff /nesi/nobackup/ga02470/gene_trees/rephasing_HEB_OGgenes/OGs_to_remove_from_DESeq2.txt \
  /nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv \
  | awk -F'\t' '{print $1"\t"$4"\t"$5}' > flagged_axp_A1_B_geneids.tsv
    # output columns: Orthogroup, axp_A1_geneid, axp_B_geneid

wc -l flagged_axp_A1_B_geneids.tsv
    #998 flagged_axp_A1_B_geneids.tsv


#----- 2. Extract AXP A1 and B gene IDs for non-flagged OGs. Taking ~300 random OGs as a control sample

grep -Ff /nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/commonOrtho_paj0.5_min10counts/common_ogs_vcf_filtOG.txt \
   /nesi/nobackup/ga02470/rnaseq_map/orthofinder/results/Results_May02/Orthogroups/SCO_axg_axp_axi_allhaps.tsv \
  | awk -F'\t' '{print $1"\t"$4"\t"$5}' > control_axp_A1_B_geneids.tsv

wc -l control_axp_A1_B_geneids.tsv
    #6528 control_axp_A1_B_geneids.tsv


#----- 3. Remove .t1 suffix so it matches gene BED file

sed -i -E 's/\.t1(\t|$)/\1/g' flagged_axp_A1_B_geneids.tsv control_axp_A1_B_geneids.tsv


#----- 4. Get gene coordinated for orthologs

import pandas as pd

bed_cols = ["contig","start","end","gene_id","score","strand"]
bed_A1 = pd.read_csv("/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axp_A1_AGcombined_NoUnloc.genes.bed", sep="\t", header=None, names=bed_cols)
bed_B  = pd.read_csv("/nesi/nobackup/ga02470/annotation/annevo_gemoma_combined/haps_no_unlocs/axp_B_AGcombined_NoUnloc.genes.bed", sep="\t", header=None, names=bed_cols)

def build_regions(geneid_tsv, group_label, flank=2000):
    df = pd.read_csv(geneid_tsv, sep="\t", names=["OG","A1_gene","B_gene"])
    a1 = df.merge(bed_A1, left_on="A1_gene", right_on="gene_id")
    b  = df.merge(bed_B,  left_on="B_gene",  right_on="gene_id")
    for d, hap in [(a1,"A1"), (b,"B")]:
        d["start"] = (d["start"] - flank).clip(lower=0)
        d["end"]   = d["end"] + flank
        d["group"] = group_label
        d["hap"]   = hap
    return pd.concat([a1[["contig","start","end","OG","group","hap"]],
                       b[["contig","start","end","OG","group","hap"]]])

flagged_regions = build_regions("flagged_axp_A1_B_geneids.tsv", "flagged")
control_regions = build_regions("control_axp_A1_B_geneids.tsv", "control")

all_regions = pd.concat([flagged_regions, control_regions])
all_regions.to_csv("all_regions.bed", sep="\t", header=False, index=False,
                    columns=["contig","start","end","OG"])


# checking headers match first
samtools view -H /nesi/nobackup/ga02470/acanthoxyla/mapping_and_QV/map_ONT/axp_whole_genome/axp_whole_genome-ont.sorted.bam \
  | grep '^@SQ' | cut -f2 | sed 's/SN://' | sort > bam_contigs.txt

cut -f1 all_regions.bed | sort -u > region_contigs.txt

# this flagged chr08_B_chr15_B as inconcistent header name
comm -23 region_contigs.txt bam_contigs.txt

# Renaming the fused chr that has a different name in the BAM and BED files
sed -i 's/chr08_B_chr15_B/chr08_B:chr15_B/' all_regions.bed

#----- 5. Verify the fix and re-sort regions bed
cut -f1 all_regions.bed | sort -u > region_contigs.txt
comm -23 region_contigs.txt bam_contigs.txt   # should now be empty

sort -k1,1 -k2,2n all_regions.bed > all_regions.sorted.bed
    # columns are: chr_name     start   end     OG_id
