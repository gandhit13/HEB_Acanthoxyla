# Acanthoxyla homeolog expression bias — EAGLE-RC (VCF mode) pipeline

A record of the scripts that were actually run, reordered into pipeline sequence.

**The scripts in this folder are byte-identical to the originals.** Nothing was
reworded, parameterised, merged or tidied — commands, flags, hardcoded paths,
SBATCH headers, inline result counts and typos are all as they were run. Only
the file names and folder arrangement are new. Scripts that lived inside a
Jupyter notebook were lifted out one cell per file; the "source" line for each
script below gives the notebook and cell number it came from, so anything here
can be traced back to the original.

Because the scripts are unmodified, each one still has its own hardcoded paths
and its own lineage/haplotype values. Several were edited by hand between runs
(the lineage block at the top of `02a`, the promoter length in `07f`). Where
that happened it is noted under the script.

## System

New Zealand *Acanthoxyla* allotriploids: A subgenomes from *A.* "rookairimu",
B subgenomes from *Clitarchus hookeri* (cli). Homeolog pairs used for HEB:

| Lineage | Annotation prefix | A haplotype | B haplotype | Notes |
|---|---|---|---|---|
| AXG | axg | A1 | B (`axg_A3_B`) | *A. prasina* |
| AXP | axp | A1 | B | two populations, WB and MK |
| AXI (WB) | axi | A | B1 | *A. inermis* |
| AXI (PG) | axi | A | B1 | *A. inermis* |
| AXX | axx | A1 | A3 | discontinued — see Known issues #12 |

## Pipeline at a glance

```
01_reads              raw read QC, adapter + quality trimming
02_mapping_eaglerc    STAR to each haplotype; LAST homeolog VCF;
                      EAGLE-RC read classification; mapping stats
03_counts             featureCounts on subgenome BAMs; TPM/RPKM
04_orthologs          OrthoFinder; single-copy ortholog tables
      |
      +--- DESeq2 + glmmTMB HEB modelling  (not in this folder, see below)
      |
05_phasing_qc         gene-tree monophyly check; ONT coverage check
06_dnds               A vs B coding divergence (codeml)
07_promoter_divergence  A vs B promoter divergence (MAFFT, Gblocks, baseml)
08_methylation        ONT 5mCG split by subgenome; gene/promoter methylation
09_chr_tracks         1 Mb windows, gene density, repeat density
10_enrichment         KEGG enrichment of HEB gene sets (getENRICH)
11_popgen_pca         population structure (single reference + bcftools)
```

Steps 06–10 all index on the filtered common orthogroup set produced by the
DESeq2/HEB step, so they run after it. Step 11 is independent of the EAGLE-RC
path and can run any time after `01_reads`.

---

## 01_reads

**`01a_fastqc_raw.sl`** — FastQC on the raw demultiplexed reads. SLURM array,
one task per sequencing pool (8 pools across three Lincoln Genomics runs).
*Source: `2. Acanthoxyla RNAseq mapping/RNAseq_read_filtering.ipynb` cell 3.*

**`01b_trimgalore_filter.sl`** — Trim Galore (`--phred33 -q 30 --clip_R1 10
--clip_R2 10 --length 100 --paired`), then FastQC on the output. Same 8-pool
array. All lineages are written into one `filtered_reads/` directory; sample
identity is carried only in the file names.
*Source: same notebook, cell 5.*

Both scripts are `sbatch <<EOF` heredocs, i.e. they were submitted by running
the cell rather than by `sbatch script.sl`.

## 02_mapping_eaglerc

**`02a_star_index_map_haps.sl`** — builds a STAR index per haplotype assembly,
then maps a lineage's reads to each haplotype in `HAPS`. EAGLE-RC needs one BAM
per haplotype for the same sample. The `LINEAGE` / `LINEAGE2` / `HAPS` block at
the top was edited by hand per lineage; as saved it holds `axp` / `AXP` /
`"A1 A2 B"`. The trailing comment records what was run for each lineage:
axg `A1 A2 A3 B`, axi `A B1 B2`, axx `A1 A2 A3`, and AXP-MK reads mapped to the
AXX A1/A2/A3 haplotypes.
*Source: `Acanthoxyla mapping EAGLE-RC/1_acanthoxyla_STAR.sh` (whole file).*

Then, per lineage, two steps. First the homeolog variant set:

**`02b_axg_last_homeolog_vcf.sh`**, **`02d_axp_last_homeolog_vcf.sh`**,
**`02f_axi_last_homeolog_vcf.sh`** — gffread exon FASTAs per subgenome,
reciprocal `lastal` alignments (`lastdb -uNEAR -R01`, `-D10000000000`,
`last-map-probs -m 0.49`), then `homeolog_genotypes.py -f exon` to write the
fixed A/B difference VCFs in both coordinate systems: `<A>.vs.<B>.gtf.vcf` for
reads mapped to A, `<B>.vs.<A>.gtf.vcf` for reads mapped to B.
*Sources: `vcf mode/1c_axg_eagle_vcf.ipynb` cell 1, `1d_axp...` cell 1,
`1a_axi_PG...` cell 1. The axi script is shared by both AXI populations —
`1b_axi_WB...` cell 1 is identical to `1a` cell 1.*

Then the classification:

**`02c_axg_eaglerc_vcf.sl`**, **`02e_axp_eaglerc_vcf.sl`**,
**`02g_axi_PG_eaglerc_vcf.sl`**, **`02h_axi_WB_eaglerc_vcf.sl`** — per sample:
`eagle` scores each aligned read as ref vs alt subgenome at the overlapping
homeologous SNPs (`--splice --rc`); `eagle-rc --listonly` turns the scores into
a read-name list; `ref2_consensus.py --pe -u` reconciles the A-based and
B-based classifications into `chrA.list` / `chrB.list` (classifying from both
directions is what avoids reference bias); `eagle-rc --refonly --readlist`
writes the final subgenome BAMs `*.ref.ref.bam`; then `samtools flagstat` and
`samtools stats` on each.
*Sources: `1c` cell 4, `1d` cell 4, `1a` cell 4, `1b` cell 4.*

**`02i_mapping_stats.sh`** — pulls total/primary/secondary mapped counts out of
every `flagstat.*.txt` across axg, axp, axi_WB, axi_PG and axx into
`mapping_stats_all.tsv`.
*Source: `vcf mode/1f_mapping_stats.sh` (whole file).*

## 03_counts

**`03a_featurecounts.sl`** — gene-level counts from the subgenome BAMs. One
file containing three generations of counting, in the order they were run:
the main per-lineage loop (axg, axp, axi_WB, axi_PG, axx); a re-run splitting
AXP into WB and MK; and a third block that excludes the `chr05_B` rRNA locus
and recounts the AXP B haplotype. **See Known issues #1 and #2 — the three
blocks do not use the same flags.**
*Source: `vcf mode/2_featureCounts_eagle_vcf.sh` (whole file).*

**`03c_calcTPM.R`** — RPKM and TPM per count table, adapted from
<https://gist.github.com/slowkow/c6ab0348747f86e2748b>. **See Known issues #3.**
*Source: `vcf mode/3_calcTPM.R` (whole file).*

## 04_orthologs

**`04a_orthofinder_prep.sh`** — primary (longest) transcript per gene, then a
50 aa minimum with `seqkit seq -m 50`, with a before/after count table. Inputs
are the ANNEVO + GeMoMa protein FASTAs **with** unlocalised scaffolds, 13
genomes: all haplotypes plus cli. A3 and B were combined for AXG so genes on
those chromosomes are not dropped.
*Source: `Acanthoxyla mapping EAGLE-RC/HEB_orthofinder.ipynb` cell 2.*

**`04b_orthofinder.sl`** — `orthofinder -f inputs/primary_transcripts_min50aa`.
*Source: same notebook, cell 5.*

**`04c_extract_single_copy_orthologs.py`** — the interactive pandas session that
built every SCO table, with its code cells concatenated in run order (it is one
continuous session, so splitting it per cell would break the variable chain).
Produces, in order: `SCO_comparison1.tsv`, `SCO_comparison2_allhaps.tsv`, the
per-lineage pair tables (`SCO_axg_A1vB.tsv` etc.), the per-lineage triples, and
the two tables the rest of the pipeline uses —
**`SCO_axg_axp_axi_allhaps.tsv`** (Orthogroup, axg_A1, axg_A3_B, axp_A1, axp_B,
axi_A, axi_B1) and `SCO_axg_axp_axi_allhaps_withCli.tsv`. **See Known issues
#4.**
*Source: `Extract_single_copy_orthologs.ipynb`, all code cells.*

## 05_phasing_qc

Purpose: find orthogroups where the A/B phasing cannot be trusted, and show
they are phasing artefacts rather than misassemblies.

**`05a_check_monophyly.py`** — flags gene trees where cli + the B taxa
(`cli|`, `axg_A3_B|`, `axp_B|`, `axi_B1|`, `axi_B2|`) are not monophyletic.
Rerooting on a non-target leaf first (NEXUS trees are unrooted, so the seed
node would otherwise always look "outside" any MRCA), then an MRCA set
comparison, then leave-one-out to name rogue taxa and intruders. Intruders are
computed on the non-rogue core rather than the full 5-taxon MRCA because one
misplaced rogue expands the full MRCA across the tree and drags in false
intruders. The docstring notes the rogue/intruder assignment is not reliable,
so flagged trees were checked by hand.
*Source: `3. phasing_genes_with_trees.ipynb` cell 2.*

**`05b_run_monophyly_check.sh`** — runs it on
`fasta_7526commonOG_from_RNAseq_chr1A_filt.nex` and drops rows where cli alone
is rogue with no intruder. Inline results: 1800 monophyletic, 247 not. The
curated output is `OGs_to_remove_from_DESeq2.txt` (998 OGs). **See Known
issues #5.**
*Source: same notebook, cell 4.*

**`05c_flagged_og_regions_and_prep.sh`** — extracts AXP A1/B gene IDs for the
flagged OGs (998) and for a control set of retained OGs (6528) from the SCO
table, strips the `.t1` suffix, builds a ±2 kb region BED via an embedded
pandas block, then reconciles contig names against the ONT BAM header (this is
where `chr08_B_chr15_B` → `chr08_B:chr15_B` is fixed) and sorts. This file
mixes shell and Python exactly as the original cell did — the Python section was
run separately, not as part of the shell script.
*Source: same notebook, cell 7.*

**`05d_subset_ont_bam.sl`** — `samtools quickcheck`, subsets the whole-genome
AXP ONT BAM to those regions, then filters to primary alignments (`-F 0x900`).
Inline flagstat output records 1,233,446 alignments before and 755,187 after.
*Source: same notebook, cell 9.*

**`05e_mosdepth_region_cov.sl`** — `mosdepth --by all_regions.sorted.bed
--thresholds 1,3,10` on the primary-only BAM.
*Source: same notebook, cell 12.*

## 06_dnds

**`06a_build_sco_pairs.sh`** — subsets the SCO table to the common OG set from
the HEB step (`common_ogs_vcf_filtOG.txt`, 6528 OGs) and cuts it into
per-lineage A-vs-B gene ID pair tables (`AXG_SCO.tsv`, `AXP_SCO.tsv`,
`AXI_WB_SCO.tsv`).
*Source: `5. dN_dS/codeml.ipynb` cell 2.*

**`06b_extract_cds_pairs.sh`** — `samtools faidx` to pull the CDS for each A and
B gene ID per lineage.
*Source: same notebook, cell 4.*

**`06c_pair_by_og.py`** — helper: writes one FASTA per orthogroup containing
that orthogroup's A and B sequence, which is what codeml needs for a pairwise
comparison. Logs any OG with a missing sequence.
*Source: `5. dN_dS/pair_by_og.py` (whole file).*

**`06c_run_pair_by_og.sh`** — the three calls to it, one per lineage.
*Source: `codeml.ipynb` cell 5.*

**`06d_codeml_test_run.sh`** — the single-orthogroup test (OG0002866) used to
check the chain before scaling up: transeq → MAFFT → PAL2NAL → Gblocks →
codeml. Includes the conda env creation line (commented).
*Source: same notebook, cell 7.*

**`06e_codeml_array.sl`** — the production run. One SLURM array task per lineage
(1=AXG, 2=AXP, 3=AXI), orthogroups fanned out across the allocated CPUs with
`xargs -P`, resume-safe (an OG with a non-empty output is skipped), failures
logged per lineage rather than killing the task. Chain per OG: `transeq -trim Y
-clean Y` → `mafft --auto --thread 1` → `pal2nal.pl -output fasta -nogap` →
`Gblocks -t=c -e=-gb1 -b4=10 -d=y -b1=2 -b2=2` → `codeml` with `model = 0`
(pairwise one-ratio). **See Known issues #6.**
*Source: same notebook, cell 8.*

**`06f_parse_codeml.sh`** — awk-parses each codeml output for Gene_1, Gene_2, t,
S, N, dN/dS, dN, dS into a per-lineage table and a combined
`all_lineages_AvB_dNdS_combined.tsv`.
*Source: same notebook, cell 10.*

**`codeml.ctl`** — codeml control template (`runmode = -2`, `seqtype = 1`,
`CodonFreq = 2`, `omega = 0.5`, `getSE = 1`). `seqfile`, `outfile` and `model`
are overwritten per OG by `06e`.

**`OPMG_template_codeml.sh`** — the BRB/OPMG template the parsing logic in
`06f` was based on. Reference only; not part of the run.

## 07_promoter_divergence

The whole section was repeated at 500 bp, 1000 bp and 2000 bp upstream of the
TSS, because the definition of a promoter is arbitrary. The saved scripts hold
whichever length was set last.

**`07a_extract_promoters.sh`** — gene BEDs from the GFFs
(`chrom, start-1, end, gene_id, ., strand`), then `bedtools flank -l 2000 -r 0
-s` for the strand-aware upstream region, then `bedtools getfasta -name -s`
(reverse-complements minus-strand promoters so every sequence reads 5'→3'
relative to its own gene), then a header cleanup from
`>chr06_A3-g495::chr06_A3:83084-84084(-)` to `>chr06_A3-g495`.
*Source: `6. promoter divergence/6a_promoter_divergence.ipynb` cell 2.*

**`07b_sco_promoter_ids.sh`** — per-lineage gene ID lists with `.t1` stripped so
they match the promoter FASTA headers.
*Source: same notebook, cell 4.*

**`07c_extract_sco_promoters.sh`** — `samtools faidx -r` to pull just the HEB
orthogroups' promoters. Inline note: 6528 promoters per lineage × haplotype.
*Source: same notebook, cell 5.*

**`07d_pair_promoters_by_og.sh`** — `.t1`-stripped copies of the SCO tables,
then `pair_by_og.py` (reused from the codeml pipeline) to write one FASTA per
orthogroup.
*Source: same notebook, cell 7.*

**`07e_align_mafft.sl`** — `mafft --auto --thread 1` over every pair, per
lineage.
*Source: same notebook, cell 9.*

**`07f_gblocks.sh`** — Gblocks in DNA mode, array task per lineage:
`-t=d -b1=2 -b2=2 -b3=8 -b4=5 -b5=h -e=-gb1`. The comment block explains each
choice and notes that `-d=y` (used in the codon version) is not a real Gblocks
flag. `WORKDIR` points at `promoter_1000bp`; the header note says the script was
run for all three lengths, so this path was edited between runs.
*Source: `6. promoter divergence/6b_gblocks.sh` (whole file).*

**`07g_baseml.sh`** — FASTA→PHYLIP conversion and baseml on **one** orthogroup
(OG0002866), labelled "testing". **See Known issues #7.**
*Source: `6. promoter divergence/6c_baseml.sh` (whole file).*

**`baseml_promoter.ctl`** — baseml control template: `runmode = 0` (user tree;
with two taxa the single branch length *t* is the pairwise distance),
`model = 7` (REV/GTR), `fix_alpha = 0`, `ncatG = 4`, `getSE = 1`.

## 08_methylation

**`08a_q10_filter.sl`** — `NanoFilt -l 1000 -q 10` on the ONT 5mCG
modbasecalled reads, array over axg/axi/axp, plus a NanoPlot block for raw vs
Q10 read stats. **See Known issues #8.**
*Source: `7. methylation/a_q10_filtering.sh` (whole file).*

**`08b_map_all_to_haploid.sl`** — maps **all** Q10 reads of a lineage to each
haplotype separately (`minimap2 -ax map-ont --secondary=no -y`, `-y` carries the
methylation tags through), Qualimap + `modkit summary`, then drops supplementary
alignments (`-F 2048`) and re-QCs. Four sbatch blocks in one file: axi, axp,
axp again, axg. **See Known issues #9.**
*Source: `7. methylation/b_map_all_to_haploid.sh` (whole file).*

**`08c_split_by_subgenome.sl`** — assigns each read to a subgenome by comparing
its alignment score (AS) between the two haplotypes, primary alignments only
(simpler than aggregating across split mappings). Three parts in one file: a
samtools/awk block extracting per-read NM and AS; an R block classifying each
read as hap1/hap2/equal and writing the read ID lists; and a `seqtk subseq` +
NanoPlot block writing a FASTQ per partition. Inline result for axi: 2,093,640
A / 3,340,698 B / 76,387 equal. **See Known issues #10 and #11.**
*Source: `7. methylation/c_axi_split_by_sg.sl` (whole file).*

**`08d_remap_to_haploid.sl`** — remaps each partition to its own haplotype
assembly, so the pileup is built only from reads that belong to that haplotype.
*Source: `7. methylation/d_axi_remap_to_haploid.sh` (whole file).*

**`08e_bedmethyl_pileup.sl`** — `modkit pileup --cpg --only-tabs` → bedMethyl,
`awk '$4 == "m"'` to keep 5mC rows, then coverage and deletion filtering. Two
filter sets were made (`mincov5` and `mincov3`, both `maxcov30`, deletion
fraction < 0.6); mincov3 is what the later scripts use. Inline global CpG
methylation: mincov3 17.10% (A) / 17.56% (B1); mincov5 16.75% / 17.46%.
*Source: `7. methylation/e_axi_bedmethyl.sh` (whole file).*

**`08f_gene_promoter_methylation.sh`** — sorts the filtered bedMethyl and the
gene BEDs, then `bedtools map -c 12,13,12 -o sum,sum,count -null 0` to give each
gene its summed N_mod, summed N_canonical and CpG site count (the site count is
the QC filter used later to drop genes with too few CpGs before computing
weighted methylation). `-null 0` keeps genes with no overlapping CpGs.
*Source: `7. methylation/f_deeptools.ipynb` cell 1.*

**`08g_subset_beds_by_HEB_category.sh`** — splits the gene BEDs by haplotype ×
HEB category (A_dominant, B1_dominant, Nondominant) using gene ID lists written
by the R step.
*Source: same notebook, cell 4.*

**`08h_bedmethyl_to_bigwig.sh`** — `modkit bedmethyl tobigwig --mod-code m`.
*Source: same notebook, cell 6.*

**`08i_deeptools_profiles.sh`** — `computeMatrix scale-regions -b 2000 -a 2000`
and `plotProfile --yMax 100`, per haplotype across the three HEB categories.
*Source: same notebook, cell 8.*

**`08j_promoter_methylation.sh`** — the same `bedtools map` aggregation onto the
2000 bp promoter BEDs instead of genes. Inline counts: 33,403 (A) and 29,754
(B1) promoters.
*Source: `7. methylation/g_correlation_wHEB.ipynb` cell 1.*

## 09_chr_tracks

**`09a_make_windows.sh`** — `.sizes` from each `.fai` and `bedtools makewindows
-w 1000000`, giving the common 1 Mb grid for all tracks.
*Source: `4. HEB_along_chr_tracks.ipynb` cell 1.*

**`09b_gene_density.sh`** — `bedtools intersect -c` of genes per window.
*Source: same notebook, cell 3.*

**`09c_softmask_to_bed.py`** — converts the lowercase (softmasked) runs of a
FASTA into BED3.
*Source: same notebook, cell 5.*

**`09d_repeat_density.sh`** — runs the above per haplotype, then `bedtools
coverage` against the 1 Mb windows. Skips the non-`_nounloc` AXP assemblies.
*Source: same notebook, cell 6.*

**`09e_repeat_density_whole_genome.sl`** — the same track on the whole-genome
assemblies, including AXW2 hap1/hap2 and cli, with a per-genome chromosome name
pattern (cli uses `scaffold_`, the rest `chr`). **See Known issues #13.**
*Source: same notebook, cell 7.*

**`09f_tidk_telomere_dropped.sl`** — `tidk search --string TTAGG --window
1000000`. Run, then dropped as uninformative; kept here for the record.
*Source: same notebook, cell 9.*

## 10_enrichment

**`10a_getenrich_prep.sh`** — adds the `.t1` suffix to the background and
foreground gene ID lists so they match the protein FASTA, checks how many match,
and pulls the protein sequences with `seqtk subseq`. **See Known issues #14.**
*Source: `getenrich.ipynb` cell 0.*

**`10b_annot_file_maker.sh`** — runs getENRICH's `annot_file_maker.sh` over the
eggNOG annotations plus BlastKOALA and KAAS outputs, then repairs the gene IDs
(the tool strips the hyphen, so `chr01_A1g5` is sed'd back to `chr01_A1-g5`).
**See Known issues #15.**
*Source: same notebook, cell 1.*

**`10c_config.json`** — the getENRICH config for one contrast (axg_ovary_A),
listing input files, output directory and the ScriptBase R scripts. Paths are
absolute to that contrast, so this is a template to copy per contrast.
*Source: same notebook, cell 2.*

**`10d_getenrich_run.sh`** — the getENRICH call with the plot flags, plus the
one-off R package installs (commented, noted as >1 h).
*Source: same notebook, cell 3.*

## 11_popgen_pca

A separate strand from the EAGLE-RC path. All samples are mapped to **one**
common reference so genotypes are comparable across lineages, and PCR
duplicates are removed (duplicates inflate coverage at highly expressed loci
and would give false high allele frequencies). The whole thing was done twice,
once against cli and once against the AXX A1 haplotype.

cli reference:
- **`11a_star_map_to_cli.sl`** — STAR index, map, `-q 255` for uniquely mapped
  reads, Picard MarkDuplicates `--REMOVE_DUPLICATES true`, flagstat before and
  after, intermediates deleted. *`bcftools_cliRef.ipynb` cell 1.*
- **`11b_bcftools_call_cli.sl`** — `bcftools mpileup --annotate AD,DP,SP
  --min-BQ 20` then `call --multiallelic-caller --variants-only --ploidy 2
  -f GQ,GP`, plus `bcftools stats`. *cell 3.*
- **`11c_vcf_stats_cli.sl`** — `vcfrandomsample -r 0.003` then vcftools
  per-variant (`--freq2`, `--site-mean-depth`, `--site-quality`,
  `--missing-site`) and per-individual (`--depth`, `--missing-indv`, `--het`)
  stats, for choosing thresholds. *cell 5.*
- **`11d_filter_samples_cli.sl`** — drops CLM and ovary (`-O-`) samples. *cell 8.*
- **`11e_filter_sites_cli.sl`** — four threshold combinations so the PCA could be
  checked for filtering sensitivity. *cell 10.* **See Known issues #16.**

AXX A1 reference — the same five steps:
- **`11f_star_map_to_axxA1.sl`** (*`bcftools_axx_A1ref.ipynb`* cell 1),
  **`11g_bcftools_call_axxA1.sl`** (cell 3), **`11h_vcf_stats_axxA1.sl`**
  (cell 5), **`11i_filter_samples_axxA1.sl`** (cell 8),
  **`11j_filter_sites_axxA1.sl`** (cell 10). Inline counts: 44,652,182 raw SNPs;
  filtered sets of 166,246 / 285,896 / 25,059,727 / 248,160.
  **See Known issues #17.**

Both references:
- **`11k_filter_noAXXBG_both_refs.sh`** — a second sample filter applied to the
  `minDP10_maxDP200_miss80` VCF of each reference, excluding `AXX-BG` and `CLF`
  and re-filtering at `--max-missing 0.5`. Inline results: cli 94,875 sites /
  39 of 74 individuals; axxA1 98,126 sites / 39 of 74.
  *`bcftools_cliRef.ipynb` cell 12.*
- **`11l_compile_mapping_stats.py`** — collates the mapping statistics.
  *`1. Pop gene PCA plots/compile_mapping_stats.py` (whole file).*

mtDNA:
- **`11m_map_AXXWB_to_mtDNA.sl`** — maps AXX-WB-L reads to a 744 bp mtDNA
  reference (`--genomeSAindexNbases 7` for the short genome), same unique +
  dedup filtering. *`map_AXX-WB_to_mtDNA.ipynb` cell 1.*
- **`11n_mtdna_consensus.sl`** — haploid calling (`--ploidy 1`) and
  `bcftools consensus --iupac-codes` per sample, header renamed to the sample
  name. *cell 3.*

---

# Known issues and inconsistencies

Found while reorganising. Nothing here was changed in the scripts — these are
things to resolve or to state explicitly in the methods.

### Affects results

**1. featureCounts strandedness on AXP (`03a`).** The main per-lineage loop
counts with `-p -T 4 -s 2 -B -C`. The later AXP-MK / AXP-WB re-run blocks and
the rRNA-excluded B re-count use `-p ... -B -C` only — **no `-s 2`**. The
libraries are reverse-stranded, so every other lineage was counted stranded
while the AXP per-population counts were counted unstranded. If the AXP counts
used downstream came from those blocks, they are not comparable to the rest.
Either the omission was deliberate (and should be justified) or the AXP counts
need regenerating with `-s 2`. `-T` only affects speed, not the result.

**2. Two generations of AXP counts (`03a`).** The main loop counts all AXP
samples pooled (`*AXP*.${HAP}.ref.ref.bam` via the lineage glob); the second
block re-counts them split into WB and MK; the third re-counts B without the
rRNA locus. Three sets of AXP count files exist with different names. Which set
went into DESeq2 should be recorded.

**3. `03c_calcTPM.R` input list is out of date.** It lists
`axp_A1_eagleVCF_gene_counts.txt` **twice** (a duplicate line), includes the
discontinued `axx_A1` and `axx_A3` tables, and does **not** include the WB/MK
split files or the rRNA-excluded B counts. So the TPM/RPKM tables were built
from the pooled AXP counts, not from the per-population or rRNA-corrected ones.

**4. `SCO_axg_axp_axi_allhaps_withCli.tsv` is written twice (`04c`).** Cell 43
writes it from the axx-unconstrained set; cells 45–49 then overwrite the same
filename with the stricter true-1:1-including-cli set, with the comment "this
replaces the incorrectly built withAxxCli file". The final file on disk is the
strict version, but any analysis run between the two writes used the earlier
one.

**5. Gblocks `-d=y` does nothing (`06e`).** `-d` is not a Gblocks flag — the
comment block in `07f` says so explicitly. The codon alignments were therefore
trimmed with Gblocks' **default** gap handling, not "allow gaps in selected
blocks" as the inline comment in `06e` claims. The promoter version (`07f`)
uses `-b5=h`, which is the real gap-tolerance lever. The dN/dS and promoter
analyses consequently used different gap policies.

**6. No production baseml script (`07g`).** The only baseml script in the
original folder is the single-orthogroup "testing" run on OG0002866. Whatever
looped it over all 6528 orthogroups per lineage is not in the folder, so the
promoter divergence results cannot currently be reproduced from this record.
This is the biggest gap — if that script still exists somewhere it should be
added as `07h`.

**7. `08c` NanoPlot block writes to an unset variable.** The third block
references `${OUTDIR}` for all three NanoPlot output paths, but that block sets
`stats_dir`, not `OUTDIR`. As written the outputs would land in
`/nanoplot_b/` etc. relative to root, or fail.

**8. `08c` NanoPlot labels are swapped.** `axi_A_reads_Q10.fastq` is written to
`nanoplot_b/` and `axi_B_reads_Q10.fastq` to `nanoplot_a/`.

**9. `10b` commands are out of order.** The cell runs `annot_file_maker.sh`,
then greps `3kegg_annotationTOgenes_fixed.sb`, and only *then* creates that
fixed file with the sed. The grep as written runs against a file that does not
exist yet.

**10. `10a` extracts the background twice.** The `seqtk subseq` call on
`background_ids_for_fasta.txt` is duplicated, and
`foreground_proteins.faa` is never created despite
`foreground_ids_for_fasta.txt` being built.

### Cosmetic or non-blocking

**11. `02g` output path.** The axi_PG EAGLE script writes to
`axi_PG/eagle_out_2`, while `03a` counts from `axi_PG/eagle_out`. Worth
confirming which directory the counted BAMs came from.

**12. AXX is not a homeolog contrast.** The AXX A1-vs-A3 EAGLE run is in the
original `discontinued_axx/` folder and is excluded here, but AXX still appears
in `02a`'s notes, `02i`, `03a`'s main loop and `03c`'s file list. AXX has no B
subgenome, so A1 vs A3 compares two A haplotypes, not homeologs.

**13. `05b` line continuations are broken.** The `python3` invocation has
trailing whitespace after the backslashes, which stops bash treating them as
continuations. The inline example output also shows a third column named
`displaced_A_taxa`, whereas `05a` writes `intruders_in_target_mrca` — the
output shown predates the current script.

**14. `06a` has a bare `wc -l`.** No filename, so it reads stdin and hangs or
does nothing; the intended count is in the comment on the next line.

**15. `08a` and `08b` each contain several jobs in one file.** `08a` holds the
NanoFilt array plus a NanoPlot job that reads from
`methylation_trial/inputs` rather than `methylation/data`. `08b` holds four
sbatch blocks, two of which (axp) are byte-identical duplicates.

**16. `09e` writes to a scratch path.** `OUT_DIR` is
`/nesi/nobackup/ga02470/test`, so those outputs may since have been cleaned up.

**17. `11e` / `11j` reuse a variable.** `PRE3` is assigned twice for two
different filters. The output filenames differ so the files are fine, but both
`echo` lines report "Filter 3".

**18. Reference asymmetry in `11a` vs `11f`.** The cli mapping has no
`--twopassMode`; the axxA1 mapping uses `--twopassMode Basic` and has its STAR
index step commented out. The two reference runs are therefore not strictly
parallel.

---

# What is not in this folder

**The R analysis.** DESeq2 differential expression, the HEB categories, the
glmmTMB Gamma GLMM (`HEB_mag ~ Population + Tissue + log2(baseMean) + (1|OG)`),
`car::Anova` / `emmeans`, the expression density plots, and the methylation and
divergence correlations all live under
`/nesi/nobackup/ga02470/rnaseq_map/RNAseq_DC/deseq2_eagleVCF_filtOG/` and in the
R project directory. That step sits between `04_orthologs` and `05_phasing_qc`
and produces two files the later steps depend on:

- `common_ogs_vcf_filtOG.txt` — the filtered common orthogroup set (6528 OGs),
  read by `06a`
- `background_genes.txt` / `genes_of_interest.txt` per contrast, read by `10a`

Adding those scripts as `05_heb_model/` would make the record complete end to
end.

**Discontinued work**, left in the original folders and excluded here: the
`___`/`__`/`discontinued_` prefixed files, the EAGLE-RC **ngi mode** branch
(`ngi mode/`, superseded by VCF mode), the AXG and AXI_PG pre-consensus EAGLE
scripts (`1c` cell 5, marked "old script which i discontinued", and `1a`
cell 5 — both lack the `ref2_consensus.py` step), the per-lineage featureCounts
drafts inside the EAGLE notebooks (`1a` cell 7, `1b` cell 6, `1c` cell 7, `1d`
cell 6 — two marked `--> to do`, and all four still hardcode
`LINEAGE="axi"`, superseded by `03a`), the AXP/AXG/AXI mapping trials, MCscan,
LAST-EAGLE, the Timema-style STAR runs, and the AXX EAGLE VCF run.

**Not recorded anywhere:** a sample sheet mapping each library to its lineage,
population and tissue. Sample identity currently exists only inside the FASTQ
file names. For publication this is the most fragile link in the chain and is
worth writing out as a TSV alongside this folder.

---

# Appendix: provenance of this folder

Every file here is either a verbatim script or one of the two Markdown files —
there is nothing to clean up or weed out.

This folder was assembled from the original notebooks and shell scripts in the
parent `HEB/` directory, which remain untouched and are still the source of
record. Note that the parent `eagleVCF_pipeline/` directory also contains an
earlier draft set from a first pass at this reorganisation: those files are
paraphrased rewrites, not originals, and are superseded by everything in here.
If you keep only one copy, keep this one.
