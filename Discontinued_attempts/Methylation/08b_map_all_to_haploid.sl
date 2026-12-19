#!/bin/bash -e

#SBATCH --job-name=map_axi
#SBATCH --output=log/%x.%j.%a.out
#SBATCH --error=log/%x.%j.%a.err
#SBATCH --time=1-00:00:00
#SBATCH --mem=100G
#SBATCH --account=ga02470
#SBATCH --mail-user gandhit@landcareresearch.co.nz
#SBATCH --mail-type=ALL
#SBATCH --cpus-per-task=32
#SBATCH --array=1-2

module purge && ml minimap2/2.30-GCC-12.3.0 SAMtools/1.23.1-GCC-12.3.0 modkit/0.5.0-GCC-12.3.0

# array index 1 -> A haplotype, index 2 -> B1 haplotype
REF_PRES=(axi_A axi_B1)
ref_pre="${REF_PRES[$((SLURM_ARRAY_TASK_ID - 1))]}"
ref="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/haps/${ref_pre}_softmasked.fa"
inreads="/nesi/nobackup/ga02470/methylation/data/axi_modcalls_5mCG_Q10.fastq.gz"

cd /nesi/nobackup/ga02470/methylation/1_map_to_haploid

echo "Array task $SLURM_ARRAY_TASK_ID -> mapping to $ref_pre ($ref)"

# Mapping reads to ref
minimap2 -t ${SLURM_CPUS_PER_TASK} -d ${ref_pre}.mmi ${ref}
minimap2 -ax map-ont --secondary=no -y -t ${SLURM_CPUS_PER_TASK} ${ref_pre}.mmi ${inreads} | samtools sort -@8 -o all_to_${ref_pre}.sorted.bam
samtools index -c all_to_${ref_pre}.sorted.bam

# qualimap
/nesi/project/ga02470/software/QualiMap/qualimap_v2.3/qualimap bamqc -bam all_to_${ref_pre}.sorted.bam -outdir qualimap_all_to_${ref_pre} -c --java-mem-size=420G

# methylation summary
modkit summary all_to_${ref_pre}.sorted.bam > modkit_${ref_pre}.sorted.txt

# Filter supplementary aln
samtools view -@ 8 -h -F 2048 all_to_${ref_pre}.sorted.bam | samtools sort -@ 8 -o all_to_${ref_pre}.nosupp.sorted.bam

# QC filtered BAM
/nesi/project/ga02470/software/QualiMap/qualimap_v2.3/qualimap bamqc -bam all_to_${ref_pre}.nosupp.sorted.bam -outdir qualimap_all_to_${ref_pre}.nosupp -c --java-mem-size=420G
modkit summary all_to_${ref_pre}.nosupp.sorted.bam > modkit_${ref_pre}.nosupp.sorted.txt

echo "Array task $SLURM_ARRAY_TASK_ID done: $ref_pre"


#----------------------------------------------------------------------------------


#!/bin/bash -e

#SBATCH --job-name=map_axp
#SBATCH --output=log/%x.%j.%a.out
#SBATCH --error=log/%x.%j.%a.err
#SBATCH --time=1-00:00:00
#SBATCH --mem=100G
#SBATCH --account=ga02470
#SBATCH --mail-user gandhit@landcareresearch.co.nz
#SBATCH --mail-type=ALL
#SBATCH --cpus-per-task=32
#SBATCH --array=1-2

module purge && ml minimap2/2.30-GCC-12.3.0 SAMtools/1.23.1-GCC-12.3.0 modkit/0.5.0-GCC-12.3.0

# array index 1 -> A1 haplotype (nounloc), index 2 -> B haplotype
# ref_pre is used for output naming; ref_file is the actual fasta filename
# (kept separate since the A1 nounloc fasta has a longer name than the
# short "axp_A1" label used for output files)
REF_PRES=(axp_A1 axp_B)
REF_FILES=(axp_A1_nounloc_softmasked.fasta axp_B_softmasked.fasta)

ref_pre="${REF_PRES[$((SLURM_ARRAY_TASK_ID - 1))]}"
ref_file="${REF_FILES[$((SLURM_ARRAY_TASK_ID - 1))]}"
ref="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/haps/${ref_file}"
inreads="/nesi/nobackup/ga02470/methylation/data/axp_modcalls_5mCG_Q10.fastq.gz"

cd /nesi/nobackup/ga02470/methylation/1_map_to_haploid

echo "Array task $SLURM_ARRAY_TASK_ID -> mapping to $ref_pre ($ref)"

# Mapping reads to ref
minimap2 -t ${SLURM_CPUS_PER_TASK} -d ${ref_pre}.mmi ${ref}
minimap2 -ax map-ont --secondary=no -y -t ${SLURM_CPUS_PER_TASK} ${ref_pre}.mmi ${inreads} | samtools sort -@8 -o all_to_${ref_pre}.sorted.bam
samtools index -c all_to_${ref_pre}.sorted.bam

# qualimap
/nesi/project/ga02470/software/QualiMap/qualimap_v2.3/qualimap bamqc -bam all_to_${ref_pre}.sorted.bam -outdir qualimap_all_to_${ref_pre} -c --java-mem-size=420G

# methylation summary
modkit summary all_to_${ref_pre}.sorted.bam > modkit_${ref_pre}.sorted.txt

# Filter supplementary aln
samtools view -@ 8 -h -F 2048 all_to_${ref_pre}.sorted.bam | samtools sort -@ 8 -o all_to_${ref_pre}.nosupp.sorted.bam

# QC filtered BAM
/nesi/project/ga02470/software/QualiMap/qualimap_v2.3/qualimap bamqc -bam all_to_${ref_pre}.nosupp.sorted.bam -outdir qualimap_all_to_${ref_pre}.nosupp -c --java-mem-size=420G
modkit summary all_to_${ref_pre}.nosupp.sorted.bam > modkit_${ref_pre}.nosupp.sorted.txt

echo "Array task $SLURM_ARRAY_TASK_ID done: $ref_pre"


#----------------------------------------------------------------------------------


#!/bin/bash -e

#SBATCH --job-name=map_axp
#SBATCH --output=log/%x.%j.%a.out
#SBATCH --error=log/%x.%j.%a.err
#SBATCH --time=1-00:00:00
#SBATCH --mem=100G
#SBATCH --account=ga02470
#SBATCH --mail-user gandhit@landcareresearch.co.nz
#SBATCH --mail-type=ALL
#SBATCH --cpus-per-task=32
#SBATCH --array=1-2

module purge && ml minimap2/2.30-GCC-12.3.0 SAMtools/1.23.1-GCC-12.3.0 modkit/0.5.0-GCC-12.3.0

# array index 1 -> A1 haplotype (nounloc), index 2 -> B haplotype
# ref_pre is used for output naming; ref_file is the actual fasta filename
# (kept separate since the A1 nounloc fasta has a longer name than the
# short "axp_A1" label used for output files)
REF_PRES=(axp_A1 axp_B)
REF_FILES=(axp_A1_nounloc_softmasked.fasta axp_B_softmasked.fasta)

ref_pre="${REF_PRES[$((SLURM_ARRAY_TASK_ID - 1))]}"
ref_file="${REF_FILES[$((SLURM_ARRAY_TASK_ID - 1))]}"
ref="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/haps/${ref_file}"
inreads="/nesi/nobackup/ga02470/methylation/data/axp_modcalls_5mCG_Q10.fastq.gz"

cd /nesi/nobackup/ga02470/methylation/1_map_to_haploid

echo "Array task $SLURM_ARRAY_TASK_ID -> mapping to $ref_pre ($ref)"

# Mapping reads to ref
minimap2 -t ${SLURM_CPUS_PER_TASK} -d ${ref_pre}.mmi ${ref}
minimap2 -ax map-ont --secondary=no -y -t ${SLURM_CPUS_PER_TASK} ${ref_pre}.mmi ${inreads} | samtools sort -@8 -o all_to_${ref_pre}.sorted.bam
samtools index -c all_to_${ref_pre}.sorted.bam

# qualimap
/nesi/project/ga02470/software/QualiMap/qualimap_v2.3/qualimap bamqc -bam all_to_${ref_pre}.sorted.bam -outdir qualimap_all_to_${ref_pre} -c --java-mem-size=420G

# methylation summary
modkit summary all_to_${ref_pre}.sorted.bam > modkit_${ref_pre}.sorted.txt

# Filter supplementary aln
samtools view -@ 8 -h -F 2048 all_to_${ref_pre}.sorted.bam | samtools sort -@ 8 -o all_to_${ref_pre}.nosupp.sorted.bam

# QC filtered BAM
/nesi/project/ga02470/software/QualiMap/qualimap_v2.3/qualimap bamqc -bam all_to_${ref_pre}.nosupp.sorted.bam -outdir qualimap_all_to_${ref_pre}.nosupp -c --java-mem-size=420G
modkit summary all_to_${ref_pre}.nosupp.sorted.bam > modkit_${ref_pre}.nosupp.sorted.txt

echo "Array task $SLURM_ARRAY_TASK_ID done: $ref_pre"


#---------------------------------------------------------------------------------------------------


#!/bin/bash -e

#SBATCH --job-name=map_axg
#SBATCH --output=log/%x.%j.%a.out
#SBATCH --error=log/%x.%j.%a.err
#SBATCH --time=1-12:00:00
#SBATCH --mem=100G
#SBATCH --account=ga02470
#SBATCH --mail-user gandhit@landcareresearch.co.nz
#SBATCH --mail-type=ALL
#SBATCH --cpus-per-task=32
#SBATCH --array=1-2

module purge && ml minimap2/2.30-GCC-12.3.0 SAMtools/1.23.1-GCC-12.3.0 modkit/0.5.0-GCC-12.3.0

# array index 1 -> A1 haplotype, index 2 -> B haplotype
REF_PRES=(axg_A1 axg_B)
ref_pre="${REF_PRES[$((SLURM_ARRAY_TASK_ID - 1))]}"
ref="/nesi/nobackup/ga02470/acanthoxyla/GENOMES/softmasked_corrected_July2026/haps/${ref_pre}_softmasked.fasta"
inreads="/nesi/nobackup/ga02470/methylation/data/axg_modcalls_5mCG_Q10.fastq.gz"

cd /nesi/nobackup/ga02470/methylation/1_map_to_haploid
mkdir -p log

echo "Array task $SLURM_ARRAY_TASK_ID -> mapping to $ref_pre ($ref)"

# Mapping reads to ref
minimap2 -t ${SLURM_CPUS_PER_TASK} -d ${ref_pre}.mmi ${ref}
minimap2 -ax map-ont --secondary=no -y -t ${SLURM_CPUS_PER_TASK} ${ref_pre}.mmi ${inreads} | samtools sort -@8 -o all_to_${ref_pre}.sorted.bam
samtools index -c all_to_${ref_pre}.sorted.bam

# qualimap
/nesi/project/ga02470/software/QualiMap/qualimap_v2.3/qualimap bamqc -bam all_to_${ref_pre}.sorted.bam -outdir qualimap_all_to_${ref_pre} -c --java-mem-size=420G

# methylation summary
modkit summary all_to_${ref_pre}.sorted.bam > modkit_${ref_pre}.sorted.txt

# Filter supplementary aln
samtools view -@ 8 -h -F 2048 all_to_${ref_pre}.sorted.bam | samtools sort -@ 8 -o all_to_${ref_pre}.nosupp.sorted.bam

# QC filtered BAM
/nesi/project/ga02470/software/QualiMap/qualimap_v2.3/qualimap bamqc -bam all_to_${ref_pre}.nosupp.sorted.bam -outdir qualimap_all_to_${ref_pre}.nosupp -c --java-mem-size=420G
modkit summary all_to_${ref_pre}.nosupp.sorted.bam > modkit_${ref_pre}.nosupp.sorted.txt

echo "Array task $SLURM_ARRAY_TASK_ID done: $ref_pre"
