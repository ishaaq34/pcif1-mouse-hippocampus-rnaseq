# turbo_paper_star_mapping.sh
# https://www.nature.com/articles/s41596-023-00944-2#Sec13


#!/bin/bash
#SBATCH --job-name=STAR_mouse
#SBATCH --mem=80G
#SBATCH --cpus-per-task=12

set -euo pipefail

threads=12

echo "Starting STAR RNA-seq alignment..."

# Step 1: Create directories

mkdir -p star_r/mm_star
mkdir -p star_r/multiQCreports


# Step 2: Download mouse reference genome

echo "Downloading GRCm39 reference genome..."

wget -c \
https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/GRCm39.primary_assembly.genome.fa.gz \
-O star_r/GRCm39.primary_assembly.genome.fa.gz

gunzip star_r/GRCm39.primary_assembly.genome.fa.gz


# Step 3: Download GENCODE M36 annotation

echo "Downloading GENCODE M36 annotation..."

wget -c \
https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.annotation.gtf.gz \
-O star_r/gencode.vM36.annotation.gtf.gz

gunzip star_r/gencode.vM36.annotation.gtf.gz


# Step 4: Define reference files

genome=star_r/GRCm39.primary_assembly.genome.fa
gtf=star_r/gencode.vM36.annotation.gtf


# Step 5: Build STAR genome index

echo "Building STAR genome index..."

STAR \
--runThreadN "$threads" \
--runMode genomeGenerate \
--genomeFastaFiles "$genome" \
--sjdbGTFfile "$gtf" \
--sjdbOverhang 149 \
--genomeDir star_r/mm_star

echo "STAR genome index completed."


# Step 6: Align all samples

echo "Starting STAR alignment..."

for sample in $(cat Sample_id2.txt)
do

    echo "Aligning sample: $sample"

    fp=Trim_galore/${sample}_R1_val_1.fq.gz
    fr=Trim_galore/${sample}_R2_val_2.fq.gz

    STAR \
    --runThreadN "$threads" \
    --genomeDir star_r/mm_star \
    --readFilesIn "$fp" "$fr" \
    --readFilesCommand zcat \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMunmapped Within \
    --outSAMattributes NH HI AS NM MD XS \
    --twopassMode Basic \
    --alignSJDBoverhangMin 1 \
    --alignSJoverhangMin 8 \
    --alignEndsType EndToEnd \
    --outSAMstrandField intronMotif \
    --outFileNamePrefix star_r/${sample}_star_r

    # Index sorted BAM

    samtools index \
    star_r/${sample}_star_rAligned.sortedByCoord.out.bam

    echo "Completed: $sample"

done


# Step 7: Generate MultiQC report

echo "Generating MultiQC report..."

multiqc star_r \
-o star_r/multiQCreports


echo "STAR alignment completed successfully."
