#!/bin/bash

# Number of threads
threads=20

mkdir -p star_r/mm_star

# Download the mouse reference genome
wget -c https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39/GRCm39.primary_assembly.genome.fa.gz \
    -O star_r/GRCm39.primary_assembly.genome.fa.gz
gunzip star_r/GRCm39.primary_assembly.genome.fa.gz

# Download the mouse annotation
wget -c https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M39/gencode.vM39.annotation.gtf.gz \
    -O star_r/gencode.vM39.annotation.gtf.gz
gunzip star_r/gencode.vM39.annotation.gtf.gz

# STAR genome indexing
genome=star_r/GRCm39.primary_assembly.genome.fa
gtf=star_r/gencode.vM39.annotation.gtf

STAR --runThreadN $threads \
    --runMode genomeGenerate \
    --genomeFastaFiles $genome \
    --sjdbGTFfile $gtf \
    --genomeDir star_r/mm_star

# STAR alignment
for sample in $(cat sample_id.txt)
do
    fp=Trim_galore/${sample}_R1_val_1.fq.gz
    fr=Trim_galore/${sample}_R2_val_2.fq.gz

    STAR --runThreadN $threads \
        --genomeDir star_r/mm_star \
        --readFilesIn $fp $fr \
        --outSAMtype BAM SortedByCoordinate \
        --sjdbGTFfile $gtf \
        --outSAMunmapped Within \
        --outSAMattributes NH HI AS NM MD XS \
        --twopassMode Basic \
        --alignSJDBoverhangMin 1 --alignSJoverhangMin 8 \
        --alignEndsType EndToEnd \
        --outSAMstrandField intronMotif \
        --readFilesCommand zcat \
        --outFileNamePrefix star_r/${sample}_star_r
done

# Generate the alignment quality report
multiqc star_r -o star_r/multiQCreports
