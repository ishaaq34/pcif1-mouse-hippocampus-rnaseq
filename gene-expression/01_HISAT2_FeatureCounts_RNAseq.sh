
#!/bin/bash
#SBATCH --mem=200G
#SBATCH --cpus-per-task=12

set -euo pipefail

threads=8

mkdir -p hisat_improv multiQCreports

# Step 1: Download mouse reference genome

echo "Step 1: Downloading mouse reference genome..."

wget -c \
https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/GRCm39.primary_assembly.genome.fa.gz \
-O hisat_improv/GRCm39.primary_assembly.genome.fa.gz

gunzip hisat_improv/GRCm39.primary_assembly.genome.fa.gz


# Step 2: Download GENCODE M36 annotation

echo "Step 2: Downloading mouse GTF annotation..."

wget -c \
https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36/gencode.vM36.primary_assembly.annotation.gtf.gz \
-O hisat_improv/gencode.vM36.annotation.gtf.gz

gunzip hisat_improv/gencode.vM36.annotation.gtf.gz


# Step 3: Extract splice sites and exons

echo "Step 3: Extracting splice sites and exons..."

hisat2_extract_splice_sites.py \
hisat_improv/gencode.vM36.annotation.gtf \
> hisat_improv/genome.ss

hisat2_extract_exons.py \
hisat_improv/gencode.vM36.annotation.gtf \
> hisat_improv/genome.exon


# Step 4: Build HISAT2 genome index

echo "Step 4: Building HISAT2 index..."

hisat2-build -p "$threads" \
--ss hisat_improv/genome.ss \
--exon hisat_improv/genome.exon \
hisat_improv/GRCm39.primary_assembly.genome.fa \
hisat_improv/GRCm39_M36


# Step 5: HISAT2 alignment and BAM sorting

echo "Step 5: Aligning samples using HISAT2..."

for sample in $(cat sample_id.txt)
do

    echo "Aligning sample: $sample"

    hisat2 -p "$threads" \
    -x hisat_improv/GRCm39_M36 \
    -1 Trim_galore/${sample}_R1_val_1.fq.gz \
    -2 Trim_galore/${sample}_R2_val_2.fq.gz \
    2> hisat_improv/${sample}_hisat2.log \
    | samtools sort -@ 3 \
    -o hisat_improv/${sample}_hisat_improv_sorted.bam -

    samtools index \
    hisat_improv/${sample}_hisat_improv_sorted.bam

    echo "Alignment completed: $sample"

done


# Step 6: Gene-level quantification with featureCounts

echo "Step 6: Running featureCounts..."

featureCounts \
-p --countReadPairs \
-s 0 \
-t exon \
-g gene_id \
-T "$threads" \
-a hisat_improv/gencode.vM36.annotation.gtf \
-o hisat_improv/gene_counts.txt \
hisat_improv/*_hisat_improv_sorted.bam


# Step 7: Post-alignment QC with Qualimap

echo "Step 7: Running Qualimap..."

for sample in $(cat sample_id.txt)
do

    qualimap bamqc \
    -bam hisat_improv/${sample}_hisat_improv_sorted.bam \
    -outdir hisat_improv/qualimap_output/${sample} \
    -nt 4

done


# Step 8: Generate MultiQC report

echo "Step 8: Running MultiQC..."

multiqc hisat_improv -o multiQCreports


echo "HISAT2 RNA-seq pipeline completed successfully."
