
#!/bin/bash
#SBATCH --job-name=rMATS_mouse
#SBATCH --mem=30G
#SBATCH --cpus-per-task=12

set -euo pipefail

threads=12

echo "Starting rMATS-turbo analysis..."


# Step 1: Create directories

mkdir -p rmats/out_wt_ko
mkdir -p rmats/tmp_wt_ko


# Step 5: Run rMATS-turbo

echo "Running differential alternative splicing analysis..."

rmats.py \
--b1 pcif.txt \
--b2 wt.txt \
--gtf star_r/gencode.vM36.annotation.gtf \
-t paired \
--readLength 150 \
--variable-read-length \
--nthread "$threads" \
--task both \
--novelSS \
--anchorLength 1 \
--od rmats/out_wt_ko \
--tmp rmats/tmp_wt_ko


echo "rMATS-turbo analysis completed successfully."
