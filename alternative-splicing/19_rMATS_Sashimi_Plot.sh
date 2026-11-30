
# Note: from https://github.com/Xinglab/rmats2sashimiplot to make it dimension able . 


#!/bin/bash
#SBATCH --job-name=Sashimi_mouse
#SBATCH --mem=16G
#SBATCH --cpus-per-task=4

set -euo pipefail

echo "Starting sashimi plot generation..."


# Step 1: Create output directory

mkdir -p rmats/sashimi_plots


# Step 2: Generate grouping file
# Group 1: PCIF1_KO, 3 replicates
# Group 2: WT, 3 replicates

cat > rmats/grouping.gf <<'EOF'
PCIF1_KO: 1-3
WT: 4-6
EOF


# Step 3: Generate sashimi plots for SE events

python src/rmats2sashimiplot/rmats2sashimiplot.py \
--b1 pcif.txt \
--b2 wt.txt \
--event-type SE \
-e se_filtered_St6galnac6_C4b.txt \
--l1 "PCIF1_KO" \
--l2 "WT" \
--exon_s 1 \
--intron_s 15 \
--font-size 10 \
--fig-height 3 \
--fig-width 2 \
--no-text-background \
--group-info rmats/grouping.gf \
-o se3_group3


echo "Sashimi plots generated successfully."
