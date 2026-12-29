#!/bin/bash

set -euo pipefail

GTF="star_r/gencode.vM39.annotation.gtf"
READ_LENGTH=151
THREADS=4

mkdir -p rmats_151

# 1. KO-HP vs WT-HP
rmats.py \
    --b1 groups/KO_HP.txt \
    --b2 groups/WT_HP.txt \
    --gtf "$GTF" \
    -t paired \
    --readLength $READ_LENGTH \
    --variable-read-length \
    --nthread $THREADS \
    --task both \
    --novelSS \
    --anchorLength 1 \
    --od rmats_151/KO_HP_vs_WT_HP \
    --tmp rmats_151/tmp_KO_HP_vs_WT_HP

# 2. KO-CTX vs WT-CTX
rmats.py \
    --b1 groups/KO_CTX.txt \
    --b2 groups/WT_CTX.txt \
    --gtf "$GTF" \
    -t paired \
    --readLength $READ_LENGTH \
    --variable-read-length \
    --nthread $THREADS \
    --task both \
    --novelSS \
    --anchorLength 1 \
    --od rmats_151/KO_CTX_vs_WT_CTX \
    --tmp rmats_151/tmp_KO_CTX_vs_WT_CTX

# 3. WT-CTX vs WT-HP
rmats.py \
    --b1 groups/WT_CTX.txt \
    --b2 groups/WT_HP.txt \
    --gtf "$GTF" \
    -t paired \
    --readLength $READ_LENGTH \
    --variable-read-length \
    --nthread $THREADS \
    --task both \
    --novelSS \
    --anchorLength 1 \
    --od rmats_151/WT_CTX_vs_WT_HP \
    --tmp rmats_151/tmp_WT_CTX_vs_WT_HP
