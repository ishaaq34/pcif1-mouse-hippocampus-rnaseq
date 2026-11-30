
# ============================================================
# RNA-seq Differential Gene Expression Analysis
# ComBat-seq Batch Correction and DESeq2
#
# Organism: Mus musculus
# Reference: GRCm39
# Annotation: GENCODE M36
# Samples: 30
# Conditions: 6
# Batches: 2
# ============================================================


# Step 1: Load libraries

library(DESeq2)
library(sva)
library(ggplot2)
library(rtracklayer)
library(openxlsx)


# ============================================================
# Step 2: Import featureCounts data
# ============================================================

fc <- read.delim(
  "hisat_improv/gene_counts.txt",
  comment.char = "#",
  check.names = FALSE
)

# featureCounts columns 1-6 contain gene information.
# Sample counts begin at column 7.

count_matrix <- as.matrix(fc[, 7:ncol(fc)])

rownames(count_matrix) <- fc$Geneid

# Extract sample names from BAM filenames

colnames(count_matrix) <- sub(
  "_hisat_improv_sorted\\.bam$",
  "",
  basename(colnames(count_matrix))
)

storage.mode(count_matrix) <- "integer"

dim(count_matrix)
head(count_matrix)


# ============================================================
# Step 3: Import GENCODE M36 gene annotation
# ============================================================

gtf <- rtracklayer::import(
  "hisat_improv/gencode.vM36.annotation.gtf"
)

gene_gtf <- as.data.frame(
  gtf[gtf$type == "gene"]
)

annotation <- unique(
  gene_gtf[, c("gene_id", "gene_name", "gene_type")]
)

head(annotation)


# ============================================================
# Step 4: Select protein-coding genes
# ============================================================

protein_coding_ids <- annotation$gene_id[
  annotation$gene_type == "protein_coding"
]

count_matrix <- count_matrix[
  rownames(count_matrix) %in% protein_coding_ids,
  ,
  drop = FALSE
]

# Retain Ensembl gene IDs for analysis.
# Gene symbols are added to the final results.

dim(count_matrix)


# ============================================================
# Step 5: Import experimental design
# ============================================================

sampleinfo <- read.delim(
  "design.txt",
  stringsAsFactors = FALSE
)

rownames(sampleinfo) <- sampleinfo$sample

# Match metadata order to count matrix

sampleinfo <- sampleinfo[
  colnames(count_matrix),
  ,
  drop = FALSE
]

sampleinfo$batch <- factor(sampleinfo$batch)

sampleinfo$condition <- factor(
  sampleinfo$condition,
  levels = c(
    "WT",
    "PCIF1_KO",
    "WT_1hr",
    "PCIF1_KO_1hr",
    "WT_24hr",
    "PCIF1_KO_24hr"
  )
)

table(sampleinfo$condition, sampleinfo$batch)

stopifnot(
  identical(colnames(count_matrix), rownames(sampleinfo))
)


# ============================================================
# Step 6: DESeq2 using original raw counts
# Batch included in design
# ============================================================

dds_raw <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = sampleinfo,
  design = ~ batch + condition
)

# Filter low-expression genes

dds_raw <- dds_raw[
  rowMeans(counts(dds_raw)) >= 10,
]

# Run DESeq2

dds_raw <- DESeq(dds_raw)

# Export normalized raw counts

normalized_counts_raw <- counts(
  dds_raw,
  normalized = TRUE
)

write.csv(
  normalized_counts_raw,
  "normalized_counts_raw.csv"
)


# ============================================================
# Step 7: Batch-effect correction using ComBat-seq
# ============================================================

batch_vec <- as.character(sampleinfo$batch)
group_vec <- as.character(sampleinfo$condition)

combat_counts <- ComBat_seq(
  counts = count_matrix,
  batch = batch_vec,
  group = group_vec,
  full_mod = TRUE
)

# Export batch-corrected integer counts

write.csv(
  combat_counts,
  "counts_combat_seq_corrected.csv"
)


# ============================================================
# Step 8: DESeq2 using ComBat-seq corrected counts
# ============================================================

dds_c <- DESeqDataSetFromMatrix(
  countData = round(combat_counts),
  colData = sampleinfo,
  design = ~ condition
)

# Filter low-expression genes

dds_c <- dds_c[
  rowMeans(counts(dds_c)) >= 10,
]

# Perform differential expression analysis

dds_c <- DESeq(dds_c)

# Extract normalized corrected counts

normalized_counts_c <- counts(
  dds_c,
  normalized = TRUE
)

write.csv(
  normalized_counts_c,
  "normalized_counts_combatseq.csv"
)


# ============================================================
# Step 9: PCA before batch correction
# ============================================================

vsd_raw <- vst(dds_raw, blind = TRUE)

p1 <- plotPCA(
  vsd_raw,
  intgroup = "condition"
) + ggtitle("PCA Before Correction - Condition")

ggsave(
  "PCA_before_condition.png",
  p1,
  width = 6,
  height = 5,
  dpi = 300
)

p2 <- plotPCA(
  vsd_raw,
  intgroup = "batch"
) + ggtitle("PCA Before Correction - Batch")

ggsave(
  "PCA_before_batch.png",
  p2,
  width = 6,
  height = 5,
  dpi = 300
)


# ============================================================
# Step 10: PCA after ComBat-seq correction
# ============================================================

vsd_corrected <- vst(dds_c, blind = TRUE)

p3 <- plotPCA(
  vsd_corrected,
  intgroup = "condition"
) + ggtitle("PCA After Correction - Condition")

ggsave(
  "PCA_after_condition.png",
  p3,
  width = 6,
  height = 5,
  dpi = 300
)

p4 <- plotPCA(
  vsd_corrected,
  intgroup = "batch"
) + ggtitle("PCA After Correction - Batch")

ggsave(
  "PCA_after_batch.png",
  p4,
  width = 6,
  height = 5,
  dpi = 300
)


# ============================================================
# Step 11: Define differential expression comparisons
# ============================================================

contrasts_list <- list(

  PCIF1_KO_vs_WT = c(
    "condition",
    "PCIF1_KO",
    "WT"
  ),

  PCIF1_KO_1hr_vs_KO = c(
    "condition",
    "PCIF1_KO_1hr",
    "PCIF1_KO"
  ),

  PCIF1_KO_24hr_vs_KO = c(
    "condition",
    "PCIF1_KO_24hr",
    "PCIF1_KO"
  ),

  WT_1hr_vs_WT = c(
    "condition",
    "WT_1hr",
    "WT"
  ),

  WT_24hr_vs_WT = c(
    "condition",
    "WT_24hr",
    "WT"
  )
)


# ============================================================
# Step 12: Define significance thresholds
# ============================================================

lfc_threshold <- 0.5
padj_threshold <- 0.05


# ============================================================
# Step 13: Extract differential expression results
# Uses ComBat-seq corrected DESeq2 object (dds_c)
# ============================================================

all_results <- list()
significant_results <- list()

summary_table <- data.frame(
  Contrast = character(),
  Total_Genes = integer(),
  Tested_Genes = integer(),
  Upregulated = integer(),
  Downregulated = integer(),
  Significant_Genes = integer()
)

for (nm in names(contrasts_list)) {

  cat("Processing:", nm, "\n")

  res <- results(
    dds_c,
    contrast = contrasts_list[[nm]],
    alpha = padj_threshold
  )

  res <- as.data.frame(res)

  res$Geneid <- rownames(res)

  # Add gene symbols and gene types

  idx <- match(
    res$Geneid,
    annotation$gene_id
  )

  res$gene_name <- annotation$gene_name[idx]
  res$gene_type <- annotation$gene_type[idx]

  # Reorder columns

  res <- res[, c(
    "Geneid",
    "gene_name",
    "gene_type",
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj"
  )]

  # Assign regulation status

  res$regulation <- "Not Significant"

  res$regulation[
    !is.na(res$padj) &
    res$padj < padj_threshold &
    res$log2FoldChange >= lfc_threshold
  ] <- "Upregulated"

  res$regulation[
    !is.na(res$padj) &
    res$padj < padj_threshold &
    res$log2FoldChange <= -lfc_threshold
  ] <- "Downregulated"

  # Select significant genes

  sig <- res[
    res$regulation != "Not Significant",
    ,
    drop = FALSE
  ]

  sig <- sig[order(sig$padj), ]

  # Save results in R

  all_results[[nm]] <- res
  significant_results[[nm]] <- sig

  # Export full results

  write.csv(
    res,
    paste0("DESeq2_results_full_", nm, ".csv"),
    row.names = FALSE
  )

  # Export significant genes

  write.csv(
    sig,
    paste0("DE_genes_", nm, ".csv"),
    row.names = FALSE
  )

  # Calculate DEG summary

  n_up <- sum(sig$regulation == "Upregulated")
  n_down <- sum(sig$regulation == "Downregulated")

  summary_table <- rbind(
    summary_table,
    data.frame(
      Contrast = nm,
      Total_Genes = nrow(res),
      Tested_Genes = sum(!is.na(res$pvalue)),
      Upregulated = n_up,
      Downregulated = n_down,
      Significant_Genes = nrow(sig)
    )
  )

  cat(
    "Significant genes:",
    nrow(sig),
    "\n\n"
  )
}


# ============================================================
# Step 14: Export summary
# ============================================================

print(summary_table)

write.csv(
  summary_table,
  "DESeq2_DEG_summary.csv",
  row.names = FALSE
)


# ============================================================
# Step 15: Export Excel workbook
# One sheet per contrast
# ============================================================

excel_results <- c(
  list(SUMMARY = summary_table),
  significant_results
)

write.xlsx(
  excel_results,
  file = "DE_significant_genes_by_contrast.xlsx",
  overwrite = TRUE
)


# ============================================================
# Step 16: Save DESeq2 objects
# ============================================================

saveRDS(
  dds_raw,
  "DESeq2_raw_batch_adjusted.rds"
)

saveRDS(
  dds_c,
  "DESeq2_combatseq_corrected.rds"
)


# ============================================================
# Step 17: Save analysis session information
# ============================================================

writeLines(
  capture.output(sessionInfo()),
  "R_session_info.txt"
)

cat("\nRNA-seq differential expression analysis completed.\n")
