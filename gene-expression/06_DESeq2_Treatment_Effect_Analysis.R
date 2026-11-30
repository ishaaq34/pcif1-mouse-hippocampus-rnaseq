
# ============================================================
# Selection and Characterization of the Top 10 Genes Based on Absolute Mean Expression Differences Between WT_1hr and PCIF1_KO_1hr
# PCIF1 Knockout RNA-seq
# GRCm39 / GENCODE M36
# ============================================================


# Step 1: Load libraries

library(DESeq2)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(rtracklayer)
library(matrixStats)
library(officer)
library(rvg)
library(grid)


# ============================================================
# Step 2: Extract normalized counts and sample metadata
# ============================================================

normalised_counts <- counts(
  dds_c,
  normalized = TRUE
)

meta <- as.data.frame(colData(dds_c))

meta <- meta[
  colnames(normalised_counts),
  ,
  drop = FALSE
]

conditions <- as.character(meta$condition)


# ============================================================
# Step 3: Identify DEGs in WT_1hr vs WT
# ============================================================

res_wt1hr <- results(
  dds_c,
  contrast = c("condition", "WT_1hr", "WT")
)

res_wt1hr <- as.data.frame(res_wt1hr)

# Significance thresholds:
# Adjusted p-value < 0.05
# Absolute log2FoldChange > 0.5

sig_ids <- rownames(res_wt1hr)[
  !is.na(res_wt1hr$padj) &
  res_wt1hr$padj < 0.05 &
  abs(res_wt1hr$log2FoldChange) > 0.5
]

cat("Significant WT_1hr vs WT genes:", length(sig_ids), "\n")


# ============================================================
# Step 4: Rank genes by expression divergence
# WT_1hr versus PCIF1_KO_1hr
# ============================================================

expr_sig <- normalised_counts[
  sig_ids,
  ,
  drop = FALSE
]

# Mean expression in WT_1hr

mean_wt <- rowMeans(
  expr_sig[
    ,
    conditions == "WT_1hr",
    drop = FALSE
  ]
)

# Mean expression in PCIF1_KO_1hr

mean_ko <- rowMeans(
  expr_sig[
    ,
    conditions == "PCIF1_KO_1hr",
    drop = FALSE
  ]
)

# Difference in mean normalized expression

diff_expr <- mean_wt - mean_ko

# Select top 10 genes by absolute difference

top_ids <- head(
  names(sort(abs(diff_expr), decreasing = TRUE)),
  10
)

final_ids <- top_ids

cat("Selected genes:", length(final_ids), "\n")


# ============================================================
# Step 5: Import GENCODE M36 gene annotation
# ============================================================

gtf <- rtracklayer::import(
  "hisat_improv/gencode.vM36.annotation.gtf"
)

gene_gtf <- as.data.frame(
  gtf[gtf$type == "gene"]
)

annotation <- gene_gtf[
  !duplicated(gene_gtf$gene_id),
  c("gene_id", "gene_name", "seqnames")
]


# ============================================================
# Step 6: Annotate and export selected genes
# ============================================================

selected_gene_table <- annotation[
  match(final_ids, annotation$gene_id),
  ,
  drop = FALSE
]

# Replace missing gene symbols with Ensembl IDs

missing_names <- is.na(selected_gene_table$gene_name) |
  selected_gene_table$gene_name == ""

selected_gene_table$gene_name[missing_names] <-
  final_ids[missing_names]

# Add selection statistics

selected_gene_table$WT_1hr_mean <- mean_wt[final_ids]

selected_gene_table$PCIF1_KO_1hr_mean <- mean_ko[final_ids]

selected_gene_table$Difference <- diff_expr[final_ids]

selected_gene_table$Absolute_Difference <- abs(
  diff_expr[final_ids]
)

selected_gene_table$Rank <- seq_along(final_ids)

print(selected_gene_table)

write.csv(
  selected_gene_table,
  "selected_genes.csv",
  row.names = FALSE
)


# ============================================================
# Part A: Heatmap Preparation
# ============================================================


# Step 7: Apply variance-stabilizing transformation

vsd <- assay(
  vst(dds_c, blind = TRUE)
)

heatmap_mat <- vsd[
  final_ids,
  ,
  drop = FALSE
]


# ============================================================
# Step 8: Remove zero-variance genes
# ============================================================

heatmap_mat <- heatmap_mat[
  matrixStats::rowVars(heatmap_mat) > 0,
  ,
  drop = FALSE
]

cat(
  "Genes retained for heatmap:",
  nrow(heatmap_mat),
  "\n"
)


# ============================================================
# Step 9: Row-wise Z-score normalization
# ============================================================

scaled_mat <- t(
  scale(t(heatmap_mat))
)


# ============================================================
# Step 10: K-means clustering (k = 3)
# ============================================================

set.seed(1234)

km <- kmeans(
  scaled_mat,
  centers = 3,
  nstart = 25
)

# Order genes by cluster

row_order <- order(km$cluster)

scaled_mat <- scaled_mat[
  row_order,
  ,
  drop = FALSE
]

cluster_labels <- factor(
  km$cluster[row_order],
  levels = 1:3
)

# Display cluster sizes

print(table(cluster_labels))


# ============================================================
# Step 11: Define genotype and timepoint
# ============================================================

# Timepoint classification

timepoints <- ifelse(
  grepl("24hr", conditions),
  "24hr",
  ifelse(
    grepl("1hr", conditions),
    "1hr",
    "Baseline"
  )
)

# Genotype classification

genotypes <- ifelse(
  grepl("PCIF1_KO", conditions),
  "PCIF1_KO",
  "WT"
)

# Define factor order

time_f <- factor(
  timepoints,
  levels = c("Baseline", "1hr", "24hr")
)

geno_f <- factor(
  genotypes,
  levels = c("WT", "PCIF1_KO")
)


# ============================================================
# Step 12: Arrange samples
# WT first, followed by PCIF1_KO
# Baseline -> 1hr -> 24hr
# ============================================================

col_order <- order(
  geno_f,
  time_f,
  meta$batch
)

ordered_samples <- colnames(scaled_mat)[col_order]

scaled_mat_ord <- scaled_mat[
  ,
  ordered_samples,
  drop = FALSE
]

timepoints_ord <- time_f[col_order]

genotypes_ord <- geno_f[col_order]


# ============================================================
# Step 13: Define annotation colors
# ============================================================

cluster_colors <- structure(
  brewer.pal(3, "Set1"),
  names = as.character(1:3)
)

genotype_colors <- c(
  PCIF1_KO = "#1f78b4",
  WT = "#33a02c"
)

time_colors <- c(
  Baseline = "#999999",
  `1hr` = "#fb9a99",
  `24hr` = "#e31a1c"
)


# ============================================================
# Step 14: Row annotation for k-means clusters
# ============================================================

row_ha <- rowAnnotation(
  Cluster = cluster_labels,

  col = list(
    Cluster = cluster_colors
  ),

  show_legend = FALSE,

  annotation_name_gp = gpar(
    fontsize = 12,
    fontfamily = "Helvetica"
  ),

  width = unit(3, "mm")
)


# ============================================================
# Step 15: Column annotations
# ============================================================

col_ha <- HeatmapAnnotation(
  Genotype = genotypes_ord,
  Timepoint = timepoints_ord,

  col = list(
    Genotype = genotype_colors,
    Timepoint = time_colors
  ),

  annotation_name_gp = gpar(
    fontsize = 12,
    fontfamily = "Helvetica"
  ),

  annotation_height = unit(
    c(0.15, 0.15),
    "in"
  )
)


# ============================================================
# Step 16: Assign gene symbols to heatmap rows
# ============================================================

gene_labels <- annotation$gene_name[
  match(
    rownames(scaled_mat_ord),
    annotation$gene_id
  )
]

# Use Ensembl IDs for missing gene symbols

missing_labels <- is.na(gene_labels) |
  gene_labels == ""

gene_labels[missing_labels] <-
  rownames(scaled_mat_ord)[missing_labels]

# Ensure unique labels

gene_labels <- make.unique(gene_labels)


# ============================================================
# Step 17: Define heatmap color scale
# ============================================================

col_fun <- colorRamp2(
  c(-2, 0, 2),
  c("navy", "white", "firebrick3")
)


# ============================================================
# Step 18: Create ComplexHeatmap
# ============================================================

heat <- Heatmap(
  scaled_mat_ord,

  name = "Z-score",

  col = col_fun,

  # Gene labels
  row_labels = gene_labels,

  show_row_names = TRUE,
  show_column_names = FALSE,

  # Preserve cluster and sample ordering
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  cluster_row_slices = FALSE,

  # Partition genes into 3 clusters
  row_split = cluster_labels,

  # Annotations
  top_annotation = col_ha,
  left_annotation = row_ha,

  # Gene label formatting
  row_names_gp = gpar(
    fontsize = 12,
    fontfamily = "Helvetica"
  ),

  # Heatmap legend formatting
  heatmap_legend_param = list(
    title_gp = gpar(
      fontfamily = "Helvetica",
      fontsize = 12
    ),

    labels_gp = gpar(
      fontfamily = "Helvetica",
      fontsize = 12
    )
  )
)


# ============================================================
# Part B: Export Heatmap
# ============================================================


# Step 19: Save heatmap as PDF

pdf(
  "targeted_gene_heatmap.pdf",
  width = 8,
  height = 6
)

draw(
  heat,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legend = TRUE
)

dev.off()


# ============================================================
# Step 20: Save heatmap as PNG (600 dpi)
# ============================================================

png(
  "targeted_gene_heatmap.png",
  width = 8,
  height = 6,
  units = "in",
  res = 600
)

draw(
  heat,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  merge_legend = TRUE
)

dev.off()


# ============================================================
# Step 21: Export editable heatmap to PowerPoint
# ============================================================

doc <- read_pptx()

doc <- add_slide(
  doc,
  layout = "Title and Content",
  master = "Office Theme"
)

doc <- ph_with(
  doc,

  value = dml(
    code = draw(
      heat,
      heatmap_legend_side = "right",
      annotation_legend_side = "right",
      merge_legend = TRUE
    )
  ),

  location = ph_location(
    left = 0.5,
    top = 0.8,
    width = 8.8,
    height = 6.2
  )
)

print(
  doc,
  target = "targeted_gene_heatmap.pptx"
)


# ============================================================
# Step 22: Save k-means cluster assignments
# ============================================================

cluster_table <- data.frame(
  Geneid = rownames(scaled_mat_ord),
  Gene = gene_labels,
  Cluster = cluster_labels
)

write.csv(
  cluster_table,
  "targeted_gene_clusters.csv",
  row.names = FALSE
)


# ============================================================
# Completion
# ============================================================

cat("\nTargeted gene heatmap completed successfully.\n")
cat("Genes plotted:", nrow(scaled_mat_ord), "\n")
cat("Samples plotted:", ncol(scaled_mat_ord), "\n")
