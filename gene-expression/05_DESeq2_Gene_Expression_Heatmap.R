
# ==========================================================
# Heatmap and K-means Clustering of RNA-seq Data
# ==========================================================
# Genes retained after protein-coding selection and low-expression filtering

# Step 1: Load libraries

library(DESeq2)
library(ComplexHeatmap)
library(circlize)
library(matrixStats)
library(RColorBrewer)
library(rtracklayer)
library(grid)
library(officer)


# Step 2: Obtain VST-transformed expression matrix

vsd_mat <- assay(vst(dds_c, blind = TRUE))

cat("Total genes:", nrow(vsd_mat), "\n")
cat("Total samples:", ncol(vsd_mat), "\n")


# Step 3: Identify and remove Rik genes

gtf <- rtracklayer::import(
  "hisat_improv/gencode.vM36.annotation.gtf"
)

gene_annotation <- as.data.frame(
  gtf[gtf$type == "gene"]
)

gene_annotation <- unique(
  gene_annotation[, c("gene_id", "gene_name")]
)

gene_names <- gene_annotation$gene_name[
  match(rownames(vsd_mat), gene_annotation$gene_id)
]

# Use row names when gene IDs are already symbols

gene_names[is.na(gene_names)] <- rownames(vsd_mat)[
  is.na(gene_names)
]

rik_mask <- grepl("Rik$", gene_names)

cat("Rik genes removed:", sum(rik_mask), "\n")

mat <- vsd_mat[
  !rik_mask,
  ,
  drop = FALSE
]

cat("Remaining genes:", nrow(mat), "\n")


# Step 4: Remove non-finite and zero-variance genes

mat <- mat[
  rowSums(!is.finite(mat)) == 0,
  ,
  drop = FALSE
]

mat <- mat[
  matrixStats::rowVars(mat) > 0,
  ,
  drop = FALSE
]


# Step 5: Calculate row Z-scores

mat_scaled <- t(scale(t(mat)))

cat(
  "Scaled matrix:",
  nrow(mat_scaled),
  "genes x",
  ncol(mat_scaled),
  "samples\n"
)


# Step 6: K-means clustering

k_val <- 4

set.seed(1234)

kmeans_res <- kmeans(
  mat_scaled,
  centers = k_val,
  nstart = 25
)

# Order genes by cluster

order_idx <- order(kmeans_res$cluster)

mat_ordered <- mat_scaled[
  order_idx,
  ,
  drop = FALSE
]

clusters_ordered <- factor(
  kmeans_res$cluster[order_idx],
  levels = 1:k_val
)

# Create cluster dataframe

clusterDF_ordered <- data.frame(
  gene = rownames(mat_ordered),
  gene_name = gene_names[
    match(rownames(mat_ordered), rownames(vsd_mat))
  ],
  Cluster = clusters_ordered
)

print(table(clusterDF_ordered$Cluster))


# Step 7: Sample annotations

meta <- as.data.frame(colData(dds_c))

conditions <- as.character(meta$condition)

# Genotype

genotypes <- factor(
  ifelse(
    grepl("PCIF1_KO", conditions),
    "PCIF1_KO",
    "WT"
  ),
  levels = c("WT", "PCIF1_KO")
)

# Timepoint

timepoints <- factor(
  ifelse(
    grepl("24hr", conditions),
    "24hr",
    ifelse(
      grepl("1hr", conditions),
      "1hr",
      "Baseline"
    )
  ),
  levels = c("Baseline", "1hr", "24hr")
)

# Create annotation dataframe

col_annot <- data.frame(
  Genotype = genotypes,
  Timepoint = timepoints,
  Batch = factor(
    meta$batch,
    levels = c("batchA", "batchB")
  ),
  row.names = rownames(meta)
)

# Match sample order

col_annot <- col_annot[
  colnames(mat_ordered),
  ,
  drop = FALSE
]

# WT first, followed by PCIF1_KO
# Within each genotype: Baseline, 1hr, 24hr

col_order <- order(
  col_annot$Genotype,
  col_annot$Timepoint,
  col_annot$Batch
)

col_annot <- col_annot[
  col_order,
  ,
  drop = FALSE
]

mat_ordered <- mat_ordered[
  ,
  rownames(col_annot),
  drop = FALSE
]


# Step 8: Define annotation colors

cluster_colors <- RColorBrewer::brewer.pal(
  k_val,
  "Set1"
)

names(cluster_colors) <- as.character(1:k_val)

genotype_colors <- c(
  WT = "#33a02c",
  PCIF1_KO = "#1f78b4"
)

time_colors <- c(
  Baseline = "#999999",
  `1hr` = "#fb9a99",
  `24hr` = "#e31a1c"
)

batch_colors <- c(
  batchA = "#bdbdbd",
  batchB = "#636363"
)


# Step 9: Row annotation

row_ha <- rowAnnotation(
  Cluster = clusters_ordered,
  col = list(
    Cluster = cluster_colors
  ),
  show_annotation_name = TRUE,
  width = unit(6, "mm")
)


# Step 10: Column annotation

col_ha <- HeatmapAnnotation(
  Genotype = col_annot$Genotype,
  Timepoint = col_annot$Timepoint,
  Batch = col_annot$Batch,

  col = list(
    Genotype = genotype_colors,
    Timepoint = time_colors,
    Batch = batch_colors
  ),

  show_annotation_name = TRUE,
  annotation_name_side = "left",

  annotation_height = unit(
    c(6, 6, 6),
    "mm"
  )
)


# Step 11: Define heatmap color scale

col_fun <- colorRamp2(
  c(-2, 0, 2),
  c("navy", "white", "firebrick3")
)


# Step 12: Generate heatmap

ht <- Heatmap(
  mat_ordered,

  name = "Z-score",

  col = col_fun,

  show_row_names = FALSE,
  show_column_names = FALSE,

  top_annotation = col_ha,
  left_annotation = row_ha,

  # Show four k-means clusters

  row_split = clusters_ordered,
  cluster_rows = FALSE,
  cluster_row_slices = FALSE,

  # Group samples by genotype

  column_split = col_annot$Genotype,
  cluster_columns = FALSE,
  cluster_column_slices = FALSE,

  row_gap = unit(1, "mm"),
  column_gap = unit(2, "mm")
)


# Step 13: Save PNG (600 dpi)

png(
  "heatmap_ALL_genes.png",
  width = 8,
  height = 8,
  units = "in",
  res = 600
)

draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

dev.off()


# Step 14: Save PDF

pdf(
  "heatmap_ALL_genes.pdf",
  width = 8,
  height = 8
)

draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right"
)

dev.off()


# Step 15: Export PowerPoint

doc <- read_pptx()

doc <- add_slide(
  doc,
  layout = "Title and Content",
  master = "Office Theme"
)

doc <- ph_with(
  doc,
  value = "RNA-seq K-means Clustering",
  location = ph_location_type(type = "title")
)

doc <- ph_with(
  doc,
  value = external_img(
    "heatmap_ALL_genes.png",
    width = 6.2,
    height = 6.2
  ),
  location = ph_location(
    left = 1.9,
    top = 1.1,
    width = 6.2,
    height = 6.2
  )
)

print(
  doc,
  target = "heatmap_ALL_genes.pptx"
)


# Step 16: Export cluster gene lists

split_genes <- split(
  clusterDF_ordered$gene,
  clusterDF_ordered$Cluster
)

for (cl in names(split_genes)) {

  write.table(
    split_genes[[cl]],
    file = paste0(
      "cluster_genes_cluster",
      cl,
      "_ALL.txt"
    ),
    quote = FALSE,
    row.names = FALSE,
    col.names = FALSE
  )
}


# Step 17: Export complete cluster assignments

write.csv(
  clusterDF_ordered,
  "clusterDF_ordered_ALL.csv",
  row.names = FALSE
)


cat("Heatmap and k-means clustering completed.\n")
