

# Run this code after dds_c <- DESeq(dds_c) in the RNA-seq Differential....

# ==========================================================
# Volcano Plot Generation from DESeq2 Results
# ==========================================================

library(DESeq2)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tibble)
library(grid)


# Step 1: Define contrasts

Cont1 <- c("condition", "PCIF1_KO", "WT")
Cont2 <- c("condition", "PCIF1_KO_1hr", "PCIF1_KO")
Cont3 <- c("condition", "PCIF1_KO_24hr", "PCIF1_KO")
Cont4 <- c("condition", "WT_1hr", "WT")
Cont5 <- c("condition", "WT_24hr", "WT")


# Step 2: Extract DESeq2 results

results_list <- list(
  "Pcif1_vs_WT" = results(dds_c, contrast = Cont1),
  "Pcif1_1hr_vs_Pcif1" = results(dds_c, contrast = Cont2),
  "Pcif1_24hr_vs_Pcif1" = results(dds_c, contrast = Cont3),
  "WT_1hr_vs_WT" = results(dds_c, contrast = Cont4),
  "WT_24hr_vs_WT" = results(dds_c, contrast = Cont5)
)




# Step 4: Significance thresholds

lfc_threshold <- 0.5
padj_threshold <- 0.05
baseMean_threshold <- 15


# Step 5: Fixed volcano plot theme

volcano_theme <- theme_minimal(
  base_family = "Helvetica",
  base_size = 12
) +
  theme(
    legend.position = "none",
    axis.title = element_blank(),
    axis.text = element_text(
      family = "Helvetica",
      size = 12,
      color = "black"
    ),
    axis.line = element_line(
      color = "black",
      linewidth = 0.3528
    ),
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.3528
    ),
    axis.ticks.length = unit(5, "pt"),
    axis.ticks.x.top = element_blank(),
    axis.ticks.y.right = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(
      hjust = 0.5,
      face = "bold"
    )
  )


# Step 6: Volcano plot function

analyze_condition <- function(res, condition_name) {

  # Convert DESeq2 results to dataframe

  df <- as.data.frame(res) %>%
    rownames_to_column("genes")

  # Remove missing and non-finite values

  df <- df %>%
    filter(
      is.finite(log2FoldChange),
      !is.na(padj),
      !is.na(baseMean)
    )

  # Calculate -log10 adjusted P-value

  df$neg_log10_pval <- -log10(
    pmax(df$padj, .Machine$double.xmin)
  )

  # Classify genes

  df$significance <- "Not Significant"

  df$significance[
    df$log2FoldChange >= lfc_threshold &
    df$padj < padj_threshold &
    df$baseMean > baseMean_threshold
  ] <- "Upregulated"

  df$significance[
    df$log2FoldChange <= -lfc_threshold &
    df$padj < padj_threshold &
    df$baseMean > baseMean_threshold
  ] <- "Downregulated"

  # Select top 3 significant genes

  top_genes <- df %>%
    filter(significance != "Not Significant") %>%
    arrange(padj) %>%
    head(3)

  # Generate volcano plot

  ggp1 <- ggplot(
    df,
    aes(
      x = log2FoldChange,
      y = neg_log10_pval,
      color = significance
    )
  ) +

    geom_point(
      alpha = 0.7,
      size = 3
    ) +

    geom_text_repel(
      data = top_genes,
      aes(label = genes),
      size = 3,
      family = "Helvetica"
    ) +

    scale_color_manual(
      values = c(
        "Upregulated" = "red",
        "Downregulated" = "blue",
        "Not Significant" = "grey"
      )
    ) +

    geom_vline(
      xintercept = c(-0.5, 0.5),
      linetype = "dashed"
    ) +

    geom_hline(
      yintercept = -log10(0.05),
      linetype = "dashed"
    ) +

    volcano_theme

  # Save PNG

  ggsave(
    filename = paste0(
      condition_name,
      "_volcano_plot.png"
    ),
    plot = ggp1,
    width = 2.4,
    height = 2.12,
    dpi = 600
  )

  # Save SVG

  ggsave(
    filename = paste0(
      condition_name,
      "_volcano_plot.svg"
    ),
    plot = ggp1,
    width = 2.4,
    height = 2.12
  )

  return(ggp1)
}


# Step 7: Generate volcano plots

plot_list <- lapply(
  names(results_list),
  function(name) {
    analyze_condition(
      results_list[[name]],
      name
    )
  }
)

names(plot_list) <- names(results_list)


# Step 8: Display all plots

for (name in names(plot_list)) {
  print(plot_list[[name]])
}

cat("All volcano plots generated successfully.\n")
