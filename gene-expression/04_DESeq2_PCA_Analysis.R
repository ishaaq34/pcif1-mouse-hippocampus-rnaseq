
# ==========================================================
# PCA Visualization of RNA-seq Data
# ==========================================================

library(DESeq2)
library(ggplot2)
library(ggpubr)
library(grid)


# Step 1: Extract PCA data

pca_data <- plotPCA(
  rld,
  intgroup = "condition",
  returnData = TRUE
)

percentVar <- round(
  100 * attr(pca_data, "percentVar")
)


# Step 2: Define fixed PCA theme

pca_theme <- theme_minimal(
  base_size = 12,
  base_family = "Helvetica"
) +
  theme(
    legend.title = element_blank(),

    plot.title = element_text(
      hjust = 0.5,
      family = "Helvetica",
      size = 12,
      color = "black"
    ),

    axis.title.x = element_text(
      family = "Helvetica",
      size = 12,
      color = "black"
    ),

    axis.title.y = element_text(
      family = "Helvetica",
      size = 12,
      color = "black"
    ),

    axis.text.x = element_text(
      family = "Helvetica",
      size = 12,
      color = "black"
    ),

    axis.text.y = element_text(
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

    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),

    axis.ticks.x.top = element_line(
      color = "black",
      linewidth = 0.3528
    ),

    axis.ticks.y.left = element_line(
      color = "black",
      linewidth = 0.3528
    )
  )


# Step 3: Create PCA plot with legend and axis titles

pca_plot1 <- ggplot(
  pca_data,
  aes(
    x = PC1,
    y = PC2,
    color = condition
  )
) +
  geom_point(size = 3) +
  scale_color_brewer(palette = "Set1") +
  labs(
    x = paste0("PC1: ", percentVar[1], "% variance"),
    y = paste0("PC2: ", percentVar[2], "% variance")
  ) +
  pca_theme


# Step 4: Save PCA plot with legend

ggsave(
  "pca_plot1.pdf",
  pca_plot1,
  width = 2.8,
  height = 2.36
)


# Step 5: PCA plot without legend and axis titles

pca_plot <- pca_plot1 +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    legend.position = "none"
  )


# Step 6: Save PCA plot without legend

ggsave(
  "pca_plot.pdf",
  pca_plot,
  width = 2.8,
  height = 2.36
)


# Step 7: Extract legend separately

legend_only <- ggpubr::get_legend(pca_plot1)


# Step 8: Display legend

grid.newpage()
grid.draw(legend_only)
