
# ============================================================
# rMATS / maser: PSI Quadrant and Top 5 Splicing Events
# Comparison: PCIF1_KO vs WT
# Helvetica | Base Size 12
# ============================================================


# Step 1: Load libraries

library(readxl)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(openxlsx)


# ============================================================
# Step 2: Input and output
# ============================================================

COMPARISON <- "PCIF1_KO_vs_WT"

outdir <- file.path("maser_analysis", COMPARISON)

out_file <- file.path(
  outdir,
  paste0("pcif_wt_s_filt_top_events_", COMPARISON, ".xlsx")
)

# Excel workbook contains five event-type worksheets:
# SE, A3SS, A5SS, RI, MXE
#
# ID         : Alternative splicing event identifier
# geneSymbol : Associated gene symbol
# PSI_1      : PCIF1_KO replicate PSI values (rMATS group 1)
# PSI_2      : WT replicate PSI values (rMATS group 2)


# ============================================================
# Step 3: Calculate mean PSI
# ============================================================

# Convert comma-separated replicate values to mean PSI

mean_psi <- function(x) {
  mean(
    as.numeric(strsplit(as.character(x), ",")[[1]]),
    na.rm = TRUE
  )
}


# ============================================================
# Step 4: Read all five event worksheets
# ============================================================

event_types <- c("SE", "A3SS", "A5SS", "RI", "MXE")

plot_data <- bind_rows(
  lapply(event_types, function(type) {

    df <- read_excel(out_file, sheet = type)

    data.frame(
      Comparison = COMPARISON,
      EventType = type,
      event_id = as.character(df$ID),
      gene_symbol = as.character(df$geneSymbol),
      WT_PSI = vapply(df$PSI_2, mean_psi, numeric(1)),
      KO_PSI = vapply(df$PSI_1, mean_psi, numeric(1))
    )
  })
)


# ============================================================
# Step 5: Calculate Delta PSI
# ============================================================

plot_data <- plot_data %>%
  filter(
    is.finite(WT_PSI),
    is.finite(KO_PSI),
    between(WT_PSI, 0, 1),
    between(KO_PSI, 0, 1)
  ) %>%
  mutate(
    event_label = coalesce(
      na_if(trimws(gene_symbol), ""),
      event_id
    ),

    delta_psi = KO_PSI - WT_PSI,

    abs_delta = abs(delta_psi),

    quadrant = cut(
      delta_psi,
      breaks = c(-Inf, -0.1, 0.1, Inf),
      labels = c("Lower in KO", "No Change", "Higher in KO")
    )
  )


# ============================================================
# Step 6: Summarize PSI changes
# ============================================================

quad_counts <- plot_data %>%
  count(quadrant, name = "n") %>%
  mutate(
    perc = round(100 * n / sum(n), 1),
    label = paste0(n, " (", perc, "%)")
  )

print(quad_counts)


# ============================================================
# Step 7: Define colors and count-label positions
# ============================================================

quad_colors <- c(
  "Higher in KO" = "#377EB8",
  "Lower in KO" = "#4DAF4A",
  "No Change" = "gray80"
)

count_labels <- quad_counts %>%
  filter(quadrant != "No Change") %>%
  mutate(
    x = c(
      "Higher in KO" = 0.05,
      "Lower in KO" = 0.55
    )[as.character(quadrant)],

    y = c(
      "Higher in KO" = 0.95,
      "Lower in KO" = 0.05
    )[as.character(quadrant)]
  )


# ============================================================
# Step 8: Create PSI quadrant plot
# ============================================================

p <- ggplot(plot_data, aes(x = WT_PSI, y = KO_PSI)) +

  geom_abline(
    intercept = 0,
    slope = 1,
    color = "black",
    linewidth = 0.35
  ) +

  geom_abline(
    intercept = 0.1,
    slope = 1,
    linetype = "dashed",
    color = "black",
    linewidth = 0.35
  ) +

  geom_abline(
    intercept = -0.1,
    slope = 1,
    linetype = "dashed",
    color = "black",
    linewidth = 0.35
  ) +

  geom_point(
    aes(color = quadrant),
    size = 1.6
  ) +

  geom_text(
    data = count_labels,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    family = "Helvetica",
    size = 3.5,
    color = "black"
  ) +

  scale_color_manual(values = quad_colors) +

  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +

  coord_fixed() +

  labs(
    x = "PSI (WT)",
    y = "PSI (PCIF1 KO)"
  ) +

  theme_bw(base_size = 12, base_family = "Helvetica") +

  theme(
    legend.position = "none",

    axis.text = element_text(
      size = 12,
      color = "black",
      family = "Helvetica"
    ),

    axis.title = element_text(
      size = 12,
      color = "black",
      family = "Helvetica"
    )
  )


# ============================================================
# Step 9: Save PSI quadrant plot
# ============================================================

ggsave(
  file.path(outdir, paste0("histoplot_", COMPARISON, ".png")),
  p, width = 4, height = 3, dpi = 600
)

ggsave(
  file.path(outdir, paste0("histoplot_", COMPARISON, ".pdf")),
  p, width = 4, height = 3
)


# ============================================================
# Step 10: Select top 5 splicing events
# ============================================================

# Top 5 by absolute Delta PSI

top5_abs <- plot_data %>%
  slice_max(abs_delta, n = 5, with_ties = FALSE)

# Top 5 with higher PSI in KO

top5_higher_in_KO <- plot_data %>%
  filter(delta_psi > 0) %>%
  slice_max(delta_psi, n = 5, with_ties = FALSE)

# Top 5 with lower PSI in KO

top5_lower_in_KO <- plot_data %>%
  filter(delta_psi < 0) %>%
  slice_min(delta_psi, n = 5, with_ties = FALSE)


# ============================================================
# Step 11: Display top 5 events
# ============================================================

print(top5_abs)

print(top5_higher_in_KO)

print(top5_lower_in_KO)


# ============================================================
# Step 12: Export top 5 results to Excel
# ============================================================

# Save separately to preserve the original event workbook.

write.xlsx(
  list(
    Top5_Absolute = top5_abs,
    Top5_Higher_KO = top5_higher_in_KO,
    Top5_Lower_KO = top5_lower_in_KO
  ),
  file = file.path(
    outdir,
    paste0("PSI_Top5_Summary_", COMPARISON, ".xlsx")
  ),
  overwrite = TRUE
)


# ============================================================
# Step 13: Export top 5 results to CSV
# ============================================================

write.csv(
  top5_abs,
  file.path(outdir, paste0("top5_by_abs_delta_", COMPARISON, ".csv")),
  row.names = FALSE
)

write.csv(
  top5_higher_in_KO,
  file.path(outdir, paste0("top5_higher_in_KO_", COMPARISON, ".csv")),
  row.names = FALSE
)

write.csv(
  top5_lower_in_KO,
  file.path(outdir, paste0("top5_lower_in_KO_", COMPARISON, ".csv")),
  row.names = FALSE
)


# ============================================================
# Step 14: Label top 5 events on the PSI plot
# ============================================================

p2 <- p +

  geom_text_repel(
    data = top5_abs,
    aes(label = event_label),
    family = "Helvetica",
    size = 3.2,
    max.overlaps = 50,
    seed = 1234
  )


# ============================================================
# Step 15: Save labeled PSI plot
# ============================================================

ggsave(
  file.path(
    outdir,
    paste0("histoplot_", COMPARISON, "_top5_labels.png")
  ),
  p2, width = 2.5, height = 2.5, dpi = 600
)

ggsave(
  file.path(
    outdir,
    paste0("histoplot_", COMPARISON, "_top5_labels.pdf")
  ),
  p2, width = 2.5, height = 2.5
)


# ============================================================
# Step 16: Display figures
# ============================================================

print(p)
print(p2)

cat("PSI analysis completed.\n")
