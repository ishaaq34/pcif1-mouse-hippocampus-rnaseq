# ============================================================
# rMATS / maser: Differential Splicing, GO, and PSI Analysis
# Comparison: PCIF1_KO_1hr_vs_PCIF1_KO
# Reference: Mouse GRCm39 / GENCODE M36
# ============================================================

# Step 1: Load packages
library(maser)
library(clusterProfiler)
library(org.Mm.eg.db)
library(dplyr)
library(ggplot2)
library(readxl)
library(openxlsx)
library(officer)
library(rvg)
library(grid)

# Step 2: Set comparison and rMATS results directory
# Change path to the directory containing the five *.MATS.JC.txt files.
# Keep the sample order consistent with the original rMATS --b1 / --b2.
path <- "REPLACE_WITH_KO_1HR_RMATS_DIRECTORY"
COMPARISON <- "PCIF1_KO_1hr_vs_PCIF1_KO"
group1 <- "PCIF1 KO 1hr"   # rMATS --b1, treatment group
group2 <- "PCIF1 KO"  # rMATS --b2, baseline group
outdir <- file.path("maser_analysis", COMPARISON)
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

event_types <- c("SE", "A3SS", "A5SS", "RI", "MXE")
keywords <- c("synapse", "memory", "potential", "cognition", "glut", "learning")

# Step 3: Set analysis thresholds
AVG_READS <- 20
SPLICING_FDR <- 0.05
DELTA_PSI <- 0.10
GO_CUTOFF <- 0.05
TOP_TERMS <- 10


# Step 4: Import and filter rMATS results
splicing <- maser(path, c(group1, group2), ftype = "JC")
coverage_filtered <- filterByCoverage(splicing, avg_reads = AVG_READS)
significant <- topEvents(coverage_filtered, fdr = SPLICING_FDR,
                         deltaPSI = DELTA_PSI)
print(significant)

# Step 5: Extract annotations and summarize significant events
annotations <- setNames(
  lapply(event_types, function(type) annotation(significant, type)),
  event_types
)

event_summary <- data.frame(
  Comparison = COMPARISON,
  EventType = event_types,
  Events = sapply(annotations, nrow),
  UniqueGenes = sapply(annotations, function(df) {
    length(unique(na.omit(df$geneSymbol)))
  })
)
print(event_summary)
write.table(event_summary,
            file.path(outdir, paste0("Alternative_Splicing_Summary_", COMPARISON, ".txt")),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Step 6: GO Biological Process enrichment, separately for each event type
# Uses the original default GO background (no custom universe).
# Select the top 10 GO terms before keyword filtering.
gene_sets <- lapply(annotations, function(df) unique(na.omit(df$geneSymbol)))
go_types <- names(gene_sets)[lengths(gene_sets) >= 10]

go_tables <- lapply(go_types, function(type) {
  result <- enrichGO(
    gene = gene_sets[[type]],
    OrgDb = org.Mm.eg.db,
    keyType = "SYMBOL",
    ont = "BP",
    pvalueCutoff = GO_CUTOFF,
    qvalueCutoff = GO_CUTOFF,
    readable = TRUE
  )
  as.data.frame(result) %>%
    arrange(p.adjust) %>%
    head(TOP_TERMS) %>%
    mutate(Comparison = COMPARISON,
           EventType = type,
           logP = -log10(p.adjust)) %>%
    relocate(Comparison)
})
combined_go <- bind_rows(go_tables)

# Step 7: Export GO results
write.table(combined_go,
            file.path(outdir, paste0("enrichment_filtered_", COMPARISON, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.xlsx(combined_go,
           file.path(outdir, paste0("Combined_GO_Results_", COMPARISON, ".xlsx")),
           overwrite = TRUE)

# Step 8: Apply original neuroscience keyword filtering
# Keyword filtering occurs AFTER each event type's top 10 were selected.
plot_go <- combined_go %>%
  filter(grepl(paste(keywords, collapse = "|"), Description,
               ignore.case = TRUE)) %>%
  arrange(desc(logP)) %>%
  head(50)
plot_go$Description <- factor(plot_go$Description,
                              levels = rev(unique(plot_go$Description)))

write.xlsx(plot_go,
           file.path(outdir, paste0("Filtered_GO_ForPlot_", COMPARISON, ".xlsx")),
           overwrite = TRUE)

# Step 9: Create and export GO dot plot
p_go <- ggplot(plot_go,
               aes(x = EventType, y = Description, size = Count, color = logP)) +
  geom_point(alpha = 1) +
  scale_color_gradient(
    low = "blue", high = "red", name = "-log10(p.adj)",
    guide = guide_colorbar(barwidth = unit(0.10, "in"),
                           barheight = unit(0.55, "in"),
                           title.position = "top", title.hjust = 0.5)
  ) +
  scale_size(range = c(1.5, 4), name = "Gene Count") +
  theme_minimal(base_family = "Helvetica", base_size = 12) +
  theme(
    axis.text = element_text(size = 12, color = "black", family = "Helvetica"),
    axis.title = element_blank(),
    axis.line = element_line(color = "black", linewidth = 0.3528),
    axis.ticks = element_line(color = "black", linewidth = 0.3528),
    panel.grid.major = element_line(linewidth = 0.1764)
  )

ggsave(file.path(outdir, paste0("Unified_GO_Terms_", COMPARISON, ".png")),
       p_go, width = 7, height = 2.5, dpi = 600)
ggsave(file.path(outdir, paste0("Unified_GO_Terms_", COMPARISON, ".pdf")),
       p_go, width = 7, height = 2.5)

doc <- read_pptx()
doc <- add_slide(doc, layout = "Title and Content", master = "Office Theme")
doc <- ph_with(doc, dml(ggobj = p_go),
               location = ph_location_type(type = "body"))
print(doc, target = file.path(outdir,
                             paste0("Unified_GO_Terms_editable_", COMPARISON, ".pptx")))

# Step 10: Export maser display() event tables to one Excel workbook
# Uses the original interactive-widget extraction method.
# Each widget is expected to expose its table through widget$x$data.
event_tables <- setNames(
  lapply(event_types, function(type) {
    widget <- maser::display(significant, type)
    tbl <- as.data.frame(widget$x$data, stringsAsFactors = FALSE)
    colnames(tbl) <- make.names(colnames(tbl))
    tbl$Comparison <- COMPARISON
    relocate(tbl, Comparison)
  }),
  event_types
)

out_file <- file.path(outdir,
                      paste0("pcif_wt_s_filt_top_events_", COMPARISON, ".xlsx"))
write.xlsx(c(event_tables, list(SUMMARY = event_summary)),
           file = out_file, overwrite = TRUE)

# Step 11: Read replicate PSI values back from the Excel workbook
# PSI_1 = group1 (1hr) and PSI_2 = group2 (baseline).
# The input is expected to contain comma-separated replicate measurements.
mean_psi <- function(x) {
  mean(as.numeric(strsplit(as.character(x), ",")[[1]]), na.rm = TRUE)
}

plot_data <- bind_rows(lapply(event_types, function(type) {
  df <- read_excel(out_file, sheet = type)
  data.frame(
    Comparison = COMPARISON,
    EventType = type,
    Group1_PSI = vapply(df$PSI_1, mean_psi, numeric(1)),
    Group2_PSI = vapply(df$PSI_2, mean_psi, numeric(1))
  )
}))

# Step 12: Calculate Delta PSI (1hr minus baseline)
plot_data <- plot_data %>%
  filter(is.finite(Group1_PSI), is.finite(Group2_PSI)) %>%
  mutate(
    delta_psi = Group1_PSI - Group2_PSI,
    quadrant = c("Lower at 1hr", "No change", "Higher at 1hr")[
      1 + (delta_psi >= -0.1) + (delta_psi > 0.1)
    ]
  )

quadrant_counts <- plot_data %>%
  count(quadrant, name = "n") %>%
  mutate(percentage = round(100 * n / sum(n), 1),
         label = paste0(n, " (", percentage, "%)"))
print(quadrant_counts)

# Step 13: Create PSI scatter plot with correct biological group labels
quadrant_colors <- c(
  "Higher at 1hr" = "#377EB8",
  "Lower at 1hr" = "#4DAF4A",
  "No change" = "gray80"
)

count_labels <- quadrant_counts %>%
  filter(quadrant != "No change") %>%
  mutate(
    x = c("Higher at 1hr" = 0.05, "Lower at 1hr" = 0.55)[quadrant],
    y = c("Higher at 1hr" = 0.95, "Lower at 1hr" = 0.05)[quadrant]
  )

p_psi <- ggplot(plot_data, aes(x = Group2_PSI, y = Group1_PSI)) +
  geom_abline(intercept = 0, slope = 1, color = "black", linewidth = 0.3528) +
  geom_abline(intercept = 0.1, slope = 1, linetype = "dashed",
              color = "black", linewidth = 0.3528) +
  geom_abline(intercept = -0.1, slope = 1, linetype = "dashed",
              color = "black", linewidth = 0.3528) +
  geom_point(aes(color = quadrant), size = 1.2) +
  geom_text(data = count_labels, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = 0,
            size = 3.5, family = "Helvetica", color = "black") +
  scale_color_manual(values = quadrant_colors) +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  coord_fixed() +
  labs(x = paste0("PSI (", group2, ")"),
       y = paste0("PSI (", group1, ")")) +
  theme_bw(base_size = 12, base_family = "Helvetica") +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 12, color = "black", family = "Helvetica"),
    axis.title = element_text(size = 12, color = "black", family = "Helvetica")
  )

# Step 14: Export PSI plot and source data
ggsave(file.path(outdir, paste0("histoplot_", COMPARISON, ".png")),
       p_psi, width = 3, height = 2.5, dpi = 600)
ggsave(file.path(outdir, paste0("histoplot_", COMPARISON, ".pdf")),
       p_psi, width = 3, height = 2.5)
write.csv(plot_data,
          file.path(outdir, paste0("PSI_Event_Data_", COMPARISON, ".csv")),
          row.names = FALSE)
writeLines(capture.output(sessionInfo()),
           file.path(outdir, "R_session_info.txt"))

print(p_go)
print(p_psi)
message("Analysis complete: ", COMPARISON)
