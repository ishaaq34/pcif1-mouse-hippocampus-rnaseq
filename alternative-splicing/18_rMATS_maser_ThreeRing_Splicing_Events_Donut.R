
# ============================================================
# Three-Ring Donut Chart of Alternative Splicing Events
# Single-column Journal Figure (3.3 inches)
# Helvetica Font | Base Size 12 | Okabe-Ito Palette
# ============================================================


# Step 1: Load libraries

library(ggplot2)
library(ggforce)
library(dplyr)
library(scales)
library(grid)


# Step 2: Import alternative splicing event counts
#
# Input file: Alternative_splicing_event_counts.txt
# Format: Tab-separated text file with a header
#
# Required columns:
#   Comparison : Experimental comparison (character)
#                PCIF1_vs_WT, WT_1hr_vs_WT, PCIF1KO_1hr_vs_KO
#
#   EventType  : Alternative splicing event category (character)
#                SE, A3SS, A5SS, RI, MXE
#
#   Events     : Number of detected splicing events (integer)
#
# Expected structure: 15 rows × 3 columns
# Each row represents one event type within one comparison.


d <- read.delim("Alternative_splicing_event_counts.txt", header = TRUE)

# ============================================================
# Step 3: Define ring ordering
# Inner -> Middle -> Outer
# ============================================================

ring_order <- c(
  "PCIF1_vs_WT",
  "WT_1hr_vs_WT",
  "PCIF1KO_1hr_vs_KO"
)

d$Comparison <- factor(
  d$Comparison,
  levels = ring_order
)


# ============================================================
# Step 4: Calculate proportions and polar coordinates
# ============================================================

prep_ring <- function(df, comp, inner_r, width) {

  sub <- df %>%
    filter(Comparison == comp) %>%
    arrange(EventType) %>%
    mutate(
      value = Events,

      frac = value / sum(value),

      ymax = cumsum(frac),

      ymin = dplyr::lag(
        ymax,
        default = 0
      ),

      start = 2 * pi * ymin,

      end = 2 * pi * ymax,

      r0 = inner_r,

      r = inner_r + width,

      Comparison = comp
    )

  return(sub)
}


# ============================================================
# Step 5: Define ring dimensions
# ============================================================

inner_radius <- 0.28
ring_width <- 0.17

rings <- list()

for (i in seq_along(ring_order)) {

  comp <- ring_order[i]

  rings[[i]] <- prep_ring(
    d,
    comp,
    inner_r = inner_radius +
      (i - 1) * (ring_width + 0.02),
    width = ring_width
  )
}

plot_df <- bind_rows(rings)


# ============================================================
# Step 6: Define Okabe-Ito colorblind-safe palette
# ============================================================

palette <- c(
  "SE"   = "#E69F00",
  "A3SS" = "#0072B2",
  "A5SS" = "#009E73",
  "RI"   = "#CC79A7",
  "MXE"  = "#56B4E9"
)


# ============================================================
# Step 7: Calculate count-label positions
# 
# ============================================================

plot_df <- plot_df %>%
  mutate(
    mid_angle = (start + end) / 2,

    label_x = (r0 + r) / 2 * cos(mid_angle - pi/2),

    label_y = (r0 + r) / 2 * sin(mid_angle - pi/2),

    count_label = ifelse(
      frac >= 0.05,
      as.character(value),
      ""
    )
  )


# ============================================================
# Step 8: Create three-ring donut chart
# 
# ============================================================

p <- ggplot(plot_df) +

  geom_arc_bar(
    aes(
      x0 = 0,
      y0 = 0,
      r0 = r0,
      r = r,
      start = start,
      end = end,
      fill = EventType
    ),
    color = "white",
    size = 0.25,
    alpha = 0.98
  ) +

  geom_text(
    aes(
      x = label_x,
      y = label_y,
      label = count_label
    ),
    size = 3.5,
    family = "Helvetica",
    color = "black"
  ) +

  scale_fill_manual(
    values = palette
  ) +

  coord_fixed() +

  theme_void(
    base_size = 12,
    base_family = "Helvetica"
  ) +

  theme(
    legend.position = "right",

    legend.title = element_blank(),

    legend.text = element_text(
      family = "Helvetica",
      size = 12,
      color = "black"
    ),

    legend.key.size = unit(
      0.35,
      "cm"
    ),

    plot.margin = margin(
      5, 5, 5, 5
    )
  )


# ============================================================
# Step 9: Export journal-ready figures
# ============================================================

png_file <- "Splicing_Events_ThreeRingDonut_SingleColumn.png"

pdf_file <- "Splicing_Events_ThreeRingDonut_SingleColumn.pdf"


# Save PNG at 600 dpi

ggsave(
  filename = png_file,
  plot = p,
  width = 3.3,
  height = 3.3,
  dpi = 600
)


# Save vector PDF

ggsave(
  filename = pdf_file,
  plot = p,
  width = 3.3,
  height = 3.3
)


# ============================================================
# Step 10: Display figure
# ============================================================

print(p)


# ============================================================
# Step 11: Summarize alternative splicing events
# ============================================================

event_summary <- d %>%
  group_by(Comparison) %>%
  summarise(
    Total_Events = sum(Events),
    .groups = "drop"
  )

print(event_summary)


# ============================================================
# Step 12: Completion message
# ============================================================

message(
  "Saved: ",
  normalizePath(png_file),
  " and ",
  normalizePath(pdf_file)
)

cat("Three-ring donut chart completed successfully.\n")
