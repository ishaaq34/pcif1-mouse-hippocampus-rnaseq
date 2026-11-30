
# ============================================================
# rMATS Alternative Splicing and GO Enrichment Analysis
# PCIF1 Knockout Mouse RNA-seq
#
# Reference: GRCm39 / GENCODE M36
# Comparison: PCIF1_KO vs WT
#
# Analyses:
# 1. Import rMATS results using maser
# 2. Filter significant alternative splicing events
# 3. GO Biological Process enrichment
# 4. Neuroscience-related GO term filtering
# 5. Unified GO enrichment dot plot
# 6. Editable PowerPoint export
# 7. Event tables in Excel
# 8. PSI scatter plot
# ============================================================


# ============================================================
# Step 1: Load libraries
# ============================================================

library(maser)
library(rtracklayer)
library(clusterProfiler)
library(org.Mm.eg.db)
library(openxlsx)
library(officer)
library(rvg)
library(ggplot2)
library(dplyr)
library(tibble)
library(stringr)
library(readxl)
library(purrr)
library(grid)


# ============================================================
# Step 2: Define input paths and comparison
# ============================================================

# Directory containing rMATS output files:
# SE.MATS.JC.txt
# A3SS.MATS.JC.txt
# A5SS.MATS.JC.txt
# RI.MATS.JC.txt
# MXE.MATS.JC.txt

path <- "rmats/out_wt_ko"

COMPARISON <- "PCIF1_KO_vs_WT"

# Output directory

outdir <- file.path(
  "maser_analysis",
  COMPARISON
)

dir.create(
  outdir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Add comparison column to output tables

add_comparison_col <- function(df, label = COMPARISON) {

  if (!is.data.frame(df)) return(df)

  if (!"Comparison" %in% colnames(df)) {
    df$Comparison <- label
  }

  df <- dplyr::relocate(df, Comparison)

  return(df)
}


# ============================================================
# Step 3: Import rMATS results using maser
# ============================================================

# Group 1: PCIF1_KO
# Group 2: WT
#
# JC = Junction Counts only

pcif_wt_s <- maser(
  path,
  c("PCIF1_KO", "WT"),
  ftype = "JC"
)

print(pcif_wt_s)


# ============================================================
# Step 4: Filter low-coverage splicing events
# ============================================================

# Minimum average read coverage = 20

npc_filt <- filterByCoverage(
  pcif_wt_s,
  avg_reads = 20
)

print(npc_filt)


# ============================================================
# Step 5: Select significant splicing events
# ============================================================

# FDR < 0.05
# Absolute Delta PSI >= 0.10

npc_filt_top <- topEvents(
  npc_filt,
  fdr = 0.05,
  deltaPSI = 0.1
)

print(npc_filt_top)


# ============================================================
# Step 6: GO enrichment and plotting parameters
# ============================================================

FDR_CUTOFF <- 0.05

MIN_GENESET_SIZE <- 5

TOP_TERMS <- 10

SIMPLIFY_CUTOFF <- 0.7




# ============================================================
# Step 7: Extract annotations for five splicing types
# ============================================================

filtered_files <- list(

  SE = annotation(
    npc_filt_top, "SE"
  ),

  A3SS = annotation(
    npc_filt_top, "A3SS"
  ),

  A5SS = annotation(
    npc_filt_top, "A5SS"
  ),

  RI = annotation(
    npc_filt_top, "RI"
  ),

  MXE = annotation(
    npc_filt_top, "MXE"
  )
)


# ============================================================
# Step 8: Summarize events and unique genes
# ============================================================

event_summary <- data.frame(
  Comparison = COMPARISON,

  EventType = names(filtered_files),

  Events = sapply(
    filtered_files,
    nrow
  ),

  UniqueGenes = sapply(
    filtered_files,
    function(df) {
      length(unique(na.omit(df$geneSymbol)))
    }
  )
)

print(event_summary)

write.table(
  event_summary,
  file = file.path(
    outdir,
    paste0(
      "Alternative_Splicing_Summary_",
      COMPARISON,
      ".txt"
    )
  ),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)


# ============================================================
# Step 9: GO enrichment for each splicing event type
# ============================================================

# Original approach retained:
# - SYMBOL gene identifiers
# - org.Mm.eg.db
# - Biological Process ontology
# - Default GO enrichment universe
# - No custom minGSSize argument
# - Top 10 GO terms selected before keyword filtering

all_go_results <- list()

for (event_type in names(filtered_files)) {

  message("Processing: ", event_type)

  df <- filtered_files[[event_type]]

  if (!is.data.frame(df) || nrow(df) == 0) {
    message("No annotations for ", event_type)
    next
  }

  genes <- unique(
    na.omit(df$geneSymbol)
  )

  message("Unique genes: ", length(genes))

  if (length(genes) >= 10) {

    go_res <- tryCatch({

      enrichGO(
        gene = genes,
        OrgDb = org.Mm.eg.db,
        keyType = "SYMBOL",
        ont = "BP",
        pvalueCutoff = FDR_CUTOFF,
        qvalueCutoff = FDR_CUTOFF,
        readable = TRUE
      )

    }, error = function(e) {

      message(
        "GO enrichment failed for ",
        event_type,
        ": ",
        e$message
      )

      NULL
    })

    if (!is.null(go_res) &&
        nrow(as.data.frame(go_res)) > 0) {

      simple_df <- as.data.frame(go_res) %>%
        arrange(p.adjust) %>%
        head(TOP_TERMS) %>%
        mutate(
          EventType = event_type,
          Comparison = COMPARISON,
          logP = -log10(p.adjust)
        )

      simple_df <- add_comparison_col(
        simple_df
      )

      all_go_results[[event_type]] <- simple_df

    } else {

      message(
        "No significant GO terms for ",
        event_type
      )
    }

  } else {

    message(
      "Not enough genes for GO enrichment: ",
      event_type
    )
  }
}


# ============================================================
# Step 10: Combine GO enrichment results
# ============================================================

combined_data <- bind_rows(
  all_go_results
)

if (nrow(combined_data) > 0) {

  tsv_name <- file.path(
    outdir,
    paste0(
      "enrichment_filtered_",
      COMPARISON,
      ".tsv"
    )
  )

  xlsx_name <- file.path(
    outdir,
    paste0(
      "Combined_GO_Results_",
      COMPARISON,
      ".xlsx"
    )
  )

  write.table(
    combined_data,
    tsv_name,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE
  )

  openxlsx::write.xlsx(
    as.data.frame(combined_data),
    file = xlsx_name,
    overwrite = TRUE
  )

  message("GO results saved.")

} else {

  message("No GO enrichment results available.")
}


# ============================================================
# Step 11: Filter neuroscience-related GO terms
# ============================================================

# Original approach retained:
# Filter keywords only after selecting top 10 GO
# terms for each event type.

keywords <- c(
  "synapse",
  "memory",
  "potential",
  "cognition",
  "glut",
  "learning"
)

match_type <- "any"

max_terms <- 50

sort_by <- "logP"

kw_pattern <- paste0(
  "(?i)",
  paste(keywords, collapse = "|")
)


if (nrow(combined_data) > 0) {

  combined_data$Description <- as.character(
    combined_data$Description
  )

  if (match_type == "all") {

    matches_all <- sapply(
      seq_len(nrow(combined_data)),
      function(i) {

        desc <- combined_data$Description[i]

        all(
          sapply(
            keywords,
            function(k) {
              grepl(
                k,
                desc,
                ignore.case = TRUE
              )
            }
          )
        )
      }
    )

    keep_idx <- which(matches_all)

  } else {

    keep_idx <- which(
      grepl(
        kw_pattern,
        combined_data$Description,
        perl = TRUE
      )
    )
  }

  filtered_data <- combined_data[
    keep_idx,
    ,
    drop = FALSE
  ]

  if (nrow(filtered_data) > 0) {

    if (sort_by %in% names(filtered_data)) {

      filtered_data <- filtered_data[
        order(-filtered_data[[sort_by]]),
        ,
        drop = FALSE
      ]
    }

    if (nrow(filtered_data) > max_terms) {

      filtered_data <- filtered_data[
        seq_len(max_terms),
        ,
        drop = FALSE
      ]
    }

    filtered_data$Description <- factor(
      filtered_data$Description,
      levels = rev(
        unique(filtered_data$Description)
      )
    )

    filtered_data <- add_comparison_col(
      filtered_data
    )

  } else {

    message("No GO terms matched the keywords.")
  }

} else {

  filtered_data <- tibble()
}


# ============================================================
# Step 12: Unified GO enrichment dot plot
# ============================================================

if (nrow(filtered_data) > 0) {

  unified_plot <- ggplot(
    filtered_data,
    aes(
      x = EventType,
      y = Description,
      size = Count,
      color = logP
    )
  ) +

    geom_point(alpha = 1) +

    scale_color_gradient(
      low = "blue",
      high = "red",
      name = "-log10(p.adj)",

      guide = guide_colorbar(
        barwidth = unit(0.10, "in"),
        barheight = unit(0.55, "in"),
        title.position = "top",
        title.hjust = 0.5
      )
    ) +

    scale_size(
      range = c(1.5, 4),
      name = "Gene Count"
    ) +

    theme_minimal(
      base_family = "Helvetica"
    ) +

    theme(
      text = element_text(
        size = 12,
        colour = "black",
        family = "Helvetica"
      ),

      axis.text.y = element_text(
        size = 12,
        colour = "black",
        family = "Helvetica"
      ),

      axis.text.x = element_text(
        size = 12,
        colour = "black",
        family = "Helvetica"
      ),

      axis.title.x = element_blank(),

      axis.title.y = element_blank(),

      axis.line = element_line(
        color = "black",
        linewidth = 0.3528
      ),

      axis.ticks = element_line(
        color = "black",
        linewidth = 0.3528
      ),

      panel.grid.major = element_line(
        linewidth = 0.1764
      )
    )


  # ==========================================================
  # Step 13: Save GO plots
  # ==========================================================

  png_name <- file.path(
    outdir,
    paste0(
      "Unified_GO_Terms_",
      COMPARISON,
      ".png"
    )
  )

  pdf_name <- file.path(
    outdir,
    paste0(
      "Unified_GO_Terms_",
      COMPARISON,
      ".pdf"
    )
  )

  ggsave(
    png_name,
    unified_plot,
    width = 7,
    height = 2.5,
    dpi = 600
  )

  ggsave(
    pdf_name,
    unified_plot,
    width = 7,
    height = 2.5
  )


  # Export filtered GO table

  filtered_xlsx <- file.path(
    outdir,
    paste0(
      "Filtered_GO_ForPlot_",
      COMPARISON,
      ".xlsx"
    )
  )

  openxlsx::write.xlsx(
    as.data.frame(filtered_data),
    file = filtered_xlsx,
    overwrite = TRUE
  )


  # ==========================================================
  # Step 14: Editable PowerPoint export
  # ==========================================================

  doc <- read_pptx()

  doc <- add_slide(
    doc,
    layout = "Title and Content",
    master = "Office Theme"
  )

  doc <- ph_with(
    doc,
    value = "Unified GO Terms",
    location = ph_location_type(type = "title")
  )

  doc <- ph_with(
    doc,
    value = dml(ggobj = unified_plot),
    location = ph_location_type(type = "body")
  )

  print(
    doc,
    target = file.path(
      outdir,
      paste0(
        "Unified_GO_Terms_editable_",
        COMPARISON,
        ".pptx"
      )
    )
  )

  print(unified_plot)
}


# ============================================================
# Step 15: Export splicing event tables to Excel
# ============================================================

# Original export approach retained:
# 1. Extract data from maser::display()
# 2. Fall back to annotation()
# 3. Create one worksheet per splicing event type

event_types <- c(
  "SE",
  "A3SS",
  "A5SS",
  "RI",
  "MXE"
)

out_file <- file.path(
  outdir,
  paste0(
    "pcif_wt_s_filt_top_events_",
    COMPARISON,
    ".xlsx"
  )
)

wb <- openxlsx::createWorkbook()


for (etype in event_types) {

  message("Processing event type: ", etype)

  ok <- FALSE
  tbl <- NULL

  # Extract data from interactive maser widget

  attempt <- try({

    widget <- maser::display(
      npc_filt_top,
      etype
    )

    if (!is.null(widget$x) &&
        !is.null(widget$x$data)) {

      tbl <- as.data.frame(
        widget$x$data,
        stringsAsFactors = FALSE
      )

      ok <- TRUE

    } else if (
      !is.null(widget$x) &&
      !is.null(widget$x$state) &&
      !is.null(widget$x$state$data)
    ) {

      tbl <- as.data.frame(
        widget$x$state$data,
        stringsAsFactors = FALSE
      )

      ok <- TRUE
    }

  }, silent = TRUE)


  # Original annotation() fallback

  if (!ok) {

    message(
      "Widget data not found. Using annotation(): ",
      etype
    )

    df_ann <- tryCatch(
      annotation(npc_filt_top, etype),
      error = function(e) NULL,
      warning = function(w) NULL
    )

    if (!is.null(df_ann) &&
        is.data.frame(df_ann)) {

      tbl <- as.data.frame(
        df_ann,
        stringsAsFactors = FALSE
      )

      ok <- TRUE
    }
  }


  # Skip empty tables

  if (!ok ||
      is.null(tbl) ||
      nrow(tbl) == 0) {

    warning(
      "No data available for ",
      etype
    )

    next
  }


  # Standardize column names

  colnames(tbl) <- make.names(
    colnames(tbl)
  )

  # Add comparison label

  tbl <- add_comparison_col(tbl)


  # Create Excel worksheet

  sheet_name <- etype

  openxlsx::addWorksheet(
    wb,
    sheetName = sheet_name
  )

  openxlsx::writeData(
    wb,
    sheet = sheet_name,
    x = tbl
  )

  message(
    "Exported ",
    nrow(tbl),
    " rows for ",
    etype
  )
}


# ============================================================
# Step 16: Add summary worksheet
# ============================================================

sheets <- openxlsx::sheets(wb)

if (length(sheets) > 0) {

  summary_df <- purrr::map_dfr(
    sheets,
    function(s) {

      df <- openxlsx::readWorkbook(
        wb,
        sheet = s
      )

      tibble::tibble(
        Sheet = s,
        Comparison = COMPARISON,
        Rows = nrow(df),
        Cols = ncol(df),

        UniqueGenes = if (
          "geneSymbol" %in% colnames(df)
        ) {

          length(
            unique(
              na.omit(df$geneSymbol)
            )
          )

        } else {

          NA_integer_
        }
      )
    }
  )

  openxlsx::addWorksheet(
    wb,
    sheetName = "SUMMARY"
  )

  openxlsx::writeData(
    wb,
    sheet = "SUMMARY",
    x = summary_df
  )
}


# Step 17: Save event workbook

openxlsx::saveWorkbook(
  wb,
  file = out_file,
  overwrite = TRUE
)

message("Event workbook saved: ", out_file)


# ============================================================
# Step 18: Read PSI values from exported Excel workbook
# ============================================================

# Original method retained.
#
# PSI_1 = PCIF1_KO (rMATS group 1)
# PSI_2 = WT (rMATS group 2)
#
# PSI values are comma-separated replicate measurements.

excel_file <- out_file

if (file.exists(excel_file)) {

  excel_event_types <- readxl::excel_sheets(
    excel_file
  )

  excel_event_types <- setdiff(
    excel_event_types,
    "SUMMARY"
  )

  plot_data <- tibble()


  for (sheet in excel_event_types) {

    message("Reading sheet: ", sheet)

    df <- readxl::read_excel(
      excel_file,
      sheet = sheet
    )


    # Preserve PSI_1 and PSI_2 workbook extraction

    if (!all(
      c("PSI_1", "PSI_2") %in% colnames(df)
    )) {

      message(
        "PSI_1/PSI_2 columns missing in ",
        sheet,
        ". Skipping."
      )

      next
    }


    df_proc <- df %>%
      mutate(

        KO_PSI = purrr::map_dbl(
          strsplit(as.character(PSI_1), ","),
          ~ mean(
            as.numeric(.x),
            na.rm = TRUE
          )
        ),

        WT_PSI = purrr::map_dbl(
          strsplit(as.character(PSI_2), ","),
          ~ mean(
            as.numeric(.x),
            na.rm = TRUE
          )
        ),

        EventType = sheet,

        Comparison = COMPARISON

      ) %>%
      dplyr::select(
        Comparison,
        EventType,
        WT_PSI,
        KO_PSI
      )


    plot_data <- bind_rows(
      plot_data,
      df_proc
    )
  }


  # ==========================================================
  # Step 19: Calculate Delta PSI and classify events
  # ==========================================================

  if (nrow(plot_data) > 0) {

    plot_data <- plot_data %>%
      filter(
        is.finite(WT_PSI),
        is.finite(KO_PSI)
      ) %>%
      mutate(

        delta_psi = KO_PSI - WT_PSI,

        quadrant = case_when(
          delta_psi > 0.1 ~ "Higher in KO",
          delta_psi < -0.1 ~ "Lower in KO",
          TRUE ~ "No Change"
        )
      )
  }


  # ==========================================================
  # Step 20: Summarize PSI changes
  # ==========================================================

  if (nrow(plot_data) > 0) {

    quad_counts <- plot_data %>%
      group_by(quadrant) %>%
      summarise(
        n = n(),
        .groups = "drop"
      ) %>%
      mutate(
        perc = round(
          100 * n / sum(n),
          1
        )
      )

    print(quad_counts)


    # Export PSI table

    write.csv(
      plot_data,
      file = file.path(
        outdir,
        paste0(
          "PSI_Event_Data_",
          COMPARISON,
          ".csv"
        )
      ),
      row.names = FALSE
    )


    # ========================================================
    # Step 21: PSI scatter plot colors
    # ========================================================

    quad_colors <- c(
      "Higher in KO" = "#377EB8",
      "Lower in KO" = "#4DAF4A",
      "No Change" = "gray80"
    )


    # ========================================================
    # Step 22: Generate PSI scatter plot
    # ========================================================

    p <- ggplot(
      plot_data,
      aes(
        x = WT_PSI,
        y = KO_PSI
      )
    ) +

      geom_rect(
        aes(
          xmin = 0,
          xmax = 1,
          ymin = 0,
          ymax = 1
        ),
        fill = "white",
        color = NA
      ) +

      geom_abline(
        intercept = 0,
        slope = 1,
        color = "black",
        linewidth = 0.3528
      ) +

      geom_abline(
        intercept = 0.1,
        slope = 1,
        linetype = "dashed",
        color = "black",
        linewidth = 0.3528
      ) +

      geom_abline(
        intercept = -0.1,
        slope = 1,
        linetype = "dashed",
        color = "black",
        linewidth = 0.3528
      ) +

      geom_point(
        aes(color = quadrant),
        size = 1.2
      ) +

      scale_color_manual(
        values = quad_colors
      ) +

      xlim(0, 1) +

      ylim(0, 1) +

      coord_fixed() +

      labs(
        x = "PSI (WT)",
        y = "PSI (PCIF1 KO)",
        color = ""
      ) +

      theme_bw(
        base_size = 12,
        base_family = "Helvetica"
      ) +

      theme(
        legend.position = "none",

        axis.text = element_text(
          size = 12,
          colour = "black",
          family = "Helvetica"
        ),

        axis.title = element_text(
          size = 12,
          colour = "black",
          family = "Helvetica"
        )
      )


    # ========================================================
    # Step 23: Annotate PSI quadrant counts
    # ========================================================

    if ("Higher in KO" %in% quad_counts$quadrant) {

      p <- p + annotate(
        "text",
        x = 0.05,
        y = 0.95,

        label = paste0(
          quad_counts$n[
            quad_counts$quadrant == "Higher in KO"
          ],
          " (",
          quad_counts$perc[
            quad_counts$quadrant == "Higher in KO"
          ],
          "%)"
        ),

        hjust = 0,
        family = "Helvetica",
        size = 3.5,
        color = "black"
      )
    }


    if ("Lower in KO" %in% quad_counts$quadrant) {

      p <- p + annotate(
        "text",
        x = 0.55,
        y = 0.05,

        label = paste0(
          quad_counts$n[
            quad_counts$quadrant == "Lower in KO"
          ],
          " (",
          quad_counts$perc[
            quad_counts$quadrant == "Lower in KO"
          ],
          "%)"
        ),

        hjust = 0,
        family = "Helvetica",
        size = 3.5,
        color = "black"
      )
    }


    # ========================================================
    # Step 24: Export PSI plots
    # ========================================================

    fname_png <- file.path(
      outdir,
      paste0(
        "histoplot_",
        COMPARISON,
        ".png"
      )
    )

    fname_pdf <- file.path(
      outdir,
      paste0(
        "histoplot_",
        COMPARISON,
        ".pdf"
      )
    )

    ggsave(
      fname_png,
      p,
      width = 3,
      height = 2.5,
      dpi = 600
    )

    ggsave(
      fname_pdf,
      p,
      width = 3,
      height = 2.5
    )

    print(p)

    message("PSI plots saved.")
  }
}


# ============================================================
# Step 25: Display maser event tables in RStudio
# ============================================================

if (interactive()) {

  maser::display(npc_filt_top, "SE")

  maser::display(npc_filt_top, "MXE")

  maser::display(npc_filt_top, "RI")

  maser::display(npc_filt_top, "A5SS")

  maser::display(npc_filt_top, "A3SS")
}


# ============================================================
# Step 26: Save R session information
# ============================================================

writeLines(
  capture.output(sessionInfo()),
  file.path(
    outdir,
    "R_session_info.txt"
  )
)


# ============================================================
# Optional: Convert saved R script to R Markdown
# ============================================================

# Run separately after saving this code as an R file:
#
# knitr::spin(
#   "Final_command_KO_Wt.r",
#   knit = FALSE,
#   format = "Rmd"
# )


# ============================================================
# Completion
# ============================================================

cat(
  "\nAlternative splicing and GO analysis completed.\n"
)
