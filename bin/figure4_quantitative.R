#!/usr/bin/env -S Rscript --vanilla

# Quantitative figure generation.
# Outputs:
#   data/figures/Figure_4_quantitative_comparison.{png,pdf}
#   data/figures/Figure_S11_ms2_acquisition_metrics.{png,pdf}

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(tibble)
  library(tidyr)
})

script_path <- tryCatch(
  normalizePath(sys.frame(1)$ofile, mustWork = TRUE),
  error = function(e) NA_character_
)

if (is.na(script_path)) {
  args_file <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args_file, value = TRUE)
  script_path <- if (length(file_arg) == 1) {
    normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)
  } else {
    NA_character_
  }
}

script_dir <- if (!is.na(script_path)) dirname(script_path) else getwd()
data_root_env <- Sys.getenv("CHROMIUM_DATA_ROOT", unset = NA_character_)
data_root <- if (!is.na(data_root_env)) normalizePath(data_root_env, mustWork = TRUE) else normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
skyline_dir <- file.path(data_root, "data", "Skyline_Exports", "AscendvPrototype")
mmcc_dir <- file.path(data_root, "data", "Skyline_Exports", "MMCC")
quantitative_data_dir <- file.path(data_root, "data", "Quantitative")
figure_dir <- file.path(data_root, "figures")
png_dir <- file.path(figure_dir, "png")
pdf_dir <- file.path(figure_dir, "pdf")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)

fragment_palette <- c(
  "HCD" = "#38699F",
  "reCID" = "#A94F45"
)

instrument_palette <- c(
  "Ascend" = "#4E9275",
  "Chromium" = "#7A6AAE"
)

instrument_display_labels <- c(
  "Ascend" = "Ascend",
  "Chromium" = "Prototype"
)

condition_table <- tribble(
  ~condition_id, ~Instrument, ~Frag_Mode,
  "Asc_HCD", "Ascend", "HCD",
  "Asc_reCID", "Ascend", "reCID",
  "Proto_HCD", "Prototype", "HCD",
  "Proto_reCID", "Prototype", "reCID"
)

figure_theme <- theme_bw(base_size = 12) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(size = 10, face = "bold"),
    axis.text.y = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "grey35", fill = NA, linewidth = 0.35),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    plot.margin = margin(5, 8, 5, 8, "pt"),
    plot.background = element_rect(fill = "white", color = NA),
    legend.title = element_blank()
  )

figure4_tag_theme <- theme(
  plot.tag = element_text(size = 17, face = "bold"),
  plot.tag.position = c(0, 1)
)

figure4_text_theme <- theme(
  axis.title = element_text(size = 13, face = "bold"),
  axis.text = element_text(size = 11),
  axis.text.x = element_text(size = 11, face = "bold"),
  plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
  plot.margin = margin(16, 8, 5, 8, "pt")
)

panel_label_plot <- function(label, size = 17, x = -0.24) {
  ggplot() +
    annotate(
      "text",
      x = x,
      y = 0.5,
      label = label,
      hjust = 0,
      vjust = 0.5,
      fontface = "bold",
      size = size / .pt
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0, "pt"))
}

empty_label_plot <- function() {
  ggplot() +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0, "pt"))
}

supplement_theme <- theme_bw(base_size = 12) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35, linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "grey35", fill = NA, linewidth = 0.35),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(color = "grey25", size = 10),
    axis.text.x = element_text(face = "bold"),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 10),
    legend.key.width = unit(0.7, "cm"),
    plot.margin = margin(5, 8, 5, 8, "pt")
  )

replicate_cv <- function(df, cols) {
  apply(df[, cols, drop = FALSE], 1, function(values) {
    values <- suppressWarnings(as.numeric(values))
    mean_value <- mean(values, na.rm = TRUE)
    if (!is.finite(mean_value) || mean_value == 0) {
      return(NA_real_)
    }
    sd(values, na.rm = TRUE) / mean_value * 100
  })
}

read_peptide_cv <- function(condition_id, instrument, frag_mode) {
  filepath <- file.path(skyline_dir, paste0(condition_id, "_DIA_peptide_quant.csv"))
  if (!file.exists(filepath)) {
    stop("Missing peptide quant file: ", filepath, call. = FALSE)
  }

  df <- read.csv(filepath, check.names = FALSE)
  area_cols <- grep(" Normalized Area$", names(df), value = TRUE)
  if (length(area_cols) < 2) {
    stop("Expected replicate Normalized Area columns in ", filepath, call. = FALSE)
  }

  protein_id <- if ("Protein Name" %in% names(df)) {
    df$`Protein Name`
  } else if ("Protein" %in% names(df)) {
    df$Protein
  } else {
    df$`Protein Accession`
  }

  peptide_id <- if ("Peptide Sequence" %in% names(df)) {
    df$`Peptide Sequence`
  } else if ("Peptide Modified Sequence" %in% names(df)) {
    df$`Peptide Modified Sequence`
  } else {
    df$Peptide
  }

  tibble(
    condition_id = condition_id,
    Instrument = instrument,
    Frag_Mode = frag_mode,
    Feature_ID = paste(protein_id, peptide_id, sep = "|"),
    CV = replicate_cv(df, area_cols)
  )
}

read_peptide_ion_counts <- function(condition_id, instrument, frag_mode, correction_factor) {
  filepath <- file.path(skyline_dir, paste0(condition_id, "_DIA_peptide_ions.csv"))
  if (!file.exists(filepath)) {
    stop("Missing peptide ion file: ", filepath, call. = FALSE)
  }

  df <- read.csv(filepath, check.names = FALSE)
  required_cols <- c(
    "Protein Name",
    "Peptide Sequence",
    "Replicate Name",
    "LC Peak Analyte Ion Count Fragment"
  )
  missing_cols <- setdiff(required_cols, names(df))
  if (length(missing_cols) > 0) {
    stop("Missing columns in ", filepath, ": ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  df %>%
    mutate(
      Feature_ID = paste(.data$`Protein Name`, .data$`Peptide Sequence`, sep = "|"),
      LC_Ion_Count = suppressWarnings(as.numeric(.data$`LC Peak Analyte Ion Count Fragment`))
    ) %>%
    filter(is.finite(LC_Ion_Count), LC_Ion_Count > 0) %>%
    group_by(Feature_ID) %>%
    summarize(
      Instrument = instrument,
      Frag_Mode = frag_mode,
      Peptide = first(.data$`Peptide Sequence`),
      Protein = first(.data$`Protein Name`),
      Replicates = n_distinct(.data$`Replicate Name`),
      Median_LC_Ion_Count = median(LC_Ion_Count, na.rm = TRUE) / correction_factor,
      .groups = "drop"
    )
}

make_prototype_lc_ion_values <- function() {
  hcd_counts <- read_peptide_ion_counts("Proto_HCD", "Prototype", "HCD", correction_factor = 9.9)
  recid_counts <- read_peptide_ion_counts("Proto_reCID", "Prototype", "reCID", correction_factor = 9.9)

  inner_join(
    hcd_counts %>% select(Feature_ID, HCD = Median_LC_Ion_Count),
    recid_counts %>% select(Feature_ID, reCID = Median_LC_Ion_Count),
    by = "Feature_ID"
  )
}

mix_percent_lookup <- c(
  "MixA" = 100,
  "MixB" = 70,
  "MixC" = 50,
  "MixD" = 30,
  "MixE" = 10,
  "MixF" = 7,
  "MixG" = 5,
  "MixH" = 3,
  "MixI" = 1,
  "MixJ" = 0.7,
  "MixK" = 0.5,
  "MixL" = 0.3,
  "MixM" = 0.1,
  "MixN" = 0
)

read_mmcc_peptide_ratios <- function(filepath, frag_mode) {
  if (!file.exists(filepath)) {
    stop("Missing MMCC peptide quant file: ", filepath, call. = FALSE)
  }

  df <- read.csv(filepath, check.names = FALSE)
  area_cols <- grep(" Normalized Area$", names(df), value = TRUE)
  if (length(area_cols) == 0) {
    stop("Expected MMCC Normalized Area columns in ", filepath, call. = FALSE)
  }

  long_data <- df %>%
    mutate(Feature_ID = paste(.data$Protein, .data$`Peptide Modified Sequence`, sep = "|")) %>%
    select(Feature_ID, Peptide, `Peptide Modified Sequence`, Protein, all_of(area_cols)) %>%
    pivot_longer(cols = all_of(area_cols), names_to = "Run", values_to = "Area_Raw") %>%
    mutate(
      Area = suppressWarnings(as.numeric(if_else(Area_Raw == "#N/A", NA_character_, as.character(Area_Raw)))),
      Mix = sub(".*_(Mix[A-Z])_Rep[0-9]+ Normalized Area$", "\\1", Run),
      Replicate = sub(".*_Rep([0-9]+) Normalized Area$", "\\1", Run),
      Condition_Percent = unname(mix_percent_lookup[Mix]),
      Condition = paste0(Condition_Percent, "%"),
      Frag_Mode = factor(frag_mode, levels = c("HCD", "reCID"))
    ) %>%
    filter(!is.na(Condition_Percent), is.finite(Area))

  reference_data <- long_data %>%
    filter(Mix == "MixA") %>%
    select(Feature_ID, Replicate, Reference_Area = Area)

  long_data %>%
    inner_join(reference_data, by = c("Feature_ID", "Replicate")) %>%
    filter(Reference_Area > 0, Area > 0) %>%
    mutate(
      Ratio_Value = Area / Reference_Area,
      Log2_Ratio = log2(Ratio_Value)
    ) %>%
    filter(is.finite(Log2_Ratio))
}

summarize_mmcc_peptides <- function() {
  bind_rows(
    read_mmcc_peptide_ratios(file.path(mmcc_dir, "Prototype_MMCC_HCD_peptide_quant.csv"), "HCD"),
    read_mmcc_peptide_ratios(file.path(mmcc_dir, "Prototype_MMCC_reCID_peptide_quant.csv"), "reCID")
  ) %>%
    group_by(Frag_Mode, Feature_ID, Peptide, `Peptide Modified Sequence`, Protein, Condition_Percent, Condition) %>%
    summarize(
      mean_Ratio = mean(Ratio_Value, na.rm = TRUE),
      mean_L2R = mean(Log2_Ratio, na.rm = TRUE),
      Replicates = n_distinct(Replicate),
      .groups = "drop"
    ) %>%
    filter(is.finite(mean_L2R))
}

read_apex_peptide_ions <- function(condition_id, instrument, frag_mode) {
  filepath <- file.path(skyline_dir, paste0(condition_id, "_DIA_peptide_ions.csv"))
  if (!file.exists(filepath)) {
    stop("Missing peptide ion export: ", filepath, call. = FALSE)
  }

  read.csv(filepath, check.names = FALSE) %>%
    transmute(
      Instrument = instrument,
      Frag_Mode = frag_mode,
      Apex_Total_Ion_Count = suppressWarnings(as.numeric(.data[["Apex Total Ion Count Fragment"]]))
    ) %>%
    filter(is.finite(Apex_Total_Ion_Count), Apex_Total_Ion_Count > 0)
}

read_pap_file <- function(frag_mode, filename) {
  filepath <- file.path(skyline_dir, filename)
  if (!file.exists(filepath)) {
    stop("Missing PAP export: ", filepath, call. = FALSE)
  }

  required_cols <- c(
    "Replicate Name",
    "Protein Name",
    "Protein Gene",
    "Peptide Sequence",
    "Precursor Mz",
    "Precursor Charge",
    "Points Across Peak"
  )

  df <- read.csv(filepath, check.names = FALSE)
  missing_cols <- setdiff(required_cols, names(df))
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns in ", filepath, ": ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  df %>%
    transmute(
      Frag_Mode = frag_mode,
      Replicate = .data[["Replicate Name"]],
      Protein = .data[["Protein Name"]],
      Gene = .data[["Protein Gene"]],
      Peptide = .data[["Peptide Sequence"]],
      Precursor_Mz = suppressWarnings(as.numeric(.data[["Precursor Mz"]])),
      Precursor_Charge = suppressWarnings(as.integer(.data[["Precursor Charge"]])),
      Points_Across_Peak = suppressWarnings(as.numeric(.data[["Points Across Peak"]]))
    ) %>%
    filter(
      is.finite(Precursor_Mz),
      is.finite(Precursor_Charge),
      is.finite(Points_Across_Peak)
    )
}

make_points_across_peak_values <- function() {
  pap_raw <- bind_rows(
    read_pap_file("HCD", "Proto_HCD_DIA_peptide_PAP.csv"),
    read_pap_file("reCID", "Proto_reCID_DIA_peptide_PAP.csv")
  )

  peptide_mean_pap <- pap_raw %>%
    mutate(
      Precursor_Key = paste(
        Protein,
        Peptide,
        sprintf("%.6f", Precursor_Mz),
        Precursor_Charge,
        sep = "|"
      ),
      Peptide_Key = paste(Protein, Peptide, sep = "|")
    ) %>%
    group_by(Frag_Mode, Replicate, Peptide_Key, Protein, Gene, Peptide, Precursor_Key) %>%
    summarize(
      Points_Across_Peak = mean(Points_Across_Peak, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(Frag_Mode, Peptide_Key, Protein, Gene, Peptide, Precursor_Key) %>%
    summarize(
      Mean_Precursor_Points_Across_Peak = mean(Points_Across_Peak, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(Frag_Mode, Peptide_Key, Protein, Gene, Peptide) %>%
    summarize(
      Mean_Points_Across_Peak = mean(Mean_Precursor_Points_Across_Peak, na.rm = TRUE),
      N_Precursors = n_distinct(Precursor_Key),
      .groups = "drop"
    ) %>%
    mutate(Floored_Mean_Points_Across_Peak = floor(Mean_Points_Across_Peak))

  shared_peptides <- peptide_mean_pap %>%
    distinct(Peptide_Key, Frag_Mode) %>%
    count(Peptide_Key, name = "N_Fragmentation_Modes") %>%
    filter(N_Fragmentation_Modes == 2)

  peptide_mean_pap %>%
    inner_join(shared_peptides %>% select(Peptide_Key), by = "Peptide_Key") %>%
    mutate(Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID")))
}

GeomFlatViolin <- ggproto(
  "GeomFlatViolin",
  GeomViolin,
  setup_data = function(data, params) {
    data$width <- data$width %||%
      params$width %||%
      (resolution(data$x, FALSE) * 0.9)

    if (!"ymin" %in% names(data)) {
      data$ymin <- data$y
    }
    if (!"ymax" %in% names(data)) {
      data$ymax <- data$y
    }

    data %>%
      mutate(
        ymin = pmin(ymin, y),
        ymax = pmax(ymax, y),
        xmin = x,
        xmax = x + width / 2
      )
  },
  draw_group = function(data, panel_scales, coord) {
    data <- data %>%
      mutate(
        xminv = x,
        xmaxv = x + violinwidth * (xmax - x)
      )

    newdata <- bind_rows(
      data %>% arrange(y) %>% mutate(x = xminv),
      data %>% arrange(desc(y)) %>% mutate(x = xmaxv)
    )
    newdata <- bind_rows(newdata, newdata[1, ])

    ggplot2:::ggname("geom_flat_violin", GeomPolygon$draw_panel(newdata, panel_scales, coord))
  }
)

geom_flat_violin <- function(mapping = NULL, data = NULL, stat = "ydensity",
                             position = "dodge", ..., trim = TRUE, scale = "area",
                             na.rm = FALSE, show.legend = NA, inherit.aes = TRUE) {
  layer(
    data = data,
    mapping = mapping,
    stat = stat,
    geom = GeomFlatViolin,
    position = position,
    show.legend = show.legend,
    inherit.aes = inherit.aes,
    params = list(trim = trim, scale = scale, na.rm = na.rm, ...)
  )
}

make_figure4 <- function() {
  cv_data <- bind_rows(lapply(seq_len(nrow(condition_table)), function(i) {
    row <- condition_table[i, ]
    read_peptide_cv(
      as.character(row$condition_id),
      as.character(row$Instrument),
      as.character(row$Frag_Mode)
    )
  })) %>%
    filter(is.finite(CV)) %>%
    mutate(
      Instrument = factor(Instrument, levels = c("Ascend", "Prototype")),
      Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID"))
    )

  shared_feature_ids <- cv_data %>%
    distinct(Feature_ID, condition_id) %>%
    count(Feature_ID, name = "n_conditions") %>%
    filter(n_conditions == nrow(condition_table))

  prototype_cv_histogram_data <- cv_data %>%
    inner_join(shared_feature_ids %>% select(Feature_ID), by = "Feature_ID") %>%
    filter(Instrument == "Prototype") %>%
    mutate(Plot_Frag_Mode = factor(as.character(Frag_Mode), levels = c("reCID", "HCD")))

  cv_median_data <- prototype_cv_histogram_data %>%
    group_by(Plot_Frag_Mode) %>%
    summarize(Median_CV = median(CV, na.rm = TRUE), .groups = "drop") %>%
    mutate(Label = sprintf("Median: %.1f%%", Median_CV))

  panel_a <- ggplot(prototype_cv_histogram_data, aes(x = CV, fill = Plot_Frag_Mode)) +
    geom_histogram(
      binwidth = 1,
      boundary = 0,
      alpha = 0.85,
      color = "white",
      linewidth = 0.12
    ) +
    geom_vline(
      data = cv_median_data,
      aes(xintercept = Median_CV),
      linetype = "dashed",
      color = "grey20",
      linewidth = 0.55
    ) +
    geom_text(
      data = cv_median_data,
      aes(x = Median_CV, y = Inf, label = Label),
      inherit.aes = FALSE,
      hjust = -0.08,
      vjust = 1.4,
      size = 3.6,
      fontface = "bold",
      color = "grey15"
    ) +
    facet_grid(Plot_Frag_Mode ~ .) +
    scale_fill_manual(values = fragment_palette, breaks = c("reCID", "HCD")) +
    scale_x_continuous(
      breaks = seq(0, 30, 10),
      labels = label_number(suffix = "%"),
      expand = expansion(mult = c(0, 0.02))
    ) +
    scale_y_continuous(labels = label_comma(), expand = expansion(mult = c(0, 0.18))) +
    coord_cartesian(xlim = c(0, 30), clip = "on") +
    labs(title = NULL, x = "Peptide CV (%)", y = "Count") +
    figure_theme +
    guides(fill = "none") +
    theme(
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35, linetype = "dashed"),
      strip.background = element_blank(),
      strip.text.y = element_text(size = 11, face = "bold", angle = 0),
      plot.margin = margin(5, 12, 5, 8, "pt")
    ) +
    figure4_text_theme

  lc_values <- make_prototype_lc_ion_values() %>%
    pivot_longer(cols = c("HCD", "reCID"), names_to = "Frag_Mode", values_to = "LC_Ion_Count") %>%
    mutate(Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID"))) %>%
    filter(is.finite(LC_Ion_Count), LC_Ion_Count > 0)

  lc_summary <- lc_values %>%
    group_by(Frag_Mode) %>%
    summarize(Median = median(LC_Ion_Count), Label_Y = 720000, .groups = "drop")

  panel_b <- ggplot(lc_values, aes(x = Frag_Mode, y = LC_Ion_Count, fill = Frag_Mode)) +
    geom_violin(width = 0.78, trim = TRUE, color = "grey25", linewidth = 0.35, alpha = 0.95) +
    geom_boxplot(width = 0.18, outlier.shape = NA, color = "grey20", fill = "white", linewidth = 0.35) +
    geom_text(
      data = lc_summary,
      aes(x = Frag_Mode, y = Label_Y, label = paste0("Median: ", comma(round(Median)))),
      inherit.aes = FALSE,
      color = "grey20",
      fontface = "bold",
      size = 3.5,
      vjust = 0
    ) +
    scale_fill_manual(values = fragment_palette) +
    scale_y_log10(
      breaks = 10^(1:6),
      labels = trans_format("log10", math_format(10^.x))
    ) +
    coord_cartesian(ylim = c(10, 1000000), clip = "on") +
    labs(title = NULL, x = NULL, y = "LC peak peptide ion count") +
    figure_theme +
    theme(
      legend.position = "none",
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35, linetype = "dashed")
    ) +
    figure4_text_theme

  mmcc_values <- summarize_mmcc_peptides() %>%
    filter(Condition_Percent %in% c(1, 5, 10, 30, 50, 70)) %>%
    mutate(
      Condition = factor(Condition, levels = c("1%", "5%", "10%", "30%", "50%", "70%")),
      Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID"))
    ) %>%
    filter(mean_L2R >= -8, mean_L2R <= 0.7) %>%
    group_by(Frag_Mode, Condition) %>%
    mutate(
      Plot_Lower = quantile(mean_L2R, 0.01, na.rm = TRUE),
      Plot_Upper = quantile(mean_L2R, 0.99, na.rm = TRUE)
    ) %>%
    ungroup() %>%
    filter(mean_L2R >= Plot_Lower, mean_L2R <= Plot_Upper)

  expected_lines <- tibble(
    Condition = factor(c("1%", "5%", "10%", "30%", "50%", "70%"), levels = c("1%", "5%", "10%", "30%", "50%", "70%")),
    Expected_Log2_Ratio = log2(c(1, 5, 10, 30, 50, 70) / 100),
    Expected_Log2_Ratio_Min = Expected_Log2_Ratio,
    Expected_Log2_Ratio_Max = Expected_Log2_Ratio
  )

  make_mmcc_panel <- function(frag_mode, title_text, plot_color, plot_data = mmcc_values) {
    single_data <- plot_data %>% filter(Frag_Mode == frag_mode)
    condition_levels <- levels(single_data$Condition)
    mm_pt0 <- 0.72
    mm_bxvi_l <- 1.0
    hlines <- tibble(
      y = log2(c(1, 5, 10, 30, 50, 70) / 100),
      xend = mm_pt0 + c(0.75, 1 + mm_bxvi_l, 2 + mm_bxvi_l, 3 + mm_bxvi_l, 4 + mm_bxvi_l, 5 + mm_bxvi_l)
    )

    ggplot(single_data, aes(x = Condition, y = mean_L2R, fill = Condition, color = Condition)) +
      geom_segment(
        data = hlines,
        aes(
          x = 0,
          xend = xend,
          y = y,
          yend = y
        ),
        inherit.aes = FALSE,
        linetype = "dashed",
        linewidth = 0.5,
        color = plot_color
      ) +
      geom_flat_violin(
        scale = "area",
        width = 1,
        trim = TRUE,
        alpha = 0.2,
        position = position_nudge(x = 0.2)
      ) +
      geom_boxplot(width = 0.3, outlier.shape = NA, alpha = 1, notch = FALSE, linewidth = 0.3, fill = NA) +
      ylim(-10, 2) +
      scale_x_discrete(expand = c(0.1, 0)) +
      scale_fill_manual(values = rep(plot_color, length(condition_levels))) +
      scale_color_manual(values = rep(plot_color, length(condition_levels))) +
      labs(title = title_text, x = "% Unlabeled HeLa", y = "log2(A/A100)") +
      theme_classic() +
      theme(
        text = element_text(size = 12),
        axis.title = element_text(size = 13, face = "bold"),
        axis.text = element_text(size = 11),
        axis.text.x = element_text(size = 11, face = "bold"),
        axis.line = element_line(color = "black", linewidth = 0.6),
        axis.ticks = element_line(color = "black", linewidth = 0.6),
        legend.title = element_text(size = 11),
        legend.text = element_text(size = 11),
        strip.text = element_text(size = 11),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        legend.position = "none",
        plot.background = element_rect(fill = "white", color = NA),
        plot.margin = margin(5, 8, 5, 8, "pt")
      )
  }

  panel_c <- make_mmcc_panel("HCD", "HCD peptide-level", fragment_palette[["HCD"]])
  panel_d <- make_mmcc_panel("reCID", "reCID peptide-level", fragment_palette[["reCID"]])

  figure4_panel_a <- panel_label_plot("A") / panel_b +
    plot_layout(heights = c(0.055, 1))

  figure4_panel_b <- panel_label_plot("B") / panel_a +
    plot_layout(heights = c(0.055, 1))

  figure4_panels_ab <- (figure4_panel_a | figure4_panel_b) +
    plot_layout(widths = c(1, 1.18)) &
    theme(plot.background = element_rect(fill = "white", color = NA))

  figure4_panel_c_left <- panel_label_plot("C") / panel_c +
    plot_layout(heights = c(0.055, 1))

  figure4_panel_c_right <- empty_label_plot() / panel_d +
    plot_layout(heights = c(0.055, 1))

  figure4_mmcc_panels <- (figure4_panel_c_left | figure4_panel_c_right) &
    theme(plot.background = element_rect(fill = "white", color = NA))

  figure4 <- figure4_panels_ab / figure4_mmcc_panels +
    plot_layout(widths = c(1, 1.18), heights = c(1.08, 1)) +
    theme(
      plot.background = element_rect(fill = "white", color = NA)
    )

  ggsave(file.path(png_dir, "Figure_4_quantitative_comparison.png"), figure4, width = 9.6, height = 7.4, dpi = 300, bg = "white")
  ggsave(file.path(pdf_dir, "Figure_4_quantitative_comparison.pdf"), figure4, width = 9.6, height = 7.4, bg = "white")
  invisible(figure4)
}

make_acquisition_control_supplement <- function() {
  apex_total_ions <- bind_rows(
    read_apex_peptide_ions("Asc_HCD", "Ascend", "HCD"),
    read_apex_peptide_ions("Asc_reCID", "Ascend", "reCID"),
    read_apex_peptide_ions("Proto_HCD", "Chromium", "HCD"),
    read_apex_peptide_ions("Proto_reCID", "Chromium", "reCID")
  ) %>%
    mutate(
      Apex_Total_Ion_Count = case_when(
        Instrument == "Ascend" ~ Apex_Total_Ion_Count / 9.3,
        Instrument == "Chromium" ~ Apex_Total_Ion_Count / 9.9,
        TRUE ~ Apex_Total_Ion_Count
      ),
      Instrument = factor(Instrument, levels = c("Ascend", "Chromium")),
      Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID"))
    )

  apex_thresholds <- tibble(
    Instrument = factor(c("Ascend", "Chromium"), levels = c("Ascend", "Chromium")),
    Threshold_Apex_Total_Ion_Count = c(1000000 / 9.3, 1000000 / 9.9)
  )

  apex_plot <- ggplot(apex_total_ions, aes(x = Instrument, y = Apex_Total_Ion_Count, fill = Frag_Mode)) +
    geom_violin(
      position = position_dodge(width = 0.78),
      width = 0.72,
      alpha = 0.68,
      color = "grey25",
      linewidth = 0.25,
      trim = TRUE,
      scale = "width",
      key_glyph = draw_key_rect
    ) +
    geom_boxplot(
      position = position_dodge(width = 0.78),
      width = 0.16,
      alpha = 0.88,
      color = "grey20",
      linewidth = 0.3,
      outlier.shape = NA,
      show.legend = FALSE
    ) +
    geom_errorbar(
      data = apex_thresholds,
      aes(
        x = Instrument,
        ymin = Threshold_Apex_Total_Ion_Count,
        ymax = Threshold_Apex_Total_Ion_Count
      ),
      inherit.aes = FALSE,
      width = 0.72,
      linetype = "dashed",
      color = "grey20",
      linewidth = 0.55
    ) +
    scale_x_discrete(labels = instrument_display_labels) +
    scale_y_log10(breaks = 10^(1:6), labels = trans_format("log10", math_format(10^.x))) +
    scale_fill_manual(values = fragment_palette) +
    guides(fill = guide_legend(ncol = 1, override.aes = list(alpha = 0.85))) +
    labs(title = NULL, x = NULL, y = "Apex total ion count") +
    supplement_theme +
    theme(
      legend.position = c(0.80, 0.17),
      legend.justification = c(0.5, 0.5),
      legend.background = element_rect(fill = alpha("white", 0.8), color = "grey45", linewidth = 0.2),
      legend.text = element_text(size = 9),
      legend.key.width = unit(0.32, "cm"),
      legend.key.height = unit(0.24, "cm"),
      legend.spacing.y = unit(0.02, "cm"),
      legend.margin = margin(2, 3, 2, 3),
      legend.box.margin = margin(0, 0, 0, 0)
    )

  injection_time_cache <- file.path(quantitative_data_dir, "ascend_chromium_ms2_injection_times.csv")
  if (!file.exists(injection_time_cache)) {
    stop("Missing cached injection-time table: ", injection_time_cache, call. = FALSE)
  }

  injection_times <- read.csv(injection_time_cache, check.names = FALSE) %>%
    filter(is.finite(Injection_Time_ms), Injection_Time_ms > 0) %>%
    mutate(
      Instrument = factor(Instrument, levels = c("Ascend", "Chromium")),
      Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID"))
    )

  injection_plot <- ggplot() +
    geom_histogram(
      data = filter(injection_times, Instrument == "Chromium"),
      aes(
        x = Injection_Time_ms,
        y = after_stat(ifelse(count > 0, count, NA_real_)),
        fill = Instrument,
        color = Instrument
      ),
      binwidth = 1,
      position = "identity",
      alpha = 0.3,
      linewidth = 0.25,
      boundary = 0,
      na.rm = TRUE
    ) +
    geom_histogram(
      data = filter(injection_times, Instrument == "Ascend"),
      aes(
        x = Injection_Time_ms,
        y = after_stat(ifelse(count > 0, count, NA_real_)),
        fill = Instrument,
        color = Instrument
      ),
      binwidth = 1,
      position = "identity",
      alpha = 0.3,
      linewidth = 0.25,
      boundary = 0,
      na.rm = TRUE
    ) +
    facet_wrap(~Frag_Mode, ncol = 1) +
    coord_cartesian(xlim = c(0, 55)) +
    scale_x_continuous(breaks = seq(0, 55, by = 10)) +
    scale_y_log10(
      breaks = 10^(0:6),
      labels = trans_format("log10", math_format(10^.x)),
      expand = expansion(mult = c(0, 0.05))
    ) +
    scale_fill_manual(values = instrument_palette, breaks = c("Ascend", "Chromium"), labels = instrument_display_labels) +
    scale_color_manual(values = instrument_palette, breaks = c("Ascend", "Chromium"), labels = instrument_display_labels) +
    labs(title = NULL, x = "Injection time (ms)", y = "MS2 spectra count") +
    supplement_theme

  pap_values <- make_points_across_peak_values()
  pap_summary <- pap_values %>%
    group_by(Frag_Mode) %>%
    summarize(
      Median_Points_Across_Peak = median(Floored_Mean_Points_Across_Peak, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      Label = paste0("Median: ", number(Median_Points_Across_Peak, accuracy = 1)),
      Label_X = Median_Points_Across_Peak + 0.45,
      Label_Y = 28500
    )

  pap_plot <- ggplot(pap_values, aes(x = Floored_Mean_Points_Across_Peak, fill = Frag_Mode)) +
    geom_histogram(binwidth = 1, center = 0, alpha = 0.9, color = "white", linewidth = 0.12) +
    geom_vline(
      data = pap_summary,
      aes(xintercept = Median_Points_Across_Peak),
      linetype = "dashed",
      color = "grey20",
      linewidth = 0.55
    ) +
    geom_text(
      data = pap_summary,
      aes(x = Label_X, y = Label_Y, label = Label),
      inherit.aes = FALSE,
      hjust = 0,
      vjust = 1,
      size = 3.3,
      fontface = "bold",
      color = "grey15"
    ) +
    facet_grid(. ~ Frag_Mode) +
    scale_fill_manual(values = fragment_palette, breaks = c("reCID", "HCD")) +
    scale_x_continuous(breaks = seq(0, 14, 2), expand = expansion(mult = c(0, 0.03))) +
    scale_y_continuous(
      labels = label_comma(),
      breaks = seq(0, 30000, by = 10000),
      expand = expansion(mult = c(0, 0.08))
    ) +
    coord_cartesian(xlim = c(0, 13), ylim = c(0, 30000), clip = "on") +
    labs(title = NULL, x = "Points across peak", y = "Peptide count") +
    supplement_theme +
    guides(fill = "none") +
    theme(strip.background = element_blank(), legend.position = "bottom")

  combined_plot <- apex_plot + pap_plot + injection_plot +
    plot_layout(
      design = "
AB
CC
",
      widths = c(1.03, 0.97),
      heights = c(1, 1),
      guides = "keep"
    ) +
    plot_annotation(tag_levels = "A") &
    theme(
      plot.tag = element_text(face = "bold", size = 16),
      plot.background = element_rect(fill = "white", color = NA)
    )

  ggsave(
    file.path(png_dir, "Figure_S11_ms2_acquisition_metrics.png"),
    combined_plot,
    width = 9.6,
    height = 7.2,
    dpi = 300,
    bg = "white"
  )
  ggsave(
    file.path(pdf_dir, "Figure_S11_ms2_acquisition_metrics.pdf"),
    combined_plot,
    width = 9.6,
    height = 7.2,
    bg = "white"
  )

  invisible(combined_plot)
}

make_figure4()
make_acquisition_control_supplement()

message("Wrote quantitative figures to: ", figure_dir)
