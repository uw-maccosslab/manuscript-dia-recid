#!/usr/bin/env Rscript

required_packages <- c("readr", "dplyr", "tidyr", "ggplot2", "patchwork", "scales")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Install missing R packages before running: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

script_args <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", script_args[grepl("^--file=", script_args)])
script_dir <- if (length(script_file) > 0) dirname(normalizePath(script_file[1])) else getwd()
data_root_env <- Sys.getenv("CHROMIUM_DATA_ROOT", unset = NA_character_)
data_root <- if (!is.na(data_root_env)) normalizePath(data_root_env, mustWork = TRUE) else normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
data_dir <- file.path(data_root, "data", "Skyline_Exports", "NCI7")
detection_dir <- file.path(data_root, "data", "Detections", "NCI7")
derived_dir <- file.path(data_root, "data", "derived", "NCI7", "new_analysis")
output_dir <- file.path(data_root, "figures")
png_dir <- file.path(output_dir, "png")
pdf_dir <- file.path(output_dir, "pdf")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)

cell_line_order <- c("NCI7", "NCI4", "RPMI 8226", "H226", "COLO205", "CCRF-CEM", "T47D", "H23", "A549")
method_order <- c("Prototype HCD", "Prototype reCID", "Astral Zoom HCD")
area_column_pattern <- "( Sum)? Normalized Area$"
min_cell_lines <- 9

method_display_labels <- c(
  "Prototype HCD" = "Apex HCD",
  "Prototype reCID" = "Apex reCID",
  "Astral Zoom HCD" = "Orbitrap Astral Zoom HCD"
)

method_title_labels <- c(
  "Prototype HCD" = "Apex HCD",
  "Prototype reCID" = "Apex reCID",
  "Astral Zoom HCD" = "Orbitrap Astral Zoom HCD"
)

method_colors <- c(
  "Prototype HCD" = "#3b6ea5",
  "Prototype reCID" = "#b05248",
  "Astral Zoom HCD" = "#4d908e"
)

cell_line_colors <- c(
  "NCI7" = "#1b9e77",
  "NCI4" = "#d95f02",
  "RPMI 8226" = "#7570b3",
  "H226" = "#e7298a",
  "COLO205" = "#66a61e",
  "CCRF-CEM" = "#e6ab02",
  "T47D" = "#a6761d",
  "H23" = "#666666",
  "A549" = "#1f78b4"
)

comparison_order <- tibble(
  Comparison = c("Prototype HCD vs reCID", "Prototype HCD vs Astral Zoom HCD", "Prototype reCID vs Astral Zoom HCD"),
  Method_X = c("Prototype HCD", "Prototype HCD", "Prototype reCID"),
  Method_Y = c("Prototype reCID", "Astral Zoom HCD", "Astral Zoom HCD")
)

comparison_display_labels <- c(
  "Prototype HCD vs reCID" = "Apex HCD vs reCID",
  "Prototype HCD vs Astral Zoom HCD" = "Apex HCD vs\nOrbitrap Astral Zoom HCD",
  "Prototype reCID vs Astral Zoom HCD" = "Apex reCID vs\nOrbitrap Astral Zoom HCD"
)

method_files <- tibble(
  Method = method_order,
  File = c(
    "HCD_NCI7_full_protein_abundance.csv",
    "reCID_NCI7_full_protein_abundance.csv",
    "AstralZoomHCD_NCI7_full_protein_abundance.csv"
  )
)

detection_stats_files <- tibble(
  Method = method_order,
  File = c(
    "report-HCD-NCI7.stats.tsv",
    "report-reCID-NCI7.stats.tsv",
    "report-NCI7-Zoom.stats.tsv"
  )
)

parse_cell_line <- function(sample_id) {
  parsed <- sub("^\\d+_NCI7_(HCD|reCID)_([^_]+)_\\d+$", "\\2", sample_id)
  recode(
    parsed,
    "NCIH23" = "H23",
    "NCIH226" = "H226",
    "CCRFCEM" = "CCRF-CEM",
    "RPMI8226" = "RPMI 8226",
    "NCI4pool" = "NCI4",
    "NCI7pool" = "NCI7",
    .default = parsed
  )
}

parse_stats_sample <- function(file_name) {
  sub("^.*[\\\\/]", "", file_name)
}

parse_stats_cell_line <- function(sample_id) {
  parsed <- sub("^.*_NCI7_(HCD|reCID)_([^_]+)_\\d+\\.mzML$", "\\2", sample_id)
  recode(
    parsed,
    "NCIH23" = "H23",
    "NCIH226" = "H226",
    "CCRFCEM" = "CCRF-CEM",
    "RPMI8226" = "RPMI 8226",
    "NCI4pool" = "NCI4",
    "NCI7pool" = "NCI7",
    .default = parsed
  )
}

parse_stats_replicate <- function(sample_id) {
  sub("^.*_([0-9]+)\\.mzML$", "\\1", sample_id)
}

read_detection_stats <- function(method, filepath) {
  if (!file.exists(filepath)) {
    stop("Missing detection stats file: ", filepath, call. = FALSE)
  }

  read_tsv(filepath, show_col_types = FALSE) %>%
    transmute(
      Method = method,
      Sample_ID = parse_stats_sample(File.Name),
      Cell_Line = parse_stats_cell_line(Sample_ID),
      Replicate = parse_stats_replicate(Sample_ID),
      Proteins_Detected = suppressWarnings(as.numeric(Proteins.Identified))
    ) %>%
    filter(Cell_Line %in% cell_line_order, is.finite(Proteins_Detected)) %>%
    mutate(
      Method = factor(Method, levels = method_order),
      Cell_Line = factor(Cell_Line, levels = cell_line_order),
      Replicate = factor(Replicate)
    )
}

read_protein_long <- function(method, filepath) {
  raw_df <- read_csv(filepath, show_col_types = FALSE, na = c("#N/A", "NA", ""))
  area_cols <- grep(area_column_pattern, names(raw_df), value = TRUE)

  raw_df %>%
    select(Protein, Gene = `Protein Gene`, all_of(area_cols)) %>%
    pivot_longer(
      cols = all_of(area_cols),
      names_to = "Sample_Column",
      values_to = "Abundance"
    ) %>%
    mutate(
      Method = method,
      Sample_ID = sub(area_column_pattern, "", Sample_Column),
      Cell_Line = parse_cell_line(Sample_ID),
      Replicate = sub("^.*_([0-9]{2})$", "\\1", Sample_ID),
      Abundance = suppressWarnings(as.numeric(Abundance))
    ) %>%
    filter(Cell_Line %in% cell_line_order) %>%
    mutate(
      Method = factor(Method, levels = method_order),
      Cell_Line = factor(Cell_Line, levels = cell_line_order),
      Replicate = factor(Replicate)
    )
}

protein_long <- method_files %>%
  rowwise() %>%
  mutate(Data = list(read_protein_long(Method, file.path(data_dir, File)))) %>%
  ungroup() %>%
  select(Data) %>%
  unnest(Data)

protein_detections <- detection_stats_files %>%
  rowwise() %>%
  mutate(Data = list(read_detection_stats(Method, file.path(detection_dir, File)))) %>%
  ungroup() %>%
  select(Data) %>%
  unnest(Data)

write_csv(protein_detections, file.path(derived_dir, "nci7_main_figure_protein_detections.csv"))

panel_a <- ggplot(protein_detections, aes(x = Cell_Line, y = Proteins_Detected, fill = Method)) +
  stat_summary(
    fun = mean,
    geom = "col",
    position = position_dodge(width = 0.82),
    width = 0.72,
    color = "grey25",
    linewidth = 0.25
  ) +
  geom_point(
    aes(color = Method),
    position = position_jitterdodge(jitter.width = 0.08, dodge.width = 0.82),
    size = 1.5,
    alpha = 0.85,
    show.legend = FALSE
  ) +
  scale_fill_manual(values = method_colors, labels = method_display_labels) +
  scale_color_manual(values = method_colors, labels = method_display_labels) +
  scale_x_discrete(limits = rev(cell_line_order)) +
  scale_y_continuous(
    breaks = seq(5000, 10000, by = 1000),
    labels = comma,
    expand = expansion(mult = c(0, 0.02))
  ) +
  coord_cartesian(ylim = c(5000, 10000)) +
  labs(
    tag = "A",
    x = NULL,
    y = "Proteins detected",
    fill = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.tag = element_text(face = "bold", size = 18),
    plot.tag.position = c(0.005, 1.02),
    axis.title = element_text(face = "bold", size = 11),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "top",
    legend.text = element_text(size = 11),
    panel.grid.major = element_line(linetype = "dashed", color = "grey88"),
    panel.grid.minor = element_blank()
  )

make_pca_df <- function(plot_df, method_label) {
  method_df <- plot_df %>%
    filter(Method == method_label) %>%
    mutate(
      PCA_Abundance = if_else(is.finite(Abundance) & Abundance > 0, Abundance, 0),
      Log2_Abundance = log2(PCA_Abundance + 1)
    ) %>%
    select(Sample_ID, Cell_Line, Replicate, Protein, Log2_Abundance)

  sample_meta <- method_df %>%
    distinct(Sample_ID, Cell_Line, Replicate) %>%
    arrange(Cell_Line, Replicate)

  wide_df <- method_df %>%
    select(Sample_ID, Protein, Log2_Abundance) %>%
    pivot_wider(names_from = Protein, values_from = Log2_Abundance)

  mat_df <- wide_df %>%
    arrange(match(Sample_ID, sample_meta$Sample_ID))
  sample_ids <- mat_df$Sample_ID
  mat <- as.matrix(mat_df %>% select(-Sample_ID))
  mat[!is.finite(mat)] <- 0
  nonconstant_cols <- apply(mat, 2, function(x) sd(x) > 0)
  mat <- mat[, nonconstant_cols, drop = FALSE]
  pca <- prcomp(mat, center = TRUE, scale. = TRUE)
  var_explained <- 100 * (pca$sdev^2 / sum(pca$sdev^2))

  scores <- as_tibble(pca$x[, 1:2, drop = FALSE]) %>%
    mutate(Sample_ID = sample_ids) %>%
    left_join(sample_meta, by = "Sample_ID") %>%
    mutate(
      Method = method_label,
      PC2 = if (method_label == "Prototype reCID") -PC2 else PC2,
      PC1_Label = sprintf("PC1 (%.1f%%)", var_explained[1]),
      PC2_Label = sprintf("PC2 (%.1f%%)", var_explained[2]),
      Proteins_Used = ncol(mat)
    )

  scores
}

pca_scores <- lapply(method_order, function(method_label) make_pca_df(protein_long, method_label)) %>%
  bind_rows() %>%
  mutate(Method = factor(Method, levels = method_order))

write_csv(pca_scores, file.path(derived_dir, "nci7_main_figure_protein_pca_scores.csv"))

plot_pca <- function(method_label, panel_tag = NULL) {
  plot_df <- pca_scores %>% filter(Method == method_label)
  label_df <- plot_df %>%
    group_by(Cell_Line) %>%
    summarize(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop") %>%
    mutate(
      Label_PC1 = PC1,
      Label_PC2 = if_else(method_label == "Astral Zoom HCD" & Cell_Line == "A549", PC2 - 10, PC2),
      Label_Vjust = if_else(method_label == "Astral Zoom HCD" & Cell_Line == "A549", 0.5, -0.85)
    )
  x_label <- unique(plot_df$PC1_Label)
  y_label <- unique(plot_df$PC2_Label)

  ggplot(plot_df, aes(x = PC1, y = PC2, fill = Cell_Line)) +
    geom_point(shape = 21, size = 3.4, stroke = 0.35, color = "black", alpha = 0.92) +
    geom_text(
      data = label_df,
      aes(x = Label_PC1, y = Label_PC2, label = Cell_Line, vjust = Label_Vjust),
      fontface = "bold",
      size = 3.7,
      show.legend = FALSE,
      check_overlap = TRUE
    ) +
    scale_fill_manual(values = cell_line_colors, drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = 0.2)) +
    scale_y_continuous(expand = expansion(mult = 0.14)) +
    labs(
      tag = panel_tag,
      title = method_title_labels[[method_label]],
      x = x_label,
      y = y_label,
      fill = "Cell line"
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.tag = element_text(face = "bold", size = 18),
      plot.tag.position = c(0.01, 1.03),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
      plot.subtitle = element_text(hjust = 0.5, size = 8.5),
      axis.title = element_text(face = "bold", size = 11),
      axis.text = element_text(color = "black"),
      legend.position = "none",
      panel.grid.major = element_line(linetype = "dashed", color = "grey88"),
      panel.grid.minor = element_blank()
    )
}

panel_b <- wrap_plots(
  plot_pca("Prototype HCD", panel_tag = "B"),
  plot_pca("Prototype reCID", panel_tag = "C"),
  plot_pca("Astral Zoom HCD", panel_tag = "D"),
  ncol = 3
)

mean_profiles <- protein_long %>%
  mutate(Profile_Abundance = if_else(is.finite(Abundance) & Abundance > 0, Abundance, 0)) %>%
  group_by(Method, Protein, Gene, Cell_Line) %>%
  summarize(Abundance = mean(Profile_Abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(Log2_Abundance = log2(Abundance + 1))

write_csv(mean_profiles, file.path(derived_dir, "nci7_main_figure_protein_cell_line_mean_log2_profiles.csv"))

calc_feature_profile_correlations <- function(profile_df, method_x, method_y, comparison) {
  pair_proteins <- profile_df %>%
    filter(Method %in% c(method_x, method_y)) %>%
    distinct(Protein, Gene)

  x_df <- profile_df %>%
    filter(Method == method_x) %>%
    select(Protein, Gene, Cell_Line, X = Log2_Abundance)

  y_df <- profile_df %>%
    filter(Method == method_y) %>%
    select(Protein, Cell_Line, Y = Log2_Abundance)

  pair_grid <- tidyr::crossing(
    pair_proteins,
    Cell_Line = factor(cell_line_order, levels = cell_line_order)
  )

  pair_grid %>%
    left_join(x_df, by = c("Protein", "Gene", "Cell_Line")) %>%
    left_join(y_df, by = c("Protein", "Cell_Line")) %>%
    mutate(
      X = replace_na(X, 0),
      Y = replace_na(Y, 0)
    ) %>%
    group_by(Protein, Gene) %>%
    summarize(
      Cell_Lines_Compared = n_distinct(Cell_Line[is.finite(X) & is.finite(Y)]),
      Spearman_Rho = if (
        Cell_Lines_Compared >= min_cell_lines &&
          n_distinct(X[is.finite(X) & is.finite(Y)]) > 1 &&
          n_distinct(Y[is.finite(X) & is.finite(Y)]) > 1
      ) {
        cor(X, Y, method = "spearman", use = "complete.obs")
      } else {
        NA_real_
      },
      .groups = "drop"
    ) %>%
    filter(Cell_Lines_Compared >= min_cell_lines, is.finite(Spearman_Rho)) %>%
    mutate(
      Comparison = comparison,
      Method_X = method_x,
      Method_Y = method_y
    )
}

feature_correlations <- comparison_order %>%
  rowwise() %>%
  mutate(
    Correlation_Data = list(calc_feature_profile_correlations(mean_profiles, Method_X, Method_Y, Comparison))
  ) %>%
  ungroup() %>%
  select(Correlation_Data) %>%
  unnest(Correlation_Data) %>%
  mutate(Comparison = factor(Comparison, levels = comparison_order$Comparison))

write_csv(feature_correlations, file.path(derived_dir, "nci7_main_figure_protein_feature_spearman_correlations.csv"))

histogram_breaks <- seq(0, 1, by = 0.04)
hist_y_limit <- feature_correlations %>%
  filter(Spearman_Rho >= 0, Spearman_Rho <= 1) %>%
  group_split(Comparison) %>%
  lapply(function(df) max(hist(df$Spearman_Rho, breaks = histogram_breaks, plot = FALSE)$counts)) %>%
  unlist() %>%
  max(na.rm = TRUE)
hist_y_limit <- ceiling(hist_y_limit / 500) * 500

plot_histogram <- function(comparison_label, panel_tag = NULL) {
  plot_df <- feature_correlations %>%
    filter(Comparison == comparison_label, Spearman_Rho >= 0, Spearman_Rho <= 1)

  stats <- plot_df %>%
    summarize(
      Proteins = n(),
      Median_Spearman_Rho = median(Spearman_Rho, na.rm = TRUE),
      Pct_Rho_Ge_0_8 = mean(Spearman_Rho >= 0.8, na.rm = TRUE)
    )

  label <- sprintf(
    "n = %s\nmedian rho = %.2f\nrho >= 0.8: %.0f%%",
    comma(stats$Proteins),
    stats$Median_Spearman_Rho,
    100 * stats$Pct_Rho_Ge_0_8
  )

  ggplot(plot_df, aes(x = Spearman_Rho)) +
    geom_histogram(binwidth = 0.04, boundary = 0, fill = "#9b3f35", color = "white", linewidth = 0.25) +
    geom_vline(
      data = stats,
      aes(xintercept = Median_Spearman_Rho),
      linetype = "dashed",
      linewidth = 0.75,
      color = "grey20"
    ) +
    annotate("text", x = 0, y = Inf, label = label, hjust = 0, vjust = 1.18, size = 3.1) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.25)) +
    scale_y_continuous(
      limits = c(0, hist_y_limit),
      breaks = seq(0, hist_y_limit, by = 500),
      labels = comma,
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
      tag = panel_tag,
      title = comparison_display_labels[[comparison_label]],
      x = "Spearman rho across NCI samples",
      y = "Proteins"
    ) +
    theme_bw(base_size = 11) +
    theme(
      plot.tag = element_text(face = "bold", size = 18),
      plot.tag.position = c(0.01, 1.03),
      plot.title = element_text(face = "bold", hjust = 0.5, size = 12, lineheight = 0.95),
      axis.title = element_text(face = "bold", size = 11),
      axis.text = element_text(color = "black"),
      panel.grid.major = element_line(linetype = "dashed", color = "grey88"),
      panel.grid.minor = element_blank()
    )
}

panel_d <- wrap_plots(
  plot_histogram("Prototype HCD vs reCID", panel_tag = "E"),
  plot_histogram("Prototype HCD vs Astral Zoom HCD", panel_tag = "F"),
  plot_histogram("Prototype reCID vs Astral Zoom HCD", panel_tag = "G"),
  ncol = 3
)

combined_figure <- panel_a / plot_spacer() / panel_b / plot_spacer() / panel_d +
  plot_layout(heights = c(0.95, 0.18, 1.55, 0.22, 1.21)) &
  theme(plot.margin = margin(6, 8, 6, 8))

ggsave(
  file.path(pdf_dir, "Figure_6_nci7_protein_method_comparison.pdf"),
  combined_figure,
  width = 12,
  height = 9,
  dpi = 700
)
ggsave(
  file.path(png_dir, "Figure_6_nci7_protein_method_comparison.png"),
  combined_figure,
  width = 12,
  height = 9,
  dpi = 300
)

message("Done. Wrote main protein method comparison figure to: ", output_dir)
