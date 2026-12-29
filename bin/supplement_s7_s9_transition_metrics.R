#!/usr/bin/env -S Rscript --vanilla

# Final mechanism figures.
# Generates the main transition-count/fragment m/z figure and the centroids
# per MS2 spectrum supplementary figure.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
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
    data_root_env <- Sys.getenv("CHROMIUM_DATA_ROOT", unset = NA_character_)
    if (!is.na(data_root_env)) {
      normalizePath(file.path(data_root_env, "bin", "supplement_s7_s9_transition_metrics.R"), mustWork = TRUE)
    } else {
      normalizePath("data/bin/supplement_s7_s9_transition_metrics.R", mustWork = TRUE)
    }
  }
}

script_dir <- dirname(script_path)
data_root_env <- Sys.getenv("CHROMIUM_DATA_ROOT", unset = NA_character_)
data_root <- if (!is.na(data_root_env)) normalizePath(data_root_env, mustWork = TRUE) else normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
skyline_dir <- file.path(data_root, "data", "Skyline_Exports", "AscendvPrototype")
centroid_path <- file.path(data_root, "data", "Quantitative", "ms2_centroids_per_spectrum.csv")
figure_dir <- file.path(data_root, "figures")
png_dir <- file.path(figure_dir, "png")
pdf_dir <- file.path(figure_dir, "pdf")

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)

fragment_palette <- c("HCD" = "#38699F", "reCID" = "#A94F45")

if (!file.exists(centroid_path)) {
  stop("Missing centroid table: ", centroid_path, call. = FALSE)
}

transition_files <- tibble::tribble(
  ~Frag_Mode, ~Transition_File,
  "HCD", "Proto_HCD_DIA_transitions.csv",
  "reCID", "Proto_reCID_DIA_transitions.csv"
)

read_first_replicate_transitions <- function(frag_mode, transition_file) {
  transition_path <- file.path(skyline_dir, transition_file)
  if (!file.exists(transition_path)) {
    stop("Missing transition file: ", transition_path, call. = FALSE)
  }

  required_cols <- c(
    "Replicate Name",
    "Protein Name",
    "Peptide Sequence",
    "Precursor Mz",
    "Precursor Charge",
    "Fragment Ion",
    "Product Mz",
    "Area"
  )

  transition_data <- fread(transition_path, select = required_cols)
  first_replicate <- sort(unique(transition_data[["Replicate Name"]]))[1]
  message(frag_mode, ": using first replicate ", first_replicate)

  transition_data <- transition_data[`Replicate Name` == first_replicate]
  transition_data[, Frag_Mode := frag_mode]
  transition_data[, Area := suppressWarnings(as.numeric(Area))]
  transition_data[, Fragment_Mz := suppressWarnings(as.numeric(`Product Mz`))]
  transition_data[, Ion_Type := tolower(substr(`Fragment Ion`, 1, 1))]
  transition_data[, Precursor_Key := paste(
    `Protein Name`,
    `Peptide Sequence`,
    sprintf("%.6f", as.numeric(`Precursor Mz`)),
    `Precursor Charge`,
    sep = "|"
  )]

  transition_data[]
}

raw_transition_values <- bind_rows(lapply(seq_len(nrow(transition_files)), function(i) {
  read_first_replicate_transitions(
    transition_files$Frag_Mode[i],
    transition_files$Transition_File[i]
  )
})) %>%
  mutate(Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID")))

shared_precursor_keys <- raw_transition_values %>%
  distinct(Frag_Mode, Precursor_Key) %>%
  group_by(Precursor_Key) %>%
  summarize(Modes_Detected = n_distinct(Frag_Mode), .groups = "drop") %>%
  filter(Modes_Detected == 2) %>%
  select(Precursor_Key)

precursor_transition_counts <- raw_transition_values %>%
  semi_join(shared_precursor_keys, by = "Precursor_Key") %>%
  group_by(Frag_Mode, Precursor_Key) %>%
  summarize(
    Transitions_b = n_distinct(`Fragment Ion`[Ion_Type == "b" & is.finite(Area) & Area > 0]),
    Transitions_y = n_distinct(`Fragment Ion`[Ion_Type == "y" & is.finite(Area) & Area > 0]),
    .groups = "drop"
  )

fragment_mz_values <- raw_transition_values %>%
  semi_join(shared_precursor_keys, by = "Precursor_Key") %>%
  filter(
    is.finite(Area),
    Area > 0,
    is.finite(Fragment_Mz),
    Ion_Type %in% c("b", "y")
  ) %>%
  distinct(Precursor_Key, Frag_Mode, `Fragment Ion`, Fragment_Mz, Ion_Type) %>%
  mutate(
    Ion_Group = recode(Ion_Type, "b" = "b-ions", "y" = "y-ions"),
    Ion_Group = factor(Ion_Group, levels = c("b-ions", "y-ions"))
  )

mechanism_theme <- theme_bw(base_size = 12) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "grey25"),
    axis.text.x = element_text(size = 10, face = "bold"),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.35),
    panel.grid.minor = element_line(color = "grey93", linewidth = 0.25),
    panel.border = element_rect(color = "grey55", fill = NA, linewidth = 0.35),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
    legend.position = "bottom",
    legend.title = element_blank()
  )

centroid_theme <- theme_bw(base_size = 12) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35, linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "grey45", fill = NA, linewidth = 0.35),
    axis.title = element_text(face = "bold", size = 12),
    axis.text = element_text(color = "grey25", size = 10),
    axis.text.x = element_text(face = "bold"),
    plot.background = element_rect(fill = "white", color = NA),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 10)
  )

make_transition_count_panel <- function(count_data, ion_group, title = NULL, y_label = NULL, x_label = NULL) {
  ggplot(filter(count_data, Ion_Group == ion_group), aes(x = Transition_Count, fill = Frag_Mode)) +
    geom_histogram(
      binwidth = 1,
      boundary = -0.5,
      position = position_dodge2(width = 0.85, preserve = "single"),
      color = NA,
      alpha = 0.95
    ) +
    scale_fill_manual(values = fragment_palette) +
    scale_x_continuous(breaks = seq(0, 12, by = 2), limits = c(-0.5, 12.5)) +
    scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.08))) +
    labs(title = title, x = x_label, y = y_label) +
    mechanism_theme
}

count_data <- precursor_transition_counts %>%
  pivot_longer(
    cols = c(Transitions_b, Transitions_y),
    names_to = "Ion_Group",
    values_to = "Transition_Count"
  ) %>%
  mutate(
    Ion_Group = recode(Ion_Group, "Transitions_b" = "b", "Transitions_y" = "y"),
    Ion_Group = factor(Ion_Group, levels = c("b", "y"))
  )

make_fragment_mz_density_panel <- function(density_data, ion_group, title = NULL, y_label = NULL, x_label = NULL) {
  ggplot(filter(density_data, Ion_Group == ion_group), aes(x = Fragment_Mz, color = Frag_Mode)) +
    geom_density(aes(y = after_stat(scaled)), linewidth = 0.95, adjust = 1.1) +
    scale_color_manual(values = fragment_palette) +
    scale_x_continuous(labels = comma, expand = expansion(mult = c(0.02, 0.02))) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
    labs(title = title, x = x_label, y = y_label) +
    mechanism_theme
}

transition_y_plot <- make_transition_count_panel(
  count_data,
  "y",
  title = "y-ions",
  y_label = "Number of precursors",
  x_label = "Number of transitions"
)

transition_b_plot <- make_transition_count_panel(
  count_data,
  "b",
  title = "b-ions",
  x_label = "Number of transitions"
)

transition_count_plot <- transition_y_plot + transition_b_plot +
  plot_layout(nrow = 1, guides = "collect") &
  theme(
    legend.position = "bottom",
    plot.margin = margin(t = 8, r = 4, b = 4, l = 4)
  )

fragment_y_plot <- make_fragment_mz_density_panel(
  fragment_mz_values,
  "y-ions",
  title = "y-ions",
  y_label = "Relative density",
  x_label = "Fragment m/z"
)

fragment_b_plot <- make_fragment_mz_density_panel(
  fragment_mz_values,
  "b-ions",
  title = "b-ions",
  x_label = "Fragment m/z"
)

fragment_mz_plot <- fragment_y_plot + fragment_b_plot +
  plot_layout(nrow = 1, guides = "collect") &
  theme(
    legend.position = "bottom",
    plot.margin = margin(t = 8, r = 4, b = 4, l = 4)
  )

transition_fragment_plot <- (
  (transition_y_plot | transition_b_plot) /
    ((fragment_y_plot + guides(color = "none")) | (fragment_b_plot + guides(color = "none")))
) +
  plot_layout(heights = c(1, 1), guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    legend.position = "bottom",
    plot.tag = element_text(face = "bold", size = 15),
    plot.background = element_rect(fill = "white", color = NA)
  )

ggsave(
  file.path(pdf_dir, "Figure_4_transition_fragment_metrics.pdf"),
  transition_fragment_plot,
  width = 8.6,
  height = 6.2,
  device = cairo_pdf
)
ggsave(
  file.path(png_dir, "Figure_4_transition_fragment_metrics.png"),
  transition_fragment_plot,
  width = 8.6,
  height = 6.2,
  dpi = 350
)

centroid_counts <- read.csv(centroid_path, check.names = FALSE) %>%
  mutate(
    Instrument = factor(Instrument, levels = c("Ascend", "Prototype")),
    Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID"))
  )

centroid_plot <- ggplot(centroid_counts, aes(x = Instrument, y = Centroids_Per_Spectrum, fill = Frag_Mode)) +
  geom_violin(
    position = position_dodge(width = 0.78),
    width = 0.72,
    alpha = 0.68,
    color = "grey25",
    linewidth = 0.25,
    trim = TRUE,
    scale = "width"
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
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0.02, 0.18))) +
  scale_x_discrete(labels = c("Ascend" = "Ascend", "Prototype" = "Apex")) +
  scale_fill_manual(values = fragment_palette) +
  labs(x = NULL, y = "Centroids per MS2 spectrum") +
  centroid_theme

ggsave(
  file.path(png_dir, "Figure_S6_ms2_centroids_per_spectrum.png"),
  centroid_plot,
  width = 5.6,
  height = 3.5,
  dpi = 350,
  bg = "white"
)
ggsave(
  file.path(pdf_dir, "Figure_S6_ms2_centroids_per_spectrum.pdf"),
  centroid_plot,
  width = 5.6,
  height = 3.5,
  bg = "white",
  device = cairo_pdf
)

message("Wrote mechanism figures to: ", figure_dir)
