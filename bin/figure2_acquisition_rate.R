suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(readr)
  library(scales)
  library(tidyr)
})

script_path <- tryCatch(normalizePath(sys.frame(1)$ofile, mustWork = TRUE), error = function(e) NA_character_)
if (is.na(script_path)) {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  script_path <- if (length(file_arg) == 1) normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE) else getwd()
}

script_dir <- dirname(script_path)
data_root_env <- Sys.getenv("CHROMIUM_DATA_ROOT", unset = NA_character_)
data_root <- if (!is.na(data_root_env)) normalizePath(data_root_env, mustWork = TRUE) else normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
data_dir <- file.path(data_root, "data", "AcquisitionRate", "03_analysis")
quantitative_data_dir <- file.path(data_root, "data", "Quantitative")
derived_dir <- file.path(data_root, "data", "derived", "acquisition_rate")
figures_dir <- file.path(data_root, "figures")
png_dir <- file.path(figures_dir, "png")
pdf_dir <- file.path(figures_dir, "pdf")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)

input_file <- file.path(data_dir, "dia_acquisition_metrics_results.csv")

resolution_palette <- c(
  "3,250" = "#4C78A8",
  "5,400" = "#72B7B2",
  "7,500" = "#54A24B",
  "15,000" = "#ECAE8B",
  "30,000" = "#B279A2"
)

fragment_palette <- c(
  "HCD" = "#38699F",
  "reCID" = "#A94F45"
)

instrument_palette <- c(
  "Ascend" = "#4E9275",
  "Chromium" = "#7A6AAE"
)

instrument_labels <- c(
  "Ascend" = "Ascend",
  "Chromium" = "Apex"
)

resolution_levels <- c("3,250", "5,400", "7,500", "15,000", "30,000")

read_acquisition_data <- function(path) {
  read_csv(path, show_col_types = FALSE) %>%
    mutate(
      instrument = factor(instrument, levels = c("Ascend", "Chromium")),
      fragMode = factor(fragMode, levels = c("HCD", "reCID")),
      resolution_label = factor(
        recode(
          as.character(resolution),
          `3000` = "3,250",
          `5000` = "5,400",
          `7000` = "7,500",
          `15000` = "15,000",
          `30000` = "30,000"
        ),
        levels = resolution_levels
      )
    ) %>%
    arrange(instrument, fragMode, resolution, activation_ms, injection_ms)
}

interp_y_at_x <- function(x, y, xout) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  if (length(x) < 2 || xout < min(x) || xout > max(x)) return(NA_real_)
  ord <- order(x)
  approx(x[ord], y[ord], xout = xout, ties = "ordered")$y
}

theme_acquisition <- function(base_size = 15) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major = element_line(color = "grey93", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 14),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      panel.spacing = unit(1.0, "lines"),
      axis.title = element_text(face = "bold"),
      axis.text = element_text(color = "black"),
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.background = element_rect(fill = "white", color = NA)
    )
}

build_15k_rate_plot <- function(df) {
  df_15k <- df %>%
    filter(fragMode %in% c("HCD", "reCID")) %>%
    filter(fragMode == "HCD" | activation_ms == 5) %>%
    filter(resolution == 15000) %>%
    mutate(
      instrument_color = as.character(instrument),
      resolution_label = factor("15,000 resolving power", levels = "15,000 resolving power")
    )

  ggplot(df_15k, aes(
    x = injection_ms,
    y = averageMS2RateHz,
    color = fragMode,
    linetype = instrument_color,
    group = interaction(fragMode, instrument_color)
  )) +
    geom_line(aes(linewidth = instrument_color), alpha = 0.85) +
    facet_grid(. ~ resolution_label) +
    scale_color_manual(values = fragment_palette, name = "Fragmentation") +
    scale_linetype_manual(
      values = c("Ascend" = "22", "Chromium" = "solid"),
      labels = instrument_labels,
      name = "Instrument"
    ) +
    scale_linewidth_manual(values = c("Ascend" = 1.5, "Chromium" = 1.7), guide = "none") +
    guides(
      linetype = guide_legend(order = 1, nrow = 1, override.aes = list(linewidth = 1.5)),
      color = guide_legend(order = 2, nrow = 1, override.aes = list(linewidth = 1.5))
    ) +
    labs(
      x = "Injection time (ms)",
      y = "Acquisition rate (Hz)"
    ) +
    scale_y_continuous(
      breaks = seq(10, 30, by = 5),
      expand = expansion(mult = c(0.02, 0))
    ) +
    coord_cartesian(ylim = c(9, 30)) +
    theme_acquisition(base_size = 15) +
    theme(
      legend.position = "bottom",
      legend.box = "vertical",
      legend.margin = margin(0, 0, 0, 0),
      legend.spacing.y = unit(0.02, "cm"),
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 10.5),
      legend.key.width = unit(0.9, "cm"),
      legend.key.height = unit(0.35, "cm")
    )
}

build_injection_gain_plot <- function(df, target_rate_hz = 19) {
  source_df <- df %>%
    filter(fragMode %in% c("HCD", "reCID")) %>%
    filter(fragMode == "HCD" | activation_ms == 5) %>%
    filter(resolution == 15000) %>%
    mutate(
      instrument = factor(instrument, levels = c("Ascend", "Chromium")),
      fragMode = factor(fragMode, levels = c("HCD", "reCID"))
    )

  gain_df <- source_df %>%
    group_by(fragMode) %>%
    group_modify(~ {
      ascend_df <- .x %>% filter(instrument == "Ascend")
      chromium_df <- .x %>% filter(instrument == "Chromium")
      ascend_inj <- interp_y_at_x(
        ascend_df$averageMS2RateHz,
        ascend_df$injection_ms,
        target_rate_hz
      )
      chromium_inj <- interp_y_at_x(
        chromium_df$averageMS2RateHz,
        chromium_df$injection_ms,
        target_rate_hz
      )
      tibble(
        target_rate_hz = target_rate_hz,
        chromium_inj_ms = chromium_inj,
        ascend_inj_ms = ascend_inj,
        gain_ms = chromium_inj - ascend_inj
      )
    }) %>%
    ungroup() %>%
    filter(is.finite(gain_ms))

  write_csv(gain_df, file.path(derived_dir, "Figure_2_acquisition_rate_values.csv"))

  ggplot(gain_df, aes(x = fragMode, y = gain_ms, fill = fragMode)) +
    geom_col(width = 0.55, color = "black", linewidth = 0.3, alpha = 0.85) +
    geom_text(
      aes(label = sprintf("%.1f ms", gain_ms)),
      vjust = -0.4,
      size = 5,
      fontface = "bold"
    ) +
    geom_hline(yintercept = 0, linewidth = 0.4, color = "grey40") +
    annotate(
      "text",
      x = -Inf,
      y = Inf,
      label = "@ 19 Hz",
      hjust = -0.15,
      vjust = 1.5,
      size = 5.5,
      fontface = "italic",
      color = "grey30"
    ) +
    scale_fill_manual(values = fragment_palette, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
    labs(
      x = "Fragmentation mode",
      y = "Injection-time gain (ms)\nApex - Ascend"
    ) +
    theme_acquisition(base_size = 15) +
    theme(
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3)
    )
}

read_injection_time_data <- function() {
  injection_time_file <- file.path(quantitative_data_dir, "ascend_chromium_ms2_injection_times.csv")
  if (!file.exists(injection_time_file)) {
    stop("Missing cached injection-time table: ", injection_time_file, call. = FALSE)
  }

  read_csv(injection_time_file, show_col_types = FALSE) %>%
    filter(is.finite(Injection_Time_ms), Injection_Time_ms > 0) %>%
    mutate(
      Instrument = factor(Instrument, levels = c("Ascend", "Chromium")),
      Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID"))
    )
}

build_injection_time_histogram_plot <- function(injection_times) {
  ggplot(injection_times, aes(x = Injection_Time_ms, fill = Instrument, color = Instrument)) +
    geom_histogram(
      aes(y = after_stat(ifelse(count > 0, count, NA_real_))),
      binwidth = 1,
      boundary = 0,
      position = "identity",
      alpha = 0.3,
      linewidth = 0.25,
      na.rm = TRUE
    ) +
    facet_grid(Frag_Mode ~ .) +
    coord_cartesian(xlim = c(0, 55), clip = "off") +
    scale_x_continuous(breaks = seq(0, 50, by = 10), expand = expansion(mult = c(0, 0.02))) +
    scale_y_log10(
      breaks = 10^(0:5),
      labels = trans_format("log10", math_format(10^.x)),
      expand = expansion(mult = c(0, 0.06))
    ) +
    scale_fill_manual(values = instrument_palette, breaks = c("Ascend", "Chromium"), labels = instrument_labels, name = "Instrument") +
    scale_color_manual(values = instrument_palette, guide = "none") +
    labs(
      x = "Injection time (ms)",
      y = "MS2 spectra count",
      fill = "Instrument",
      color = NULL
    ) +
    theme_acquisition(base_size = 15) +
    theme(
      panel.grid.major.x = element_line(color = "grey92", linewidth = 0.3),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.3),
      axis.text.x = element_text(size = 12, color = "black"),
      strip.text = element_text(size = 13, face = "bold"),
      legend.position = "bottom",
      legend.title = element_text(size = 11, face = "bold"),
      legend.text = element_text(size = 10.5),
      legend.key.width = unit(0.8, "cm"),
      legend.key.height = unit(0.35, "cm"),
      legend.margin = margin(0, 0, 0, 0)
    )
}

build_combined_15k_figure <- function(rate_plot, injection_time_plot) {
  rate_panel <- rate_plot +
    theme(plot.margin = margin(8, 8, 8, 12))

  injection_time_panel <- injection_time_plot +
    theme(plot.margin = margin(8, 12, 8, 8))

  (rate_panel | injection_time_panel) +
    plot_layout(widths = c(1, 1), guides = "keep") +
    plot_annotation(tag_levels = "A") &
    theme(
      plot.tag = element_text(face = "bold", size = 20)
    )
}

build_resolving_power_plot <- function(df) {
  df_lines <- df %>%
    filter(fragMode %in% c("HCD", "reCID"), resolution %in% c(3000, 5000, 7000, 15000, 30000)) %>%
    mutate(
      frag_label = factor(fragMode, levels = c("HCD", "reCID")),
      resolution_draw_order = factor(resolution_label, levels = resolution_levels)
    )

  best_recid_activation <- df_lines %>%
    filter(frag_label == "reCID") %>%
    group_by(instrument, resolution, resolution_label, activation_ms) %>%
    summarise(mean_rate_hz = mean(averageMS2RateHz, na.rm = TRUE), .groups = "drop") %>%
    group_by(instrument, resolution, resolution_label) %>%
    slice_max(mean_rate_hz, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(instrument, resolution, resolution_label, activation_ms)

  plot_df <- bind_rows(
    df_lines %>% filter(frag_label == "HCD"),
    df_lines %>%
      filter(frag_label == "reCID") %>%
      inner_join(
        best_recid_activation,
        by = c("instrument", "resolution", "resolution_label", "activation_ms")
      )
  ) %>%
    arrange(instrument, frag_label, resolution_draw_order, injection_ms) %>%
    mutate(
      instrument_label = factor(
        recode(as.character(instrument), "Ascend" = "Ascend", "Chromium" = "Apex"),
        levels = c("Ascend", "Apex")
      )
    )

  axis_cap <- bind_rows(
    plot_df %>%
      filter(frag_label == "HCD") %>%
      distinct(frag_label, instrument, instrument_label) %>%
      mutate(injection_ms = min(plot_df$injection_ms, na.rm = TRUE), averageMS2RateHz = 85),
    plot_df %>%
      filter(frag_label == "reCID") %>%
      distinct(frag_label, instrument, instrument_label) %>%
      mutate(injection_ms = min(plot_df$injection_ms, na.rm = TRUE), averageMS2RateHz = 27)
  )

  ggplot(plot_df, aes(x = injection_ms, y = averageMS2RateHz)) +
    geom_line(
      aes(
        color = resolution_label,
        linetype = resolution_label,
        group = interaction(instrument, resolution_label, drop = TRUE)
      ),
      linewidth = 1.15,
      lineend = "round"
    ) +
    geom_blank(data = axis_cap) +
    facet_grid(frag_label ~ instrument_label, scales = "free_y") +
    scale_color_manual(values = resolution_palette, breaks = resolution_levels, limits = resolution_levels) +
    scale_linetype_manual(
      values = c(
        "3,250" = "solid",
        "5,400" = "longdash",
        "7,500" = "dotdash",
        "15,000" = "twodash",
        "30,000" = "dashed"
      )
    ) +
    guides(
      color = guide_legend(
        title = "Resolving Power",
        nrow = 1,
        byrow = TRUE,
        title.position = "left",
        override.aes = list(
          linewidth = 1.6,
          linetype = c("solid", "longdash", "dotdash", "twodash", "dashed")
        )
      ),
      linetype = "none"
    ) +
    labs(
      x = "Injection time (ms)",
      y = "Acquisition rate (Hz)",
      color = "Resolving Power"
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.02, 0.04))) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0))) +
    theme_acquisition(base_size = 14) +
    theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.justification = "left",
      legend.box.just = "left",
      legend.box = "vertical",
      legend.title = element_text(face = "bold", hjust = 0, size = 10.5),
      legend.text = element_text(size = 8.8),
      legend.key.width = unit(1.15, "cm"),
      legend.spacing.x = unit(0.65, "cm"),
      axis.title = element_text(face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
      plot.subtitle = element_text(hjust = 0.5, size = 11)
    )
}

acquisition_df <- read_acquisition_data(input_file)
injection_time_df <- read_injection_time_data()

rate_15k_plot <- build_15k_rate_plot(acquisition_df)
injection_time_plot <- build_injection_time_histogram_plot(injection_time_df)
combined_15k_plot <- build_combined_15k_figure(rate_15k_plot, injection_time_plot)
resolving_power_plot <- build_resolving_power_plot(acquisition_df)

ggsave(file.path(png_dir, "Figure_2_acquisition_rate_injection_time.png"), combined_15k_plot, width = 8, height = 5, dpi = 300, bg = "white")
ggsave(file.path(pdf_dir, "Figure_2_acquisition_rate_injection_time.pdf"), combined_15k_plot, width = 8, height = 5, bg = "white")

ggsave(file.path(png_dir, "Figure_S1_acquisition_rate_resolving_power.png"), resolving_power_plot, width = 8, height = 4.8, dpi = 300, bg = "white")
ggsave(file.path(pdf_dir, "Figure_S1_acquisition_rate_resolving_power.pdf"), resolving_power_plot, width = 8, height = 4.8, bg = "white")

message("Wrote acquisition-rate figures to: ", figures_dir)
