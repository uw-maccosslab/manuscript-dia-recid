#!/usr/bin/env Rscript

required_packages <- c("mzR", "data.table", "dplyr", "ggplot2", "ggrepel", "patchwork")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages) > 0) {
  stop("Install missing R packages before running: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(mzR)
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

initial_dir <- getwd()
script_args <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", script_args[grepl("^--file=", script_args)])
script_dir <- if (length(script_file) > 0) dirname(normalizePath(script_file[1])) else getwd()
data_root_env <- Sys.getenv("CHROMIUM_DATA_ROOT", unset = NA_character_)
data_root <- if (!is.na(data_root_env)) normalizePath(data_root_env, mustWork = TRUE) else normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
calibration_dir <- file.path(data_root, "data", "Calibration")
derived_dir <- file.path(data_root, "data", "derived", "calibration")
output_dir <- file.path(data_root, "figures")
png_dir <- file.path(output_dir, "png")
pdf_dir <- file.path(output_dir, "pdf")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)

glufib_masses <- data.frame(
  mz = c(480.23, 627.32, 684.35, 813.39, 942.4291, 1056.47, 1171.50, 1285.54),
  ion = c("480.225", "627.3235", "684.35", "813.3879", "942.4291", "1056.47", "1171.5", "1285.54")
)

ref_ion <- "942.4291"

ot_files <- data.frame(
  instrument = c("Ascend", "Prototype"),
  source_file = c("Ascend_glufib_OT_15k.mzML", "Chromium_glufib_OT_15k.mzML"),
  stringsAsFactors = FALSE
) %>%
  mutate(path = file.path(calibration_dir, source_file))

missing_files <- ot_files$path[!file.exists(ot_files$path)]
if (length(missing_files) > 0) {
  stop("Missing calibration mzML file(s): ", paste(missing_files, collapse = ", "))
}

match_known_ions <- function(spectrum_df, matching_ion_mz_df, tolerance = 0.5) {
  matches <- lapply(seq_len(nrow(matching_ion_mz_df)), function(i) {
    idx <- which(abs(spectrum_df$mz - matching_ion_mz_df$mz[i]) < tolerance)
    if (length(idx) == 0) {
      return(NULL)
    }

    best <- idx[which.max(spectrum_df$intensity[idx])]
    data.table(
      scan_num = spectrum_df$scan_num[best],
      mz = spectrum_df$mz[best],
      intensity = spectrum_df$intensity[best],
      injectionTime = spectrum_df$injectionTime[best],
      ion_match = matching_ion_mz_df$ion[i],
      ion_match_mz = matching_ion_mz_df$mz[i]
    )
  })

  rbindlist(matches, use.names = TRUE, fill = TRUE)
}

process_mzml_matches <- function(ms_file, matching_ion_mz_df, tolerance = 0.5) {
  ms_data <- openMSfile(ms_file)
  on.exit(close(ms_data))
  ms_header <- header(ms_data)
  num_spectra <- nrow(ms_header)

  message("Reading matched ions from ", basename(ms_file), " (", num_spectra, " scans)")
  matched <- lapply(seq_len(num_spectra), function(i) {
    spectrum <- spectra(ms_data, i)
    if (nrow(spectrum) == 0) {
      return(NULL)
    }

    spectrum_df <- data.table(
      scan_num = i,
      mz = spectrum[, 1],
      intensity = spectrum[, 2],
      injectionTime = ms_header$injectionTime[i]
    )
    match_known_ions(spectrum_df, matching_ion_mz_df, tolerance)
  })

  rbindlist(matched, use.names = TRUE, fill = TRUE)
}

calc_ion_count <- function(df) {
  mutate(df, IonCount = intensity * (injectionTime / 1000))
}

calc_intensity_ratio <- function(df, ref_ion) {
  df %>%
    group_by(scan_num) %>%
    mutate(
      ref_intensity = {
        vals <- intensity[ion_match == ref_ion]
        if (length(vals) == 0 || all(is.na(vals))) NA_real_ else max(vals, na.rm = TRUE)
      },
      intensity_ratio = ifelse(ion_match != ref_ion, intensity / ref_intensity, NA_real_)
    ) %>%
    ungroup() %>%
    filter(is.finite(ref_intensity))
}

calc_calibration_data <- function(df, ref_ion) {
  a_a_value <- mean(df$IonCount[df$ion_match == ref_ion], na.rm = TRUE)

  df %>%
    group_by(ion_match) %>%
    summarize(
      R_bar = mean(intensity_ratio, na.rm = TRUE),
      R_bar_sq = R_bar^2,
      sigma_T_sq = var(intensity_ratio, na.rm = TRUE),
      A_a = a_a_value,
      A_b = mean(IonCount[ion_match != ref_ion], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(x = R_bar_sq * ((1 / A_a) + (1 / A_b))) %>%
    filter(ion_match != ref_ion, is.finite(x), is.finite(sigma_T_sq), !is.na(A_b))
}

fit_calibration_model <- function(regression_df) {
  if (nrow(regression_df) < 2) {
    stop("Need at least two matched ions for calibration regression")
  }
  lm(sigma_T_sq ~ x, data = regression_df)
}

plot_calibration_regression <- function(regression_df, instrument, x_limits, y_limits) {
  model <- fit_calibration_model(regression_df)
  slope <- coef(model)[["x"]]
  intercept <- coef(model)[["(Intercept)"]]
  r_squared <- summary(model)$r.squared
  equation <- sprintf("slope = %.1f\nintercept = %.3g\nR^2 = %.3f", slope, intercept, r_squared)

  ggplot(regression_df, aes(x = x, y = sigma_T_sq)) +
    geom_point(size = 3.1, color = "#2f6f9f") +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "#b24a3f", linewidth = 1.1) +
    geom_text_repel(aes(label = ion_match), size = 3.8, max.overlaps = Inf, box.padding = 0.45) +
    annotate(
      "text",
      x = x_limits[1],
      y = y_limits[2],
      label = equation,
      hjust = 0,
      vjust = 1,
      size = 3.8
    ) +
    scale_x_continuous(expand = expansion(mult = c(0.04, 0.08))) +
    scale_y_continuous(expand = expansion(mult = c(0.04, 0.08))) +
    coord_cartesian(xlim = x_limits, ylim = y_limits) +
    labs(
      title = instrument,
      x = expression(bar(R)^2 ~ "(1/" * A[a] ~ "+ 1/" * A[b] * ")"),
      y = expression("Variance (" * sigma[T]^2 * ")")
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 18),
      axis.title = element_text(face = "bold", size = 15),
      axis.title.x = element_text(margin = margin(t = 8)),
      axis.title.y = element_text(margin = margin(r = 8)),
      axis.text = element_text(size = 12, color = "black"),
      panel.grid.minor = element_blank(),
      plot.margin = margin(5.5, 18, 5.5, 5.5),
      legend.position = "none"
    )
}

regression_tables <- lapply(seq_len(nrow(ot_files)), function(i) {
  cfg <- ot_files[i, ]
  matched_df <- process_mzml_matches(cfg$path, glufib_masses, tolerance = 0.5) %>%
    as_tibble() %>%
    mutate(instrument = cfg$instrument, source_file = cfg$source_file)

  write.csv(
    matched_df,
    file.path(derived_dir, paste0(tolower(cfg$instrument), "_ot_matched_ions.csv")),
    row.names = FALSE
  )

  ratio_df <- calc_intensity_ratio(calc_ion_count(matched_df), ref_ion)
  regression_df <- calc_calibration_data(ratio_df, ref_ion) %>%
    mutate(instrument = cfg$instrument, source_file = cfg$source_file, ref_ion = ref_ion)

  write.csv(
    regression_df,
    file.path(derived_dir, paste0(tolower(cfg$instrument), "_ot_regression_data.csv")),
    row.names = FALSE
  )

  regression_df
})

regression_data <- bind_rows(regression_tables)
write.csv(regression_data, file.path(derived_dir, "ot_calibration_regression_data.csv"), row.names = FALSE)

summary_data <- regression_data %>%
  group_by(instrument, source_file, ref_ion) %>%
  group_modify(~ {
    model <- fit_calibration_model(.x)
    model_summary <- summary(model)
    data.frame(
      n_regression_points = nrow(.x),
      R_sq = model_summary$r.squared,
      slope = coef(model)[["x"]],
      intercept = coef(model)[["(Intercept)"]],
      slope_se = model_summary$coefficients["x", "Std. Error"]
    )
  }) %>%
  ungroup()
write.csv(summary_data, file.path(derived_dir, "ot_calibration_regression_summary.csv"), row.names = FALSE)

expand_range <- function(values, lower_mult = 0.04, upper_mult = 0.08) {
  value_range <- range(values, na.rm = TRUE)
  value_span <- diff(value_range)
  if (value_span == 0) {
    value_span <- abs(value_range[1])
  }
  value_range + c(-lower_mult, upper_mult) * value_span
}

x_limits <- expand_range(regression_data$x)
y_limits <- expand_range(regression_data$sigma_T_sq)

regression_plots <- lapply(c("Ascend", "Prototype"), function(instrument) {
  plot_calibration_regression(
    regression_data %>% filter(instrument == !!instrument),
    instrument = if (instrument == "Prototype") "Apex" else instrument,
    x_limits = x_limits,
    y_limits = y_limits
  )
})

combined_plot <- wrap_plots(regression_plots, ncol = 2)

ggsave(
  file.path(pdf_dir, "Figure_S8_ot_calibration_linear_regression.pdf"),
  combined_plot,
  width = 10,
  height = 5.2,
  dpi = 700
)
ggsave(
  file.path(png_dir, "Figure_S8_ot_calibration_linear_regression.png"),
  combined_plot,
  width = 10,
  height = 5.2,
  dpi = 300
)

message("Done. Wrote OT calibration regression outputs to: ", script_dir)
