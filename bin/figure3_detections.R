#!/usr/bin/env -S Rscript --vanilla

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(stringr)
  library(tibble)
  library(tidyr)
})

script_path <- tryCatch(
  normalizePath(sys.frame(1)$ofile, mustWork = TRUE),
  error = function(e) NA_character_
)

if (is.na(script_path)) {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  script_path <- if (length(file_arg) == 1) {
    normalizePath(sub("^--file=", "", file_arg), mustWork = TRUE)
  } else {
    NA_character_
  }
}

script_dir <- if (!is.na(script_path)) dirname(script_path) else getwd()
data_root_env <- Sys.getenv("CHROMIUM_DATA_ROOT", unset = NA_character_)
data_root <- if (!is.na(data_root_env)) normalizePath(data_root_env, mustWork = TRUE) else normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
detection_dir <- file.path(data_root, "data", "Detections")
derived_dir <- file.path(data_root, "data", "derived", "detections")
figure_dir <- file.path(data_root, "figures")
png_dir <- file.path(figure_dir, "png")
pdf_dir <- file.path(figure_dir, "pdf")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)

stats_columns <- c("Precursors.Identified", "Proteins.Identified")

fill_palette <- c(
  "HCD_DIA-NN" = "#9CBFD1",
  "HCD_Carafe" = "#38699F",
  "reCID_DIA-NN" = "#DCA0A0",
  "reCID_Carafe" = "#A94F45",
  "HCD" = "#38699F",
  "reCID" = "#A94F45",
  "HCD_Non-staggered" = "#6F8462",
  "HCD_Staggered" = "#BFCDAE",
  "reCID_Non-staggered" = "#8A6B79",
  "reCID_Staggered" = "#D0B4BE"
)

fill_labels <- c(
  "HCD_DIA-NN" = "HCD - DIA-NN Library",
  "HCD_Carafe" = "HCD - Carafe Library",
  "reCID_DIA-NN" = "reCID - DIA-NN Library",
  "reCID_Carafe" = "reCID - Carafe Library",
  "HCD" = "HCD",
  "reCID" = "reCID",
  "HCD_Non-staggered" = "HCD - Non-staggered",
  "HCD_Staggered" = "HCD - Staggered",
  "reCID_Non-staggered" = "reCID - Non-staggered",
  "reCID_Staggered" = "reCID - Staggered"
)

figure_theme <- theme_bw(base_size = 12) +
  theme(
    axis.title = element_text(face = "bold"),
    axis.text.x = element_text(size = 8.5, margin = margin(t = 2, b = 8)),
    axis.text.y = element_text(size = 11),
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    plot.background = element_rect(fill = "white", color = NA),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.title = element_blank(),
    legend.position = "bottom",
    plot.margin = margin(5, 8, 8, 5, "pt")
  )

file_leaf <- function(path) {
  sub("^.*[\\\\/]", "", path)
}

read_stats_file <- function(filepath, ...) {
  if (!file.exists(filepath)) {
    stop("Missing DIA-NN stats file: ", filepath, call. = FALSE)
  }

  stats <- read.delim(filepath, sep = "\t", stringsAsFactors = FALSE, check.names = TRUE)
  missing_cols <- setdiff(stats_columns, names(stats))
  if (length(missing_cols) > 0) {
    stop(
      "Missing expected detection columns in ", filepath, ": ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE
    )
  }

  stats %>%
    mutate(
      Source_File = basename(filepath),
      Run_File = file_leaf(File.Name),
      ...
    )
}

make_detection_long <- function(raw_data) {
  raw_data %>%
    pivot_longer(
      cols = all_of(stats_columns),
      names_to = "Metric",
      values_to = "Count"
    ) %>%
    mutate(
      Count = as.numeric(Count),
      Metric = recode(
        Metric,
        "Precursors.Identified" = "Precursors detected",
        "Proteins.Identified" = "Proteins detected"
      ),
      Metric = factor(Metric, levels = c("Precursors detected", "Proteins detected"))
    )
}

mean_sd_summary <- function(long_data, group_cols) {
  long_data %>%
    group_by(across(all_of(group_cols))) %>%
    summarise(
      Replicates = n(),
      Mean_Count = mean(Count, na.rm = TRUE),
      SD_Count = sd(Count, na.rm = TRUE),
      .groups = "drop"
    )
}

save_plot_pair <- function(plot, basename, width, height) {
  ggsave(
    filename = file.path(png_dir, paste0(basename, ".png")),
    plot = plot,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
  ggsave(
    filename = file.path(pdf_dir, paste0(basename, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    bg = "white"
  )
}

detection_axis_step <- function(limits) {
  if (max(limits, na.rm = TRUE) > 20000) {
    10000
  } else {
    500
  }
}

detection_axis_limits <- function(limits, precursor_lower = NULL) {
  step <- detection_axis_step(limits)
  lower <- if (step == 10000) {
    if (is.null(precursor_lower)) {
      floor(min(limits, na.rm = TRUE) / step) * step
    } else {
      precursor_lower
    }
  } else {
    floor(min(limits, na.rm = TRUE) / step) * step
  }
  upper <- ceiling(max(limits, na.rm = TRUE) / step) * step
  c(lower, upper)
}

detection_axis_breaks <- function(limits) {
  axis_limits <- detection_axis_limits(limits)
  seq(axis_limits[1], axis_limits[2], by = detection_axis_step(axis_limits))
}

make_detection_bar_plot <- function(
  long_data,
  summary_data,
  title,
  x_var,
  fill_var,
  fill_values,
  x_labels = waiver(),
  annotate_groups = NULL,
  divider_x = NULL,
  legend_rows = 1,
  improvement = NULL,
  x_improvement = NULL,
  tag_panels = FALSE,
  y_lower_overrides = NULL,
  y_upper_overrides = NULL
) {
  fill_breaks <- levels(droplevels(summary_data[[fill_var]]))
  dodge_width <- 0.75
  precursor_lower <- if (!is.null(y_lower_overrides) && "Precursors detected" %in% names(y_lower_overrides)) {
    y_lower_overrides[["Precursors detected"]]
  } else {
    50000
  }

  metric_baselines <- long_data %>%
    group_by(Metric) %>%
    summarise(
      Bar_Baseline = if_else(
        first(Metric) == "Precursors detected",
        precursor_lower,
        max(0, floor(min(Count, na.rm = TRUE) / 500) * 500)
      ),
      .groups = "drop"
    )
  summary_data <- summary_data %>%
    left_join(metric_baselines, by = "Metric") %>%
    mutate(
      Error_Ymin = pmax(Mean_Count - SD_Count, Bar_Baseline)
    )

  make_metric_panel <- function(metric_name, panel_title, y_label) {
    panel_summary <- filter(summary_data, Metric == metric_name)
    panel_long <- filter(long_data, Metric == metric_name)
    panel_lower <- if (metric_name == "Precursors detected") {
      precursor_lower
    } else {
      floor(min(panel_long$Count, na.rm = TRUE) / 500) * 500
    }
    if (!is.null(y_lower_overrides) && metric_name %in% names(y_lower_overrides)) {
      panel_lower <- y_lower_overrides[[metric_name]]
    }
    panel_axis_limits <- function(limits) {
      step <- detection_axis_step(limits)
      panel_upper <- ceiling(max(limits, na.rm = TRUE) / step) * step
      if (!is.null(y_upper_overrides) && metric_name %in% names(y_upper_overrides)) {
        panel_upper <- y_upper_overrides[[metric_name]]
      }
      c(panel_lower, panel_upper)
    }
    panel_axis_breaks <- function(limits) {
      axis_limits <- panel_axis_limits(limits)
      unique(c(
        seq(axis_limits[1], axis_limits[2], by = detection_axis_step(axis_limits)),
        axis_limits[2]
      ))
    }
    panel_improvement <- NULL
    if (!is.null(improvement)) {
      from_label <- improvement$from
      to_label <- improvement$to
      group_var <- improvement$group_var
      panel_range <- max(panel_summary$Mean_Count + panel_summary$SD_Count, na.rm = TRUE) - panel_lower
      y_offset <- if (metric_name == "Precursors detected") {
        max(panel_range * 0.055, 1500)
      } else {
        max(panel_range * 0.09, 100)
      }

      panel_improvement <- panel_summary %>%
        mutate(
          Compare_Group = as.character(.data[[group_var]]),
          X_Num = as.numeric(.data[[x_var]])
        ) %>%
        filter(Compare_Group %in% c(from_label, to_label)) %>%
        select(X_Num, Compare_Group, Mean_Count, SD_Count) %>%
        tidyr::pivot_wider(
          names_from = Compare_Group,
          values_from = c(Mean_Count, SD_Count),
          names_sep = "__"
        ) %>%
        mutate(
          From_Mean = .data[[paste0("Mean_Count__", from_label)]],
          To_Mean = .data[[paste0("Mean_Count__", to_label)]],
          From_Top = From_Mean + .data[[paste0("SD_Count__", from_label)]],
          To_Top = To_Mean + .data[[paste0("SD_Count__", to_label)]],
          Percent_Change = 100 * (To_Mean - From_Mean) / From_Mean,
          Label = if (isTRUE(improvement$label_winner)) {
            if_else(
              To_Mean >= From_Mean,
              paste0(to_label, " +", sprintf("%.1f%%", 100 * (To_Mean - From_Mean) / From_Mean)),
              paste0(from_label, " +", sprintf("%.1f%%", 100 * (From_Mean - To_Mean) / To_Mean))
            )
          } else {
            if_else(
              Percent_Change >= 0,
              paste0("+", sprintf("%.1f%%", Percent_Change)),
              sprintf("%.1f%%", Percent_Change)
            )
          },
          X_Start = X_Num - dodge_width / 4,
          X_End = X_Num + dodge_width / 4,
          Y = pmax(From_Top, To_Top) + y_offset,
          Tick_Lower = Y - y_offset * 0.18,
          Label_Y = Y + y_offset * 0.65
        )
    }
    panel_x_improvement <- NULL
    if (!is.null(x_improvement)) {
      from_label <- x_improvement$from
      to_label <- x_improvement$to
      group_var <- x_improvement$group_var
      fill_levels_for_offsets <- levels(droplevels(panel_summary[[fill_var]]))
      fill_offsets <- seq(
        -dodge_width / 2 + dodge_width / (2 * length(fill_levels_for_offsets)),
        dodge_width / 2 - dodge_width / (2 * length(fill_levels_for_offsets)),
        length.out = length(fill_levels_for_offsets)
      )
      names(fill_offsets) <- fill_levels_for_offsets
      panel_range <- max(panel_summary$Mean_Count + panel_summary$SD_Count, na.rm = TRUE) - panel_lower
      y_offset <- if (metric_name == "Precursors detected") {
        max(panel_range * 0.05, 1300)
      } else {
        max(panel_range * 0.08, 90)
      }

      panel_x_improvement <- panel_summary %>%
        mutate(
          Compare_X = as.character(.data[[x_var]]),
          Compare_Group = as.character(.data[[group_var]]),
          X_Num = as.numeric(.data[[x_var]]) + unname(fill_offsets[as.character(.data[[fill_var]])])
        ) %>%
        filter(Compare_X %in% c(from_label, to_label)) %>%
        select(Compare_Group, Compare_X, X_Num, Mean_Count, SD_Count) %>%
        tidyr::pivot_wider(
          names_from = Compare_X,
          values_from = c(X_Num, Mean_Count, SD_Count),
          names_sep = "__"
        ) %>%
        mutate(
          From_Mean = .data[[paste0("Mean_Count__", from_label)]],
          To_Mean = .data[[paste0("Mean_Count__", to_label)]],
          From_Top = From_Mean + .data[[paste0("SD_Count__", from_label)]],
          To_Top = To_Mean + .data[[paste0("SD_Count__", to_label)]],
          Winner = if_else(To_Mean >= From_Mean, to_label, from_label),
          Percent_Change = if_else(
            To_Mean >= From_Mean,
            100 * (To_Mean - From_Mean) / From_Mean,
            100 * (From_Mean - To_Mean) / To_Mean
          ),
          Label = paste0(Winner, " +", sprintf("%.1f%%", Percent_Change)),
          Group_Order = match(Compare_Group, fill_levels_for_offsets),
          X_Start = pmin(.data[[paste0("X_Num__", from_label)]], .data[[paste0("X_Num__", to_label)]]),
          X_End = pmax(.data[[paste0("X_Num__", from_label)]], .data[[paste0("X_Num__", to_label)]]),
          X_Label = (X_Start + X_End) / 2,
          Y = pmax(From_Top, To_Top) + y_offset + (Group_Order - 1) * y_offset * 1.45,
          Tick_Lower = Y - y_offset * 0.18,
          Label_Y = Y + y_offset * 0.65
        )
    }

    p <- ggplot(
      panel_summary,
      aes(x = .data[[x_var]], y = Mean_Count, fill = .data[[fill_var]])
    )

    if (!is.null(divider_x)) {
      p <- p +
        geom_vline(
          xintercept = divider_x,
          linetype = "dashed",
          color = "grey70",
          linewidth = 0.4
        )
    }

    p <- p +
      geom_col(
        position = position_dodge(width = dodge_width),
        width = 0.65,
        color = "black",
        linewidth = 0.25
      ) +
      geom_errorbar(
        aes(ymin = Error_Ymin, ymax = Mean_Count + SD_Count),
        position = position_dodge(width = dodge_width),
        width = 0.25,
        linewidth = 0.5
      ) +
      geom_point(
        data = panel_long,
        aes(x = .data[[x_var]], y = Count, fill = .data[[fill_var]]),
        position = position_jitterdodge(jitter.width = 0.08, dodge.width = dodge_width, seed = 1),
        inherit.aes = FALSE,
        shape = 21,
        size = 1.5,
        color = "black",
        stroke = 0.3
      ) +
      scale_x_discrete(labels = x_labels, expand = expansion(add = 0.45)) +
      scale_fill_manual(
        values = fill_values[fill_breaks],
        breaks = fill_breaks,
        labels = fill_labels[fill_breaks],
        name = NULL
      ) +
      scale_y_continuous(
        labels = scales::comma,
        limits = panel_axis_limits,
        breaks = panel_axis_breaks,
        expand = expansion(mult = c(0, 0.04)),
        oob = scales::squish
      ) +
      coord_cartesian(clip = "off") +
      labs(x = NULL, y = y_label, title = panel_title) +
      guides(fill = guide_legend(nrow = legend_rows, byrow = TRUE)) +
      figure_theme +
      theme(
        panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35, linetype = "dashed"),
        legend.key.size = unit(0.45, "cm"),
        legend.text = element_text(size = 9),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0)
      )

    if (!is.null(panel_improvement) && nrow(panel_improvement) > 0) {
      p <- p +
        geom_segment(
          data = panel_improvement,
          aes(x = X_Start, xend = X_End, y = Y, yend = Y),
          inherit.aes = FALSE,
          linetype = "dashed",
          linewidth = 0.35,
          color = "grey25"
        ) +
        geom_segment(
          data = panel_improvement,
          aes(x = X_Start, xend = X_Start, y = Tick_Lower, yend = Y),
          inherit.aes = FALSE,
          linewidth = 0.35,
          color = "grey25"
        ) +
        geom_segment(
          data = panel_improvement,
          aes(x = X_End, xend = X_End, y = Tick_Lower, yend = Y),
          inherit.aes = FALSE,
          linewidth = 0.35,
          color = "grey25"
        ) +
        geom_text(
          data = panel_improvement,
          aes(x = X_Num, y = Label_Y, label = Label),
          inherit.aes = FALSE,
          size = 3.4,
          fontface = "bold",
          color = "grey20"
        )
    }

    if (!is.null(panel_x_improvement) && nrow(panel_x_improvement) > 0) {
      p <- p +
        geom_segment(
          data = panel_x_improvement,
          aes(x = X_Start, xend = X_End, y = Y, yend = Y),
          inherit.aes = FALSE,
          linetype = "dashed",
          linewidth = 0.35,
          color = "grey25"
        ) +
        geom_segment(
          data = panel_x_improvement,
          aes(x = X_Start, xend = X_Start, y = Tick_Lower, yend = Y),
          inherit.aes = FALSE,
          linewidth = 0.35,
          color = "grey25"
        ) +
        geom_segment(
          data = panel_x_improvement,
          aes(x = X_End, xend = X_End, y = Tick_Lower, yend = Y),
          inherit.aes = FALSE,
          linewidth = 0.35,
          color = "grey25"
        ) +
        geom_text(
          data = panel_x_improvement,
          aes(x = X_Label, y = Label_Y, label = Label),
          inherit.aes = FALSE,
          size = 3.6,
          fontface = "bold",
          color = "grey20"
        )
    }

    if (!is.null(annotate_groups)) {
      p <- p +
        geom_text(
          data = annotate_groups,
          aes(x = x, y = -Inf, label = label),
          inherit.aes = FALSE,
          vjust = 3.05,
          fontface = "bold",
          size = 4,
          color = "grey15"
        )
    }

    p
  }

  combined_plot <- (
    make_metric_panel("Precursors detected", "Precursors", "Precursors detected") |
      make_metric_panel("Proteins detected", "Proteins", "Proteins detected")
  ) +
    plot_layout(guides = "collect") &
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.position = "bottom"
    )

  if (isTRUE(tag_panels)) {
    combined_plot <- combined_plot + plot_annotation(title = title, tag_levels = "A")
    combined_plot <- combined_plot &
      theme(
        plot.tag = element_text(face = "bold", size = 15),
        plot.tag.position = c(0.01, 0.99)
      )
  } else {
    combined_plot <- combined_plot +
      plot_annotation(title = title)
  }

  combined_plot
}

avp_files <- tribble(
  ~filename, ~Instrument, ~Frag_Mode, ~Library,
  "report-Asc-HCD.stats.tsv", "Ascend", "HCD", "Carafe",
  "report-Asc-HCD-NC.stats.tsv", "Ascend", "HCD", "DIA-NN",
  "report-Asc-reCID.stats.tsv", "Ascend", "reCID", "Carafe",
  "report-Asc-reCID-NC.stats.tsv", "Ascend", "reCID", "DIA-NN",
  "report-Chr-HCD.stats.tsv", "Prototype", "HCD", "Carafe",
  "report-Chr-HCD-NC.stats.tsv", "Prototype", "HCD", "DIA-NN",
  "report-Chr-reCID.stats.tsv", "Prototype", "reCID", "Carafe",
  "report-Chr-reCID-NC.stats.tsv", "Prototype", "reCID", "DIA-NN"
) %>%
  mutate(filepath = file.path(detection_dir, "AscendvPrototype", filename))

avp_raw <- bind_rows(lapply(seq_len(nrow(avp_files)), function(i) {
  row <- avp_files[i, ]
  read_stats_file(
    row$filepath,
    Experiment = "Ascend vs Prototype",
    Instrument = row$Instrument,
    Frag_Mode = row$Frag_Mode,
    Library = row$Library,
    Fill_Group = paste(row$Frag_Mode, row$Library, sep = "_"),
    X_Group = paste(row$Instrument, row$Frag_Mode, sep = " - ")
  )
})) %>%
  mutate(
    Instrument = factor(Instrument, levels = c("Ascend", "Prototype")),
    Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID")),
    Library = factor(Library, levels = c("DIA-NN", "Carafe")),
    X_Group = factor(
      X_Group,
      levels = c("Ascend - HCD", "Prototype - HCD", "Ascend - reCID", "Prototype - reCID")
    ),
    Fill_Group = factor(Fill_Group, levels = c("HCD_DIA-NN", "HCD_Carafe", "reCID_DIA-NN", "reCID_Carafe"))
  )

avp_long <- make_detection_long(avp_raw)
avp_summary <- mean_sd_summary(
  avp_long,
  c("Experiment", "X_Group", "Instrument", "Frag_Mode", "Library", "Fill_Group", "Metric")
)

avp_x_labels <- c(
  "Ascend - HCD" = "Ascend",
  "Prototype - HCD" = "Apex",
  "Ascend - reCID" = "Ascend",
  "Prototype - reCID" = "Apex"
)

carafe_library_plot <- make_detection_bar_plot(
  avp_long,
  avp_summary,
  title = NULL,
  x_var = "X_Group",
  fill_var = "Fill_Group",
  fill_values = fill_palette,
  x_labels = avp_x_labels,
  annotate_groups = tibble(x = c(1.5, 3.5), label = c("HCD", "reCID")),
  divider_x = 2.5,
  legend_rows = 1,
  improvement = list(group_var = "Library", from = "DIA-NN", to = "Carafe"),
  tag_panels = TRUE
)

avp_carafe_long <- avp_long %>%
  filter(Library == "Carafe") %>%
  mutate(
    X_Group = Instrument,
    Fill_Group = Frag_Mode
  )

avp_carafe_summary <- mean_sd_summary(
  avp_carafe_long,
  c("Experiment", "X_Group", "Instrument", "Frag_Mode", "Fill_Group", "Metric")
) %>%
  mutate(
    X_Group = factor(X_Group, levels = c("Ascend", "Prototype")),
    Fill_Group = factor(Fill_Group, levels = c("HCD", "reCID"))
  )

avp_carafe_long <- avp_carafe_long %>%
  mutate(
    X_Group = factor(X_Group, levels = c("Ascend", "Prototype")),
    Fill_Group = factor(Fill_Group, levels = c("HCD", "reCID"))
  )

make_avp_carafe_count_panel <- function(metric_name, panel_title, y_label, y_lower) {
  panel_summary <- filter(avp_carafe_summary, Metric == metric_name)
  panel_long <- filter(avp_carafe_long, Metric == metric_name)
  y_step <- if (metric_name == "Precursors detected") 10000 else 500
  dodge_width <- 0.75
  y_offset <- if (metric_name == "Precursors detected") 1400 else 90

  bracket_data <- panel_summary %>%
    mutate(
      X_Num = as.numeric(X_Group),
      Method = as.character(Frag_Mode)
    ) %>%
    select(X_Num, X_Group, Method, Mean_Count, SD_Count) %>%
    tidyr::pivot_wider(
      names_from = Method,
      values_from = c(Mean_Count, SD_Count),
      names_sep = "__"
    ) %>%
    mutate(
      HCD_Mean = .data[["Mean_Count__HCD"]],
      reCID_Mean = .data[["Mean_Count__reCID"]],
      HCD_Top = HCD_Mean + .data[["SD_Count__HCD"]],
      reCID_Top = reCID_Mean + .data[["SD_Count__reCID"]],
      Winner = if_else(reCID_Mean >= HCD_Mean, "reCID", "HCD"),
      Percent_Change = if_else(
        reCID_Mean >= HCD_Mean,
        100 * (reCID_Mean - HCD_Mean) / HCD_Mean,
        100 * (HCD_Mean - reCID_Mean) / reCID_Mean
      ),
      Label = paste0(Winner, " +", sprintf("%.1f%%", Percent_Change)),
      X_Start = X_Num - dodge_width / 4,
      X_End = X_Num + dodge_width / 4,
      Y = pmax(HCD_Top, reCID_Top) + y_offset,
      Tick_Lower = Y - y_offset * 0.18,
      Label_Y = Y + y_offset * 0.65 +
        if_else(metric_name == "Precursors detected", 450, 0)
    )

  y_upper <- ceiling(max(c(
    panel_summary$Mean_Count + panel_summary$SD_Count,
    bracket_data$Label_Y
  ), na.rm = TRUE) / y_step) * y_step

  ggplot(panel_summary, aes(x = X_Group, y = Mean_Count, fill = Fill_Group)) +
    geom_col(
      position = position_dodge(width = dodge_width),
      width = 0.65,
      color = "black",
      linewidth = 0.25
    ) +
    geom_errorbar(
      aes(ymin = pmax(Mean_Count - SD_Count, y_lower), ymax = Mean_Count + SD_Count),
      position = position_dodge(width = dodge_width),
      width = 0.25,
      linewidth = 0.5
    ) +
    geom_point(
      data = panel_long,
      aes(x = X_Group, y = Count, fill = Fill_Group),
      position = position_jitterdodge(jitter.width = 0.08, dodge.width = dodge_width, seed = 1),
      inherit.aes = FALSE,
      shape = 21,
      size = 1.5,
      color = "black",
      stroke = 0.3
    ) +
    geom_segment(
      data = bracket_data,
      aes(x = X_Start, xend = X_End, y = Y, yend = Y),
      inherit.aes = FALSE,
      linetype = "dashed",
      linewidth = 0.35,
      color = "grey25"
    ) +
    geom_segment(
      data = bracket_data,
      aes(x = X_Start, xend = X_Start, y = Tick_Lower, yend = Y),
      inherit.aes = FALSE,
      linewidth = 0.35,
      color = "grey25"
    ) +
    geom_segment(
      data = bracket_data,
      aes(x = X_End, xend = X_End, y = Tick_Lower, yend = Y),
      inherit.aes = FALSE,
      linewidth = 0.35,
      color = "grey25"
    ) +
    geom_text(
      data = bracket_data,
      aes(x = X_Num, y = Label_Y, label = Label),
      inherit.aes = FALSE,
      size = 3.6,
      fontface = "bold",
      color = "grey20"
    ) +
    scale_fill_manual(
      values = fill_palette[c("HCD", "reCID")],
      breaks = c("HCD", "reCID"),
      labels = fill_labels[c("HCD", "reCID")],
      name = NULL
    ) +
    scale_x_discrete(labels = c("Ascend" = "Ascend", "Prototype" = "Apex")) +
    scale_y_continuous(
      labels = scales::comma,
      limits = c(y_lower, y_upper),
      breaks = seq(y_lower, y_upper, by = y_step),
      expand = expansion(mult = c(0, 0.04)),
      oob = scales::squish
    ) +
    coord_cartesian(clip = "off") +
    labs(x = NULL, y = y_label, title = panel_title) +
    figure_theme +
    theme(
      axis.text.x = element_text(size = 11, face = "bold", margin = margin(t = 2, b = 8)),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35, linetype = "dashed"),
      legend.key.size = unit(0.45, "cm"),
      legend.text = element_text(size = 9),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.margin = margin(0, 0, 0, 0),
        plot.margin = margin(5, 8, 18, 5, "pt")
      )

}

avp_gain_summary <- avp_carafe_summary %>%
  select(Metric, Frag_Mode, X_Group, Mean_Count) %>%
  tidyr::pivot_wider(names_from = X_Group, values_from = Mean_Count) %>%
  mutate(
    Metric_Short = factor(
      recode(
        as.character(Metric),
        "Precursors detected" = "Precursors",
        "Proteins detected" = "Proteins"
      ),
      levels = c("Precursors", "Proteins")
    ),
    Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID")),
    Percent_Gain = 100 * (Prototype - Ascend) / Ascend,
    Label = sprintf("%.1f%%", Percent_Gain)
  )

avp_gain_plot <- ggplot(avp_gain_summary, aes(x = Metric_Short, y = Percent_Gain, fill = Frag_Mode)) +
  geom_col(
    position = position_dodge(width = 0.82),
    width = 0.76,
    color = "black",
    linewidth = 0.25
  ) +
  geom_text(
    aes(label = Label),
    position = position_dodge(width = 0.82),
    vjust = -0.45,
    size = 3.2,
    fontface = "bold",
    color = "grey20"
  ) +
  scale_fill_manual(
    values = fill_palette[c("HCD", "reCID")],
    breaks = c("HCD", "reCID"),
    labels = fill_labels[c("HCD", "reCID")],
    name = NULL
  ) +
  scale_y_continuous(
    limits = c(0, ceiling(max(avp_gain_summary$Percent_Gain, na.rm = TRUE) / 5) * 5 + 5),
    breaks = seq(0, ceiling(max(avp_gain_summary$Percent_Gain, na.rm = TRUE) / 5) * 5 + 5, by = 5),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0.04))
  ) +
  guides(fill = "none") +
  labs(x = NULL, y = "Apex vs Ascend\nimprovement %", title = NULL) +
  figure_theme +
  theme(
    axis.text.x = element_text(size = 11, face = "bold", margin = margin(t = 2, b = 8)),
    axis.text.y = element_text(size = 11),
    panel.border = element_rect(color = "grey20", fill = NA, linewidth = 1),
    axis.ticks = element_line(color = "grey20", linewidth = 0.55),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35, linetype = "dashed"),
    legend.key.size = unit(0.45, "cm"),
    legend.text = element_text(size = 9),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.margin = margin(0, 0, 0, 0)
  )

avp_precursor_panel <- make_avp_carafe_count_panel(
  "Precursors detected",
  "Precursors",
  "Precursors detected",
  60000
)
avp_protein_panel <- make_avp_carafe_count_panel(
  "Proteins detected",
  "Proteins",
  "Proteins detected",
  5500
)

avp_counts_plot <- (avp_precursor_panel | avp_protein_panel) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(face = "bold", size = 15),
    plot.tag.position = c(0.01, 0.99),
    legend.position = "bottom"
  )

ce_files <- tribble(
  ~filename, ~Frag_Mode, ~Library, ~AT_ms,
  "report-CE-HCD.stats.tsv", "HCD", "Carafe", NA_real_,
  "report-HCD-NC.stats.tsv", "HCD", "DIA-NN", NA_real_,
  "report-CE-reCID-2msAT.stats.tsv", "reCID", "Carafe", 2,
  "report-CE-reCID-5msAT.stats.tsv", "reCID", "Carafe", 5,
  "report-reCID-2msAT-NC.stats.tsv", "reCID", "DIA-NN", 2,
  "report-reCID-5msAT-NC.stats.tsv", "reCID", "DIA-NN", 5
) %>%
  mutate(filepath = file.path(detection_dir, "CE_Optimization", filename))

ce_raw <- bind_rows(lapply(seq_len(nrow(ce_files)), function(i) {
  row <- ce_files[i, ]
  read_stats_file(
    row$filepath,
    Experiment = "CE Optimization",
    Frag_Mode = row$Frag_Mode,
    Library = row$Library,
    AT_ms = row$AT_ms,
    Fill_Group = paste(row$Frag_Mode, row$Library, sep = "_")
  )
})) %>%
  mutate(
    CE = as.numeric(str_extract(Run_File, "\\d+(?=CE)")),
    AT_Label = if_else(is.na(AT_ms), "HCD", paste0("reCID ", AT_ms, " ms AT")),
    Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID")),
    Library = factor(Library, levels = c("DIA-NN", "Carafe")),
    AT_Label = factor(AT_Label, levels = c("HCD", "reCID 2 ms AT", "reCID 5 ms AT")),
    Fill_Group = factor(Fill_Group, levels = c("HCD_DIA-NN", "HCD_Carafe", "reCID_DIA-NN", "reCID_Carafe"))
  )

ce_long <- make_detection_long(ce_raw)
ce_summary <- mean_sd_summary(
  ce_long,
  c("Experiment", "Frag_Mode", "Library", "AT_ms", "AT_Label", "Fill_Group", "CE", "Metric")
) %>%
  mutate(
    Metric_Short = factor(
      recode(
        as.character(Metric),
        "Precursors detected" = "Precursors",
        "Proteins detected" = "Proteins"
      ),
      levels = c("Precursors", "Proteins")
    )
  )

ce_reference_data <- ce_summary %>%
  filter(
    Library == "Carafe",
    Frag_Mode == "HCD" | (Frag_Mode == "reCID" & AT_ms == 5)
  ) %>%
  mutate(
    Method = factor(
      if_else(Frag_Mode == "HCD", "HCD", "reCID (5 ms AT)"),
      levels = c("HCD", "reCID (5 ms AT)")
    )
  )

ce_method_palette <- c(
  "HCD" = "#4F7D73",
  "reCID (5 ms AT)" = "#8C6A9E"
)
ce_method_shapes <- c(
  "HCD" = 16,
  "reCID (5 ms AT)" = 15
)

make_ce_panel <- function(metric_name, y_label, panel_subtitle) {
  panel_data <- filter(ce_reference_data, Metric == metric_name)
  y_step <- if (metric_name == "Precursors detected") 20000 else 500
  y_lower <- if (metric_name == "Precursors detected") 40000 else 5500
  y_limits <- c(
    y_lower,
    ceiling(max(panel_data$Mean_Count + panel_data$SD_Count, na.rm = TRUE) / y_step) * y_step
  )

  ggplot(
    panel_data,
    aes(x = CE, y = Mean_Count, color = Method, shape = Method, group = Method)
    ) +
    geom_line(linewidth = 1.25, lineend = "round") +
    geom_errorbar(
      aes(ymin = pmax(Mean_Count - SD_Count, y_lower), ymax = Mean_Count + SD_Count),
      width = 0.5,
      linewidth = 0.45
    ) +
    geom_point(size = 3.4) +
    scale_x_continuous(breaks = c(20, 28, 36, 44)) +
    scale_y_continuous(
      limits = y_limits,
      breaks = seq(y_limits[1], y_limits[2], by = y_step),
      labels = scales::comma,
      expand = expansion(mult = c(0, 0.04)),
      oob = scales::squish
    ) +
    scale_color_manual(values = ce_method_palette, name = NULL) +
    scale_shape_manual(values = ce_method_shapes, name = NULL) +
    labs(
      x = "NCE",
      y = y_label,
      subtitle = panel_subtitle
    ) +
    coord_cartesian(clip = "off") +
    guides(
      color = guide_legend(override.aes = list(shape = c(16, 15), linewidth = 1.1, size = 3.0))
    ) +
    figure_theme +
    theme(
      axis.title = element_text(face = "bold", size = 12),
      axis.text = element_text(color = "grey20", size = 10),
      axis.text.x = element_text(size = 10, margin = margin(t = 2, b = 8)),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35, linetype = "dashed"),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      legend.background = element_rect(fill = "white", color = NA),
      legend.key = element_blank(),
      legend.text = element_text(size = 9),
      legend.spacing.y = unit(0.5, "pt"),
      plot.subtitle = element_text(face = "bold", size = 12, hjust = 0.5),
      plot.margin = margin(10, 7, 4, 7, "pt")
    )
}

ce_plot <- (
  make_ce_panel("Precursors detected", "Precursors detected", "Precursors") |
    make_ce_panel("Proteins detected", "Proteins detected", "Proteins")
) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(
    plot.tag = element_text(face = "bold", size = 15),
    plot.tag.position = c(0.01, 0.99),
    legend.position = "bottom",
    legend.justification = "center"
  )

staggered_files <- tribble(
  ~filename, ~Acquisition, ~Frag_Mode,
  "report-Chr-HCD.stats.tsv", "Non-staggered", "HCD",
  "report-HCD-staggered.stats.tsv", "Staggered", "HCD",
  "report-Chr-reCID.stats.tsv", "Non-staggered", "reCID",
  "report-reCID-staggered.stats.tsv", "Staggered", "reCID"
) %>%
  mutate(filepath = file.path(detection_dir, "Staggered", filename))

staggered_raw <- bind_rows(lapply(seq_len(nrow(staggered_files)), function(i) {
  row <- staggered_files[i, ]
  read_stats_file(
    row$filepath,
    Experiment = "Staggered",
    Acquisition = row$Acquisition,
    Frag_Mode = row$Frag_Mode,
    Fill_Group = paste(row$Frag_Mode, row$Acquisition, sep = "_")
  )
})) %>%
  mutate(
    Acquisition = factor(Acquisition, levels = c("Non-staggered", "Staggered")),
    Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID")),
    X_Group = factor(Frag_Mode, levels = c("HCD", "reCID")),
    Fill_Group = factor(
      Fill_Group,
      levels = c("HCD_Non-staggered", "HCD_Staggered", "reCID_Non-staggered", "reCID_Staggered")
    )
  )

staggered_long <- make_detection_long(staggered_raw)
staggered_summary <- mean_sd_summary(
  staggered_long,
  c("Experiment", "X_Group", "Frag_Mode", "Acquisition", "Fill_Group", "Metric")
)

staggered_plot <- make_detection_bar_plot(
  staggered_long,
  staggered_summary,
  title = NULL,
  x_var = "X_Group",
  fill_var = "Fill_Group",
  fill_values = fill_palette,
  legend_rows = 1,
  improvement = list(group_var = "Acquisition", from = "Non-staggered", to = "Staggered"),
  tag_panels = TRUE,
  y_lower_overrides = list("Precursors detected" = 80000),
  y_upper_overrides = list("Proteins detected" = 8000)
)

all_long <- bind_rows(avp_long, ce_long, staggered_long)
all_summary <- bind_rows(avp_summary, ce_summary, staggered_summary)

write.csv(
  all_long,
  file.path(derived_dir, "detection_replicate_counts.csv"),
  row.names = FALSE
)
write.csv(
  all_summary,
  file.path(derived_dir, "detection_summary_counts.csv"),
  row.names = FALSE
)

# Manuscript Figure 3: library comparison (A-B) above the Carafe-only
# Ascend vs Apex comparison (C-E).
figure3_instrument_row <- (
  avp_precursor_panel |
    avp_protein_panel |
    avp_gain_plot
) +
  plot_layout(widths = c(1, 1, 0.78), guides = "collect") +
  plot_annotation(tag_levels = list(c("C", "D", "E"))) &
  theme(
    plot.tag = element_text(face = "bold", size = 15),
    plot.tag.position = c(0.01, 0.99),
    legend.position = "none"
  )

figure3_plot <- (
  wrap_elements(full = carafe_library_plot) /
    wrap_elements(full = figure3_instrument_row)
) +
  plot_layout(heights = c(1, 1))

save_plot_pair(figure3_plot, "Figure_3_carafe_library_detections", width = 10.4, height = 8.8)
save_plot_pair(ce_plot, "Figure_S2_ce_optimization_detections", width = 7.6, height = 4.4)
save_plot_pair(staggered_plot, "Figure_S5_staggered_dia_detections", width = 7.2, height = 4.4)

upset_set_table <- tribble(
  ~Set, ~Safe_Set, ~File,
  "Ascend HCD", "Ascend_HCD", "Asc_HCD_DIA_Upset.csv",
  "Ascend reCID", "Ascend_reCID", "Asc_reCID_DIA_Upset.csv",
  "Apex HCD", "Prototype_HCD", "Proto_HCD_DIA_Upset.csv",
  "Apex reCID", "Prototype_reCID", "Proto_reCID_DIA_Upset.csv"
)

upset_theme <- theme_bw(base_size = 12) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35, linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "grey35", fill = NA, linewidth = 0.35),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "grey25"),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.tag = element_text(face = "bold", size = 16),
    plot.tag.position = c(0.055, 0.99),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(5, 8, 5, 8, "pt")
  )

read_upset_detection_file <- function(filename) {
  filepath <- file.path(detection_dir, "AscendvPrototype", filename)
  if (!file.exists(filepath)) {
    stop("Missing UpSet input file: ", filepath, call. = FALSE)
  }

  df <- read.csv(filepath, check.names = FALSE)
  if (all(c("Protein", "Peptide", "Precursor") %in% names(df))) {
    return(
      df %>%
        transmute(
          Protein = as.character(.data[["Protein"]]),
          Peptide = as.character(.data[["Peptide"]]),
          Precursor = as.character(.data[["Precursor"]]),
          Precursor_Key = paste(Protein, Peptide, Precursor, sep = "|")
        ) %>%
        filter(
          !is.na(Protein), Protein != "",
          !is.na(Peptide), Peptide != "",
          !is.na(Precursor), Precursor != ""
        ) %>%
        distinct(Protein, Peptide, Precursor, Precursor_Key)
    )
  }

  required_cols <- c("Protein Name", "Peptide Sequence", "Precursor Mz", "Precursor Charge")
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
      Protein = as.character(.data[["Protein Name"]]),
      Peptide = as.character(.data[["Peptide Sequence"]]),
      Precursor_Mz = suppressWarnings(as.numeric(.data[["Precursor Mz"]])),
      Precursor_Charge = suppressWarnings(as.integer(.data[["Precursor Charge"]])),
      Precursor = paste0(sprintf("%.6f", Precursor_Mz), "_z", Precursor_Charge),
      Precursor_Key = paste(Protein, Peptide, Precursor, sep = "|")
    ) %>%
    filter(
      !is.na(Protein), Protein != "",
      !is.na(Peptide), Peptide != "",
      is.finite(Precursor_Mz),
      is.finite(Precursor_Charge)
    ) %>%
    distinct(Protein, Peptide, Precursor, Precursor_Key)
}

upset_feature_sets <- lapply(seq_len(nrow(upset_set_table)), function(i) {
  detected <- read_upset_detection_file(upset_set_table$File[[i]])
  list(
    precursor = unique(detected$Precursor_Key),
    protein = unique(detected$Protein)
  )
})
names(upset_feature_sets) <- upset_set_table$Safe_Set

build_upset_membership <- function(feature_type = c("precursor", "protein")) {
  feature_type <- match.arg(feature_type)
  set_vectors <- lapply(upset_feature_sets, `[[`, feature_type)
  all_features <- sort(unique(unlist(set_vectors, use.names = FALSE)))

  membership <- tibble(Feature = all_features)
  for (safe_set in names(set_vectors)) {
    membership[[safe_set]] <- membership$Feature %in% set_vectors[[safe_set]]
  }

  membership
}

make_upset_intersections <- function(membership, top_n = 6) {
  set_cols <- upset_set_table$Safe_Set

  intersections <- membership %>%
    group_by(across(all_of(set_cols))) %>%
    summarize(Count = n(), .groups = "drop") %>%
    filter(if_any(all_of(set_cols), identity)) %>%
    mutate(
      Degree = rowSums(across(all_of(set_cols))),
      Pattern = apply(across(all_of(set_cols)), 1, function(x) paste(as.integer(x), collapse = ""))
    ) %>%
    arrange(desc(Count), desc(Degree), Pattern) %>%
    slice_head(n = top_n) %>%
    mutate(Intersection = factor(seq_len(n()), levels = seq_len(n())))

  matrix_data <- intersections %>%
    select(Intersection, all_of(set_cols)) %>%
    pivot_longer(cols = all_of(set_cols), names_to = "Safe_Set", values_to = "Detected") %>%
    left_join(upset_set_table %>% select(Set, Safe_Set), by = "Safe_Set") %>%
    mutate(
      Set = factor(Set, levels = rev(upset_set_table$Set)),
      Intersection = factor(Intersection, levels = levels(intersections$Intersection))
    )

  list(intersections = intersections, matrix_data = matrix_data)
}

make_upset_plot <- function(feature_type, title, y_label, panel_tag) {
  membership <- build_upset_membership(feature_type)
  upset_data <- make_upset_intersections(membership, top_n = 6)
  intersections <- upset_data$intersections
  matrix_data <- upset_data$matrix_data
  active_lines <- filter(matrix_data, Detected)

  bar_plot <- ggplot(intersections, aes(x = Intersection, y = Count)) +
    geom_col(fill = "grey30", width = 0.72) +
    geom_text(
      aes(label = comma(Count)),
      vjust = -0.35,
      size = 2.6,
      fontface = "bold",
      color = "grey20"
    ) +
    scale_y_continuous(labels = label_comma(), expand = expansion(mult = c(0, 0.16))) +
    labs(title = title, x = NULL, y = y_label, tag = panel_tag) +
    upset_theme +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank()
    )

  matrix_plot <- ggplot(matrix_data, aes(x = Intersection, y = Set)) +
    geom_point(color = "grey83", size = 2.1) +
    geom_line(
      data = active_lines,
      aes(group = Intersection),
      color = "grey30",
      linewidth = 0.35
    ) +
    geom_point(
      data = active_lines,
      color = "grey30",
      size = 2.5
    ) +
    labs(x = NULL, y = NULL) +
    upset_theme +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid = element_blank()
    )

  bar_plot / matrix_plot + plot_layout(heights = c(2.8, 1.25))
}

precursor_upset <- make_upset_plot("precursor", "Precursor overlap", "Precursors", "A")
protein_upset <- make_upset_plot("protein", "Protein overlap", "Proteins", "B")

rank_condition_files <- tribble(
  ~Instrument, ~Frag_Mode, ~File,
  "Ascend", "HCD", "Asc_HCD_DIA_Upset.csv",
  "Ascend", "reCID", "Asc_reCID_DIA_Upset.csv",
  "Prototype", "HCD", "Proto_HCD_DIA_Upset.csv",
  "Prototype", "reCID", "Proto_reCID_DIA_Upset.csv"
)

read_rank_input <- function(filename, instrument, frag_mode) {
  filepath <- file.path(detection_dir, "AscendvPrototype", filename)
  if (!file.exists(filepath)) {
    stop("Missing rank input file: ", filepath, call. = FALSE)
  }

  df <- read.csv(filepath, check.names = FALSE)
  df$Rank_Replicate <- if ("Replicate Name" %in% names(df)) {
    as.character(df[["Replicate Name"]])
  } else {
    "Replicate"
  }

  required_cols <- c("Protein Name", "Peptide Sequence", "Precursor Mz", "Precursor Charge", "Normalized Area")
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
      Instrument = instrument,
      Frag_Mode = frag_mode,
      Replicate = as.character(.data[["Rank_Replicate"]]),
      Protein = as.character(.data[["Protein Name"]]),
      Peptide = as.character(.data[["Peptide Sequence"]]),
      Precursor_Mz = suppressWarnings(as.numeric(.data[["Precursor Mz"]])),
      Precursor_Charge = suppressWarnings(as.integer(.data[["Precursor Charge"]])),
      Normalized_Area = suppressWarnings(as.numeric(.data[["Normalized Area"]])),
      Precursor = paste0(sprintf("%.6f", Precursor_Mz), "_z", Precursor_Charge),
      Precursor_Key = paste(Protein, Peptide, Precursor, sep = "|")
    ) %>%
    filter(
      !is.na(Protein), Protein != "",
      !is.na(Peptide), Peptide != "",
      is.finite(Precursor_Mz),
      is.finite(Precursor_Charge),
      is.finite(Normalized_Area),
      Normalized_Area > 0
    )
}

rank_input <- bind_rows(lapply(seq_len(nrow(rank_condition_files)), function(i) {
  read_rank_input(
    rank_condition_files$File[[i]],
    rank_condition_files$Instrument[[i]],
    rank_condition_files$Frag_Mode[[i]]
  )
}))

build_prototype_rank <- function(feature_type = c("peptide", "protein")) {
  feature_type <- match.arg(feature_type)

  if (feature_type == "peptide") {
    detected_by_instrument <- rank_input %>%
      distinct(Frag_Mode, Feature_Key = Precursor_Key, Instrument) %>%
      mutate(Detected = TRUE) %>%
      pivot_wider(
        names_from = Instrument,
        values_from = Detected,
        values_fill = FALSE
      )

    prototype_abundance <- rank_input %>%
      filter(Instrument == "Prototype") %>%
      group_by(Frag_Mode, Feature_Key = Precursor_Key, Replicate) %>%
      summarize(
        Replicate_Normalized_Area = mean(Normalized_Area, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      group_by(Frag_Mode, Feature_Key) %>%
      summarize(
        Mean_Normalized_Area = mean(Replicate_Normalized_Area, na.rm = TRUE),
        .groups = "drop"
      )
  } else {
    protein_abundance <- rank_input %>%
      group_by(Instrument, Frag_Mode, Feature_Key = Protein, Replicate) %>%
      summarize(
        Replicate_Normalized_Area = sum(Normalized_Area, na.rm = TRUE),
        .groups = "drop"
      )

    detected_by_instrument <- protein_abundance %>%
      distinct(Frag_Mode, Feature_Key, Instrument) %>%
      mutate(Detected = TRUE) %>%
      pivot_wider(
        names_from = Instrument,
        values_from = Detected,
        values_fill = FALSE
      )

    prototype_abundance <- protein_abundance %>%
      filter(Instrument == "Prototype") %>%
      group_by(Frag_Mode, Feature_Key) %>%
      summarize(
        Mean_Normalized_Area = mean(Replicate_Normalized_Area, na.rm = TRUE),
        .groups = "drop"
      )
  }

  prototype_abundance %>%
    inner_join(detected_by_instrument, by = c("Frag_Mode", "Feature_Key")) %>%
    mutate(
      Ascend = coalesce(Ascend, FALSE),
      Prototype = coalesce(Prototype, FALSE),
      Prototype_Only = Prototype & !Ascend,
      Log2_Mean_Normalized_Area = log2(Mean_Normalized_Area),
      Frag_Mode = factor(Frag_Mode, levels = c("HCD", "reCID"))
    ) %>%
    arrange(Frag_Mode, desc(Mean_Normalized_Area)) %>%
    group_by(Frag_Mode) %>%
    mutate(Rank = row_number()) %>%
    ungroup()
}

peptide_rank <- build_prototype_rank("peptide")
protein_rank <- build_prototype_rank("protein")

rank_counts <- function(rank_data) {
  rank_data %>%
    group_by(Frag_Mode) %>%
    summarize(
      Prototype_Only_N = sum(Prototype_Only, na.rm = TRUE),
      .groups = "drop"
    )
}

peptide_rank_counts <- rank_counts(peptide_rank)
protein_rank_counts <- rank_counts(protein_rank)

rank_theme <- theme_bw(base_size = 12) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linewidth = 0.35, linetype = "dashed"),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "grey35", fill = NA, linewidth = 0.35),
    axis.title = element_text(face = "bold", size = 11),
    axis.title.y = element_text(face = "bold", size = 10, margin = margin(r = 3)),
    axis.text = element_text(color = "grey25", size = 9),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
    plot.subtitle = element_text(hjust = 0.5, color = "grey25", size = 9),
    plot.tag = element_text(face = "bold", size = 16),
    plot.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(4, 7, 4, 7, "pt")
  )

make_rank_panel <- function(
  rank_data,
  counts_data,
  frag_mode,
  feature_label,
  panel_tag = NULL,
  show_x = TRUE,
  show_legend = FALSE
) {
  panel_data <- filter(rank_data, Frag_Mode == frag_mode)
  prototype_only_alpha <- if (feature_label == "Protein") 0.2 else 0.015
  tag_position <- if (identical(panel_tag, "C")) c(0.055, 0.99) else c(0.01, 0.99)

  ggplot(panel_data, aes(x = Rank, y = Log2_Mean_Normalized_Area)) +
    geom_line(
      aes(color = "Apex detections"),
      linewidth = 2.4,
      lineend = "round",
      show.legend = show_legend
    ) +
    geom_point(
      data = filter(panel_data, Prototype_Only),
      aes(color = "Detected only in Apex"),
      alpha = prototype_only_alpha,
      size = 0.35,
      show.legend = show_legend
    ) +
    scale_x_continuous(labels = label_comma(), expand = expansion(mult = c(0.015, 0.055))) +
    scale_y_continuous(labels = label_number(accuracy = 1)) +
    scale_color_manual(
      values = c(
        "Apex detections" = "black",
        "Detected only in Apex" = "#E36A5C"
      ),
      breaks = c("Apex detections", "Detected only in Apex"),
      name = NULL
    ) +
    labs(
      title = frag_mode,
      x = NULL,
      y = "log2 normalized area",
      tag = panel_tag
    ) +
    guides(
      color = guide_legend(
        override.aes = list(
          linewidth = c(1.5, 0),
          linetype = c("solid", "blank"),
          shape = c(NA, 16),
          size = c(0, 2.8),
          alpha = c(1, 1)
        )
      )
    ) +
    rank_theme +
    theme(
      plot.tag.position = tag_position,
      legend.position = if (show_legend) "bottom" else "none",
      legend.text = element_text(size = 8.5),
      legend.key.width = unit(0.48, "cm"),
      legend.key.height = unit(0.28, "cm"),
      legend.margin = margin(0, 0, 0, 0),
      legend.box.margin = margin(0, 0, 0, 0),
      axis.text.x = if (show_x) element_text(color = "grey25", size = 9) else element_blank(),
      axis.ticks.x = if (show_x) element_line(color = "grey35") else element_blank()
    )
}

make_rank_side_by_side <- function(rank_data, counts_data, feature_label, panel_tag) {
  rank_panels <- wrap_plots(
    make_rank_panel(
      rank_data,
      counts_data,
      "HCD",
      feature_label,
      panel_tag = panel_tag,
      show_x = TRUE,
      show_legend = FALSE
    ),
    make_rank_panel(
      rank_data,
      counts_data,
      "reCID",
      feature_label,
      panel_tag = NULL,
      show_x = TRUE,
      show_legend = FALSE
    ),
    ncol = 2,
    widths = c(1, 1)
  )
  x_axis_title <- ggplot() +
    annotate(
      "text",
      x = 0.5,
      y = 0.5,
      label = paste(feature_label, "ranking"),
      fontface = "bold",
      size = 4
    ) +
    xlim(0, 1) +
    ylim(0, 1) +
    theme_void() +
    theme(plot.margin = margin(0, 0, 0, 0))

  if (feature_label == "Protein") {
    rank_legend <- ggplot() +
      annotate("segment", x = 0.16, xend = 0.23, y = 0.5, yend = 0.5, linewidth = 1.6, lineend = "round") +
      annotate("text", x = 0.255, y = 0.5, label = "Apex detections", hjust = 0, size = 3.1) +
      annotate("point", x = 0.59, y = 0.5, color = "#E36A5C", size = 2.8) +
      annotate("text", x = 0.62, y = 0.5, label = "Detected only in Apex", hjust = 0, size = 3.1) +
      xlim(0, 1) +
      ylim(0, 1) +
      theme_void() +
      theme(plot.margin = margin(0, 0, 0, 0))

    (rank_panels / x_axis_title / rank_legend) +
      plot_layout(heights = c(1, 0.08, 0.09))
  } else {
    (rank_panels / x_axis_title) +
      plot_layout(heights = c(1, 0.08))
  }
}

peptide_rank_side_plot <- make_rank_side_by_side(peptide_rank, peptide_rank_counts, "Peptide", "A")
protein_rank_side_plot <- make_rank_side_by_side(protein_rank, protein_rank_counts, "Protein", "B")

if (exists("precursor_upset") && exists("protein_upset")) {
  detection_overlap_plot <- wrap_plots(
    precursor_upset,
    protein_upset,
    ncol = 2,
    widths = c(1, 1)
  ) &
    theme(plot.background = element_rect(fill = "white", color = NA))

  ggsave(
    file.path(png_dir, "Figure_S3_detection_overlap.png"),
    detection_overlap_plot,
    width = 10,
    height = 4.1,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(pdf_dir, "Figure_S3_detection_overlap.pdf"),
    detection_overlap_plot,
    width = 10,
    height = 4.1,
    bg = "white"
  )

  detection_rank_plot <- wrap_plots(
    peptide_rank_side_plot,
    protein_rank_side_plot,
    ncol = 1,
    heights = c(1, 1)
  ) &
    theme(plot.background = element_rect(fill = "white", color = NA))

  ggsave(
    file.path(png_dir, "Figure_S4_prototype_rank_abundance.png"),
    detection_rank_plot,
    width = 8.5,
    height = 7.2,
    dpi = 300,
    bg = "white"
  )

  ggsave(
    file.path(pdf_dir, "Figure_S4_prototype_rank_abundance.pdf"),
    detection_rank_plot,
    width = 8.5,
    height = 7.2,
    bg = "white"
  )
} else {
  warning("Skipping split UpSet/rank figures because UpSet panels were not created.", call. = FALSE)
}

message("Wrote detection summaries to: ", derived_dir)
message("Wrote detection figures to: ", figure_dir)
