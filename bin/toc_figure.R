#!/usr/bin/env -S Rscript --vanilla

# Graphical table-of-contents figure.
# Outputs:
#   figures/png/TOC_graphic.png
#   figures/pdf/TOC_graphic.pdf

suppressPackageStartupMessages({
  library(ggplot2)
  library(grid)
  library(scales)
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
figure_dir <- file.path(data_root, "figures")
png_dir <- file.path(figure_dir, "png")
pdf_dir <- file.path(figure_dir, "pdf")
dir.create(png_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(pdf_dir, recursive = TRUE, showWarnings = FALSE)

hcd_color <- "#38699F"
recid_color <- "#A94F45"
ascend_color <- "#4E9275"
grey_dark <- "#333333"
grey_mid <- "#8E8E8E"
grey_light <- "#F2F3F5"
grey_line <- "#C9CDD2"

arrow_spec <- arrow(length = unit(0.22, "cm"), type = "closed")

segment_df <- data.frame(
  x = c(31.5, 66.5),
  xend = c(38.5, 73.5),
  y = c(27.5, 27.5),
  yend = c(27.5, 27.5)
)

peptide_nodes <- data.frame(
  x = seq(42, 58, by = 2),
  y = 32.7 + c(0, 0.4, -0.2, 0.3, -0.3, 0.1, -0.2, 0.2, 0),
  residue = c("A", "L", "K", "S", "R", "T", "H", "V", "Y")
)

peptide_links <- data.frame(
  x = head(peptide_nodes$x, -1),
  xend = tail(peptide_nodes$x, -1),
  y = head(peptide_nodes$y, -1),
  yend = tail(peptide_nodes$y, -1)
)

spectra <- data.frame(
  Mode = rep(c("HCD", "reCID"), each = 8),
  x = c(41, 42.5, 44.2, 45.6, 47.1, 48.5, 50.2, 51.4,
        51.5, 53, 54.4, 55.8, 57.2, 58.5, 60.1, 61.4),
  yend = c(15, 21, 18, 25, 16, 28, 20, 23,
           17, 24, 19, 29, 23, 32, 22, 27)
)

mini_bars <- data.frame(
  x = c(78, 80, 84, 86),
  yend = c(19, 27, 18, 29),
  method = rep(c("HCD", "reCID"), 2),
  group = rep(c("DIA-NN", "Carafe"), each = 2)
)

heatmap_tiles <- expand.grid(col = 0:5, row = 0:3)
heatmap_tiles$xmin <- 91.5 + heatmap_tiles$col * 1.15
heatmap_tiles$xmax <- heatmap_tiles$xmin + 0.82
heatmap_tiles$ymin <- 17.5 + heatmap_tiles$row * 1.15
heatmap_tiles$ymax <- heatmap_tiles$ymin + 0.82
heatmap_tiles$fill <- rep(c("#D7E6DF", "#B7D4C8", "#E0C2BE", "#C9867E", "#A9BCD3", "#E8E8E8"), 4)

toc_plot <- ggplot() +
  annotate("rect", xmin = 2, xmax = 98, ymin = 3, ymax = 48, fill = "white", color = NA) +
  annotate("text", x = 50, y = 45.7, label = "High-throughput reCID-DIA expands Orbitrap proteome coverage",
           size = 4.8, fontface = "bold", color = grey_dark) +
  annotate("text", x = 50, y = 42.4, label = "Rapid acquisition, complementary fragmentation, and quantitative DIA readouts",
           size = 2.9, color = "#555555") +

  annotate("rect", xmin = 5, xmax = 31, ymin = 10, ymax = 39, fill = "#FAFAFA", color = grey_line, linewidth = 0.45) +
  annotate("rect", xmin = 39, xmax = 66, ymin = 10, ymax = 39, fill = "#FAFAFA", color = grey_line, linewidth = 0.45) +
  annotate("rect", xmin = 74, xmax = 96, ymin = 10, ymax = 39, fill = "#FAFAFA", color = grey_line, linewidth = 0.45) +
  geom_segment(data = segment_df, aes(x = x, xend = xend, y = y, yend = yend),
               arrow = arrow_spec, linewidth = 0.8, color = grey_mid) +

  annotate("text", x = 18, y = 36.2, label = "Modified Orbitrap\nDIA", fontface = "bold", size = 3.2, color = grey_dark, lineheight = 0.9) +
  annotate("rect", xmin = 8, xmax = 25.5, ymin = 19, ymax = 31, fill = "#EFF3F6", color = grey_dark, linewidth = 0.45) +
  annotate("rect", xmin = 25.5, xmax = 29, ymin = 22, ymax = 28, fill = "#D9E4EA", color = grey_dark, linewidth = 0.45) +
  annotate("rect", xmin = 10, xmax = 14, ymin = 22, ymax = 28, fill = "white", color = grey_dark, linewidth = 0.35) +
  annotate("rect", xmin = 16, xmax = 21.5, ymin = 21, ymax = 29, fill = "#F3E9E8", color = recid_color, linewidth = 0.5) +
  annotate("text", x = 18.75, y = 25, label = "reCID", fontface = "bold", size = 3.2, color = recid_color) +
  annotate("point", x = c(7.6, 9.1, 15.2, 22.5, 24.1, 27.3), y = c(25, 25, 25, 25, 25, 25),
           size = c(2, 1.8, 1.8, 1.8, 1.5, 1.4), color = ascend_color) +
  annotate("segment", x = 7.7, xend = 27.8, y = 25, yend = 25, arrow = arrow_spec, linewidth = 0.55, color = ascend_color) +
  annotate("text", x = 18, y = 15.3, label = "shorter ion injection\nsupports fast DIA cycles",
           size = 3.0, color = grey_dark, lineheight = 0.95) +

  annotate("text", x = 52.5, y = 36.6, label = "Complementary\nfragmentation", fontface = "bold", size = 3.25, color = grey_dark, lineheight = 0.9) +
  geom_segment(data = peptide_links,
               aes(x = x, xend = xend, y = y, yend = yend),
               linewidth = 1.0, color = grey_dark) +
  annotate("point", x = peptide_nodes$x, y = peptide_nodes$y, size = 3.1, color = "white") +
  annotate("point", x = peptide_nodes$x, y = peptide_nodes$y, size = 2.3, color = grey_dark) +
  annotate("text", x = peptide_nodes$x[c(3, 5, 7)], y = peptide_nodes$y[c(3, 5, 7)] + 2.2,
           label = c("K", "R", "H"), size = 3.0, fontface = "bold", color = grey_dark) +
  annotate("text", x = 50, y = 29.1, label = "charge - K/R/H", size = 2.9, color = grey_dark) +
  annotate("segment", x = 45.3, xend = 43.1, y = 29.2, yend = 25.0, arrow = arrow_spec, color = hcd_color, linewidth = 0.55) +
  annotate("segment", x = 55.3, xend = 58.6, y = 29.2, yend = 25.0, arrow = arrow_spec, color = recid_color, linewidth = 0.55) +
  annotate("text", x = 43.2, y = 23.7, label = "HCD", color = hcd_color, fontface = "bold", size = 3.0) +
  annotate("text", x = 58.7, y = 23.7, label = "reCID", color = recid_color, fontface = "bold", size = 3.0) +
  geom_segment(data = spectra, aes(x = x, xend = x, y = 13, yend = yend, color = Mode),
               linewidth = 0.85, show.legend = FALSE) +
  annotate("text", x = 52.5, y = 11.7, label = "orthogonal fragments recover\nchemically distinct precursors",
           size = 2.55, color = grey_dark, lineheight = 0.92) +

  annotate("text", x = 85, y = 36.2, label = "Proteome-scale\nDIA maps", fontface = "bold", size = 3.25, color = grey_dark, lineheight = 0.9) +
  geom_rect(data = heatmap_tiles, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = heatmap_tiles$fill, color = "white", linewidth = 0.2) +
  annotate("rect", xmin = 91.25, xmax = 98.55, ymin = 17.25, ymax = 22.35, fill = NA, color = grey_line, linewidth = 0.35) +
  geom_segment(data = mini_bars, aes(x = x, xend = x, y = 17, yend = yend, color = method),
               linewidth = 3.2, show.legend = FALSE) +
  scale_color_manual(values = c("HCD" = hcd_color, "reCID" = recid_color)) +
  annotate("text", x = 81.8, y = 31.3, label = "increased\nidentifications", size = 2.6, color = grey_dark, lineheight = 0.95) +
  annotate("text", x = 94.6, y = 31.3, label = "protein profiles\nacross cells", size = 2.6, color = grey_dark, lineheight = 0.95) +

  coord_cartesian(xlim = c(0, 100), ylim = c(0, 50), clip = "off") +
  theme_void() +
  theme(plot.background = element_rect(fill = "white", color = NA))

ggsave(file.path(png_dir, "TOC_graphic.png"), toc_plot, width = 9.2, height = 4.2, dpi = 600, bg = "white")
ggsave(file.path(pdf_dir, "TOC_graphic.pdf"), toc_plot, width = 9.2, height = 4.2, bg = "white")

message("Wrote TOC graphic to: ", figure_dir)
