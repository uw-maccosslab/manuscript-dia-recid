# Data Folder Layout

This folder is organized into three active locations:

- `bin/`: R scripts and the single R Markdown driver used to regenerate figures.
- `data/`: raw exports, mzML files, helper input tables, and derived CSV outputs.
- `figures/png/`: PNG manuscript figure outputs generated from `bin/generate_all_figures.Rmd`.
- `figures/pdf/`: PDF manuscript figure outputs generated from `bin/generate_all_figures.Rmd`.

Run all R-generated figures with:

```sh
Rscript --vanilla -e 'rmarkdown::render("bin/generate_all_figures.Rmd", output_file = "generate_all_figures.html", output_dir = "figures")'
```

The generated outputs follow the current manuscript figure order:

- `Figure_2_acquisition_rate_injection_time`
- `Figure_3_carafe_library_detections`
- `Figure_4_quantitative_comparison`
- `Figure_5_nci7_protein_method_comparison`
- `Figure_S1_acquisition_rate_resolving_power`
- `Figure_S2_ce_optimization_detections`
- `Figure_S3_prototype_detection_improvement`
- `Figure_S4_detection_overlap`
- `Figure_S5_prototype_rank_abundance`
- `Figure_S6_staggered_dia_detections`
- `Figure_S7_ms2_centroids_per_spectrum`
- `Figure_S8_transition_counts_by_ion_type`
- `Figure_S9_fragment_mz_density`
- `Figure_S10_ot_calibration_linear_regression`
- `Figure_S11_ms2_acquisition_metrics`

Figure 1 is a schematic in the manuscript draft and is not currently generated
from an R script in this data folder.
