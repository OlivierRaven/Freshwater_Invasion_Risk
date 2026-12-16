# Environmental-coverage mask for the stacked SDM maps (CLAUDE.md Section 10,
# 2026-12-16).
#
# Why: the first stacks peaked in the Arctic (median 138 species >70 N, where
# the dataset has 101 records). It is not extrapolation outside the training
# range: every predictor there lies inside the range of the fitting points,
# and a Mahalanobis (ExDet NT2) check flags 0% of Arctic cells. It is thin
# coverage *inside* the range. Rivers with a warmest-month water temperature
# below 285 K are 14.4% of river cells but 0.55% of the occurrence points the
# target-group background is drawn from, so the models had almost no
# "available but unused" cold-water points to learn from, and cold-water
# cells come out suitable even for East Asian warm-temperate fish (Zacco
# platypus, Misgurnus anguillicaudatus, Oryzias sinensis).
#
# Rule: water temperature dominates the models (WT_mean is the top predictor
# for 220/344 species, WT_min for 76), so coverage is measured in the 2-D
# space WT_mean x WT_max, binned at 1 K. (WT_min is left out: in cold rivers
# it sits at the 273.25 K frozen floor and does not separate them.) A river
# cell is "covered" if its bin holds >= min_points of the 556,051 occurrence
# points (the pool the 10,000 background points per species were drawn
# from; 100 points ~ 2 expected background points per model). Sensitivity:
# 50 and 250.
#
# Output: outputs/stacked/coverage_mask_k{50,100,250}.tif on Disk_OR
#         (1 = covered, 0 = thinly covered, NA = no river cell)
#         data/derived/coverage_mask_summary.csv
#
# Run: Rscript scripts/coverage_mask.R  (~2 min)

suppressPackageStartupMessages({ library(tidyverse); library(terra) })

data_root <- Sys.getenv("FIW_DATA_ROOT", "/Volumes/Disk_OR/Freshwater_Invasion_Risk_data")
fs_dir <- file.path(data_root, "futurestreams")
stack_dir <- file.path(data_root, "outputs", "stacked")
dir.create(stack_dir, showWarnings = FALSE, recursive = TRUE)
min_points_levels <- c(50, 100, 250)

read_fs <- function(var) {
  f <- list.files(fs_dir, pattern = paste0("^", var, "_E2O_hist.*[.]nc$"), full.names = TRUE)
  stopifnot(length(f) == 1)
  r <- rast(f); crs(r) <- "EPSG:4326"; r
}
wt_mean <- read_fs("WT-mean"); wt_max <- read_fs("WT-max")

# River cells = cells with a saved suitability value (same mask for every species).
template <- rast(file.path(data_root, "outputs", "sdm_all", "Cyprinus_carpio_suitability_current.tif"))
cells <- which(!is.na(values(template, mat = FALSE)))
# One layer at a time: multi-file extraction drops rows (CLAUDE.md, 2026-10-08).
cell_env <- tibble(cell = cells,
                   lat = yFromCell(template, cells),
                   WT_mean = values(wt_mean, mat = FALSE)[cells],
                   WT_max = values(wt_max, mat = FALSE)[cells])

occ <- read_csv("data/derived/occurrences_with_predictors.csv", show_col_types = FALSE,
                col_select = c(WT_mean = `WT-mean`, WT_max = `WT-max`)) |>
  filter(!is.na(WT_mean), !is.na(WT_max), WT_max <= 350)

bin <- function(x) floor(x)
bin_counts <- occ |> count(b_mean = bin(WT_mean), b_max = bin(WT_max), name = "n_points")
cell_env <- cell_env |>
  mutate(b_mean = bin(WT_mean), b_max = bin(WT_max)) |>
  left_join(bin_counts, by = c("b_mean", "b_max")) |>
  mutate(n_points = coalesce(n_points, 0L))

summary_rows <- list()
for (k in min_points_levels) {
  covered <- cell_env$n_points >= k
  out <- rast(template); v <- rep(NA_real_, ncell(out)); v[cells] <- as.numeric(covered)
  values(out) <- v; names(out) <- paste0("covered_k", k)
  writeRaster(out, file.path(stack_dir, paste0("coverage_mask_k", k, ".tif")),
              overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))
  summary_rows[[length(summary_rows) + 1]] <- cell_env |>
    mutate(covered = covered,
           band = cut(lat, c(-60, -30, 0, 30, 45, 60, 70, 90))) |>
    group_by(band) |>
    summarise(cells = n(), share_covered = round(mean(covered), 3), .groups = "drop") |>
    bind_rows(tibble(band = "ALL", cells = length(covered), share_covered = round(mean(covered), 3))) |>
    mutate(min_points = k, .before = 1)
}
summ <- bind_rows(summary_rows)
write_csv(summ, "data/derived/coverage_mask_summary.csv")
print(summ, n = Inf)
