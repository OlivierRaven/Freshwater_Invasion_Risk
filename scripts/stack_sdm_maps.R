# Stack the per-species current-conditions SDM maps into multi-species maps
# (CLAUDE.md Section 6 step 4; first half: the stacking itself. The null-model
# test comes next and is not in this script).
#
# Species: the 351 batch SDMs minus the 7 genus-level entries (Apistogramma,
# Coregonus, Hypostomus, Nymphaea, Planorbella, Pterygoplichthys, Viviparus)
# = 344 species. Decided 2026-12-16: the 4 genera whose qualifying member
# species (>= 5,000 GBIF records) already have their own SDM are duplicates;
# the other 3 have no member species that clears the threshold, so they
# cannot be split under the same inclusion rule.
#
# Two stacks, because binary stacking is known to over-predict richness
# (stacked-SDM literature, CLAUDE.md Section 10):
#   1. Probability stack: sum of suitabilities (0-1) per cell = expected
#      number of suitable species.
#   2. Binary stack: each map cut at the threshold maximising TSS (presence
#      vs. the same target-group background used to fit it), then summed =
#      number of species predicted suitable.
# Both for all species and per taxon group.
#
# Threshold: biomod2 reports a TSS cutoff per model run, but the saved map is
# the unweighted mean of all runs (GLM + RF), so no single reported cutoff
# applies to it. The threshold is therefore recomputed on the saved mean map,
# with the presence and background points rebuilt exactly as in
# scripts/run_sdm_batch.R (same filters, set.seed(42), same slice_sample),
# so it is in-sample. The mean of biomod2's run-level TSS cutoffs is kept
# beside it for comparison.
#
# Output (external drive): outputs/stacked/richness_{prob,binary}_{all,<group>}_current.tif
#         data/derived/sdm_thresholds.csv, data/derived/stack_summary.csv
#         outputs/figures/figS_stacked_richness_unmasked.png
#
# Run: Rscript scripts/stack_sdm_maps.R  (~10-20 min)

suppressPackageStartupMessages({
  library(tidyverse); library(terra)
})

data_root <- Sys.getenv("FIW_DATA_ROOT", "/Volumes/Disk_OR/Freshwater_Invasion_Risk_data")
if (!dir.exists(data_root)) stop("Data drive not found at: ", data_root)
sdm_all_dir <- file.path(data_root, "outputs", "sdm_all")
stack_dir <- file.path(data_root, "outputs", "stacked")
dir.create(stack_dir, showWarnings = FALSE, recursive = TRUE)
terraOptions(tempdir = file.path(data_root, "terra_tmp"))

keep11 <- c("UPLAND_SKM", "CATCH_SKM", "ORD_CLAS", "slp_dg_cav", "ele_mt_cav",
            "Q_mean", "Q_bfi_mean", "Q_zfw", "WT_mean", "WT_min", "WT_max")

occ_sdm <- read_csv("data/derived/occurrences_with_predictors.csv", show_col_types = FALSE) |>
  rename(Q_mean = `Q-mean`, Q_bfi_mean = `Q-bfi_mean`, Q_zfw = `Q-zfw`,
         WT_mean = `WT-mean`, WT_min = `WT-min`, WT_max = `WT-max`)

species <- read_csv("data/derived/bulk_353_species_target_list.csv", show_col_types = FALSE) |>
  filter(str_detect(species_requested, " ")) |>                 # drop the 7 genera
  mutate(clean_name = gsub("[ -]+", "_", species_requested),     # as in run_sdm_batch.R
         tif = file.path(sdm_all_dir, paste0(clean_name, "_suitability_current.tif")))
stopifnot(nrow(species) == 344, all(file.exists(species$tif)))

biomod_cutoffs <- read_csv("data/derived/sdm_batch_evaluation.csv", show_col_types = FALSE) |>
  filter(metric.eval == "TSS") |>
  group_by(species_requested = species) |>
  summarise(biomod_tss_cutoff_mean = mean(cutoff, na.rm = TRUE), .groups = "drop")

# Threshold maximising TSS = sensitivity + specificity - 1, over 0..1000.
max_tss_threshold <- function(p, b) {
  p <- sort(p); b <- sort(b); t <- 0:1000
  sens <- 1 - findInterval(t - 1e-9, p) / length(p)   # share of presences >= t
  spec <- findInterval(t - 1e-9, b) / length(b)       # share of background < t
  tss <- sens + spec - 1
  i <- which.max(tss)
  c(threshold = t[i], tss = tss[i], sensitivity = sens[i], specificity = spec[i])
}

groups <- unique(species$taxon_group)
template <- rast(species$tif[1])
n_cells <- ncell(template)
prob_sum <- setNames(lapply(c("all", groups), \(g) numeric(n_cells)), c("all", groups))
bin_sum  <- setNames(lapply(c("all", groups), \(g) integer(n_cells)), c("all", groups))
valid <- !is.na(values(template, mat = FALSE))

thresholds <- vector("list", nrow(species))
for (i in seq_len(nrow(species))) {
  sp <- species$species_requested[i]; grp <- species$taxon_group[i]
  r <- rast(species$tif[i])

  # Rebuild the fitting points exactly as run_sdm_batch.R did.
  presence <- occ_sdm |>
    filter(species_requested == sp, if_all(all_of(keep11), ~ !is.na(.x)), WT_max <= 350) |>
    dplyr::select(decimalLongitude, decimalLatitude)
  set.seed(42)
  background <- occ_sdm |>
    filter(species_requested != sp) |>
    slice_sample(n = 10000) |>
    dplyr::select(decimalLongitude, decimalLatitude)

  p <- terra::extract(r, as.matrix(presence))[, 1]
  b <- terra::extract(r, as.matrix(background))[, 1]
  th <- max_tss_threshold(p[!is.na(p)], b[!is.na(b)])

  v <- values(r, mat = FALSE)
  v[is.na(v)] <- 0
  suitable <- v >= th[["threshold"]]
  for (g in c("all", grp)) {
    prob_sum[[g]] <- prob_sum[[g]] + v / 1000
    bin_sum[[g]]  <- bin_sum[[g]] + suitable
  }

  thresholds[[i]] <- tibble(species_requested = sp, taxon_group = grp,
                            n_presence = sum(!is.na(p)), n_background = sum(!is.na(b)),
                            threshold = th[["threshold"]], tss = th[["tss"]],
                            sensitivity = th[["sensitivity"]], specificity = th[["specificity"]],
                            prevalence = sum(suitable & valid) / sum(valid))
  rm(r, v, suitable); if (i %% 10 == 0) { gc(verbose = FALSE); message(i, "/", nrow(species)) }
}

thresholds <- bind_rows(thresholds) |> left_join(biomod_cutoffs, by = "species_requested")
write_csv(thresholds, "data/derived/sdm_thresholds.csv")

# ---- Write stacks ----
write_stack <- function(vals, name) {
  out <- rast(template); vals[!valid] <- NA; values(out) <- vals
  names(out) <- name
  writeRaster(out, file.path(stack_dir, paste0(name, "_current.tif")), overwrite = TRUE,
              gdal = c("COMPRESS=DEFLATE"))
  out
}
slug <- function(g) tolower(gsub("[^A-Za-z]+", "_", sub(" \\(.*", "", g)))
stacks <- list()
for (g in names(prob_sum)) {
  stacks[[paste0("prob_", slug(g))]] <- write_stack(prob_sum[[g]], paste0("richness_prob_", slug(g)))
  stacks[[paste0("binary_", slug(g))]] <- write_stack(as.numeric(bin_sum[[g]]), paste0("richness_binary_", slug(g)))
}

summary_tbl <- imap_dfr(stacks, function(s, nm) {
  v <- values(s, mat = FALSE); v <- v[!is.na(v)]
  tibble(stack = nm, cells = length(v), mean = mean(v), median = median(v),
         p95 = unname(quantile(v, 0.95)), max = max(v))
})
write_csv(summary_tbl, "data/derived/stack_summary.csv")
print(summary_tbl, n = Inf)
cat("\nThresholds: median TSS", round(median(thresholds$tss), 3),
    "| median prevalence", round(median(thresholds$prevalence), 3),
    "| r(own threshold, biomod mean cutoff) =",
    round(cor(thresholds$threshold, thresholds$biomod_tss_cutoff_mean, use = "complete.obs"), 2), "\n")

# ---- Figure: both stacks for all species ----
# Sequential magnitude -> one hue light->dark (dataviz reference blue ramp
# 100->700), land in light grey, no data = surface. Aggregated 3x (to 0.25
# degree) for plotting only.
blue_ramp <- c("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e")
world_map <- map_data("world")
map_panel <- function(s, title, legend) {
  d <- as.data.frame(aggregate(s, 3, fun = "mean", na.rm = TRUE), xy = TRUE)
  names(d)[3] <- "value"
  ggplot() +
    geom_polygon(data = world_map, aes(long, lat, group = group), fill = "#efefef", colour = NA) +
    geom_raster(data = d, aes(x, y, fill = value)) +
    geom_polygon(data = world_map, aes(long, lat, group = group), fill = NA,
                 colour = "#9c9c9c", linewidth = 0.08) +
    coord_fixed(1.3, xlim = c(-170, 180), ylim = c(-56, 80), expand = FALSE) +
    scale_fill_gradientn(colours = blue_ramp, name = legend) +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), axis.text = element_blank(),
          plot.title = element_text(colour = "#191919", size = 11),
          legend.title = element_text(colour = "#666666", size = 9),
          legend.text = element_text(colour = "#666666", size = 8))
}
fig_a <- map_panel(stacks$prob_all, "A. Expected number of suitable species (sum of suitabilities)",
                   "Expected\nspecies")
fig_b <- map_panel(stacks$binary_all, "B. Number of species predicted suitable (each map cut at max-TSS threshold)",
                   "Species")
png("outputs/figures/figS_stacked_richness_unmasked.png", width = 12, height = 11, units = "in", res = 200)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
print(fig_a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(fig_b, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
invisible(dev.off())
cat("Figure written.\n")
