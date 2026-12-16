# Apply the environmental-coverage mask (scripts/coverage_mask.R) to the
# stacked maps from scripts/stack_sdm_maps.R, and draw the main stack figure.
#
# A stack is a per-cell sum over species, and the mask is the same for every
# species, so masking the stack afterwards is identical to masking each
# species map before summing.
#
# Output: outputs/stacked/richness_{prob,binary}_<group>_masked_k<k>_current.tif
#         data/derived/stack_summary_masked.csv (per stack, all k)
#         data/derived/stack_by_latitude.csv    (binary_all, unmasked vs. masked)
#         outputs/figures/fig5_stacked_richness_current.png (main k = 100)
#
# Run: Rscript scripts/mask_stacks.R  (~2 min)

suppressPackageStartupMessages({ library(tidyverse); library(terra) })

data_root <- Sys.getenv("FIW_DATA_ROOT", "/Volumes/Disk_OR/Freshwater_Invasion_Risk_data")
stack_dir <- file.path(data_root, "outputs", "stacked")
k_levels <- c(50, 100, 250); k_main <- 100

stack_files <- list.files(stack_dir, pattern = "^richness_(prob|binary)_[a-z_]+_current[.]tif$", full.names = TRUE)
stack_files <- stack_files[!grepl("_masked_", stack_files)]
stopifnot(length(stack_files) == 12)

summ <- list(); masked_main <- list()
for (k in k_levels) {
  m <- rast(file.path(stack_dir, paste0("coverage_mask_k", k, ".tif")))
  for (f in stack_files) {
    s <- rast(f)
    sm <- mask(s, m, maskvalues = c(0, NA))
    nm <- sub("_current[.]tif$", "", basename(f))
    writeRaster(sm, file.path(stack_dir, paste0(nm, "_masked_k", k, "_current.tif")),
                overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))
    v <- values(sm, mat = FALSE); v <- v[!is.na(v)]
    summ[[length(summ) + 1]] <- tibble(stack = nm, min_points = k, cells = length(v), mean = mean(v),
                                       median = median(v), p95 = unname(quantile(v, 0.95)), max = max(v))
    if (k == k_main) masked_main[[nm]] <- sm
  }
}
summ <- bind_rows(summ)
write_csv(summ, "data/derived/stack_summary_masked.csv")
print(summ |> filter(min_points == k_main), n = Inf)

# Latitude profile of the binary all-species stack, unmasked vs. masked.
b_raw <- rast(file.path(stack_dir, "richness_binary_all_current.tif"))
lat_profile <- function(r, label) {
  d <- as.data.frame(r, xy = TRUE); names(d)[3] <- "rich"
  d |> mutate(band = cut(y, c(-60, -30, 0, 30, 45, 60, 70, 90))) |>
    group_by(band) |> summarise(cells = n(), median = median(rich), p95 = quantile(rich, 0.95), .groups = "drop") |>
    mutate(version = label, .before = 1)
}
lat_tbl <- bind_rows(lat_profile(b_raw, "unmasked"),
                     map_dfr(k_levels, \(k) lat_profile(
                       rast(file.path(stack_dir, paste0("richness_binary_all_masked_k", k, "_current.tif"))),
                       paste0("masked_k", k))))
write_csv(lat_tbl, "data/derived/stack_by_latitude.csv")
print(lat_tbl, n = Inf)

# ---- Main figure (k = 100) ----
# Sequential magnitude -> one hue light->dark (dataviz reference blue ramp
# 100->700). Land light grey; thinly covered cells shown in a mid grey so
# "masked" is visibly different from "no river" and from "few species".
blue_ramp <- c("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e")
world_map <- map_data("world")
m_main <- rast(file.path(stack_dir, paste0("coverage_mask_k", k_main, ".tif")))
masked_cells <- as.data.frame(aggregate(m_main, 3, fun = "mean", na.rm = TRUE), xy = TRUE) |>
  rename(cov = 3) |> filter(cov < 0.5)
map_panel <- function(s, title, legend) {
  d <- as.data.frame(aggregate(s, 3, fun = "mean", na.rm = TRUE), xy = TRUE)
  names(d)[3] <- "value"
  ggplot() +
    geom_polygon(data = world_map, aes(long, lat, group = group), fill = "#efefef", colour = NA) +
    geom_tile(data = masked_cells, aes(x, y), fill = "#bdbdbd") +
    geom_tile(data = d, aes(x, y, fill = value)) +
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
fig_a <- map_panel(masked_main$richness_binary_all,
                   "A. Number of species predicted suitable (344 species, each map cut at its max-TSS threshold)",
                   "Species")
fig_b <- map_panel(masked_main$richness_prob_all,
                   "B. Expected number of suitable species (sum of suitabilities)", "Expected\nspecies")
png("outputs/figures/fig5_stacked_richness_current.png", width = 12, height = 11.6, units = "in", res = 200)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(3, 1, heights = grid::unit(c(1, 1, 0.06), "null"))))
print(fig_a, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1))
print(fig_b, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
grid::grid.text(paste0("Grey river cells: water-temperature conditions too thinly covered by the training data ",
                       "(< ", k_main, " of 556,051 occurrence points in their 1 K bin) - left out."),
                x = 0.03, just = "left", gp = grid::gpar(col = "#666666", fontsize = 9),
                vp = grid::viewport(layout.pos.row = 3, layout.pos.col = 1))
invisible(dev.off())
cat("Figure written.\n")
