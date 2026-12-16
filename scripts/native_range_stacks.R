# Native-range-aware stacks for fish and plants (CLAUDE.md Section 10,
# 2026-12-16).
#
# Why: the plain stacks (scripts/stack_sdm_maps.R) count a species in a cell
# wherever it is suitable, including its native range. Our species are alien
# *somewhere* (SInAS), but many are Holarctic natives, so the plain stack
# mostly shows native cold-water richness, not invader overlap. For the
# meltdown question, a species should count only where it is non-native.
#
# Native ranges:
#   Fish (227 spp.): Tedesco et al. 2017, Sci Data 4:170141, "A global
#     database on freshwater fish species occurrence in drainage basins"
#     (figshare 10.6084/m9.figshare.c.3739145, CC0). 3,119 basins, status
#     native / exotic per species x basin. Matched on the FishBase valid name,
#     then the name in source, then 3 hand-mapped synonyms.
#   Plants (70 spp.): WCVP (Kew, release 2026-06-04, sftp.kew.org) native /
#     introduced per TDWG level-3 region, polygons from github.com/tdwg/wgsrpd.
#     Not covered: Riccia fluitans and Ricciocarpos natans (liverworts; WCVP
#     is vascular plants only) -> no native-range data, left out. Nymphaea
#     marliacea is a garden hybrid with no wild native range -> all cells
#     non-native.
#   Crayfish/crabs, gastropods, bivalves (47 spp.): not yet (no single
#     global native-range source); see CLAUDE.md.
#
# Per species and river cell, after the max-TSS threshold
# (data/derived/sdm_thresholds.csv) and the coverage mask (k = 100,
# scripts/coverage_mask.R):
#   native       cell in a native basin/region
#   introduced   cell in a basin/region where the species is recorded as
#                exotic/introduced ("already invaded")
#   not recorded basin/region known, species not listed there
#   no data      fish only: cell outside all Tedesco basins (left out)
# Stacks (count of species per cell):
#   nonnative = suitable & (introduced | not recorded)
#   invaded   = suitable & introduced
#   primed    = suitable & not recorded   (the early-warning candidate zones)
# For fish+plant combined, cells without Tedesco coverage are left out so
# every cell sums over the same species set.
#
# Output: outputs/stacked/{nonnative,invaded,primed}_{fish,plant,fishplant}_k100_current.tif
#         data/derived/native_range_species_summary.csv
#         data/derived/native_range_match.csv
#         outputs/figures/fig6_nonnative_stacks_current.png
#
# Run: Rscript scripts/native_range_stacks.R  (~10 min)

suppressPackageStartupMessages({ library(tidyverse); library(terra); library(sf) })

data_root <- Sys.getenv("FIW_DATA_ROOT", "/Volumes/Disk_OR/Freshwater_Invasion_Risk_data")
nr_dir <- file.path(data_root, "native_ranges")
sdm_all_dir <- file.path(data_root, "outputs", "sdm_all")
stack_dir <- file.path(data_root, "outputs", "stacked")
k_main <- 100

thresholds <- read_csv("data/derived/sdm_thresholds.csv", show_col_types = FALSE)
template <- rast(file.path(sdm_all_dir, "Cyprinus_carpio_suitability_current.tif"))
coverage <- values(rast(file.path(stack_dir, paste0("coverage_mask_k", k_main, ".tif"))), mat = FALSE)
river <- which(!is.na(coverage))            # all river cells
use <- coverage[river] == 1                 # covered river cells

# ---- Fish: Tedesco basins ----
ted <- read_delim(file.path(nr_dir, "tedesco2017", "extracted", "Occurrence_Table.csv"), delim = ";",
                  col_types = cols(.default = "c"), locale = locale(encoding = "latin1")) |>
  transmute(basin = `1.Basin.Name`, status = `3.Native.Exotic.Status`,
            valid = gsub(".", " ", `6.Fishbase.Valid.Species.Name`, fixed = TRUE),
            source = gsub(".", " ", `2.Species.Name.in.Source`, fixed = TRUE))
fish_synonyms <- c("Chelon ramada" = "Liza ramada", "Coptodon zillii" = "Tilapia zillii",
                   "Mayaheros urophthalmus" = "Cichlasoma urophthalmum")
fish <- thresholds |> filter(taxon_group == "Fish") |>
  mutate(ted_name = case_when(
    species_requested %in% ted$valid ~ species_requested,
    species_requested %in% ted$source ~ map_chr(species_requested, \(s) ted$valid[match(s, ted$source)]),
    species_requested %in% names(fish_synonyms) ~ fish_synonyms[species_requested],
    TRUE ~ NA_character_))

basins <- st_read(file.path(nr_dir, "tedesco2017", "extracted", "Basin042017_3119.shp"), quiet = TRUE)
basins$id <- seq_len(nrow(basins))
basin_r <- rasterize(vect(basins), template, field = "id")
basin_cell <- values(basin_r, mat = FALSE)[river]
basin_names <- basins$BasinName

# ---- Plants: WCVP + TDWG level 3 ----
w <- file.path(nr_dir, "wcvp", "extracted")
wnames <- data.table::fread(file.path(w, "wcvp_names.csv"), sep = "|", quote = "",
                            select = c("plant_name_id", "taxon_status", "taxon_name", "accepted_plant_name_id")) |>
  as_tibble()
plants <- thresholds |> filter(str_starts(taxon_group, "Plant"))
plant_ids <- wnames |> filter(taxon_name %in% plants$species_requested) |>
  mutate(pri = if_else(taxon_status == "Accepted", 1, 2)) |>
  group_by(taxon_name) |> slice_min(pri, n = 1, with_ties = FALSE) |> ungroup() |>
  transmute(species_requested = taxon_name,
            wcvp_id = if_else(is.na(accepted_plant_name_id), plant_name_id, accepted_plant_name_id))
plants <- plants |> left_join(plant_ids, by = "species_requested")
wdist <- data.table::fread(file.path(w, "wcvp_distribution.csv"), sep = "|", quote = "") |>
  as_tibble() |> filter(plant_name_id %in% plants$wcvp_id)
tdwg <- st_read(file.path(nr_dir, "tdwg_level3", "level3.shp"), quiet = TRUE)
tdwg$id <- seq_len(nrow(tdwg))
tdwg_r <- rasterize(vect(tdwg), template, field = "id")
tdwg_cell <- values(tdwg_r, mat = FALSE)[river]
tdwg_codes <- tdwg$LEVEL3_COD

write_csv(bind_rows(
  fish |> transmute(species_requested, taxon_group, source = "Tedesco 2017", matched_as = ted_name),
  plants |> transmute(species_requested, taxon_group, source = "WCVP 2026-06",
                      matched_as = as.character(wcvp_id))), "data/derived/native_range_match.csv")

# ---- Classify and stack ----
# status codes per cell: 1 native, 2 introduced, 3 not recorded, NA no data
classify <- function(region_cell, native_ids, intro_ids) {
  s <- rep(3L, length(region_cell))
  s[region_cell %in% intro_ids] <- 2L
  s[region_cell %in% native_ids] <- 1L       # native wins if listed as both
  s[is.na(region_cell)] <- NA_integer_
  s
}
acc <- list()
for (g in c("fish", "plant")) for (m in c("nonnative", "invaded", "primed")) acc[[paste(m, g, sep = "_")]] <- integer(length(river))
per_species <- list()

run_species <- function(sp, group, status) {
  v <- values(rast(file.path(sdm_all_dir, paste0(gsub("[ -]+", "_", sp), "_suitability_current.tif"))),
              mat = FALSE)[river]
  suit <- !is.na(v) & v >= thresholds$threshold[thresholds$species_requested == sp] & use
  nn <- suit & status %in% c(2L, 3L); inv <- suit & status == 2L; pr <- suit & status == 3L
  acc[[paste0("nonnative_", group)]] <<- acc[[paste0("nonnative_", group)]] + nn
  acc[[paste0("invaded_", group)]]   <<- acc[[paste0("invaded_", group)]] + inv
  acc[[paste0("primed_", group)]]    <<- acc[[paste0("primed_", group)]] + pr
  tibble(species_requested = sp, group, suitable_cells = sum(suit),
         share_native = mean(status[suit] == 1L, na.rm = TRUE),
         share_invaded = mean(status[suit] == 2L, na.rm = TRUE),
         share_primed = mean(status[suit] == 3L, na.rm = TRUE),
         share_no_data = mean(is.na(status[suit])))
}

for (i in seq_len(nrow(fish))) {
  if (is.na(fish$ted_name[i])) next
  rec <- ted |> filter(valid == fish$ted_name[i])
  st <- classify(basin_cell, match(rec$basin[rec$status == "native"], basin_names),
                 match(rec$basin[rec$status == "exotic"], basin_names))
  per_species[[length(per_species) + 1]] <- run_species(fish$species_requested[i], "fish", st)
}
for (i in seq_len(nrow(plants))) {
  sp <- plants$species_requested[i]
  if (sp == "Nymphaea marliacea") {                 # garden hybrid: no wild native range
    st <- classify(tdwg_cell, integer(0), integer(0))
  } else if (is.na(plants$wcvp_id[i])) {
    next                                            # liverworts: not in WCVP
  } else {
    d <- wdist |> filter(plant_name_id == plants$wcvp_id[i])
    st <- classify(tdwg_cell, match(d$area_code_l3[d$introduced == 0], tdwg_codes),
                   match(d$area_code_l3[d$introduced == 1], tdwg_codes))
  }
  per_species[[length(per_species) + 1]] <- run_species(sp, "plant", st)
}
per_species <- bind_rows(per_species)
write_csv(per_species, "data/derived/native_range_species_summary.csv")

# ---- Write stacks ----
fish_known <- !is.na(basin_cell)
write_stack <- function(vals, name) {
  out <- rast(template); v <- rep(NA_real_, ncell(out)); vals[!use] <- NA
  v[river] <- vals; values(out) <- v; names(out) <- name
  writeRaster(out, file.path(stack_dir, paste0(name, "_k", k_main, "_current.tif")),
              overwrite = TRUE, gdal = c("COMPRESS=DEFLATE"))
  out
}
stacks <- list()
for (m in c("nonnative", "invaded", "primed")) {
  f <- acc[[paste0(m, "_fish")]]; f[!fish_known] <- NA
  p <- acc[[paste0(m, "_plant")]]
  stacks[[paste0(m, "_fish")]] <- write_stack(as.numeric(f), paste0(m, "_fish"))
  stacks[[paste0(m, "_plant")]] <- write_stack(as.numeric(p), paste0(m, "_plant"))
  stacks[[paste0(m, "_fishplant")]] <- write_stack(as.numeric(f + p), paste0(m, "_fishplant"))
}

cat("Species used:", nrow(per_species), "(fish", sum(per_species$group == "fish"),
    "| plants", sum(per_species$group == "plant"), ")\n")
cat("River cells: covered", sum(use), "| covered with Tedesco basin", sum(use & fish_known), "\n")
print(per_species |> group_by(group) |>
        summarise(across(starts_with("share_"), ~ round(median(.x, na.rm = TRUE), 3)), .groups = "drop"))
lat <- yFromCell(template, river)
band <- cut(lat, c(-60, -30, 0, 30, 45, 60, 70, 90))
prof <- map_dfr(c("nonnative_fishplant", "invaded_fishplant", "primed_fishplant"), function(nm) {
  v <- values(stacks[[nm]], mat = FALSE)[river]
  tibble(stack = nm, band, v) |> filter(!is.na(v)) |> group_by(stack, band) |>
    summarise(cells = n(), median = median(v), p95 = quantile(v, 0.95), max = max(v), .groups = "drop")
})
write_csv(prof, "data/derived/native_range_stack_by_latitude.csv")
print(prof, n = Inf)

# ---- Figure ----
blue_ramp <- c("#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e")
world_map <- map_data("world")
map_panel <- function(s, title) {
  d <- as.data.frame(aggregate(s, 3, fun = "mean", na.rm = TRUE), xy = TRUE); names(d)[3] <- "value"
  ggplot() +
    geom_polygon(data = world_map, aes(long, lat, group = group), fill = "#efefef", colour = NA) +
    geom_tile(data = d, aes(x, y, fill = value)) +
    geom_polygon(data = world_map, aes(long, lat, group = group), fill = NA, colour = "#9c9c9c", linewidth = 0.08) +
    coord_fixed(1.3, xlim = c(-170, 180), ylim = c(-56, 80), expand = FALSE) +
    scale_fill_gradientn(colours = blue_ramp, name = "Species") +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 11) +
    theme(panel.grid = element_blank(), axis.text = element_blank(),
          plot.title = element_text(colour = "#191919", size = 11),
          legend.title = element_text(colour = "#666666", size = 9),
          legend.text = element_text(colour = "#666666", size = 8))
}
n_sp <- nrow(per_species)
panels <- list(
  map_panel(stacks$nonnative_fishplant, sprintf("A. Non-native species predicted suitable (%d fish and plant species; native range removed)", n_sp)),
  map_panel(stacks$invaded_fishplant, "B. ... of which already recorded as introduced in that basin / region"),
  map_panel(stacks$primed_fishplant, "C. ... of which not yet recorded there (\"primed\")"))
png("outputs/figures/fig6_nonnative_stacks_current.png", width = 12, height = 17, units = "in", res = 170)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout = grid::grid.layout(4, 1, heights = grid::unit(c(1, 1, 1, 0.07), "null"))))
for (j in 1:3) print(panels[[j]], vp = grid::viewport(layout.pos.row = j, layout.pos.col = 1))
grid::grid.text(paste("Native ranges: fish from Tedesco et al. 2017 (drainage basins), plants from WCVP (TDWG level-3 regions).",
                      "Blank river cells: thinly covered by training data, or outside the fish basin database."),
                x = 0.03, just = "left", gp = grid::gpar(col = "#666666", fontsize = 9),
                vp = grid::viewport(layout.pos.row = 4, layout.pos.col = 1))
invisible(dev.off())
cat("Figure written.\n")
