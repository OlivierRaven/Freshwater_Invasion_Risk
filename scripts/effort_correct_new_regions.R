# Sampling-effort correction for the "new regions after the cutoff" measure
# from scripts/check_temporal_depth.R (CLAUDE.md Section 10, 2026-12-16).
#
# Problem: a GADM level-1 region (state/province) with a species' first GBIF
# record after the cutoff is not necessarily new spread. It may only mean
# nobody recorded freshwater species there before (e.g. the post-2015
# citizen-science boom).
#
# Correction (target-group logic, as in target-group background sampling):
# a region counts as newly invaded only if
#   (1) it was already well sampled for the species' taxon group before the
#       cutoff: at least `effort_min` GBIF records of the group's study
#       species (the 351 SDM species, all records with coordinates) before
#       the cutoff, so the species' absence then means something; and
#   (2) the species has at least `post_min` records there after the cutoff,
#       so a single stray or misidentified record does not count.
# effort_min is varied (50 / 100 / 500) as a sensitivity check.
#
# Input:  data/derived/temporal_depth_gbif_cache.rds (from check_temporal_depth.R)
# Output: data/derived/temporal_depth_effort_corrected.csv     (per species)
#         data/derived/temporal_depth_effort_summary.csv       (per group)
#         data/derived/target_group_effort_gadm1.csv           (effort per region)
#
# Run: Rscript scripts/effort_correct_new_regions.R  (~1 min, ~10 API calls)

suppressPackageStartupMessages({
  library(jsonlite); library(dplyr); library(readr); library(purrr); library(tidyr)
})

cutoffs <- c(2015, 2018)
effort_levels <- c(50, 100, 500)
effort_main <- 100
post_min <- 2

species <- read_csv("data/derived/bulk_353_species_target_list.csv", show_col_types = FALSE)
cache <- readRDS("data/derived/temporal_depth_gbif_cache.rds")
genera <- species$species_requested[!grepl(" ", species$species_requested)]

# ---- Target-group effort per GADM-1 region, before each cutoff ----
# One query per taxon group: GBIF ORs repeated taxonKey parameters. All 351
# keys are used for effort (genus-level records are still real freshwater
# survey effort), even though the 7 genera are dropped as study species.
effort_path <- "data/derived/target_group_effort_gadm1.csv"
gbif_region_facet <- function(keys, year, attempts = 4) {
  url <- paste0(
    "https://api.gbif.org/v1/occurrence/search?",
    paste0("taxonKey=", keys, collapse = "&"),
    "&hasCoordinate=true&hasGeospatialIssue=false&limit=0",
    "&facet=gadmLevel1Gid&facetLimit=10000&year=", year
  )
  for (i in seq_len(attempts)) {
    res <- tryCatch(fromJSON(url), error = function(e) NULL)
    if (!is.null(res)) return(as_tibble(res$facets$counts[[1]]))
    Sys.sleep(2^i)
  }
  stop("GBIF query failed for ", length(keys), " keys, year ", year)
}

if (!file.exists(effort_path)) {
  effort <- expand_grid(taxon_group = unique(species$taxon_group), cutoff = cutoffs) |>
    pmap_dfr(function(taxon_group, cutoff) {
      keys <- species$usageKey[species$taxon_group == taxon_group]
      # GBIF returns 400 for more than ~100 taxonKeys in one URL (231 failed,
      # 100 worked), so query in chunks and add up. The species are disjoint,
      # so the sums are exact.
      split(keys, ceiling(seq_along(keys) / 100)) |>
        map_dfr(~ gbif_region_facet(.x, paste0("1900,", cutoff - 1))) |>
        group_by(region = name) |>
        summarise(effort_pre = sum(count), .groups = "drop") |>
        mutate(taxon_group, cutoff, .before = 1)
    })
  write_csv(effort, effort_path)
}
effort <- read_csv(effort_path, show_col_types = FALSE)

# ---- Corrected new-region counts per species ----
corrected <- species |>
  filter(!species_requested %in% genera) |>
  pmap_dfr(function(usageKey, species_requested, taxon_group) {
    x <- cache[[as.character(usageKey)]]
    map_dfr(cutoffs, function(cy) {
      pre  <- x$regions[[paste0("pre_", cy)]]
      post <- x$regions[[paste0("post_", cy)]]
      new  <- post |> filter(!name %in% pre$name)
      eff  <- effort |> filter(taxon_group == !!taxon_group, cutoff == cy)
      new  <- new |> left_join(eff |> select(region, effort_pre), by = c("name" = "region")) |>
        mutate(effort_pre = coalesce(effort_pre, 0L))
      row <- tibble(species_requested, taxon_group, cutoff = cy,
                    regions_pre = nrow(pre), regions_new_raw = nrow(new),
                    regions_new_min2 = sum(new$count >= post_min))
      for (e in effort_levels) {
        row[[paste0("regions_new_eff", e)]] <- sum(new$count >= post_min & new$effort_pre >= e)
      }
      # New regions where the group itself was barely recorded before the cutoff,
      # i.e. probably sampling growth rather than spread.
      row$regions_new_unsampled <- sum(new$effort_pre < effort_main)
      row
    })
  })
write_csv(corrected, "data/derived/temporal_depth_effort_corrected.csv")

# ---- Summary: species usable for the validation (>= 5 corrected new regions) ----
usable_n <- 5
summ <- corrected |>
  group_by(cutoff, taxon_group) |>
  summarise(
    n_species = n(),
    usable_raw = sum(regions_new_raw >= usable_n),
    usable_eff50 = sum(regions_new_eff50 >= usable_n),
    usable_eff100 = sum(regions_new_eff100 >= usable_n),
    usable_eff500 = sum(regions_new_eff500 >= usable_n),
    median_new_raw = median(regions_new_raw),
    median_new_eff100 = median(regions_new_eff100),
    share_new_unsampled = round(sum(regions_new_unsampled) / max(1, sum(regions_new_raw)), 2),
    .groups = "drop"
  )
summ <- bind_rows(summ, corrected |> group_by(cutoff) |>
  summarise(taxon_group = "ALL", n_species = n(),
            usable_raw = sum(regions_new_raw >= usable_n),
            usable_eff50 = sum(regions_new_eff50 >= usable_n),
            usable_eff100 = sum(regions_new_eff100 >= usable_n),
            usable_eff500 = sum(regions_new_eff500 >= usable_n),
            median_new_raw = median(regions_new_raw),
            median_new_eff100 = median(regions_new_eff100),
            share_new_unsampled = round(sum(regions_new_unsampled) / max(1, sum(regions_new_raw)), 2),
            .groups = "drop")) |>
  arrange(cutoff, taxon_group == "ALL", taxon_group)
write_csv(summ, "data/derived/temporal_depth_effort_summary.csv")
print(summ, width = Inf)
