# Temporal-depth check for the retrospective validation (CLAUDE.md Section 6
# step 5a, Section 11 action 6).
#
# Question: for each of the 351 species, is there enough data before AND after
# a historical cutoff (2015 or 2018) to fit on the "before" data and test on
# the "after" data?
#
# Why not use our own occurrence table: bulk_353_gbif_occurrences_clean.csv
# is a capped sample (1,000-5,000 records per species via occ_search, which
# returns the newest records first), so it under-counts older records. GBIF
# facet queries count the full record set instead, without downloading it.
#
# Two sources:
#   1. GBIF (all records with coordinates and no geospatial issue):
#      - records per year
#      - GADM level-1 regions (states/provinces) with records before the
#        cutoff, and those first recorded after it ("new regions") = spread
#        we could try to predict. Includes native-range survey gaps, so it
#        is an upper bound on real invasion spread.
#   2. SInAS v2.5 (curated alien status): regions with an alien first record
#      (eventDate) after the cutoff. SInAS ends in 2021, so the post window
#      is short.
#
# Output: data/derived/temporal_depth_by_species.csv
#         data/derived/temporal_depth_summary.csv
#
# Run: Rscript scripts/check_temporal_depth.R  (about 10-15 min, ~1,750 API calls)

suppressPackageStartupMessages({
  library(jsonlite); library(dplyr); library(readr); library(purrr); library(tidyr)
})

cutoffs <- c(2015, 2018)
species <- read_csv("data/derived/bulk_353_species_target_list.csv", show_col_types = FALSE)
out_path <- "data/derived/temporal_depth_by_species.csv"
cache_path <- "data/derived/temporal_depth_gbif_cache.rds"

gbif_facet <- function(key, facet, year = NULL, attempts = 4) {
  url <- paste0(
    "https://api.gbif.org/v1/occurrence/search?taxonKey=", key,
    "&hasCoordinate=true&hasGeospatialIssue=false&limit=0",
    "&facet=", facet, "&facetLimit=5000",
    if (!is.null(year)) paste0("&year=", year) else ""
  )
  for (i in seq_len(attempts)) {
    res <- tryCatch(fromJSON(url), error = function(e) NULL)
    if (!is.null(res)) {
      counts <- res$facets$counts[[1]]
      if (is.null(counts) || length(counts) == 0) return(tibble(name = character(), count = integer()))
      return(as_tibble(counts))
    }
    Sys.sleep(2^i)
  }
  stop("GBIF query failed: ", url)
}

# Cache per species so an interrupted run resumes where it stopped.
cache <- if (file.exists(cache_path)) readRDS(cache_path) else list()

for (i in seq_len(nrow(species))) {
  key <- as.character(species$usageKey[i])
  if (!is.null(cache[[key]])) next
  years <- gbif_facet(key, "year")
  regions <- list()
  for (cy in cutoffs) {
    regions[[paste0("pre_", cy)]]  <- gbif_facet(key, "gadmLevel1Gid", paste0("1900,", cy - 1))
    regions[[paste0("post_", cy)]] <- gbif_facet(key, "gadmLevel1Gid", paste0(cy, ",2026"))
  }
  cache[[key]] <- list(years = years, regions = regions)
  if (i %% 25 == 0) { saveRDS(cache, cache_path); message(i, "/", nrow(species)) }
  Sys.sleep(0.2)
}
saveRDS(cache, cache_path)

# ---- GBIF summary per species ----
gbif_summary <- map_dfr(seq_len(nrow(species)), function(i) {
  key <- as.character(species$usageKey[i]); x <- cache[[key]]
  yr <- x$years |> mutate(year = as.integer(name))
  row <- tibble(usageKey = species$usageKey[i])
  for (cy in cutoffs) {
    pre_r  <- x$regions[[paste0("pre_", cy)]]$name
    post_r <- x$regions[[paste0("post_", cy)]]$name
    row[[paste0("n_pre_", cy)]]  <- sum(yr$count[yr$year < cy])
    row[[paste0("n_post_", cy)]] <- sum(yr$count[yr$year >= cy])
    row[[paste0("regions_pre_", cy)]]  <- length(pre_r)
    row[[paste0("regions_new_", cy)]]  <- length(setdiff(post_r, pre_r))
    # New regions in countries that already had records before the cutoff
    # (range filling) vs. in countries with no earlier record (a jump).
    new_r <- setdiff(post_r, pre_r)
    row[[paste0("countries_new_", cy)]] <- length(setdiff(unique(sub("\\..*", "", new_r)),
                                                          unique(sub("\\..*", "", pre_r))))
  }
  row
})

# ---- SInAS: alien regions first recorded after each cutoff ----
# Space-separated despite the .csv name; fread detects the separator.
sinas <- data.table::fread("data/raw/sinas/SInAS_AlienSpeciesDB_2.5.csv",
                           select = c("Taxon", "Location", "eventDate")) |>
  as_tibble() |>
  filter(Taxon %in% species$species_requested) |>
  distinct(Taxon, Location, .keep_all = TRUE)
sinas_summary <- sinas |>
  group_by(species_requested = Taxon) |>
  summarise(
    sinas_alien_regions = n(),
    sinas_dated = sum(!is.na(eventDate)),
    sinas_new_2015 = sum(eventDate >= 2015, na.rm = TRUE),
    sinas_new_2018 = sum(eventDate >= 2018, na.rm = TRUE),
    .groups = "drop"
  )

result <- species |>
  left_join(gbif_summary, by = "usageKey") |>
  left_join(sinas_summary, by = "species_requested") |>
  mutate(across(starts_with("sinas_"), ~ coalesce(.x, 0L)))
write_csv(result, out_path)

# ---- Feasibility summary ----
# A species is "usable" for a cutoff if it has enough records before the cutoff
# to fit an SDM (>= 500, our own screening threshold, roughly 100+ after
# thinning) AND shows spread after it (>= 5 new GADM-1 regions) to test against.
summ <- map_dfr(cutoffs, function(cy) {
  r <- result |>
    mutate(fit_ok = .data[[paste0("n_pre_", cy)]] >= 500,
           spread = .data[[paste0("regions_new_", cy)]] >= 5,
           usable = fit_ok & spread)
  r |>
    group_by(taxon_group) |>
    summarise(n_species = n(), fit_ok = sum(fit_ok), spread = sum(spread), usable = sum(usable),
              median_n_pre = median(.data[[paste0("n_pre_", cy)]]),
              median_n_post = median(.data[[paste0("n_post_", cy)]]),
              median_regions_new = median(.data[[paste0("regions_new_", cy)]]),
              median_countries_new = median(.data[[paste0("countries_new_", cy)]]),
              total_sinas_new = sum(.data[[paste0("sinas_new_", cy)]]),
              .groups = "drop") |>
    bind_rows(r |> summarise(taxon_group = "ALL", n_species = n(), fit_ok = sum(fit_ok),
                             spread = sum(spread), usable = sum(usable),
                             median_n_pre = median(.data[[paste0("n_pre_", cy)]]),
                             median_n_post = median(.data[[paste0("n_post_", cy)]]),
                             median_regions_new = median(.data[[paste0("regions_new_", cy)]]),
                             median_countries_new = median(.data[[paste0("countries_new_", cy)]]),
                             total_sinas_new = sum(.data[[paste0("sinas_new_", cy)]]))) |>
    mutate(cutoff = cy, .before = 1)
})
write_csv(summ, "data/derived/temporal_depth_summary.csv")
print(summ, width = Inf)
