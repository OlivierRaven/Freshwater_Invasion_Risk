# Is invasional meltdown real? A global test of facilitation among freshwater invaders

Invasional meltdown is the idea that non-native species help each other establish
(Simberloff & Von Holle 1999). Almost all evidence for it comes from single sites.
This project tests it globally for freshwater invaders: **409 species** (227 fish,
68 aquatic plants, 114 molluscs and crustaceans), modelled at river-network
resolution, with:

- native / non-native status per place for every species;
- canal links between river systems;
- the full GBIF record set (28.7 million records);
- tests that hold recording effort and introduction pressure fixed.

## What the analysis does

1. **Species pool.** SInAS (Seebens et al. 2020) freshwater aliens with ≥5,000 GBIF
   records, plus molluscs and crustaceans with ≥250. Marine and terrestrial species
   are dropped after a WoRMS habitat check.
2. **Environment.** DynQual monthly water temperature and flow 1985–2014 (Jones et
   al. 2023) and HydroATLAS river attributes, on a 5-arcmin river/lake domain.
3. **Species distribution models.** biomod2 GLM + random forest per species. Fits:
   - v2: the main fit;
   - v3: with a recording-effort covariate;
   - v4: pre-2015 records only, for the retrospective test.
4. **Status per place.** Six categories (native, uncertain, native river system,
   non-native reachable by corridor, non-native other, no information). Sources:
   - fish: Tedesco et al. 2017 + IUCN;
   - plants: WCVP;
   - invertebrates: IUCN + literature-coded native regions;
   - hand corrections, each with a source.

   The unit is the river system (HydroBASINS); canals and water transfers count as
   human introduction routes.
5. **Corridors.** OpenStreetMap canals (via Overture Maps) and hand-coded links,
   checked against Global Dam Watch and the literature.
6. **Meltdown tests.**
   - Co-occurrence beyond effort and pressure.
   - Arrivals after 2015 against invaders already present.
   - Documented facilitation pairs against matched placebo species.
   - Which partner arrived first.
7. **Retrospective validation.** Did the places flagged as "primed" in 2015 receive
   the species afterwards?

The logbook of every decision and result is [`CLAUDE.md`](CLAUDE.md). All
computation is in [`analysis.qmd`](analysis.qmd).

## Interactive species map

**Open the map: <https://olivierraven.github.io/Freshwater_Invasion_Risk/>**
(work in progress; preliminary, unpublished results that may change).

`outputs/interactive/species_map.html` shows every species' records with their
status, the sub-catchments and river systems they fall in, canals, water transfers
and dams. Search by name, or open a species directly with `#Genus species`.

The page is not stored on `main`. It is generated, and with its per-species
data files (`species_map_data/`, about 130 MB) it is too large for normal
version control. Step `species_map` in `analysis.qmd` rebuilds it. The online
copy lives on the `gh-pages` branch, a single commit that is replaced on each
update, so its size never piles up in the history. The page needs an internet
connection for the map tiles.

## Reproducing this project

1. Install [Quarto](https://quarto.org) and R (≥ 4.3), plus the
   [DuckDB](https://duckdb.org) command-line tool with the spatial extension (we used 2.0.1).
2. Restore the package environment:
   ```r
   install.packages("renv")
   renv::restore()
   ```
3. Most raw data live outside the repository, on an external drive (`data_root` in
   the setup chunk of `analysis.qmd`). The notebook records each source, its version
   and checksum where one exists.
4. Long steps are wrapped in `run_if_needed()`: a step reruns only when its code,
   settings or inputs change. Fingerprints are kept in `data/derived/.stamps/`.
   Render with `quarto render analysis.qmd`.

The full GBIF occurrence download is doi:[10.15468/dl.b4xaxy](https://doi.org/10.15468/dl.b4xaxy).
A GBIF account is needed only to request a new download. Credentials go in
`~/.Renviron` (`GBIF_USER`, `GBIF_PWD`, `GBIF_EMAIL`), never in the project.

## File structure

```
.
├── analysis.qmd        # all data processing, models and tests (run_if_needed steps)
├── index.qmd           # manuscript (reads outputs only)
├── CLAUDE.md           # project logbook: every decision, check and result, dated
├── data/
│   ├── manual/          # hand-made inputs, one source per row (corrections, corridors, pairs)
│   └── derived/         # tables written by analysis.qmd
├── outputs/
│   ├── figures/         # figures written by analysis.qmd
│   └── interactive/     # species map (generated, not tracked)
├── templates/           # page code of the species map
├── scripts/             # unattended SDM batch runners (read their code from analysis.qmd)
├── references/          # bibliography and citation style
└── renv.lock            # package versions
```

## Data and terms

- **GBIF** records: cite the download DOI above.
- **IUCN Red List** spatial data: used for aggregated, derived status labels only.
  No IUCN range data are stored in or distributed from this repository.
- **OpenStreetMap**: © OpenStreetMap contributors, ODbL.
- **Other sources**: HydroSHEDS/HydroATLAS, Global Dam Watch, Tedesco et al. 2017,
  WCVP and DynQual, under their own licences. They are cited where used in
  `analysis.qmd`.

## Status

Analysis in progress (December 2026): status per place, corridors and the first
meltdown tests are done; the pre-2015 refit and the retrospective validation are
running. No manuscript or DOI yet.

## License

To be decided (e.g. CC BY 4.0 for text and figures, MIT for code).
