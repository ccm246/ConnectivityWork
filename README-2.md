# PAI (Protected Area Isolation) Workflow

R + Julia pipeline for computing Protected Area Isolation (Reff, effective
resistance via Circuitscape) for a landscape, following
[Brennan et al. 2022](https://doi.org/10.1126/science.abl8974) and the
Naidoo et al. 2025 regional approximation (single-variable HFI resistance
surface, no NDVI/mixed-effects model).

## Scripts

- **`PAI_replication_workflow.R`** -- the original South Africa / WDPA
  replication run. Full method notes and known deviations from the
  published paper are documented in the header comment of the script.
- **`PAI_WWF_workflow.R`** -- generalized version for WWF landscape
  shapefiles. Currently covers Nepal_TAL (incl. Kanchan_UK + India-side TAL
  corridors), SOKNOT, PACHA, Sabah, Carpathian, three India landscapes
  (BHL, CentralIndia, WICL), KAZA, and SEKA (Sebangau Katingan Landscape,
  Central Kalimantan). Same Steps 3-8 and 10-11 logic as the
  replication script, parameterized per landscape instead of hardcoded to
  South Africa. Circuitscape nodes are always real protected areas (a
  bespoke curated PA layer where the landscape ships one, otherwise
  extracted from local WDPA data); corridor/barrier layers are burned into
  the resistance surface as low/high resistance context instead of being
  used as nodes. See its header comment for the specific per-landscape
  decisions (node sourcing, CRS handling, HFP source) and known data-quality
  caveats. Multi-year (2000-2018 every 3 years, always with corridors/all
  context): outputs land at `WWF_PAI_outputs/<landscape>/` for
  year-invariant static prep (nodes, study area, slope, corridor/barrier
  masks) and `WWF_PAI_outputs/<landscape>/<year>/` per year. Resumable --
  safe to just rerun after any interruption (including Julia's Step 9, and
  including an OS-level OOM kill), already-completed work is skipped
  automatically. Requires per-year HFP rasters at
  `hfp_by_year/hfp<year>.tif` (same figshare source as `hfp2018.tif` below).
- **`pai_wwf_workflow_2018.R`** -- single-year (2018) variant of the WWF
  script, with a `use_corridors` toggle near the top (flip it and rerun to
  produce a "with corridors" vs "without corridors" comparison for 2018;
  barriers are always applied either way, only the corridor discount is
  toggled). Outputs land at `WWF_PAI_outputs_2018_corridors/` or
  `WWF_PAI_outputs_2018_nocorridors/` depending on the toggle, so both runs
  coexist.
- **`corridor_resistance_trends.R`** -- standalone analysis on top of
  `PAI_WWF_workflow.R`'s multi-year output tree: mean underlying (pre-
  corridor-discount) HFP+slope resistance per individual corridor polygon,
  per year, from each landscape's `corridors.shp` +
  `<year>/resistance_preContext.tif`. Doesn't need Step 9/Circuitscape to
  have run. Writes `WWF_PAI_outputs/corridor_resistance_trends.csv`.
- **`PAI_Calculation_Manual.md`** -- the source method manual both scripts
  implement (Part B: R Workflow).

  * **`PAI_WWF_workflow_parallel.R`** -- annual 2000-2024 WWF landscape
  workflow used for the full multi-year analysis. It separates
  year-invariant preparation from year-specific processing so nodes, study
  areas, slope, and corridor/barrier masks are calculated once per landscape
  and reused across all years. Static and annual resistance preparation uses
  two parallel R workers; the generated Julia script then runs Circuitscape
  sequentially across landscape-year combinations. The workflow is resumable
  and skips completed preparation and Circuitscape results. Year-specific
  outputs include `resistance_preContext.tif`, the final corridor-adjusted
  resistance surface, Circuitscape configuration and results, node PAI scores,
  and maps. Outputs land at
  `WWF_PAI_outputs_all_years/<landscape>/` and
  `WWF_PAI_outputs_all_years/<landscape>/<year>/`. Requires annual HFP
  rasters at `hfp/hfp<year>.tif`.
* **`run_all_years_parallel.bat`** -- Windows batch launcher for
  `PAI_WWF_workflow_parallel.R`. Runs the parallel R preparation stage, the
  generated Julia/Circuitscape workflow, and the final R results-processing
  stage in sequence. Writes combined console output to
  `workflow_all_years_parallel.log`.
* **`PAI_WWF_corridor_comparison.R`** -- no-corridor comparison workflow
  built on the completed outputs from `PAI_WWF_workflow_parallel.R`. The
  regular multi-year workflow reduces resistance inside corridor polygons by
  90 percent, using a corridor factor of 0.1. This script constructs the
  comparison scenario from each year's existing
  `resistance_preContext.tif`, retaining barrier effects where configured but
  applying no corridor resistance reduction. It reuses the existing HFP and
  slope calculations, static masks, protected-area nodes, and node rasters,
  so only the alternative Circuitscape calculations must be run again.
  Outputs land at `WWF_PAI_outputs_all_years_nocorridors/`. Writes
  `corridor_node_score_comparison_all_years.csv` for node-level comparisons
  and `corridor_landscape_PAI_comparison_all_years.csv` for annual
  landscape-level median PAI comparisons.
* **`run_corridor_comparison.bat`** -- Windows batch launcher for
  `PAI_WWF_corridor_comparison.R`. Creates the no-corridor Circuitscape
  inputs from existing pre-context resistance rasters, runs the generated
  no-corridor Julia/Circuitscape workflow, and produces the node-level and
  landscape-level comparison tables. Writes combined console output to
  `corridor_comparison.log`.
* **`plot_corridor_PAI_comparison.R`** -- creates three landscape time-series
  plots from `corridor_landscape_PAI_comparison_all_years.csv`: current PAI
  without the corridor resistance reduction, absolute PAI change from
  applying the corridor reduction, and percent PAI change.
* **`plot_PAI_corridor_ribbons.R`** -- creates a combined time-series plot in
  which each solid landscape line is the current PAI without corridor
  resistance reduction and the same-color shaded band extends to the PAI
  obtained with reduced corridor resistance. The PAI axis is inverted so
  lower isolation and better connectivity appear toward the top of the graph.

* **`PAI_WWF_workflow_HM.R`** -- the parallel workflow driven by the Global
  Human Modification index (gHM, 2022; Theobald et al.) instead of HFP, at 300 m
  or 90 m. Usage: `Rscript PAI_WWF_workflow_HM.R <extents|prep|results|check> <90|300> <scenarios>`.
  Reads from `~/Desktop/ConnectivityWork/hm/` (`hm/300m/<global *_TYPE_*.tif>` or
  `hm/<res>m/<landscape>/<TYPE>.tif` clips; 90 m clips come from Google Earth
  Engine, bounding boxes from `extents`). Reuses nodes, study areas and corridors
  from the HFP run when present, so HFP and HM share identical PA nodes. Scenarios
  (all-threats baseline, power transforms, recombined threat classes with custom
  weights) are defined in `hm_scenarios` at the top of the script. Outputs land at
  `WWF_PAI_outputs_HM300/` and `WWF_PAI_outputs_HM90/`. See the script header.

## Prerequisites

**R packages:** `sf`, `terra`, `lwgeom`, `elevatr`, `progress` -- these link
against system GDAL/GEOS/PROJ libraries (on macOS, `brew install gdal geos
proj` before installing the R packages covers this).

**Julia + Circuitscape** (Step 9 in both scripts runs outside R):
1. Install Julia: https://julialang.org/downloads/
2. In a Julia session: `using Pkg; Pkg.add("Circuitscape")`

**Network access** -- `elevatr::get_elev_raster()` (the slope step) downloads
DEM tiles on the fly; it won't work fully offline.

## Setting up on a new machine

This repo is only the scripts (~5 files, tracked in git). Everything else --
WDPA shapefiles, HFP rasters, WWF landscape shapefiles, generated outputs --
lives locally, is gitignored, and is currently ~39 GB (`hfp/` ~19 GB,
`WDPA_Aug2026_Public_shp/` ~10 GB, the rest a few GB). `git clone` alone gets
you none of that -- you need to:

1. Copy the whole local folder (not just `git clone`) to the new machine --
   AirDrop/external drive is far more practical than cloud sync at this
   size.
2. Put it at the **same path** the scripts expect: `~/Desktop/ConnectivityWork`.
   Both scripts hardcode `base_dir <- path.expand("~/Desktop/ConnectivityWork")`
   near the top -- if the folder lands anywhere else, edit that line (and
   any other path variables near it) to match.
3. Install R + the packages above, Julia + Circuitscape.jl, and confirm
   network access for the DEM download step.

## Data this repo does NOT include

All raw and generated geospatial data is excluded (see `.gitignore`) --
it's tens of GB and either downloadable or WWF-internal. You'll need to
place it locally, matching the paths each script's header sets up
(`base_dir`, `wwf_dir`, etc. -- edit these to match your machine):

| Data | Source | Used by |
|---|---|---|
| WDPA (World Database on Protected Areas) shapefiles | https://www.protectedplanet.net/en/thematic-areas/wdpa | both scripts -- `PAI_replication_workflow.R`'s whole PA set, and `PAI_WWF_workflow.R`'s node extraction for any landscape without a bespoke PA layer (SOKNOT, Sabah, Carpathian, India, KAZA) |
| Human Footprint Index (global annual, Mollweide 1km) | https://figshare.com/articles/figure/An_annual_global_terrestrial_Human_Footprint_dataset_from_2000_to_2018/16571064 | both scripts |
| WWF landscape shapefiles (Nepal TAL, Kanchan_UK, SOKNOT, PACHA, Sabah, Carpathian, India, KAZA) | WWF-internal -- request from project contact | `PAI_WWF_workflow.R` |

## Running

1. Edit the `base_dir` (and other path variables) near the top of the
   script to match your machine.
2. Run Steps 1-8 in R to build each landscape's resistance surface,
   node rasters, and `pai_config.ini`.
3. Run Step 9 in **Julia**, not R -- see the script's own Step 9 comment
   block for exact commands. This is the slow step (a national-scale
   one-to-all Circuitscape solve can take 1-2 hours; landscape-scale runs
   are much faster).
4. Back in R, run Steps 10-11 to merge Circuitscape's results onto the
   node shapefile and produce the isolation map.

### Known gotchas (already fixed in these scripts, worth knowing about)

- Julia does not expand `~` in file paths the way R does -- any path
  handed to Julia (e.g. in a generated `.jl` script) needs to be absolute
  or run through `path.expand()` in R first.
- Some source shapefiles have invalid geometries (self-intersecting
  edges) that fail under R's s2 geometry engine during `st_union()`.
  `load_features()`/`derive_study_area()` in the WWF script run
  `st_make_valid()` before unioning/using geometries to handle this.
- A shapefile can have records with corrupted per-record geometry-type
  headers that GDAL doesn't surface at `st_read()` time -- only later, when
  a call that reprojects/revalidates the whole object in one batch (e.g.
  `st_transform()` + `st_make_valid()` together) triggers GDAL to recheck
  its accumulated internal error state (hit on Carpathian's
  `CG_enetwork_final_clip.shp`, 148 of 1439 records). `load_features()`
  falls back to `chunked_read_transform()`, which re-queries the file in
  smaller batches via fresh OGR SQL `LIMIT`/`OFFSET` reads -- this sidesteps
  whatever batched-processing state trips the failure and recovers records
  a single full-object read+reproject can't.
- `st_minimum_rotated_rectangle()` "does not work correctly for
  longitude/latitude data" (GDAL's own warning) and can produce a
  malformed/undersized envelope on scattered geographic-CRS input --
  confirmed on India_CentralIndia's 27 scattered corridor polygons, where
  it caused the WDPA node-discovery query to miss real, obviously-relevant
  PAs. `derive_study_area()`/`derive_wdpa_query_area()`'s no-boundary
  fallback uses a plain bbox instead.
- **The local WDPA copy has very sparse coverage for India specifically**
  -- confirmed only 63 polygon + 27 point records nationwide (`ISO3='IND'`)
  vs. 1,729 polygon records for South Africa alone in the same dataset.
  None of the reserves India's own corridor files name (Kanha, Pench,
  Bandhavgarh, Satpura) appear in it at all. This matches a well-documented
  real-world restriction: India does not share precise protected-area
  boundaries in the public WDPA release. The India_BHL/India_CentralIndia/
  India_WICL landscapes in `PAI_WWF_workflow.R` run, but their discovered
  node sets aren't trustworthy until a proper India PA boundary source
  (e.g. WII/MoEFCC data) is substituted -- unresolved as of 2026-08-25.
