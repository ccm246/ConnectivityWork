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
  shapefiles (Nepal TAL, Kanchan_UK TAL corridors, SOKNOT, Sabah sub-projects).
  Same Steps 3-8 and 10-11 logic as the replication script, parameterized
  per landscape instead of hardcoded to South Africa. See its header comment
  for the specific per-landscape decisions (node definitions, CRS handling,
  HFP source).
- **`PAI_Calculation_Manual.md`** -- the source method manual both scripts
  implement (Part B: R Workflow).

## Prerequisites

**R packages:** `sf`, `terra`, `lwgeom`, `elevatr`, `progress`

**Julia + Circuitscape** (Step 9 in both scripts runs outside R):
1. Install Julia: https://julialang.org/downloads/
2. In a Julia session: `using Pkg; Pkg.add("Circuitscape")`

## Data this repo does NOT include

All raw and generated geospatial data is excluded (see `.gitignore`) --
it's tens of GB and either downloadable or WWF-internal. You'll need to
place it locally, matching the paths each script's header sets up
(`base_dir`, `wwf_dir`, etc. -- edit these to match your machine):

| Data | Source | Used by |
|---|---|---|
| WDPA (World Database on Protected Areas) shapefiles | https://www.protectedplanet.net/en/thematic-areas/wdpa | `PAI_replication_workflow.R` |
| Human Footprint Index (global annual, Mollweide 1km) | https://figshare.com/articles/figure/An_annual_global_terrestrial_Human_Footprint_dataset_from_2000_to_2018/16571064 | both scripts |
| WWF landscape shapefiles (Nepal TAL, Kanchan_UK, SOKNOT, Sabah) | WWF-internal -- request from project contact | `PAI_WWF_workflow.R` |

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
  `derive_study_area()` in the WWF script runs `st_make_valid()` on
  boundary geometries before unioning to handle this.
