##############################################################################
# PAI workflow -- generalized for WWF landscape shapefiles (Nepal, SOKNOT,
# Sabah), adapted from PAI_replication_workflow.R (the South Africa/WDPA run).
#
# READ THIS BLOCK BEFORE RUNNING -----------------------------------------
#
# WHY THIS IS A SEPARATE SCRIPT: none of the WWF_shapefiles data has a WDPA
# schema (no SITE_ID/STATUS/DESIG_ENG/REP_AREA), each landscape is a bespoke
# bundle of differently-named files, and several files are in different CRSs
# even within the same landscape (Sabah alone mixes WGS84, Pseudo-Mercator,
# UTM 50N, and Timbalai 1948/RSO Borneo). Steps 0-2 of the original script
# (WDPA unzip + best-practice filtering) don't apply at all here. Steps 3-8
# and 10-11 (resistance surface, slope, rasterize nodes, Circuitscape export,
# results processing, mapping) reuse the same logic, just parameterized per
# landscape instead of hardcoded to South Africa.
#
# DECISIONS MADE (confirmed with you before writing this):
#   1) Sabah is run as separate per-project landscapes, not one combined
#      landscape, since its 6 corridor shapefiles aren't one contiguous area.
#   2) Nodes = the named corridor/PA polygons themselves (not centroids of a
#      WDPA-style PA layer, since none exists here). For Nepal, that means
#      the two PA-like layers (tal_pas2026_dd + tal_india_pas); corridors
#      there are treated as context, not separate nodes, to stay closest to
#      the original "isolation between protected areas" concept -- flag this
#      to me if you intended corridors as nodes too, it's a one-line change.
#      For SOKNOT, the corridor network IS the only named layer, so it's
#      used directly as nodes.
#   3) SD Guthrie Corridor 1 (1 feature) + 2 (2 features) are combined into
#      one "SD Guthrie" landscape (3 nodes) since they're clearly two parts
#      of the same named corridor.
#   4) Sabah Softwoods Corridor (1 feature) and KLK Bukit Tabin (1 feature)
#      are merged into one landscape (2 nodes) per your choice -- Circuit-
#      scape needs >=2 nodes to compute isolation between anything.
#
# HFP DATA: the local ~/Desktop/ConnectivityWork/hfp/2020 100m tile mosaic
# used for South Africa does NOT cover Nepal, SOKNOT, or Sabah -- checked all
# 819 tiles directly, zero intersect any of the three regions (it's a partial
# regional download, not truly global, despite spanning several continents).
# These three landscapes instead use ~/Desktop/ConnectivityWork/hfp2018.tif,
# the figshare global annual HFP product (Mollweide, 1km resolution, confirmed
# extent -180/180 lon, -65/90 lat -- genuinely global). This is coarser than
# South Africa's 100m local data but is the manual's actual documented source
# and is what the paper itself is built on, so if anything this is a closer
# match to the original method than the South Africa run's substitute data.
#
# RESOLUTION: RESAMPLE_COARSE is OFF (native ~100m) by default for all these
# landscapes, unlike the South Africa run -- these are landscape-scale
# extents, not country-wide, so the 9.6M-node memory problem from that run
# is unlikely to recur. Check the node count Circuitscape reports when you
# run Step 9; if it's impractical, set resample_fact for that landscape's
# config below (see South Africa's RESAMPLE_FACT = 25 for reference).
##############################################################################

## ---- Packages --------------------------------------------------------
library(sf)
library(terra)
library(lwgeom)
library(elevatr)
library(progress)

terraOptions(memfrac = 0.3)  # same 8GB-RAM safety margin as the South Africa run

## ---- Global paths ------------------------------------------------------
base_dir <- path.expand("~/Desktop/ConnectivityWork")
wwf_dir  <- file.path(base_dir, "WWF_shapefiles")
sabah_extracted_dir <- file.path(wwf_dir, "Sabah_extracted")  # extracted from the .ppkx
hfp_global_path <- file.path(base_dir, "hfp2018.tif")  # global 1km mosaic, NOT the SA-only hfp/2020 tiles
out_root <- file.path(base_dir, "WWF_PAI_outputs")
dir.create(out_root, showWarnings = FALSE)

##############################################################################
## Helper functions (reused across all landscapes)
##############################################################################

# Reads one or more shapefiles, keeps only geometry + a chosen name field,
# reprojects everything to WGS84, combines into one node set with a fresh
# sequential PA_ID (same role as WDPA PA_ID in the original script).
load_nodes <- function(file_specs) {
  parts <- lapply(file_specs, function(spec) {
    x <- st_read(spec$path, quiet = TRUE)
    x <- st_transform(x, 4326)
    if (!is.null(spec$name_field) && spec$name_field %in% names(x)) {
      node_name <- as.character(x[[spec$name_field]])
    } else {
      node_name <- paste0(tools::file_path_sans_ext(basename(spec$path)), "_", seq_len(nrow(x)))
    }
    st_sf(node_name = node_name, source_file = basename(spec$path), geometry = st_geometry(x))
  })
  nodes <- do.call(rbind, parts)
  nodes$PA_ID <- seq_len(nrow(nodes))
  nodes
}

# Study area: either buffer a given landscape boundary directly, or (if no
# boundary file exists) derive one the same way Step 1 of the original
# script did -- minimum rotated rectangle around the union of nodes, then
# buffer. Matches PAI_Calculation_Manual.md Step 1 either way.
derive_study_area <- function(nodes, boundary_path = NULL, buffer_m = 50000) {
  if (!is.null(boundary_path)) {
    # boundary_path may be one or several files (e.g. a merged landscape
    # spanning multiple named boundary shapefiles) -- read and union all.
    boundary_geoms <- lapply(boundary_path, function(p) {
      st_geometry(st_make_valid(st_transform(st_read(p, quiet = TRUE), 4326)))
    })
    base_geom <- st_union(do.call(c, boundary_geoms))
  } else {
    base_geom <- st_minimum_rotated_rectangle(st_union(st_geometry(nodes)))
  }
  # CAVEAT (inherited from the original script): geographic coordinates, so
  # this buffer distance is approximate. Project to a local UTM/equal-
  # distance CRS first if precise buffer distance matters for your landscape.
  study_area <- st_buffer(base_geom, dist = buffer_m, endCapStyle = "FLAT")
  st_sf(geometry = study_area)
}

# Steps 3-6 from the original script: HFP mosaic -> permeability -> resistance
# -> slope adjustment -> optional coarsening. Parameterized by study area and
# an optional aggregation factor instead of hardcoded to South Africa.
build_resistance_surface <- function(study_area_sf, out_dir, resample_fact = NULL) {
  study_area_vect <- vect(study_area_sf)

  # Single global 1km GeoTIFF (Mollweide), not a tile mosaic -- rast() opens
  # it lazily (disk-backed), so crop() below only reads the small windowed
  # portion needed for this landscape, not the full 2.36GB file.
  hfp_global <- rast(hfp_global_path)
  hfp_clip <- crop(hfp_global, project(study_area_vect, crs(hfp_global))) |>
    mask(project(study_area_vect, crs(hfp_global)))
  hfp_clip <- project(hfp_clip, "EPSG:4326")

  study_area_bbox <- st_bbox(study_area_sf)
  loc_df <- data.frame(x = c(study_area_bbox["xmin"], study_area_bbox["xmax"]),
                        y = c(study_area_bbox["ymin"], study_area_bbox["ymax"]))
  dem <- get_elev_raster(locations = loc_df, prj = st_crs(study_area_sf)$wkt, z = 9, clip = "bbox")
  dem <- rast(dem)
  slope <- terrain(dem, v = "slope", unit = "degrees")
  slope_clip <- crop(slope, study_area_vect) |> mask(study_area_vect)
  slope_resampled <- resample(slope_clip, hfp_clip, method = "bilinear")

  # *** Same caveat as the original script: single-variable HFI power-law
  # shortcut, not the paper's full HFI+NDVI mixed-effects model. ***
  # hfp_min/hfp_max must come from hfp_adj (post zero-substitution), not the
  # raw clip -- a genuine 0 in the raw data makes hfp_min^(-0.014) = Inf,
  # which collapses permeability (and hence resistance_final) to a flat
  # constant with no error. Hit this with PACHA's real zero-HFP pixels.
  hfp_adj <- app(hfp_clip, fun = function(x) ifelse(x == 0, 0.1, x))
  hfp_min <- global(hfp_adj, "min", na.rm = TRUE)[1, 1]
  hfp_max <- global(hfp_adj, "max", na.rm = TRUE)[1, 1]
  permeability <- app(hfp_adj, fun = function(x) {
    (x^(-0.014) - hfp_max^(-0.014)) / (hfp_min^(-0.014) - hfp_max^(-0.014))
  })
  resistance_raw <- 1 - permeability
  resistance_noZero <- app(resistance_raw, fun = function(x) ifelse(x == 0, 0.0001, x))

  slope_max <- global(slope_resampled, "max", na.rm = TRUE)[1, 1]
  resistance_slopeAdj <- resistance_noZero^(1 - (slope_resampled / slope_max))

  if (!is.null(resample_fact)) {
    resistance_final <- project(resistance_slopeAdj, "ESRI:54009")
    resistance_final <- aggregate(resistance_final, fact = resample_fact, fun = "mean")
  } else {
    resistance_final <- resistance_slopeAdj
  }

  writeRaster(resistance_final, file.path(out_dir, "resistance_final.tif"), overwrite = TRUE)
  resistance_final
}

# Step 7: rasterize node polygons onto the resistance grid. Includes the CRS
# fix from the South Africa run -- rasterize() does not reproject its inputs,
# so if resample_fact reprojected resistance_final to Mollweide, nodes must
# be reprojected to match before rasterizing, or you silently get an all-NA
# raster with no error.
rasterize_nodes <- function(nodes, resistance_final, out_dir) {
  nodes_pts <- st_point_on_surface(nodes)
  nodes_pts_for_raster <- project(vect(nodes_pts), crs(resistance_final))
  pa_raster <- rasterize(nodes_pts_for_raster, resistance_final, field = "PA_ID")
  writeRaster(pa_raster, file.path(out_dir, "pa_centroids.tif"), overwrite = TRUE)
  st_write(nodes_pts, file.path(out_dir, "nodes.shp"), delete_layer = TRUE, quiet = TRUE)
  write.csv(st_drop_geometry(nodes_pts), file.path(out_dir, "PA_ID_lookup.csv"), row.names = FALSE)
  pa_raster
}

# Steps 8-9 setup: export ASCII grids + write the Circuitscape ini. Does NOT
# run Julia -- see run_all_circuitscape.jl (written below) for that, which
# loops over every landscape's ini file in one Julia session and explicitly
# captures + saves each result (avoiding the `ans`-gets-cleared problem from
# the South Africa run).
export_circuitscape <- function(resistance_final, pa_raster, out_dir) {
  writeRaster(resistance_final, file.path(out_dir, "resistance.asc"), filetype = "AAIGrid",
              overwrite = TRUE, NAflag = -9999)
  writeRaster(pa_raster, file.path(out_dir, "pa_centroids.asc"), filetype = "AAIGrid",
              overwrite = TRUE, NAflag = -9999)
  stopifnot(identical(dim(resistance_final), dim(pa_raster)))

  ini_content <- sprintf('
[Circuitscape mode]
data_type = raster
scenario = one-to-all

[Habitat raster or graph]
habitat_file = %s/resistance.asc
habitat_map_is_resistances = True

[Short circuit regions (aka polygons)]
point_file = %s/pa_centroids.asc

[Output options]
write_cur_maps = False
output_file = %s/pai_results
', out_dir, out_dir, out_dir)
  writeLines(ini_content, file.path(out_dir, "pai_config.ini"))
}

# Prep pipeline for one landscape: Steps 1-8. Returns the node set (needed
# later for Step 10/11) and writes everything else to out_dir.
prep_landscape <- function(cfg) {
  message("=== Prepping landscape: ", cfg$name, " ===")
  out_dir <- file.path(out_root, cfg$name)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  nodes <- load_nodes(cfg$node_files)
  message(nrow(nodes), " nodes loaded for ", cfg$name)
  if (nrow(nodes) < 2) {
    stop(cfg$name, ": only ", nrow(nodes), " node(s) -- Circuitscape needs at least 2 to compute isolation.")
  }

  study_area <- derive_study_area(nodes, cfg$boundary_file, cfg$buffer_m %||% 50000)
  st_write(study_area, file.path(out_dir, "study_area.shp"), delete_layer = TRUE, quiet = TRUE)

  resistance_final <- build_resistance_surface(study_area, out_dir, cfg$resample_fact)
  pa_raster <- rasterize_nodes(nodes, resistance_final, out_dir)
  export_circuitscape(resistance_final, pa_raster, out_dir)

  message(cfg$name, " ready. Circuitscape ini at: ", file.path(out_dir, "pai_config.ini"))
  invisible(nodes)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

##############################################################################
## Landscape configs
##############################################################################
nepal_dir <- file.path(wwf_dir, "Nepal polygons")
soknot_dir <- file.path(wwf_dir, "SOKNOT CORRIDOR NETWORK and Geoscope")
kanchan_dir <- file.path(wwf_dir, "Kanchan_UK")
pacha_dir <- file.path(wwf_dir, "PACHA corridor prioritization")

landscapes <- list(
  # Kanchan_UK's 13 TAL corridors (final_tal_13corrid_may2026_dd.shp, NAME_
  # field) are pooled in here as nodes alongside the PAs -- same landscape
  # (Nepal TAL), per your call to run them together rather than as separate
  # PA-isolation vs. corridor-isolation results.
  Nepal_TAL = list(
    name = "Nepal_TAL",
    node_files = list(
      list(path = file.path(nepal_dir, "tal_pas2026_dd.shp"), name_field = "PAS_NAME"),
      list(path = file.path(nepal_dir, "tal_india_pas.shp"), name_field = "TMU_NAME"),
      list(path = file.path(kanchan_dir, "final_tal_13corrid_may2026_dd.shp"), name_field = "NAME_")
    ),
    boundary_file = file.path(nepal_dir, "talb_dd.shp"),
    buffer_m = 50000,
    resample_fact = NULL
  ),
  SOKNOT = list(
    name = "SOKNOT",
    node_files = list(
      list(path = file.path(soknot_dir, "SOKNOT CORRIDOR NETWORK.shp"), name_field = "Corridor")
    ),
    boundary_file = file.path(soknot_dir, "SOKNOT BOUNDARY.shp"),
    buffer_m = 50000,
    resample_fact = NULL
  ),
  # Corridors are nodes here (same pattern as SOKNOT/Kanchan_UK), not the 59
  # core habitat patches the corridors connect. corridorID values (e.g.
  # "1_13") reference the pair of core-patch IDs each corridor links --
  # prioritization_core_areas.shp has those patches, but a corrupted record
  # (see boundary_file note below) means it isn't used. Source CRS is South
  # America Albers Equal Area Conic, reprojected to WGS84 by
  # load_nodes()/derive_study_area() like every other landscape.
  PACHA = list(
    name = "PACHA",
    node_files = list(
      list(path = file.path(pacha_dir, "extracted", "PACHA_corridors_with_scores.shp"), name_field = "corridorID")
    ),
    boundary_file = NULL,  # prioritization_core_areas.shp has a corrupted record
                            # (invalid geometry type code on its last feature) --
                            # falls back to deriving the study area from node union,
                            # same as the Sabah sub-projects below.
    buffer_m = 50000,
    resample_fact = NULL
  ),
  # All three former sub-projects (Begahak, SD Guthrie, Softwoods/KLK) pooled
  # into one connected Sabah landscape per your call, rather than run
  # separately. Boundary is the union of the two relevant named landscape
  # boundaries (Tawau-Kunak + Tabin, adjacent to each other) -- NOT
  # Sabah_extracted/sabah_boundary/"sabah boundary.shp", which is the entire
  # Malaysian state (~74,000 km^2) and would massively over-extend the study
  # area beyond these specific corridors.
  Sabah = list(
    name = "Sabah",
    node_files = list(
      list(path = file.path(sabah_extracted_dir, "begahak_ecological_corridor", "Begahak Ecological Corridor.shp"), name_field = NULL),
      list(path = file.path(sabah_extracted_dir, "sd_guthrie_corridors", "SD Guthrie Corridor 1.shp"), name_field = NULL),
      list(path = file.path(sabah_extracted_dir, "sd_guthrie_corridors", "SD Guthrie Corridor 2.shp"), name_field = "RV_NAME"),
      list(path = file.path(sabah_extracted_dir, "sabah_softwoods_corridor", "Sabah Softwoods Corridor.shp"), name_field = NULL),
      list(path = file.path(sabah_extracted_dir, "klk_bukit_tabin", "KLK_Bukit Tabin.shp"), name_field = NULL)
    ),
    boundary_file = c(
      file.path(sabah_extracted_dir, "landscape_boundaries", "Tawau-Kunak landscape.shp"),
      file.path(sabah_extracted_dir, "landscape_boundaries", "Tabin landscape.shp")
    ),
    buffer_m = 50000,
    resample_fact = NULL
  )
)

##############################################################################
## Run Steps 1-8 for every landscape
##############################################################################
node_sets <- list()
for (cfg in landscapes) {
  node_sets[[cfg$name]] <- tryCatch(
    prep_landscape(cfg),
    error = function(e) { message("FAILED: ", cfg$name, " -- ", conditionMessage(e)); NULL }
  )
}

##############################################################################
## Step 9: Run Circuitscape for all landscapes at once (in Julia)
##############################################################################
# Writes a companion Julia script that loops over every landscape's
# pai_config.ini, computes it, and immediately writes the result to disk --
# avoiding the earlier problem where compute()'s return value only lived in
# the REPL's `ans` and was lost on session restart.
julia_script <- sprintf('
using Circuitscape, DelimitedFiles

landscapes = %s

for name in landscapes
    cfg_path = joinpath("%s", name, "pai_config.ini")
    println("=== Running Circuitscape for ", name, " ===")
    result = compute(cfg_path)
    out_path = joinpath("%s", name, "pai_results_effective_resistances.txt")
    open(out_path, "w") do io
        println(io, "PA_ID\\tReff")
        writedlm(io, result, \'\\t\')
    end
    println("wrote ", out_path)
end
', paste0('["', paste(names(landscapes), collapse = '", "'), '"]'), out_root, out_root)
writeLines(julia_script, file.path(out_root, "run_all_circuitscape.jl"))
message("Wrote ", file.path(out_root, "run_all_circuitscape.jl"),
        " -- run this once in Julia (`julia run_all_circuitscape.jl` from a terminal, ",
        "or include() it from a Julia session) to process every landscape.")

##############################################################################
## Steps 10-11: Process results + map, per landscape (run after Julia finishes)
##############################################################################
process_landscape_results <- function(cfg_name, nodes) {
  out_dir <- file.path(out_root, cfg_name)
  results_file <- file.path(out_dir, "pai_results_effective_resistances.txt")
  if (!file.exists(results_file)) {
    message(cfg_name, ": no Circuitscape output yet -- run run_all_circuitscape.jl first.")
    return(invisible(NULL))
  }

  pai_results <- read.csv(results_file, sep = "\t")
  names(pai_results) <- c("PA_ID", "Reff")

  nodes_pts <- st_point_on_surface(nodes)
  nodes_final <- merge(nodes_pts, pai_results, by = "PA_ID")
  st_write(nodes_final, file.path(out_dir, "nodes_with_PAI.shp"), delete_layer = TRUE, quiet = TRUE)

  landscape_PAI <- median(pai_results$Reff, na.rm = TRUE)
  message(cfg_name, ": landscape-level PAI (median Reff) = ", round(landscape_PAI, 4),
          " across ", nrow(pai_results), " nodes")

  # Map: nodes colored by Reff, study area as context (mirrors Step 11 of the
  # South Africa script, applied to point nodes since these landscapes don't
  # have a consistent polygon-boundary source per node the way WDPA did).
  study_area <- st_read(file.path(out_dir, "study_area.shp"), quiet = TRUE)
  rng <- range(nodes_final$Reff, na.rm = TRUE)
  pal <- colorRampPalette(c("#2c7bb6", "#ffffbf", "#d7191c"))(100)
  breaks <- seq(rng[1], rng[2], length.out = 101)
  cols <- pal[pmin(100, pmax(1, findInterval(nodes_final$Reff, breaks, all.inside = TRUE)))]

  png(file.path(out_dir, paste0(cfg_name, "_PAI_map.png")), width = 1600, height = 1400, res = 170)
  par(mar = c(1, 1, 3, 1))
  plot(st_geometry(study_area), col = "grey96", border = "grey70",
       main = paste0("Protected Area / Corridor Isolation -- ", cfg_name))
  plot(st_geometry(nodes_final), col = cols, bg = cols, pch = 21, cex = 1.3, add = TRUE)
  legend_vals <- round(seq(rng[1], rng[2], length.out = 5), 2)
  legend("bottomleft", legend = legend_vals, fill = pal[round(seq(1, 100, length.out = 5))],
         title = "Reff (higher = more isolated)", bty = "n", cex = 0.8)
  dev.off()

  invisible(nodes_final)
}

# After running run_all_circuitscape.jl in Julia, come back and run:
   for (name in names(landscapes)) process_landscape_results(name, node_sets[[name]])
