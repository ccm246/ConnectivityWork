##############################################################################
# PAI workflow driven by the Global Human Modification index (gHM, 2022)
# instead of the Human Footprint Index. Derived from PAI_WWF_workflow_parallel.R:
# same landscapes, same nodes, same slope / corridor / barrier logic, same
# Circuitscape one-to-all setup. What changes:
#
#   * Resistance comes from gHM (0 = unmodified, 1 = fully modified), at 300 m
#     or 90 m, 2022 only. gHM is already on a fixed 0-1 scale, so it is NOT
#     min-max rescaled per landscape the way HFP was -- values mean the same
#     thing in every landscape.
#   * Resolution is a command-line argument. Each resolution gets its own
#     output tree (WWF_PAI_outputs_HM300 / WWF_PAI_outputs_HM90) because the
#     slope grid, corridor masks and node raster are all built on the HM grid.
#   * "Scenarios" (see hm_scenarios below) change how gHM is turned into
#     resistance: use the published all-threats layer (AA) as-is, apply a
#     power transform, or recombine the per-threat-class layers with custom
#     weights. Static prep (DEM/slope/nodes) is shared by all scenarios at a
#     given resolution; only the resistance + Circuitscape run is repeated.
#   * Nodes, study areas and corridors are built from the landscape configs
#     below, exactly as in the parallel HFP script -- so both use identical
#     nodes as long as both scripts carry the same configs. Optional shortcut
#     (OFF by default): set PAI_REUSE_HFP=1 to copy nodes/study areas/corridors
#     from an existing HFP run (WWF_PAI_outputs_all_years/<landscape>/) instead.
#     Only do that when that run was made with the current configs; otherwise it
#     silently carries over stale nodes.
#
# USAGE (from the repo folder; base folder defaults to ~/Desktop/ConnectivityWork,
# override with the PAI_BASE_DIR environment variable):
#   Rscript PAI_WWF_workflow_HM.R extents            # bbox table for the 90 m GEE export
#   Rscript PAI_WWF_workflow_HM.R prep 300 baseline  # build inputs (300 or 90; scenario list, comma-separated, or "all")
#   julia -t auto WWF_PAI_outputs_HM300/run_all_circuitscape.jl   (run from inside that folder)
#   Rscript PAI_WWF_workflow_HM.R results 300 baseline
#   Rscript PAI_WWF_workflow_HM.R check 300          # does recombining the 8 classes reproduce AA?
#
# INPUT DATA (in <base>/hm/):
#   hm/300m/HMv2024080101_2022s_AA_300.tif  (+ _AG_, _BU_, _EX_, _FR_, _HI_, _NS_, _PO_, _TI_)
#       global Zenodo 300 m files; any file name containing _<TYPE>_ and ending .tif
#       is found, and the study-area window is cropped from it.
#   hm/90m/<landscape>/<TYPE>.tif
#       90 m clips exported per landscape from Google Earth Engine (global 90 m
#       is impractical). Run `extents` first to get each landscape's bounding box.
#       Only AA is needed for scenarios that use it; the 8 class layers are
#       needed only for recombination scenarios. The same per-landscape layout
#       (hm/300m/<landscape>/<TYPE>.tif) also works at 300 m and takes priority
#       over the global file.
#
# NOT SUPPORTED (vs. the HFP script): resample_fact coarsening. It reprojected
# resistance onto a different grid than the node raster, which fails the
# dimension check. To go coarser, run the 300 m resolution instead.
##############################################################################

## ---- Packages --------------------------------------------------------
library(sf)
library(terra)
library(lwgeom)
library(elevatr)
library(progress)

terraOptions(memfrac = 0.3)  # same 8GB-RAM safety margin as the South Africa run

## ---- Global paths ------------------------------------------------------
# NB: on Windows, path.expand("~") is Documents, so "~/Desktop/..." would point
# at Documents/Desktop. Set PAI_BASE_DIR if your folder lives elsewhere.
base_dir <- Sys.getenv("PAI_BASE_DIR", unset = path.expand("~/Desktop/ConnectivityWork"))
wwf_dir  <- file.path(base_dir, "WWF_shapefiles")
sabah_extracted_dir <- file.path(wwf_dir, "Sabah_extracted")
wdpa_polygon_files <- file.path(base_dir, "WDPA_Aug2026_Public_shp",
                                 paste0("part", 1:3),
                                 "WDPA_Aug2026_Public_shp-polygons.shp")

args <- commandArgs(trailingOnly = TRUE)
run_mode <- if (length(args) == 0) "prep" else args[1]
hm_res <- if (length(args) >= 2) as.integer(args[2]) else 300L
if (!hm_res %in% c(90L, 300L)) stop("resolution must be 90 or 300 (metres)")

hm_dir     <- file.path(base_dir, "hm")
reuse_root <- file.path(base_dir, "WWF_PAI_outputs_all_years")  # existing HFP run (only read when PAI_REUSE_HFP=1, and for the extents/check helpers)
reuse_hfp_static <- identical(Sys.getenv("PAI_REUSE_HFP", "0"), "1")
out_root   <- file.path(base_dir, sprintf("WWF_PAI_outputs_HM%d", hm_res))
dir.create(out_root, showWarnings = FALSE)

# DEM zoom for elevatr (z=9 ~ 300 m/px at the equator, z=10 ~ 150 m). 90 m is
# set to 10 rather than 11-12 so big landscapes don't need thousands of tiles;
# raise it for small landscapes if you want finer slope.
dem_zoom <- c(`300` = 9, `90` = 10)[[as.character(hm_res)]]

## ---- HM scenarios ------------------------------------------------------
# Each scenario = how gHM becomes resistance.
#   weights  : NULL -> use the published all-threats layer (AA) directly.
#              named vector over the 8 threat classes -> recombine the class
#              layers as 1 - prod(1 - clamp(w_i * HM_i, 0, 1)) (probabilistic
#              OR). Run `check` first to confirm this reproduces AA; if it does
#              not, the paper's combination rule differs and weights below are
#              not comparable to the published index.
#   exponent : resistance = HM^exponent (1 = linear; <1 raises low values,
#              >1 suppresses them).
#   exp_c    : (optional) instead of a power, the negative-exponential transform
#              used by Poor et al. (global natural-lands connectivity preprint):
#              f = 100 - 99 * (1 - exp(-c * (1 - HM))) / (1 - exp(-c)), here
#              divided by 100 so resistance runs 0.01-1 and the slope step still
#              works. Larger c = low/moderate HM stays easy to cross; small c is
#              near-linear. They tested c = 0.25, 2, 4, 8 and report c = 2.
#              NB: these scenarios use a different resistance scale than the
#              power-transform ones (floor 0.01 vs 0.0001), so compare node
#              RANKS across scenarios, not absolute Reff values.
# Classes: AG agriculture, BU residential/commercial/recreation, EX energy &
# mining, FR biological resource use, HI human accessibility, NS natural
# systems modification, PO pollution, TI transportation & service corridors.
hm_classes <- c("AG", "BU", "EX", "FR", "HI", "NS", "PO", "TI")
w_all <- setNames(rep(1, length(hm_classes)), hm_classes)
hm_scenarios <- list(
  baseline      = list(weights = NULL, exponent = 1),
  baseline_sqrt = list(weights = NULL, exponent = 0.5),
  baseline_sq   = list(weights = NULL, exponent = 2),
  recombined    = list(weights = w_all, exponent = 1),                 # should equal baseline
  noHI          = list(weights = replace(w_all, "HI", 0), exponent = 1),
  TI_x2         = list(weights = replace(w_all, "TI", 2), exponent = 1),
  AG_half       = list(weights = replace(w_all, "AG", 0.5), exponent = 1),
  # PO = the pollution class (the poster's air-pollution layer is presumably
  # inside it; the class layers cannot separate air pollution from other
  # pollution, so this drops all of PO).
  noPO          = list(weights = replace(w_all, "PO", 0), exponent = 1),
  exp_c0.25     = list(weights = NULL, exp_c = 0.25),
  exp_c2        = list(weights = NULL, exp_c = 2),
  exp_c8        = list(weights = NULL, exp_c = 8),
  # Closest approximation of the preprint's resistance: no pollution + c = 2.
  noPO_exp_c2   = list(weights = replace(w_all, "PO", 0), exp_c = 2)
)
scenario_names <- if (length(args) >= 3 && args[3] != "all") strsplit(args[3], ",")[[1]] else names(hm_scenarios)
if (length(args) < 3) scenario_names <- "baseline"
bad <- setdiff(scenario_names, names(hm_scenarios))
if (length(bad)) stop("unknown scenario(s): ", paste(bad, collapse = ", "))

## ---- HM readers --------------------------------------------------------
# Finds one threat-class layer for a landscape: a per-landscape clip
# (hm/<res>m/<landscape>/<TYPE>.tif) wins over a global file whose name
# contains _<TYPE>_ (and 2022).
hm_layer_path <- function(landscape, type, res = hm_res) {
  d <- file.path(hm_dir, paste0(res, "m"))
  clip <- file.path(d, landscape, paste0(type, ".tif"))
  if (file.exists(clip)) return(clip)
  # HI (human accessibility) and HA are interchangeable in the published file names.
  alt <- if (type == "HI") "(HI|HA)" else type
  g <- list.files(d, pattern = sprintf("_%s_.*\\.tif$", alt), full.names = TRUE)
  g <- g[grepl("2022", basename(g))]
  if (length(g) == 0) stop("no HM layer found for ", landscape, " type ", type, " (looked for ", clip,
                           " and a global *_", type, "_*.tif with 2022 in ", d, ")")
  g[1]
}

# Reads the requested classes cropped to `window` (a SpatExtent) as one named
# SpatRaster, forced onto the first layer's grid.
read_hm <- function(landscape, types, window) {
  layers <- lapply(types, function(tp) {
    r <- rast(hm_layer_path(landscape, tp))
    if (!same.crs(r, "EPSG:4326")) r <- project(r, "EPSG:4326")
    r <- crop(r, window, snap = "out")
    names(r) <- tp
    r
  })
  for (i in seq_along(layers)[-1]) {
    if (!compareGeom(layers[[1]], layers[[i]], stopOnError = FALSE)) {
      layers[[i]] <- resample(layers[[i]], layers[[1]], method = "near")
    }
  }
  do.call(c, layers)
}

# 1 - prod(1 - clamp(w_i * HM_i, 0, 1)) over the class layers.
combine_hm <- function(stack, weights) {
  parts <- lapply(names(weights), function(n) 1 - clamp(stack[[n]] * weights[[n]], 0, 1))
  1 - Reduce(`*`, parts)
}

# gHM for one (landscape, scenario), cropped/masked to the study area.
hm_for_scenario <- function(landscape, spec, study_area_vect) {
  window <- ext(study_area_vect)
  hm <- if (is.null(spec$weights)) {
    read_hm(landscape, "AA", window)[[1]]
  } else {
    combine_hm(read_hm(landscape, names(spec$weights), window), spec$weights)
  }
  mask(crop(hm, study_area_vect), study_area_vect)
}

##############################################################################
## Helper functions (reused across all landscapes)
##############################################################################

# Some inputs (confirmed on Carpathian's CG_enetwork_final_clip.shp: 148 of
# 1439 records) have per-record geometry-type headers GDAL can't parse. On
# the GDAL/sf version this was first debugged against, this did NOT surface
# as an error at st_read() time -- st_read() returned all rows successfully,
# and it only surfaced once a later call that reprojects/revalidates the
# WHOLE object in one batch (e.g. st_transform() + st_make_valid() together)
# triggered GDAL to recheck its accumulated internal error state. On a
# different GDAL version (confirmed on PACHA's prioritization_core_areas.shp,
# "Unrecognized geometry type code '11528'"), the SAME class of corrupted
# record instead throws immediately at st_read() time -- so both the read
# and the transform/validate step below are wrapped in tryCatch, not just
# the latter. Critically, re-querying the same file in smaller batches via
# fresh OGR SQL LIMIT/OFFSET reads sidesteps whatever batched-processing
# state trips this either way -- tested down to individual records on the
# Carpathian file and it recovered all 1439 with zero unrecoverable drops,
# just slower (bisecting per-record took ~950s; 100-row chunks with
# bisection only as a fallback for a chunk that still fails took ~37s).
# Some shapefiles ship without a .prj (confirmed on the 2026 Nepal TAL files, whose
# coordinates are plain lon/lat degrees). st_transform() errors on a missing CRS,
# so a spec can say assume_crs = 4326 to label such a layer before transforming.
# Only applied when the layer's CRS is actually missing.
set_missing_crs <- function(x, crs = NULL) {
  if (!is.null(crs) && is.na(st_crs(x))) {
    message("No CRS on input -- assuming EPSG:", crs)
    st_crs(x) <- crs
  }
  x
}

chunked_read_transform <- function(path, target_crs = 4326, chunk_size = 100, assume_crs = NULL) {
  lyr <- st_layers(path)
  layer_name <- lyr$name[1]
  total <- lyr$features[1]
  n_dropped <- 0L

  safe_read_transform <- function(offset, limit) {
    q <- sprintf('SELECT * FROM "%s" LIMIT %d OFFSET %d', layer_name, limit, offset)
    x <- tryCatch(st_read(path, query = q, quiet = TRUE), error = function(e) NULL)
    if (is.null(x)) return(NULL)
    x <- set_missing_crs(x, assume_crs)
    tryCatch(st_make_valid(st_transform(x, target_crs)), error = function(e) NULL)
  }
  read_valid_chunk <- function(offset, limit) {
    if (limit <= 0) return(NULL)
    result <- safe_read_transform(offset, limit)
    if (!is.null(result)) return(result)
    if (limit == 1) { n_dropped <<- n_dropped + 1L; return(NULL) }
    half <- limit %/% 2
    parts <- list(read_valid_chunk(offset, half), read_valid_chunk(offset + half, limit - half))
    parts <- Filter(Negate(is.null), parts)
    if (length(parts) == 0) return(NULL)
    do.call(rbind, parts)
  }

  starts <- seq(0, total - 1, by = chunk_size)
  chunks <- lapply(starts, function(s) read_valid_chunk(s, min(chunk_size, total - s)))
  clean <- do.call(rbind, Filter(Negate(is.null), chunks))
  if (n_dropped > 0) {
    message(basename(path), ": dropped ", n_dropped,
            " record(s) with unrecoverably corrupted geometry out of ", total)
  }
  clean
}

# Reads one or more vector files (shapefile, .kml, or a /vsizip/{...}/doc.kml
# path into a .kmz -- see the India landscape configs below), keeps only
# geometry + a chosen name field, reprojects everything to WGS84, and
# combines into one feature set with a fresh sequential PA_ID. Used for real
# PA nodes (pa_files), corridor context (corridor_files), and barrier context
# (barrier_files) alike -- st_make_valid() is applied unconditionally since
# at least one input (PACHA's core areas) has topologically invalid records
# that otherwise silently break downstream rasterize/union calls.
load_features <- function(file_specs) {
  parts <- lapply(file_specs, function(spec) {
    # Say WHICH file is missing instead of a bare GDAL "Open failed".
    if (!grepl("^/vsi", spec$path) && !file.exists(spec$path)) stop("input file not found: ", spec$path)
    # Read + transform + validate wrapped as one tryCatch, not just the
    # transform/validate step -- see chunked_read_transform()'s comment:
    # the same class of corrupted-geometry record can throw at st_read()
    # time on some GDAL versions, not just later at transform time.
    x <- tryCatch(st_make_valid(st_transform(set_missing_crs(st_read(spec$path, quiet = TRUE), spec$assume_crs), 4326)), error = function(e) NULL)
    if (is.null(x)) x <- chunked_read_transform(spec$path, target_crs = 4326, assume_crs = spec$assume_crs)
    # Optional attribute filter, e.g. keep = list(field = "PA_BZ", values = "Protected Area")
    # keeps core protected areas and drops buffer zones from a combined layer.
    if (!is.null(spec$keep)) {
      x <- x[x[[spec$keep$field]] %in% spec$keep$values, ]
      message(basename(spec$path), ": kept ", nrow(x), " feature(s) with ", spec$keep$field,
              " in {", paste(spec$keep$values, collapse = ", "), "}")
    }
    # Optional arbitrary filter: spec$filter is a function(sf) -> sf (e.g. drop
    # Proposed / UNESCO-MAB records from a WDPA-style layer).
    if (!is.null(spec$filter)) {
      x <- spec$filter(x)
      message(basename(spec$path), ": ", nrow(x), " feature(s) after filter")
    }
    # Optional spatial clip: keep features intersecting spec$clip_to (boundary
    # file path(s)) buffered by spec$clip_buffer_m metres -- the same region
    # extract_wdpa_pas() queries for landscapes that use WDPA instead.
    if (!is.null(spec$clip_to)) {
      clip_geom <- st_buffer(read_union_boundary(spec$clip_to), dist = spec$clip_buffer_m %||% 0,
                             endCapStyle = "FLAT")
      x <- x[lengths(st_intersects(x, clip_geom)) > 0, ]
      message(basename(spec$path), ": ", nrow(x), " feature(s) within the clip boundary")
    }
    if (!is.null(spec$name_field) && spec$name_field %in% names(x)) {
      node_name <- as.character(x[[spec$name_field]])
    } else {
      node_name <- paste0(tools::file_path_sans_ext(basename(spec$path)), "_", seq_len(nrow(x)))
    }
    st_sf(node_name = node_name, source_file = basename(spec$path), geometry = st_geometry(x))
  })
  feats <- do.call(rbind, parts)
  feats$PA_ID <- seq_len(nrow(feats))
  feats
}

# Extracts real protected areas from the local WDPA dump for landscapes that
# don't ship a bespoke PA layer (SOKNOT, Sabah, Carpathian, India). Reads
# each of the 3 WDPA parts with a bbox pushdown filter (wkt_filter) so the
# ~307K-feature dataset is never fully loaded, applies the same STATUS/
# DESIG_ENG best-practice filters as PAI_replication_workflow.R Step 2 (its
# 35 km^2 minimum-area filter is deliberately NOT applied here -- see the
# header comment), then filters to features actually intersecting
# query_boundary (the bbox pushdown alone can admit corner-of-bbox misses).
extract_wdpa_pas <- function(query_boundary_sf, iucn_cats = NULL) {
  boundary_wgs84 <- st_transform(query_boundary_sf, 4326)
  bbox <- st_bbox(boundary_wgs84)
  bbox_wkt <- st_as_text(st_as_sfc(bbox))

  parts <- lapply(wdpa_polygon_files, function(f) {
    x <- st_read(f, quiet = TRUE, wkt_filter = bbox_wkt)
    if (nrow(x) == 0) return(NULL)
    st_transform(x, 4326)
  })
  pas <- do.call(rbind, parts[!vapply(parts, is.null, logical(1))])
  if (is.null(pas) || nrow(pas) == 0) {
    stop("extract_wdpa_pas: no WDPA records found within the query boundary's bbox")
  }

  pas <- pas[pas$STATUS != "Proposed" &
             !grepl("UNESCO-MAB Biosphere Reserve", pas$DESIG_ENG, ignore.case = TRUE), ]
  # Optional per-landscape IUCN category filter (e.g. Sabah: strict core areas
  # only, Ia and II). NULL keeps every category, as before.
  if (!is.null(iucn_cats)) {
    pas <- pas[pas$IUCN_CAT %in% iucn_cats, ]
    if (nrow(pas) == 0) stop("extract_wdpa_pas: no WDPA records with IUCN_CAT in {",
                             paste(iucn_cats, collapse = ", "), "} within the query boundary")
  }
  pas <- st_make_valid(pas)
  pas <- pas[st_intersects(pas, st_union(boundary_wgs84), sparse = FALSE)[, 1], ]

  node_name <- ifelse(!is.na(pas$NAME) & nzchar(pas$NAME), pas$NAME, pas$NAME_ENG)
  nodes <- st_sf(node_name = node_name, source_file = "WDPA_extract", geometry = st_geometry(pas))
  nodes$PA_ID <- seq_len(nrow(nodes))
  nodes
}

# Reads and unions one or more boundary shapefiles (e.g. a merged landscape
# spanning multiple named boundary files), reprojected to WGS84. Shared by
# derive_study_area() and derive_wdpa_query_area() below.
read_union_boundary <- function(boundary_path) {
  boundary_geoms <- lapply(boundary_path, function(p) {
    if (!grepl("^/vsi", p) && !file.exists(p)) stop("boundary file not found: ", p)
    x <- tryCatch(st_make_valid(st_transform(st_read(p, quiet = TRUE), 4326)), error = function(e) NULL)
    # Same corrupted-geometry recovery as load_features() (PACHA's core areas are
    # also its boundary, and contain the bad '11528' record).
    if (is.null(x)) x <- chunked_read_transform(p, target_crs = 4326)
    st_geometry(x)
  })
  st_union(do.call(c, boundary_geoms))
}

# Study area: either buffer a given landscape boundary directly, or (if no
# boundary file exists) derive one from a plain bbox envelope around the
# union of nodes, then buffer. Matches PAI_Calculation_Manual.md Step 1
# either way. Originally this fallback used st_minimum_rotated_rectangle()
# (matching Step 1 of the South Africa run), but that throws "does not work
# correctly for longitude/latitude data" and can produce a malformed/
# undersized rectangle on scattered geographic-CRS input -- confirmed on
# India_CentralIndia's 27 scattered corridor polygons, where it caused the
# WDPA query below to miss real, obviously-relevant PAs (Kanha, Pench,
# Bandhavgarh -- all named directly in the corridor file). A plain bbox is
# always well-formed in lon/lat and never under-covers its input, at the
# cost of a less tightly-fitted (larger, axis-aligned) envelope -- an
# acceptable trade since this only sizes a buffer/query region, not a
# precise cartographic boundary.
derive_study_area <- function(nodes, boundary_path = NULL, buffer_m = 50000) {
  base_geom <- if (!is.null(boundary_path)) {
    read_union_boundary(boundary_path)
  } else {
    st_as_sfc(st_bbox(st_union(st_geometry(nodes))))
  }
  # CAVEAT (inherited from the original script): geographic coordinates, so
  # this buffer distance is approximate. Project to a local UTM/equal-
  # distance CRS first if precise buffer distance matters for your landscape.
  study_area <- st_buffer(base_geom, dist = buffer_m, endCapStyle = "FLAT")
  st_sf(geometry = study_area)
}

# Boundary to query WDPA within, for landscapes with no bespoke PA layer:
# the landscape's own boundary file if it has one (SOKNOT, Sabah, Carpathian,
# KAZA), else a buffered bbox envelope around its corridor files (the 3
# India landscapes with no boundary file at all) -- same no-boundary
# fallback derive_study_area() uses (see its comment re: bbox vs. minimum
# rotated rectangle), just fed corridors since real nodes don't exist yet.
derive_wdpa_query_area <- function(corridors, boundary_path = NULL, buffer_m = 50000) {
  base_geom <- if (!is.null(boundary_path)) {
    read_union_boundary(boundary_path)
  } else {
    st_as_sfc(st_bbox(st_union(st_geometry(corridors))))
  }
  st_sf(geometry = st_buffer(base_geom, dist = buffer_m, endCapStyle = "FLAT"))
}

# Corridor/barrier context burn-in helper, shared by the static prep phase
# below. rasterize() with fun="length" (touches) would double-count
# overlapping features, so mask to a plain 0/1 presence raster via a dummy
# field instead.
burn_in_mask <- function(polys_sf, template) {
  polys_vect <- project(vect(st_union(st_geometry(polys_sf))), crs(template))
  presence <- rasterize(polys_vect, template, field = 1, background = 0)
  presence == 1
}

# Step 7: rasterize node polygons onto a template raster grid, and export
# both the raster point layer and the ASCII grid Circuitscape needs
# (point_file). Run once per landscape in the static phase -- node locations
# don't depend on HFP year, and the ASCII output is shared across every
# year's pai_config.ini (see export_circuitscape_year()). Includes the CRS
# fix from the South Africa run -- rasterize() does not reproject its
# inputs, so nodes must be reprojected to match the template CRS before
# rasterizing, or you silently get an all-NA raster with no error.
rasterize_nodes <- function(nodes, template, out_dir) {
  nodes_pts <- st_point_on_surface(nodes)
  nodes_pts_for_raster <- project(vect(nodes_pts), crs(template))
  pa_raster <- rasterize(nodes_pts_for_raster, template, field = "PA_ID")
  # Circuitscape sees one node per cell: nodes that share a cell (coarse grid) or
  # fall outside the raster silently disappear from the run.
  n_kept <- length(stats::na.omit(unique(values(pa_raster))))
  if (n_kept < nrow(nodes)) {
    warning(n_kept, " of ", nrow(nodes), " nodes survive rasterization at this resolution ",
            "(others share a cell with another node or fall outside the raster).", call. = FALSE)
  }
  writeRaster(pa_raster, file.path(out_dir, "pa_centroids.tif"), overwrite = TRUE)
  writeRaster(pa_raster, file.path(out_dir, "pa_centroids.asc"), filetype = "AAIGrid",
              overwrite = TRUE, NAflag = -9999)
  st_write(nodes_pts, file.path(out_dir, "nodes.shp"), delete_layer = TRUE, quiet = TRUE)
  write.csv(st_drop_geometry(nodes_pts), file.path(out_dir, "PA_ID_lookup.csv"), row.names = FALSE)
  pa_raster
}

load_static_cache <- function(cfg) {
  out_dir <- file.path(out_root, cfg$name)
  slope_resampled <- rast(file.path(out_dir, "slope_resampled.tif"))
  corridor_path <- file.path(out_dir, "corridor_mask.tif")
  barrier_path <- file.path(out_dir, "barrier_mask.tif")
  list(
    nodes = st_read(file.path(out_dir, "nodes.shp"), quiet = TRUE),
    study_area = st_read(file.path(out_dir, "study_area.shp"), quiet = TRUE),
    slope_resampled = slope_resampled,
    slope_max = global(slope_resampled, "max", na.rm = TRUE)[1, 1],
    corridor_mask = if (file.exists(corridor_path)) rast(corridor_path) else NULL,
    barrier_mask = if (file.exists(barrier_path)) rast(barrier_path) else NULL,
    pa_raster = rast(file.path(out_dir, "pa_centroids.tif"))
  )
}

# Scenario-independent prep for one landscape at the chosen HM resolution:
# nodes, corridor/barrier masks, study area, slope, node raster. Built from the
# landscape configs exactly as the parallel HFP script does; only copies nodes/
# study area/corridors from an HFP run when PAI_REUSE_HFP=1. The HM AA layer is only the grid template here.
prep_landscape_static <- function(cfg) {
  message("=== Prepping landscape (static, ", hm_res, " m): ", cfg$name, " ===")
  out_dir <- file.path(out_root, cfg$name)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  required <- file.path(out_dir, c("nodes.shp", "study_area.shp", "slope_resampled.tif", "pa_centroids.tif"))
  if (!is.null(cfg$corridor_files)) required <- c(required, file.path(out_dir, "corridor_mask.tif"))
  if (!is.null(cfg$barrier_files)) required <- c(required, file.path(out_dir, "barrier_mask.tif"))
  if (all(file.exists(required))) {
    message(cfg$name, " static prep already complete, loading cached files.")
    return(load_static_cache(cfg))
  }

  reuse <- function(f) if (reuse_hfp_static) file.path(reuse_root, cfg$name, f) else ""  # "" -> file.exists() is FALSE

  corridors <- if (file.exists(reuse("corridors.shp"))) {
    st_read(reuse("corridors.shp"), quiet = TRUE)
  } else if (!is.null(cfg$corridor_files)) {
    load_features(cfg$corridor_files)
  } else NULL
  barriers <- if (!is.null(cfg$barrier_files)) load_features(cfg$barrier_files) else NULL
  if (!is.null(corridors) && nrow(corridors) > 0) {
    st_write(corridors, file.path(out_dir, "corridors.shp"), delete_layer = TRUE, quiet = TRUE)
  }

  nodes <- if (file.exists(reuse("nodes.shp"))) {
    message(cfg$name, ": reusing nodes from the HFP run.")
    st_read(reuse("nodes.shp"), quiet = TRUE)
  } else if (!is.null(cfg$pa_files)) {
    load_features(cfg$pa_files)
  } else {
    extract_wdpa_pas(derive_wdpa_query_area(corridors, cfg$boundary_file, cfg$buffer_m %||% 50000), cfg$iucn_cats)
  }
  message(nrow(nodes), " real PA node(s) loaded for ", cfg$name)
  if (nrow(nodes) < 2) {
    stop(cfg$name, ": only ", nrow(nodes), " node(s) -- Circuitscape needs at least 2 to compute isolation.")
  }

  study_area <- if (file.exists(reuse("study_area.shp"))) {
    st_read(reuse("study_area.shp"), quiet = TRUE)
  } else {
    derive_study_area(nodes, cfg$boundary_file, cfg$buffer_m %||% 50000)
  }
  st_write(study_area, file.path(out_dir, "study_area.shp"), delete_layer = TRUE, quiet = TRUE)
  study_area_vect <- vect(study_area)

  # Grid template: the all-threats HM layer on this landscape's study area.
  hm_template <- hm_for_scenario(cfg$name, list(weights = NULL), study_area_vect)

  study_area_bbox <- st_bbox(study_area)
  loc_df <- data.frame(x = c(study_area_bbox["xmin"], study_area_bbox["xmax"]),
                        y = c(study_area_bbox["ymin"], study_area_bbox["ymax"]))
  dem <- get_elev_raster(locations = loc_df, prj = st_crs(study_area)$wkt, z = dem_zoom, clip = "bbox")
  dem <- rast(dem)
  slope <- terrain(dem, v = "slope", unit = "degrees")
  slope_clip <- crop(slope, study_area_vect) |> mask(study_area_vect)
  slope_resampled <- resample(slope_clip, hm_template, method = "bilinear")
  slope_max <- global(slope_resampled, "max", na.rm = TRUE)[1, 1]
  writeRaster(slope_resampled, file.path(out_dir, "slope_resampled.tif"), overwrite = TRUE)

  corridor_mask <- if (!is.null(corridors) && nrow(corridors) > 0) burn_in_mask(corridors, hm_template) else NULL
  barrier_mask  <- if (!is.null(barriers)  && nrow(barriers)  > 0) burn_in_mask(barriers,  hm_template) else NULL
  if (!is.null(corridor_mask)) writeRaster(corridor_mask, file.path(out_dir, "corridor_mask.tif"), overwrite = TRUE)
  if (!is.null(barrier_mask))  writeRaster(barrier_mask,  file.path(out_dir, "barrier_mask.tif"),  overwrite = TRUE)

  pa_raster <- rasterize_nodes(nodes, hm_template, out_dir)

  message(cfg$name, " static prep ready.")
  list(nodes = nodes, study_area = study_area, slope_resampled = slope_resampled,
       slope_max = slope_max, corridor_mask = corridor_mask, barrier_mask = barrier_mask,
       pa_raster = pa_raster)
}

# One (landscape, scenario): HM -> resistance -> slope adjustment -> corridor/
# barrier burn-in -> Circuitscape inputs, written to out_root/<name>/<scenario>/.
# Skips if that folder's pai_config.ini exists. Transform order mirrors the HFP
# script: floor at 0.0001 (Circuitscape needs strictly positive resistance),
# then resistance^(1 - slope/slope_max), then corridor (x0.1) / barrier (x10).
prep_landscape_scenario <- function(cfg, scenario, static, corridor_factor = 0.1, barrier_factor = 10) {
  scen_dir <- file.path(out_root, cfg$name, scenario)
  dir.create(scen_dir, showWarnings = FALSE, recursive = TRUE)
  if (file.exists(file.path(scen_dir, "pai_config.ini"))) {
    message(cfg$name, " ", scenario, ": already prepped, skipping.")
    return(invisible(NULL))
  }
  message("--- Prepping ", cfg$name, " / ", scenario, " (", hm_res, " m) ---")
  spec <- hm_scenarios[[scenario]]

  hm <- hm_for_scenario(cfg$name, spec, vect(static$study_area))
  if (!compareGeom(hm, static$slope_resampled, stopOnError = FALSE)) {
    hm <- resample(hm, static$slope_resampled, method = "near")
  }
  hm <- clamp(hm, 0, 1)
  writeRaster(hm, file.path(scen_dir, "hm_used.tif"), overwrite = TRUE)

  resistance_raw <- if (!is.null(spec$exp_c)) {
    1 - 0.99 * (1 - exp(-spec$exp_c * (1 - hm))) / (1 - exp(-spec$exp_c))
  } else {
    hm^spec$exponent
  }
  resistance <- clamp(resistance_raw, lower = 0.0001, upper = 1)
  resistance_slopeAdj <- resistance^(1 - (static$slope_resampled / static$slope_max))
  writeRaster(resistance_slopeAdj, file.path(scen_dir, "resistance_preContext.tif"), overwrite = TRUE)

  if (!is.null(static$corridor_mask)) {
    resistance_slopeAdj <- ifel(static$corridor_mask, resistance_slopeAdj * corridor_factor, resistance_slopeAdj)
  }
  if (!is.null(static$barrier_mask)) {
    resistance_slopeAdj <- ifel(static$barrier_mask, resistance_slopeAdj * barrier_factor, resistance_slopeAdj)
  }
  writeRaster(resistance_slopeAdj, file.path(scen_dir, "resistance_final.tif"), overwrite = TRUE)

  # Nodes whose cell has no resistance (e.g. HM is NA over water) cannot be solved.
  n_bad <- global(!is.na(static$pa_raster) & is.na(resistance_slopeAdj), "sum", na.rm = TRUE)[1, 1]
  if (!is.na(n_bad) && n_bad > 0) {
    warning(cfg$name, " ", scenario, ": ", n_bad, " node cell(s) have NA resistance (water/no data); ",
            "Circuitscape may fail or drop them.", call. = FALSE)
  }

  static_dir <- file.path(out_root, cfg$name)
  # 90 m grids are large enough to risk OOM kills (Carpathian needed this under HFP).
  export_circuitscape_year(resistance_slopeAdj, static$pa_raster, static_dir, scen_dir,
                           low_memory = hm_res == 90L)
  message(cfg$name, " ", scenario, " ready. Circuitscape ini at: ", file.path(scen_dir, "pai_config.ini"))
  invisible(NULL)
}

# Steps 8-9 setup for one (landscape, year): export this year's resistance
# ASCII grid + write the Circuitscape ini. point_file references the
# landscape-level pa_centroids.asc (shared across years, written once by
# rasterize_nodes() in prep_landscape_static()) -- Circuitscape's ini keys
# don't require habitat_file/point_file to be co-located, so there's no
# need to duplicate that raster into every year's folder. Does NOT run
# Julia -- see run_all_circuitscape.jl (written below), which loops over
# every (landscape, year) pair in one Julia session.
export_circuitscape_year <- function(resistance_final, pa_raster, static_dir, year_dir, low_memory = FALSE) {
  writeRaster(resistance_final, file.path(year_dir, "resistance.asc"), filetype = "AAIGrid",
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

[Calculation options]
low_memory_mode = %s

[Output options]
write_cur_maps = False
output_file = %s/pai_results
', year_dir, static_dir, if (low_memory) "True" else "False", year_dir)
  writeLines(ini_content, file.path(year_dir, "pai_config.ini"))
}

`%||%` <- function(a, b) if (is.null(a)) b else a

##############################################################################
## Landscape configs
##############################################################################
nepal_dir <- file.path(wwf_dir, "Nepal polygons")
nepal2026_dir <- file.path(base_dir, "Landscape_Connectivity_Nepal2026")  # 2026 Nepal TAL update
soknot_dir <- file.path(wwf_dir, "SOKNOT CORRIDOR NETWORK and Geoscope")
kanchan_dir <- file.path(wwf_dir, "Kanchan_UK")
pacha_dir <- file.path(wwf_dir, "PACHA corridor prioritization")
carpathian_bg_dir <- file.path(wwf_dir, "Carpathian", "Background data", "DATA_podklady")
carpathian_barriers_dir <- file.path(wwf_dir, "Carpathian", "Barriers", "DATA_bariery_FG")
carpathian_enet_dir <- file.path(wwf_dir, "Carpathian", "Ecological network", "DATA_ekologicka_sit")
india_tal_dir <- file.path(wwf_dir, "India", "TAL")
india_central_dir <- file.path(wwf_dir, "India", "Central_India", "MP")
india_bhl_dir <- file.path(wwf_dir, "India", "BHL")
india_wicl_dir <- file.path(wwf_dir, "India", "WICL")
kaza_dir <- file.path(wwf_dir, "kaza")
kaza_corridors_dir <- file.path(kaza_dir, "kazacorridors")
koridor_seka_dir <- file.path(wwf_dir, "Koridor SEKA")

# .kmz files are zip archives -- GDAL's KML driver needs an explicit
# /vsizip/{archive}/member.kml path (both confirmed .kmz inputs below package
# their content as "doc.kml"), rather than the archive path directly.
vsizip_kml <- function(kmz_path, member = "doc.kml") sprintf("/vsizip/{%s}/%s", kmz_path, member)

landscapes <- list(
  # Nepal_TAL spans both sides of the India-Nepal border already (its PA
  # nodes include tal_india_pas.shp), so the India/TAL folder's 8 shapefiles
  # + 1 kmz of named Uttarakhand corridors are added here as corridor
  # context rather than becoming a separate landscape. 3 of India/TAL's KML
  # files are corrupted (stripped by an email security scanner -- see header
  # comment) and are omitted: Dudhwa-Katerniaghat, Lagga-bagga,
  # dudhwa-kishanpur.
  Nepal_TAL = list(
    name = "Nepal_TAL",
    pa_files = list(
      # 2026 update: the 6 Nepal TAL core protected areas (Parsa, Chitwan,
      # Krishnasaar, Shuklaphanta, Banke, Bardia). The same file also holds 5
      # buffer zones, which are not nodes -- filtered out via keep=. No .prj
      # ships with it, hence assume_crs.
      list(path = file.path(nepal2026_dir, "protected_area_tal_nepal.shp"), name_field = "PAS_NAME_",
           keep = list(field = "PA_BZ", values = "Protected Area"), assume_crs = 4326),
      list(path = file.path(nepal_dir, "tal_india_pas.shp"), name_field = "TMU_NAME")
    ),
    corridor_files = list(
      # 2026 update: 13 Nepal TAL biological corridors (replaces Kanchan_UK's
      # final_tal_13corrid_may2026_dd.shp). LOW_HIGH_R holds the Connectivity
      # Importance rank (High/Low) -- not used yet; every corridor gets the same
      # corridor_factor.
      list(path = file.path(nepal2026_dir, "biological_corridor_tal_nepal.shp"), name_field = "NAME_", assume_crs = 4326),
      list(path = file.path(india_tal_dir, "Chila-motichur_corridor.shp"), name_field = "Name"),
      list(path = file.path(india_tal_dir, "Kansrao-Barkot_corridor.shp"), name_field = "Name"),
      list(path = file.path(india_tal_dir, "Lachhiwala-Thano_corridor.shp"), name_field = "Name"),
      list(path = file.path(india_tal_dir, "Lansdowne_corridor.shp"), name_field = "Name"),
      list(path = file.path(india_tal_dir, "Song_river_corridor.shp"), name_field = "Name"),
      list(path = file.path(india_tal_dir, "Teenpani_corridor.shp"), name_field = "Name"),
      list(path = file.path(india_tal_dir, "Thano_Barkot corridor.shp"), name_field = "Name"),
      list(path = file.path(india_tal_dir, "Yamun_river_corridor.shp"), name_field = "Name"),
      list(path = vsizip_kml(file.path(india_tal_dir, "kml file Garha corridor.kmz")), name_field = "Name")
    ),
    boundary_file = file.path(nepal_dir, "talb_dd.shp"),
    buffer_m = 50000,
    resample_fact = NULL
  ),
  # SOKNOT (Southern Kenya-Northern Tanzania). Nodes come from the updated
  # core-area layer PAs_TZ_KE.shp (WDPA-schema, Kenya + Tanzania, in the SOKNOT
  # folder) instead of a live WDPA extraction: clipped to SOKNOT BOUNDARY.shp
  # + 50 km (the region the WDPA query used), with the same STATUS != Proposed /
  # no UNESCO-MAB filters the WDPA extraction applied. The corridor network
  # becomes low-resistance context instead of nodes.
  SOKNOT = list(
    name = "SOKNOT",
    pa_files = list(
      list(path = file.path(soknot_dir, "PAs_TZ_KE.shp"), name_field = "NAME",
           filter = function(x) x[x$STATUS != "Proposed" &
                                  !grepl("UNESCO-MAB Biosphere Reserve", x$DESIG_ENG, ignore.case = TRUE), ],
           clip_to = file.path(soknot_dir, "SOKNOT BOUNDARY.shp"), clip_buffer_m = 50000)
    ),
    corridor_files = list(
      list(path = file.path(soknot_dir, "SOKNOT CORRIDOR NETWORK.shp"), name_field = "Corridor")
    ),
    boundary_file = file.path(soknot_dir, "SOKNOT BOUNDARY.shp"),
    buffer_m = 50000,
    resample_fact = NULL
  ),
  # prioritization_core_areas.shp (59 core habitat patches, PatchID field)
  # previously had a note about a corrupted record blocking its use -- that
  # no longer reproduces on the current GDAL/sf version (it reads as 59
  # valid MULTIPOLYGON features; 4 are topologically invalid but
  # load_features() runs st_make_valid() on everything). Used directly as
  # both the PA nodes and the boundary (its own union). corridorID values
  # (e.g. "1_13") reference the pair of core-patch IDs each corridor links --
  # PACHA_corridors_with_scores.shp is now corridor context, not nodes.
  PACHA = list(
    name = "PACHA",
    pa_files = list(
      list(path = file.path(pacha_dir, "extracted_core", "prioritization_core_areas.shp"), name_field = "PatchID")
    ),
    corridor_files = list(
      list(path = file.path(pacha_dir, "extracted", "PACHA_corridors_with_scores.shp"), name_field = "corridorID")
    ),
    boundary_file = file.path(pacha_dir, "extracted_core", "prioritization_core_areas.shp"),
    buffer_m = 50000,
    resample_fact = NULL
  ),
  # All three former sub-projects (Begahak, SD Guthrie, Softwoods/KLK) pooled
  # into one connected Sabah landscape per your call, rather than run
  # separately. Boundary is the union of the two relevant named landscape
  # boundaries (Tawau-Kunak + Tabin, adjacent to each other) -- NOT
  # Sabah_extracted/sabah_boundary/"sabah boundary.shp", which is the entire
  # Malaysian state (~74,000 km^2) and would massively over-extend the study
  # area beyond these specific corridors. No bespoke PA layer exists here
  # either (ecological_corridors.gdb is present but fails to open even with
  # the OpenFileGDB driver -- "GDAL Error: Open failed" -- so it isn't a
  # usable source); nodes come from WDPA within that same boundary union.
  Sabah = list(
    name = "Sabah",
    pa_files = NULL,
    # Only strict-protection WDPA categories count as core areas here
    # (IUCN Ia = strict nature reserve, II = national park); other WDPA
    # categories in Sabah are excluded from the node set.
    iucn_cats = c("Ia", "II"),
    corridor_files = list(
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
  ),
  # New landscape. CG_enetwork_final.shp is a pre-built, already-classified
  # connectivity product (WWF's own modeled ecological network), not raw PA
  # polygons -- real PA nodes come from WDPA within carpathians_border.shp.
  # All 3 categories in the clipped ecological network (favorable/suitable
  # habitat, movement/migration zone, critical zone) become corridor
  # (low-resistance) context, since WWF modeled the whole layer as
  # permeable/connective habitat. Barriers (major roads + settlements) are
  # unique to this landscape and become high-resistance context.
  Carpathian = list(
    name = "Carpathian",
    pa_files = NULL,
    corridor_files = list(
      list(path = file.path(carpathian_enet_dir, "CG_enetwork_final_clip.shp"), name_field = "SUBC_NAME")
    ),
    barrier_files = list(
      list(path = file.path(carpathian_barriers_dir, "CG_siln_D1_diss.shp"), name_field = "fclass"),
      list(path = file.path(carpathian_barriers_dir, "settlement_diss.shp"), name_field = NULL)
    ),
    boundary_file = file.path(carpathian_bg_dir, "carpathians_border.shp"),
    buffer_m = 50000,
    resample_fact = NULL
  ),
  # New landscape. India/TAL is folded into Nepal_TAL above (see that entry's
  # comment), and India/WGNL is an empty folder with no data yet, so neither
  # appears here. The remaining 3 subregions are geographically distant from
  # each other and from TAL, so each is its own landscape. None ships a
  # bespoke PA layer (every file here is literally named "*_corridor") --
  # nodes come from WDPA within a buffered envelope of each subregion's
  # corridor file(s), since none has a boundary file either.
  India_BHL = list(
    name = "India_BHL",
    pa_files = NULL,
    corridor_files = list(
      list(path = file.path(india_bhl_dir, "Orang to Majuli survey area.kml"), name_field = "Name")
    ),
    boundary_file = NULL,
    buffer_m = 50000,
    resample_fact = NULL
  ),
  India_CentralIndia = list(
    name = "India_CentralIndia",
    pa_files = NULL,
    corridor_files = list(
      list(path = file.path(india_central_dir, "MP_Corridors_August.shp"), name_field = "Name")
    ),
    boundary_file = NULL,
    buffer_m = 50000,
    resample_fact = NULL
  ),
  India_WICL = list(
    name = "India_WICL",
    pa_files = NULL,
    corridor_files = list(
      list(path = vsizip_kml(file.path(india_wicl_dir, "RTR_Kuno_Corridor.kmz")), name_field = "Name")
    ),
    boundary_file = NULL,
    buffer_m = 50000,
    resample_fact = NULL
  ),
  # New landscape (KAZA -- Kavango-Zambezi Transfrontier Conservation Area,
  # Southern Africa: Angola/Botswana/Namibia/Zambia/Zimbabwe). No bespoke PA
  # layer ships here either -- nodes come from WDPA within kaza_boundary_2014.
  # shp. All 3 corridor files become low-resistance context.
  KAZA = list(
    name = "KAZA",
    pa_files = NULL,
    corridor_files = list(
      list(path = file.path(kaza_corridors_dir, "CorridorBuffer_FeatureToPoly.shp"), name_field = NULL),
      list(path = file.path(kaza_corridors_dir, "LowerWestZambezi_EleCorridors_origin.shp"), name_field = "Name"),
      list(path = file.path(kaza_corridors_dir, "Wildlife_corridors_IRDNC.shp"), name_field = "ALT_NAME")
    ),
    boundary_file = file.path(kaza_dir, "kaza_boundary_2014.shp"),
    buffer_m = 50000,
    resample_fact = NULL
  ),
  # New landscape (SEKA -- Sebangau Katingan Landscape, Central Kalimantan,
  # Indonesian Borneo). No bespoke PA layer or boundary file ships here --
  # nodes come from WDPA within a buffered envelope of the corridor files
  # (same no-boundary fallback as the 3 India landscapes/PACHA). Both
  # corridor files geographically overlap (confirmed: RB_164's extent nests
  # inside Ketentuan_Khusus_Migrasi_Satwa's, both around 112.9-113.6E,
  # -1.9--0.5N) and become low-resistance context.
  SEKA = list(
    name = "SEKA",
    pa_files = NULL,
    corridor_files = list(
      list(path = file.path(koridor_seka_dir, "Ketentuan_Khusus_Migrasi_Satwa.shp"), name_field = "Locus_New"),
      list(path = file.path(koridor_seka_dir, "RB_164.shp"), name_field = NULL)
    ),
    boundary_file = NULL,
    buffer_m = 50000,
    resample_fact = NULL
  )
)

landscapes$Carpathian <- NULL


##############################################################################
## extents: bounding boxes for the 90 m Google Earth Engine export
##############################################################################
if (run_mode == "extents") {
  rows <- lapply(names(landscapes), function(nm) {
    f <- c(file.path(out_root, nm, "study_area.shp"), file.path(reuse_root, nm, "study_area.shp"))
    f <- f[file.exists(f)]
    if (length(f) == 0) return(NULL)
    bb <- st_bbox(st_read(f[1], quiet = TRUE))
    m <- 0.05  # degrees of margin so the clip fully covers the study area
    data.frame(landscape = nm, xmin = bb[["xmin"]] - m, ymin = bb[["ymin"]] - m,
               xmax = bb[["xmax"]] + m, ymax = bb[["ymax"]] + m)
  })
  ext_df <- do.call(rbind, rows)
  write.csv(ext_df, file.path(base_dir, "hm_export_extents.csv"), row.names = FALSE)
  print(ext_df)
  message("Wrote ", file.path(base_dir, "hm_export_extents.csv"))
}

##############################################################################
## check: does recombining the 8 class layers reproduce the published AA?
##############################################################################
if (run_mode == "check") {
  rows <- lapply(names(landscapes), function(nm) {
    sa <- file.path(out_root, nm, "study_area.shp")
    if (!file.exists(sa)) sa <- file.path(reuse_root, nm, "study_area.shp")
    if (!file.exists(sa)) return(NULL)
    sv <- vect(st_read(sa, quiet = TRUE))
    res <- tryCatch({
      aa  <- hm_for_scenario(nm, list(weights = NULL), sv)
      rec <- hm_for_scenario(nm, list(weights = w_all), sv)
      d <- abs(aa - rec)
      data.frame(landscape = nm, res_m = hm_res,
                 mean_abs_diff = global(d, "mean", na.rm = TRUE)[1, 1],
                 max_abs_diff = global(d, "max", na.rm = TRUE)[1, 1],
                 cor = {
                   lc <- layerCor(c(aa, rec), "pearson", na.rm = TRUE)
                   m <- if (!is.null(lc$correlation)) lc$correlation else if (!is.null(lc$pearson)) lc$pearson else lc[[1]]
                   m[1, 2]
                 })
    }, error = function(e) data.frame(landscape = nm, res_m = hm_res, mean_abs_diff = NA,
                                       max_abs_diff = NA, cor = NA, note = conditionMessage(e)))
    res
  })
  chk <- do.call(rbind, lapply(rows, function(r) if (is.null(r)) NULL else r[, c("landscape", "res_m", "mean_abs_diff", "max_abs_diff", "cor")]))
  print(chk)
  write.csv(chk, file.path(out_root, "combination_check.csv"), row.names = FALSE)
}

##############################################################################
## Steps 1-8 for every landscape x scenario
##############################################################################
run_parallel_prep <- function(worker_count = as.integer(Sys.getenv("PAI_WORKERS", "2"))) {
  worker_log <- file.path(out_root, "parallel_workers.log")
  cluster <- parallel::makeCluster(worker_count, outfile = worker_log)
  on.exit(parallel::stopCluster(cluster), add = TRUE)

  parallel::clusterEvalQ(cluster, {
    library(sf); library(terra); library(lwgeom); library(elevatr); library(progress)
    terraOptions(memfrac = 0.2)
  })
  # Everything defined at top level is shipped to the workers (functions + config).
  parallel::clusterExport(cluster, ls(.GlobalEnv), envir = .GlobalEnv)

  static_results <- parallel::parLapply(cluster, unname(landscapes), function(cfg) {
    tryCatch({ prep_landscape_static(cfg); list(name = cfg$name, ok = TRUE, error = "") },
             error = function(e) list(name = cfg$name, ok = FALSE, error = conditionMessage(e)))
  })
  valid_names <- vapply(static_results, function(x) if (x$ok) x$name else NA_character_, character(1))
  valid_names <- valid_names[!is.na(valid_names)]
  for (failure in Filter(function(x) !x$ok, static_results)) {
    message("STATIC FAILED: ", failure$name, " -- ", failure$error)
  }
  if (length(valid_names) == 0) stop("Static preparation failed for every landscape.")

  jobs <- do.call(rbind, lapply(valid_names, function(n) data.frame(name = n, scenario = scenario_names, stringsAsFactors = FALSE)))
  scen_results <- parallel::parLapply(cluster, split(jobs, seq_len(nrow(jobs))), function(job) {
    cfg <- landscapes[[job$name]]
    tryCatch({
      prep_landscape_scenario(cfg, job$scenario, load_static_cache(cfg))
      list(name = job$name, scenario = job$scenario, ok = TRUE, error = "")
    }, error = function(e) list(name = job$name, scenario = job$scenario, ok = FALSE, error = conditionMessage(e)))
  })
  for (failure in Filter(function(x) !x$ok, scen_results)) {
    message("SCENARIO FAILED: ", failure$name, " ", failure$scenario, " -- ", failure$error)
  }
}

if (run_mode == "prep") {
  # Debug aid: PAI_DEBUG=1 [PAI_ONLY=Nepal_TAL,PACHA] runs static prep one landscape
  # at a time in this R session and prints the full call stack at the failing line.
  if (nzchar(Sys.getenv("PAI_DEBUG"))) {
    only <- strsplit(Sys.getenv("PAI_ONLY", ""), ",")[[1]]
    for (cfg in landscapes) {
      if (length(only) && !(cfg$name %in% only)) next
      message("--- DEBUG static prep: ", cfg$name)
      withCallingHandlers(
        tryCatch(prep_landscape_static(cfg), error = function(e) message("FAILED: ", conditionMessage(e))),
        error = function(e) { message("Call stack:"); print(utils::tail(sys.calls(), 12)) })
    }
    quit(save = "no")
  }
  # Fail fast (before any workers start) if the HM layers are not in place.
  missing_hm <- Filter(function(n) inherits(try(hm_layer_path(n, "AA"), silent = TRUE), "try-error"), names(landscapes))
  if (length(missing_hm)) stop("No HM 'AA' layer for: ", paste(missing_hm, collapse = ", "),
    ". Put the global 2022 files (names containing _AA_ ... 2022 ... .tif, and the other classes) in ",
    file.path(hm_dir, paste0(hm_res, "m")), " or per-landscape clips in ", file.path(hm_dir, paste0(hm_res, "m"), "<landscape>", "AA.tif"))
  run_parallel_prep()

  ## Step 9: companion Julia script (resumable; skips finished/unprepared pairs)
  # Every prepped (landscape, scenario) folder found now, so one script covers all scenarios run so far.
  cfgs <- Sys.glob(file.path(out_root, "*", "*", "pai_config.ini"))
  pairs_df <- data.frame(name = basename(dirname(dirname(cfgs))), scenario = basename(dirname(cfgs)))
  # Step 9 (Circuitscape) runs in Julia, not R. R cannot call it directly here, so
  # this block WRITES a small Julia script (run_all_circuitscape.jl) that you run
  # afterwards from a terminal. The Julia code is the text inside sprintf('...');
  # sprintf fills the two %s placeholders: (1) the list of (landscape, scenario)
  # pairs, built on the line below as Julia text like [("SOKNOT", "baseline"), ...],
  # and (2) the output folder out_root. What the Julia script then does, for every
  # pair: skip it if its result file already exists (so reruns resume where they
  # stopped); skip it if prep never wrote its pai_config.ini; otherwise run
  # Circuitscape on that config and save the effective resistance of every node
  # (PA_ID, Reff) to pai_results_effective_resistances.txt. A failure in one pair
  # prints FAILED and moves on to the next instead of stopping everything.
  # Escapes: inside this R string, \\t is how a literal \t reaches Julia (a tab
  # between the two output columns) and \' is a literal single quote.
  pairs_julia <- paste0("[", paste0('("', pairs_df$name, '", "', pairs_df$scenario, '")', collapse = ", "), "]")
  julia_script <- sprintf('
using Circuitscape, DelimitedFiles

pairs = %s

for (name, scenario) in pairs
    scen_dir = joinpath("%s", name, scenario)
    cfg_path = joinpath(scen_dir, "pai_config.ini")
    result_path = joinpath(scen_dir, "pai_results_effective_resistances.txt")
    if isfile(result_path)
        println("skip (already done): ", name, " ", scenario)
        continue
    end
    if !isfile(cfg_path)
        println("skip (no config -- prep failed or not yet run): ", name, " ", scenario)
        continue
    end
    try
        println("=== Running Circuitscape for ", name, " ", scenario, " ===")
        result = compute(cfg_path)
        open(result_path, "w") do io
            println(io, "PA_ID\\tReff")
            writedlm(io, result, \'\\t\')
        end
        println("wrote ", result_path)
    catch e
        println("FAILED: ", name, " ", scenario, " -- ", e)
    end
end
', pairs_julia, out_root)
  writeLines(julia_script, file.path(out_root, "run_all_circuitscape.jl"))
  message("Wrote ", file.path(out_root, "run_all_circuitscape.jl"),
          " -- run: cd \"", out_root, "\" && julia -t auto run_all_circuitscape.jl")
}

##############################################################################
## Steps 10-11: results + map per (landscape, scenario)
##############################################################################
process_scenario_results <- function(cfg_name, scenario, nodes) {
  scen_dir <- file.path(out_root, cfg_name, scenario)
  results_file <- file.path(scen_dir, "pai_results_effective_resistances.txt")
  if (!file.exists(results_file)) {
    message(cfg_name, " ", scenario, ": no Circuitscape output yet -- run run_all_circuitscape.jl first.")
    return(invisible(NULL))
  }
  pai_results <- read.csv(results_file, sep = "\t")
  names(pai_results) <- c("PA_ID", "Reff")

  nodes_pts <- st_point_on_surface(nodes)
  nodes_final <- merge(nodes_pts, pai_results, by = "PA_ID")
  st_write(nodes_final, file.path(scen_dir, "nodes_with_PAI.shp"), delete_layer = TRUE, quiet = TRUE)
  message(cfg_name, " ", scenario, ": landscape-level PAI (median Reff) = ",
          round(median(pai_results$Reff, na.rm = TRUE), 4), " across ", nrow(pai_results), " nodes")

  study_area <- st_read(file.path(out_root, cfg_name, "study_area.shp"), quiet = TRUE)
  rng <- range(nodes_final$Reff, na.rm = TRUE)
  pal <- colorRampPalette(c("#2c7bb6", "#ffffbf", "#d7191c"))(100)
  breaks <- seq(rng[1], rng[2], length.out = 101)
  cols <- pal[pmin(100, pmax(1, findInterval(nodes_final$Reff, breaks, all.inside = TRUE)))]
  png(file.path(scen_dir, paste0(cfg_name, "_", scenario, "_PAI_map.png")), width = 1600, height = 1400, res = 170)
  par(mar = c(1, 1, 3, 1))
  plot(st_geometry(study_area), col = "grey96", border = "grey70",
       main = paste0("Protected Area Isolation -- ", cfg_name, " (HM ", hm_res, " m, ", scenario, ")"))
  plot(st_geometry(nodes_final), col = cols, bg = cols, pch = 21, cex = 1.3, add = TRUE)
  legend("bottomleft", legend = round(seq(rng[1], rng[2], length.out = 5), 2),
         fill = pal[round(seq(1, 100, length.out = 5))],
         title = "Reff (higher = more isolated)", bty = "n", cex = 0.8)
  dev.off()

  node_lookup <- read.csv(file.path(out_root, cfg_name, "PA_ID_lookup.csv"))
  node_results <- merge(node_lookup[, c("PA_ID", "node_name")], pai_results, by = "PA_ID")
  data.frame(landscape = cfg_name, hm_res_m = hm_res, scenario = scenario, node_results)
}

if (run_mode == "results") {
  valid_names <- names(landscapes)[file.exists(file.path(out_root, names(landscapes), "nodes.shp"))]
  node_sets <- setNames(lapply(valid_names, function(n) st_read(file.path(out_root, n, "nodes.shp"), quiet = TRUE)), valid_names)
  all_results <- list()
  for (name in valid_names) for (scen in scenario_names) {
    res <- process_scenario_results(name, scen, node_sets[[name]])
    if (!is.null(res)) all_results[[paste(name, scen)]] <- res
  }
  if (length(all_results) > 0) {
    df <- do.call(rbind, all_results)
    write.csv(df, file.path(out_root, "all_scenarios_PAI.csv"), row.names = FALSE)
    summ <- aggregate(Reff ~ landscape + hm_res_m + scenario, df, median)
    names(summ)[names(summ) == "Reff"] <- "median_Reff"
    write.csv(summ, file.path(out_root, "landscape_PAI_summary.csv"), row.names = FALSE)
    message("Wrote ", file.path(out_root, "all_scenarios_PAI.csv"), " and landscape_PAI_summary.csv")
  }
}
