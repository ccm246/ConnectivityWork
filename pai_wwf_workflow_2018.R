##############################################################################
# SINGLE-YEAR (2018) VARIANT, WITH A CORRIDOR ON/OFF TOGGLE.
# This is the pre-multi-year version of pai_wwf_workflow.r, kept as its own
# script (rather than a mode flag on the multi-year one) so it's simple to
# run twice -- flip `use_corridors` below and rerun -- to produce a
# "with corridors" vs "without corridors" comparison for 2018. Barriers are
# always applied in both runs; only the corridor low-resistance discount is
# toggled, to isolate its effect. For multiple years, see pai_wwf_workflow.r
# instead, which always runs with corridors/all context.
##############################################################################
#
# PAI workflow -- generalized for WWF landscape shapefiles (Nepal, SOKNOT,
# PACHA, Sabah, Carpathian, India, KAZA), adapted from PAI_replication_workflow.R
# (the South Africa/WDPA run).
#
# READ THIS BLOCK BEFORE RUNNING -----------------------------------------
#
# WHY THIS IS A SEPARATE SCRIPT: none of the WWF_shapefiles data has a WDPA
# schema (no SITE_ID/STATUS/DESIG_ENG/REP_AREA), each landscape is a bespoke
# bundle of differently-named files, and several files are in different CRSs
# even within the same landscape (Sabah alone mixes WGS84, Pseudo-Mercator,
# UTM 50N, and Timbalai 1948/RSO Borneo). Steps 3-8 and 10-11 (resistance
# surface, slope, rasterize nodes, Circuitscape export, results processing,
# mapping) reuse the same logic as the South Africa run, just parameterized
# per landscape instead of hardcoded.
#
# NODES VS. CORRIDORS (methodology fix -- this used to be wrong): the
# Circuitscape nodes for every landscape below are real protected areas, not
# corridor polygons. A corridor is not an isolation endpoint -- it is
# something that should make crossing the landscape *easier* wherever it
# exists. Concretely:
#   - Where a landscape ships a bespoke, curated PA/core-area layer
#     (Nepal_TAL's tal_pas2026_dd.shp + tal_india_pas.shp; PACHA's
#     prioritization_core_areas.shp, 59 patches), that layer is used
#     directly as nodes (`pa_files` in the config below).
#   - Where no such layer exists locally (SOKNOT, Sabah, Carpathian, all of
#     India), real PAs are extracted from the local WDPA_Aug2026_Public_shp
#     dataset (~307K polygons across part1-3) via extract_wdpa_pas(), spatial-
#     filtered to that landscape's boundary. Best-practice filters
#     (STATUS != "Proposed", exclude UNESCO-MAB Biosphere Reserve) are reused
#     from PAI_replication_workflow.R Step 2, but its 35 km^2 minimum-area
#     filter is deliberately dropped here -- that threshold was calibrated
#     for a country-wide South Africa run and would exclude small-but-
#     relevant PAs at landscape scale.
#   - Every corridor/network layer (Kanchan_UK + India-side TAL corridors,
#     SOKNOT's corridor network, PACHA_corridors_with_scores.shp, Sabah's 5
#     corridor shapefiles, Carpathian's ecological network, India's per-
#     subregion corridor files) is passed as `corridor_files` and burned into
#     the resistance surface as low resistance (see build_resistance_surface)
#     instead of being used as a node.
#   - Carpathian additionally ships a Barriers layer (major roads,
#     settlements) with no equivalent elsewhere -- passed as `barrier_files`
#     and burned in as *high* resistance, applied after the corridor burn-in
#     so a road crossing a corridor still reads as a barrier.
#
# DECISIONS MADE (confirmed with you before writing this):
#   1) Sabah is run as one combined landscape (its corridors are adjacent,
#      not one landscape per corridor), with nodes coming from WDPA within
#      the union of the Tawau-Kunak + Tabin boundaries.
#   2) India's TAL folder (8 shapefiles + 1 kmz of named corridors in
#      Uttarakhand) is NOT a separate landscape -- it's the India side of the
#      same Terai Arc Landscape that Nepal_TAL already spans (Nepal_TAL
#      already pools in tal_india_pas.shp). Those corridor files are added to
#      Nepal_TAL's corridor context instead.
#   3) 3 of India/TAL's KML files are corrupted -- an email security scanner
#      stripped their content to the text "This attachment was removed
#      because it contains data that could pose a security risk" (Dudhwa-
#      Katerniaghat, Lagga-bagga, dudhwa-kishanpur). They're omitted below;
#      re-supply working copies if you want them included. India/WGNL is an
#      empty folder (no data yet) and is likewise omitted.
#   4) India's remaining 3 subregions (BHL/Assam, Central_India/MP, WICL)
#      are geographically distant from each other and from TAL, so each is
#      its own landscape with WDPA-derived nodes and no local boundary file
#      (falls back to a buffered envelope of its corridor files, same
#      fallback derive_study_area() already used for PACHA).
#      *** KNOWN LIMITATION, UNRESOLVED: the local WDPA dataset has very
#      sparse coverage for India specifically -- confirmed only 63 polygon +
#      27 point records nationwide (ISO3='IND') across all 3 WDPA parts, vs.
#      1729 polygon records for South Africa alone in the same dataset. None
#      of Kanha/Pench/Bandhavgarh/Satpura -- all named directly in
#      MP_Corridors_August.shp -- appear in this WDPA copy at all (polygon
#      OR point). This matches a well-known real-world restriction: India
#      does not share precise protected-area boundaries in the public WDPA
#      release. Practically, this means India_BHL/India_CentralIndia/
#      India_WICL will only find whatever sparse, often minor PAs (mostly
#      wetlands) this WDPA copy happens to have for India, NOT the actual
#      reserves the corridors connect -- these 3 landscapes' node sets are
#      NOT reliable as-is. This needs a proper India PA boundary source
#      (e.g. WII/MoEFCC data) before their results should be trusted; until
#      then, treat them as a working pipeline wired up on incomplete data,
#      not a validated result.
#   5) Carpathian's CG_enetwork_final_clip.shp has 148 of 1439 records with
#      geometry-type headers GDAL can't parse in a single batched read --
#      this doesn't error at st_read() time, only once a later call
#      reprojects/revalidates the whole object together. load_features()
#      falls back to chunked_read_transform() when that happens, which
#      re-queries the file in smaller batches (recovering all 1439 records
#      here; see that function's comment for why smaller batches succeed).
#   6) KAZA (Kavango-Zambezi Transfrontier Conservation Area, Southern
#      Africa) added the same way as SOKNOT/Sabah: no bespoke PA layer, so
#      nodes come from WDPA within kaza_boundary_2014.shp, and its 3
#      corridor files become low-resistance context.
#
# HFP DATA: the local ~/Desktop/ConnectivityWork/hfp/2020 100m tile mosaic
# used for South Africa does NOT cover any of these landscapes -- checked all
# 819 tiles directly, zero intersect any of them (it's a partial regional
# download, not truly global, despite spanning several continents). These
# landscapes instead use ~/Desktop/ConnectivityWork/hfp2018.tif, the figshare
# global annual HFP product (Mollweide, 1km resolution, confirmed extent
# -180/180 lon, -65/90 lat -- genuinely global). This is coarser than South
# Africa's 100m local data but is the manual's actual documented source and
# is what the paper itself is built on, so if anything this is a closer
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
wdpa_polygon_files <- file.path(base_dir, "WDPA_Aug2026_Public_shp",
                                 paste0("part", 1:3),
                                 "WDPA_Aug2026_Public_shp-polygons.shp")  # ~307K features total, used by extract_wdpa_pas()

# Single-year (2018) run, with a corridor on/off toggle -- flip this and
# rerun to produce the "without corridors" comparison output. out_root is
# suffixed by the toggle so the two runs never overwrite each other.
use_corridors <- TRUE
out_root <- file.path(base_dir, if (use_corridors) "WWF_PAI_outputs_2018_corridors" else "WWF_PAI_outputs_2018_nocorridors")
dir.create(out_root, showWarnings = FALSE)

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
    st_geometry(st_make_valid(st_transform(st_read(p, quiet = TRUE), 4326)))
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

# Steps 3-6 from the original script: HFP mosaic -> permeability -> resistance
# -> slope adjustment -> corridor/barrier context burn-in -> optional
# coarsening. Parameterized by study area and an optional aggregation factor
# instead of hardcoded to South Africa.
#
# corridor_polys/barrier_polys (both optional sf polygon layers) implement
# the corridors-are-context-not-nodes fix: wherever a corridor polygon
# overlaps the grid, resistance is scaled down by corridor_factor (default
# 0.1, i.e. a 90% reduction, preserving the underlying HFP-derived spatial
# variation rather than flattening it to a constant); wherever a barrier
# polygon overlaps, resistance is scaled up by barrier_factor (default 10)
# -- applied AFTER the corridor step so a barrier crossing a corridor still
# reads as a barrier. Both are burned in before any resample_fact
# aggregation so a coarsened cell's mean reflects the burn-in correctly.
build_resistance_surface <- function(study_area_sf, out_dir, resample_fact = NULL,
                                      corridor_polys = NULL, barrier_polys = NULL,
                                      corridor_factor = 0.1, barrier_factor = 10) {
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

  # Corridor/barrier context burn-in. rasterize() with fun="length" (touches)
  # would double-count overlapping features, so mask to a plain 0/1 presence
  # raster via a dummy field instead.
  burn_in_mask <- function(polys_sf, template) {
    polys_vect <- project(vect(st_union(st_geometry(polys_sf))), crs(template))
    presence <- rasterize(polys_vect, template, field = 1, background = 0)
    presence == 1
  }
  if (!is.null(corridor_polys) && nrow(corridor_polys) > 0) {
    corridor_mask <- burn_in_mask(corridor_polys, resistance_slopeAdj)
    resistance_slopeAdj <- ifel(corridor_mask, resistance_slopeAdj * corridor_factor, resistance_slopeAdj)
  }
  if (!is.null(barrier_polys) && nrow(barrier_polys) > 0) {
    barrier_mask <- burn_in_mask(barrier_polys, resistance_slopeAdj)
    resistance_slopeAdj <- ifel(barrier_mask, resistance_slopeAdj * barrier_factor, resistance_slopeAdj)
  }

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

  corridors <- if (!is.null(cfg$corridor_files)) load_features(cfg$corridor_files) else NULL
  barriers  <- if (!is.null(cfg$barrier_files))  load_features(cfg$barrier_files)  else NULL

  # Nodes are real PAs: a bespoke curated layer where one exists, otherwise
  # extracted from WDPA within the landscape's boundary (or, lacking a
  # boundary file, within a buffered envelope of its corridors).
  nodes <- if (!is.null(cfg$pa_files)) {
    load_features(cfg$pa_files)
  } else {
    query_area <- derive_wdpa_query_area(corridors, cfg$boundary_file, cfg$buffer_m %||% 50000)
    extract_wdpa_pas(query_area, cfg$iucn_cats)
  }
  message(nrow(nodes), " real PA node(s) loaded for ", cfg$name)
  if (nrow(nodes) < 2) {
    stop(cfg$name, ": only ", nrow(nodes), " node(s) -- Circuitscape needs at least 2 to compute isolation.")
  }

  study_area <- derive_study_area(nodes, cfg$boundary_file, cfg$buffer_m %||% 50000)
  st_write(study_area, file.path(out_dir, "study_area.shp"), delete_layer = TRUE, quiet = TRUE)

  resistance_final <- build_resistance_surface(study_area, out_dir, cfg$resample_fact,
                                                corridor_polys = if (use_corridors) corridors else NULL,
                                                barrier_polys = barriers)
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
       main = paste0("Protected Area Isolation -- ", cfg_name))
  plot(st_geometry(nodes_final), col = cols, bg = cols, pch = 21, cex = 1.3, add = TRUE)
  legend_vals <- round(seq(rng[1], rng[2], length.out = 5), 2)
  legend("bottomleft", legend = legend_vals, fill = pal[round(seq(1, 100, length.out = 5))],
         title = "Reff (higher = more isolated)", bty = "n", cex = 0.8)
  dev.off()

  invisible(nodes_final)
}

# After running run_all_circuitscape.jl in Julia, come back and run:
   for (name in names(landscapes)) process_landscape_results(name, node_sets[[name]])
