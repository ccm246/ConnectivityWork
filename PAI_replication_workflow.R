##############################################################################
# PAI (Protected Area Isolation) replication workflow
#
# Adapted from PAI_Calculation_Manual.md (Part B: R Workflow), cross-checked
# against Brennan et al. 2022 (Science 376:1101, DOI 10.1126/science.abl8974)
# and wired up to the specific files found in your ConnectivityWork folder.
#
# See PAI_Replication_Notes.md (same folder) for the full running notes:
# file inventory, known deviations from the published paper, a change log
# of the fixes made to the manual's original code, and Circuitscape
# install steps. Keep both files in sync as things change.
#
# READ THIS BLOCK BEFORE RUNNING -----------------------------------------
#
# 1) KNOWN DEVIATION FROM THE PUBLISHED PAPER (Step 4, permeability):
#    Brennan et al. built the resistance surface from a linear mixed-effects
#    model of GPS movement ~ HFI + NDVI + body weight + dietary guild
#    (Tucker et al. 2018), refit with dietary guild = herbivore and other
#    predictors at their mean, then rescaled predictions to 0-1.
#    We do NOT have that fitted model object or an NDVI layer in your
#    folder, so this script uses the manual's single-variable power-law
#    shortcut (HFI only, no NDVI) -- the same simplification used in the
#    Naidoo et al. 2025 PNAS regional applications. Treat your output as
#    "Naidoo-style regional approximation of PAI," not an exact
#    reproduction of the Brennan et al. global numbers, UNLESS you obtain
#    NDVI (MOD13A1 500m) and refit the mixed model yourself. See the
#    marked block in Step 4 if you want to plug that in later.
#
# 2) WDPA VINTAGE: your folder has WDPA_Jul2026 (current). The paper used
#    May 2020 WDPA + an April 2018 China supplement. If you want numbers
#    that line up with the paper's own published output
#    (ConnectivityWork/6473366/PAI.csv), you'd need an archived May 2020
#    WDPA snapshot instead. This script uses your July 2026 data as-is;
#    Step 10 includes an optional comparison against the paper's PAI.csv
#    for whatever PAs still match on WDPAID.
#
# 3) HUMAN FOOTPRINT DATA: your ConnectivityWork/hfp/2020 folder
#    is a different, higher-resolution (100m) 2020 HFP product tiled into
#    ~820 COG files -- NOT the same dataset as the figshare 2000-2018
#    annual HFP the manual/paper call for. This script mosaics your local
#    tiles by default. If you want a closer match to the original method,
#    download the actual dataset instead:
#    https://figshare.com/articles/figure/An_annual_global_terrestrial_Human_Footprint_dataset_from_2000_to_2018/16571064
#    and point hfp_source at that file instead (see Step 3).
#
# 4) CIRCUITSCAPE (Step 9) requires Julia + Circuitscape.jl installed
#    separately -- it is not an R package. Run Sys.which("julia") below;
#    if it returns "", install Julia first (https://julialang.org/downloads/)
#    and in a Julia session run: using Pkg; Pkg.add("Circuitscape")
##############################################################################

## ---- Packages --------------------------------------------------------
library(sf)
library(terra)
library(lwgeom)   # for st_minimum_rotated_rectangle
library(elevatr)  # DEM download for slope
library(progress)

# Your machine has 8GB RAM; terra's default memory fraction assumes more
# headroom and will try to hold larger chunks in RAM than this machine can
# spare. Cap it lower so terra processes rasters in smaller blocks and spills
# to disk instead of contributing to vector-memory-limit crashes.
terraOptions(memfrac = 0.3)

## ---- Paths (edit to match your machine) ------------------------------
base_dir   <- "~/Desktop/ConnectivityWork"
wdpa_dir   <- file.path(base_dir, "WDPA_Jul2026_Public_shp")
hfp_dir    <- file.path(base_dir, "hfp/2020")
work_dir   <- file.path(base_dir, "PAI_replication_outputs")
dir.create(work_dir, showWarnings = FALSE)
setwd(work_dir)

## ---- STUDY AREA OF INTEREST (fill this in) ----------------------------
# Option A: filter WDPA by country ISO3 code(s), e.g. South Africa = "ZAF"
study_iso3 <- c("ZAF")     # <-- EDIT: set to your landscape's country code(s), or NULL to skip

# Option B: a rough bounding box (xmin, ymin, xmax, ymax) in WGS84, used to
# push down a spatial filter when reading the huge WDPA files so we never
# load the full global dataset into memory. Leave NULL to derive it later
# from the ISO3-filtered PAs instead.
study_bbox <- NULL         # <-- EDIT if useful, e.g. c(33.5, -5, 42, 5)

##############################################################################
## STEP 0: Unzip and merge the split WDPA shapefiles
##############################################################################
# The three WDPA_..._shp_N.zip files each contain a subset of the polygon
# layer AND a subset of the points layer (per WDPA's own splitting README:
# "load all three polygon shapefiles ... and merge them into one layer;
# do the same for the three points shapefiles"). Some PAs are only
# available as points in WDPA (no polygon boundary reported).

zips <- list.files(wdpa_dir, pattern = "^WDPA_.*_shp_[0-9]\\.zip$", full.names = TRUE)
unzip_dirs <- file.path(wdpa_dir, paste0("part", seq_along(zips)))
mapply(function(z, d) if (!dir.exists(d)) unzip(z, exdir = d), zips, unzip_dirs)

# WDPA shapefile naming has varied between "-polygons"/"_polygons" across
# download vintages -- match either.
poly_files  <- list.files(unzip_dirs, pattern = "[-_]polygons\\.shp$", full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
point_files <- list.files(unzip_dirs, pattern = "[-_]points\\.shp$",   full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
stopifnot(length(poly_files) == length(zips), length(point_files) == length(zips))

# Build an OGR SQL WHERE clause if filtering by ISO3, and/or a WKT bbox
# filter, so st_read only pulls in matching records instead of the whole
# planet (both push down to GDAL and avoid loading everything into memory).
iso_where <- if (!is.null(study_iso3)) {
  paste0("ISO3 IN (", paste(sprintf("'%s'", study_iso3), collapse = ","), ")")
} else NULL

bbox_wkt <- if (!is.null(study_bbox)) {
  b <- study_bbox  # xmin, ymin, xmax, ymax
  sprintf("POLYGON((%f %f, %f %f, %f %f, %f %f, %f %f))",
          b[1], b[2], b[3], b[2], b[3], b[4], b[1], b[4], b[1], b[2])
} else character(0)

if (is.null(study_iso3) && length(bbox_wkt) == 0) {
  warning("Neither study_iso3 nor study_bbox is set -- this will attempt to load the ",
          "ENTIRE global WDPA (700,000+ records) into memory. Set at least one before running.")
}

read_and_filter <- function(f) {
  # Layer name must be double-quoted for OGR SQL -- WDPA layer names
  # contain a hyphen (e.g. "WDPA_Jul2026_Public_shp-polygons"), which the
  # default OGRSQL parser treats as a bare minus sign unless quoted.
  layer_name <- tools::file_path_sans_ext(basename(f))
  st_read(f,
          query = if (!is.null(iso_where))
            paste0('SELECT * FROM "', layer_name, '" WHERE ', iso_where)
          else NULL,
          wkt_filter = bbox_wkt,
          quiet = TRUE)
}

pa_polys  <- do.call(rbind, lapply(poly_files, read_and_filter))
pa_points <- do.call(rbind, lapply(point_files, read_and_filter))

# WDPA's raw polygons commonly contain self-intersections/other topology
# errors that s2 (sf's default spherical geometry engine for lon/lat data)
# rejects outright -- e.g. "Loop 0 edge N crosses loop 1 edge M". Repair
# before any geometric operation.
pa_polys <- st_make_valid(pa_polys)

##############################################################################
## STEP 1: Create a Rectangular Study Area
##############################################################################
pas_all_geom <- st_union(c(st_geometry(pa_polys), st_geometry(pa_points)))

study_area_rect <- st_minimum_rotated_rectangle(pas_all_geom)
# CAVEAT (inherited from the manual): PA data is in geographic (lon/lat)
# coordinates, so a 50,000 m buffer here is only approximate -- degrees
# aren't a constant distance. For a landscape at higher latitudes or where
# precise buffer distance matters, project to a local equal-distance/UTM
# CRS before buffering, then project back, e.g.:
#   study_area_rect_proj <- st_transform(study_area_rect, <your UTM EPSG>)
#   study_area_buffered_proj <- st_buffer(study_area_rect_proj, 50000, endCapStyle = "FLAT")
#   study_area <- st_transform(study_area_buffered_proj, st_crs(study_area_rect))
study_area <- st_buffer(study_area_rect, dist = 50000, endCapStyle = "FLAT")
st_write(study_area, "study_area.shp", delete_layer = TRUE)

study_area_vect <- vect(study_area)
study_area_sf   <- study_area

##############################################################################
## STEP 2: Apply WDPA best-practice filters, then remove PAs < 35 km^2
##############################################################################
# Best-practice filters used by Brennan et al. (per the paper's Methods):
#  - drop PAs that didn't report an area
#  - drop 'Proposed' status
#  - drop 'UNESCO-MAB Biosphere Reserve' designation
clean_wdpa <- function(x) {
  x[!is.na(x$REP_AREA) & x$REP_AREA > 0 &
    x$STATUS != "Proposed" &
    !grepl("UNESCO-MAB Biosphere Reserve", x$DESIG_ENG, ignore.case = TRUE), ]
}
pa_polys_clean  <- clean_wdpa(pa_polys)
pa_points_clean <- clean_wdpa(pa_points)

# Area from geometry for polygons (recommended over the attribute field);
# reported area (km^2 -> m^2) for point-only records, since they have no polygon.
pa_polys_clean$area_m2  <- as.numeric(st_area(pa_polys_clean))
pa_points_clean$area_m2 <- pa_points_clean$REP_AREA * 1e6

pa_polys_filtered  <- pa_polys_clean[pa_polys_clean$area_m2 > 35000000, ]
pa_points_filtered <- pa_points_clean[pa_points_clean$area_m2 > 35000000, ]

st_write(pa_polys_filtered,  "PAs_filtered_polygons.shp", delete_layer = TRUE)
st_write(pa_points_filtered, "PAs_filtered_points.shp",   delete_layer = TRUE)

##############################################################################
## STEP 3: Human Footprint + Slope
##############################################################################
# --- 3a) Mosaic your local 2020 HFP tiles (100m product) ---
hfp_tiles <- list.files(hfp_dir, pattern = "\\.tif$", full.names = TRUE)
hfp_vrt   <- vrt(hfp_tiles)   # virtual mosaic, doesn't load everything into memory

# ALTERNATIVE (closer to the paper's actual dataset): comment the two lines
# above and instead point this at a downloaded figshare 2000-2018 HFP file:
# hfp_vrt <- rast("path/to/figshare_HFP_<year>.tif")

hfp_clip <- crop(hfp_vrt, project(study_area_vect, crs(hfp_vrt))) |>
  mask(project(study_area_vect, crs(hfp_vrt)))
hfp_clip <- project(hfp_clip, "EPSG:4326")  # align to WDPA's geographic CRS

# --- 3b) DEM -> slope, via elevatr ---
# elevatr 0.99.x's get_elev_raster() has a bug parsing sf POLYGON input
# directly (st_coordinates() dispatch throws "second argument must be a
# list" inside elevatr:::loc_check -> coord_3). Work around it by passing
# the study area's bbox corners as a plain x/y data frame instead -- with
# clip = "bbox" the result is identical (DEM cropped to the bbox either way).
study_area_bbox <- st_bbox(study_area_sf)
loc_df <- data.frame(x = c(study_area_bbox["xmin"], study_area_bbox["xmax"]),
                      y = c(study_area_bbox["ymin"], study_area_bbox["ymax"]))
dem <- get_elev_raster(locations = loc_df, prj = st_crs(study_area_sf)$wkt, z = 9, clip = "bbox")
dem <- rast(dem)
slope <- terrain(dem, v = "slope", unit = "degrees")

# --- 3c) Clip + align ---
slope_clip <- crop(slope, study_area_vect) |> mask(study_area_vect)
slope_resampled <- resample(slope_clip, hfp_clip, method = "bilinear")

writeRaster(hfp_clip, "hfp_clip.tif", overwrite = TRUE)
writeRaster(slope_resampled, "slope_resampled.tif", overwrite = TRUE)

##############################################################################
## STEP 4: Build the Resistance-to-Movement Surface
##############################################################################
# *** See caveat #1 at the top of this script. This is the manual's
# single-variable (HFI-only) approximation of the paper's full HFI+NDVI
# mixed-effects model. ***
# Use global() rather than values() -- global() streams the raster block by
# block to compute min/max without ever materializing the whole thing as an
# in-memory vector, which is what was blowing past the vector memory limit.
hfp_min <- global(hfp_clip, "min", na.rm = TRUE)[1, 1]
hfp_max <- global(hfp_clip, "max", na.rm = TRUE)[1, 1]

hfp_adj <- app(hfp_clip, fun = function(x) ifelse(x == 0, 0.1, x))

permeability <- app(hfp_adj, fun = function(x) {
  (x^(-0.014) - hfp_max^(-0.014)) / (hfp_min^(-0.014) - hfp_max^(-0.014))
})

resistance_raw <- 1 - permeability
resistance_noZero <- app(resistance_raw, fun = function(x) ifelse(x == 0, 0.0001, x))

writeRaster(resistance_noZero, "resistance_noZero.tif", overwrite = TRUE)

##############################################################################
## STEP 5: Modify Resistance by Slope
##############################################################################
slope_max <- global(slope_resampled, "max", na.rm = TRUE)[1, 1]
resistance_slopeAdj <- resistance_noZero^(1 - (slope_resampled / slope_max))
writeRaster(resistance_slopeAdj, "resistance_slopeAdj.tif", overwrite = TRUE)

##############################################################################
#Start here if 1-5 are done
##############################################################################

library(sf); library(terra)
base_dir <- "~/Desktop/ConnectivityWork"
setwd("~/Desktop/ConnectivityWork/PAI_replication_outputs")

pa_polys_filtered  <- readRDS("pa_polys_filtered_checkpoint.rds")
pa_points_filtered <- readRDS("pa_points_filtered_checkpoint.rds")
study_area_sf   <- readRDS("study_area_checkpoint.rds")
study_area_vect <- vect(study_area_sf)

resistance_slopeAdj <- rast("resistance_slopeAdj.tif")
resistance_final <- resistance_slopeAdj  # matches Step 6's else-branch when RESAMPLE_COARSE = FALSE


##############################################################################
## STEP 6: Resample to Coarser Resolution (optional -- skip for small landscapes)
##############################################################################
RESAMPLE_COARSE <- TRUE  # 1.1 billion cells at full 100m res -- rasterize() in Step 7 can't
                          # block-process like app()/crop() do, so it tries to allocate the
                          # whole ~4.5GB grid at once and aborts on an 8GB machine.

# fact=8 (~800m, ~9.6M valid Circuitscape nodes) still OOM-killed the Step 9 Julia
# run partway through a one-to-all solve across 425 focal points -- each of those
# is a separate linear-system solve over the whole graph, and memory pressure
# built up until macOS killed the process. fact=25 (~2.5km, ~1M nodes) trades
# resolution for something that will actually finish on 8GB RAM.
RESAMPLE_FACT <- 25

if (RESAMPLE_COARSE) {
  resistance_final <- project(resistance_slopeAdj, "ESRI:54009")  # Mollweide
  resistance_final <- aggregate(resistance_final, fact = RESAMPLE_FACT, fun = "mean")
  writeRaster(resistance_final, "resistance_final.tif", overwrite = TRUE)
} else {
  resistance_final <- resistance_slopeAdj
}

##############################################################################
## STEP 7: Rasterize PA Centroids
##############################################################################
# Polygons -> point-on-surface (guaranteed inside the polygon).
# Point-only WDPA records -> used as-is (they have no polygon to take a
# centroid from).
centroids_poly  <- st_point_on_surface(pa_polys_filtered)
centroids_point <- pa_points_filtered  # already point geometries

common_cols <- intersect(names(centroids_poly), names(centroids_point))
centroids <- rbind(centroids_poly[, common_cols], centroids_point[, common_cols])

centroids$PA_ID <- seq_len(nrow(centroids))

# rasterize() does not reproject its inputs to match -- when RESAMPLE_COARSE
# reprojects resistance_final to Mollweide (meters) but centroids is still
# WGS84 (degrees), every point falls outside the raster's coordinate range
# and you silently get an all-NA raster with no error. Reproject a copy for
# this call only; keep `centroids` itself in WGS84 for Step 10's outputs/joins.
centroids_for_raster <- project(vect(centroids), crs(resistance_final))
pa_raster <- rasterize(centroids_for_raster, resistance_final, field = "PA_ID")
writeRaster(pa_raster, "pa_centroids.tif", overwrite = TRUE)

# keep the SITE_ID <-> PA_ID lookup table for joining results back later.
# NOTE: this WDPA vintage (Jul2026) renamed the classic WDPAID/WDPA_PID
# identifier fields to SITE_ID/SITE_PID (Protected Planet's schema unification
# with OECM records) -- neither pa_polys_filtered nor pa_points_filtered has a
# WDPAID column anymore. SITE_ID holds the same underlying WDPA ID values.
write.csv(st_drop_geometry(centroids[, c("PA_ID", "SITE_ID", "NAME", "area_m2")]),
          "PA_ID_lookup.csv", row.names = FALSE)

##############################################################################
## STEP 8: Export Layers to ASCII for Circuitscape
##############################################################################
writeRaster(resistance_final, "resistance.asc", filetype = "AAIGrid",
            overwrite = TRUE, NAflag = -9999)
writeRaster(pa_raster, "pa_centroids.asc", filetype = "AAIGrid",
            overwrite = TRUE, NAflag = -9999)

stopifnot(identical(dim(resistance_final), dim(pa_raster)))

##############################################################################
## STEP 9: Run Circuitscape
##############################################################################
## do this directly in julia ##

# If calling Julia from R gives you trouble (e.g., `system()` can't find Julia on your PATH, or environment/package issues), run Circuitscape directly from a Julia session or terminal instead — outside of R entirely:
# 
# 1. Open a terminal (or the Julia application) and launch Julia by typing `julia`.
# 2. At the Julia prompt, run:
# ```julia
# cd("/Users/colleenmiller/Desktop/ConnectivityWork/PAI_replication_outputs")
# using Circuitscape
# compute("pai_config.ini")
# ```
#    (Use the full file path to `pai_config.ini` if it isn't in Julia's current working directory — check with `pwd()` in Julia, or set the directory first with `cd("your/path/here")`.)
# 3. Alternatively, run it directly from the terminal without opening an interactive Julia session:
# ```bash
# julia -e 'using Circuitscape; compute("pai_config.ini")'
# ```
#    from within the folder containing your `.ini` file and ASCII rasters.
# 4. Once finished, return to R to read and process the output files as shown in Step 10 below — R doesn't need to have launched the Julia process to read files Julia produced.
#                                            

## R code if it worke d##

# julia_path <- Sys.which("julia")
# if (julia_path == "") {
#   message("Julia not found on PATH. Install it (https://julialang.org/downloads/) ",
#           "and run `using Pkg; Pkg.add(\"Circuitscape\")` in a Julia session before continuing.")
# }
# 
# ini_content <- "
# [Circuitscape mode]
# data_type = raster
# scenario = one-to-all
# 
# [Habitat raster or graph]
# habitat_file = resistance.asc
# habitat_map_is_resistances = True
# 
# [Short circuit regions (aka polygons)]
# point_file = pa_centroids.asc
# 
# [Output options]
# write_cur_maps = False
# output_file = pai_results
# "
# writeLines(ini_content, "pai_config.ini")
# 
# if (julia_path != "") {
#   system("julia -e 'using Circuitscape; compute(\"pai_config.ini\")'")
# } else {
#   message("Skipping automatic Circuitscape run -- run pai_config.ini manually in Julia, ",
#           "then continue with Step 10.")
# }

##############################################################################
## STEP 10: Process Results and Derive PAI
##############################################################################
# NOTE: confirm the exact output filename Circuitscape produced in this
# folder for your installed version before running this line.
results_file <- "pai_results_effective_resistances.txt"

if (file.exists(results_file)) {
  pai_results <- read.csv(results_file, sep = "\t")
  names(pai_results) <- c("PA_ID", "Reff")

  lookup <- read.csv("PA_ID_lookup.csv")
  pai_results <- merge(pai_results, lookup, by = "PA_ID")

  pas_final <- merge(centroids, pai_results, by = "PA_ID")
  st_write(pas_final, "PAs_with_PAI.shp", delete_layer = TRUE)

  landscape_PAI <- median(pai_results$Reff, na.rm = TRUE)
  print(landscape_PAI)

  ## ---- Optional: validate against the paper's own published PAI values ----
  # ConnectivityWork/6473366/PAI.csv holds Brennan et al.'s original PAI
  # values (May 2020 WDPA), from before the WDPAID -> SITE_ID rename, so it
  # still uses the old field name. Matching your SITE_ID against its WDPAID
  # (same underlying ID values, just renamed) lets you spot-check PAs your
  # landscape shares with the original global run. Differences are expected
  # given the WDPA-vintage and permeability-method deviations noted above --
  # this is a sanity check, not an exact-match test.
  base_dir <- "~/Desktop/ConnectivityWork"
  
  published_pai_path <- file.path(base_dir, "6473366", "PAI.csv")
  if (file.exists(published_pai_path)) {
    published_pai <- read.csv(published_pai_path)
    compare <- merge(pai_results, published_pai, by.x = "SITE_ID", by.y = "WDPAID",
                     suffixes = c("_yours", "_published"))
    print(head(compare[, c("SITE_ID", "Reff", "pai")]))
    if (nrow(compare) > 2) {
      cat("Pearson correlation (yours vs. published):",
          cor(compare$Reff, compare$pai, use = "complete.obs"), "\n")
    }
  }
} else {
  message("Circuitscape output not found yet -- run Step 9 first (or run it manually in Julia).")
}

##############################################################################
## STEP 11: Map Results
##############################################################################
# Reads PAs_with_PAI.shp fresh from disk rather than relying on pas_final
# still being in memory, so this step works standalone in a resumed session
# too. Joins Reff back onto the actual PA polygon boundaries (PAs_filtered_
# polygons.shp) for a proper choropleth instead of plotting centroid dots;
# point-only WDPA records (no polygon boundary) are overlaid separately.
#
# NOTE: at coarse resolution, rasterize() in Step 7 can only keep one PA_ID
# per grid cell -- when two PAs' centroids land in the same coarse cell, one
# silently overwrites the other. PAs that lost their Reff this way show up
# gray/uncolored below rather than being hidden from the map.
pts         <- st_read("PAs_with_PAI.shp", quiet = TRUE)
polys       <- st_read("PAs_filtered_polygons.shp", quiet = TRUE)
points_only <- st_read("PAs_filtered_points.shp", quiet = TRUE)
study_area_map <- st_read("study_area.shp", quiet = TRUE)

reff_lookup <- st_drop_geometry(pts)[, c("SITE_ID_x", "Reff")]
names(reff_lookup) <- c("SITE_ID", "Reff")

polys_reff  <- merge(polys, reff_lookup, by = "SITE_ID", all.x = TRUE)
points_reff <- merge(points_only, reff_lookup, by = "SITE_ID", all.x = TRUE)

message(sum(!is.na(polys_reff$Reff)), " of ", nrow(polys_reff),
        " polygon PAs have a Reff value; ",
        sum(!is.na(points_reff$Reff)), " of ", nrow(points_reff),
        " point-only PAs have a Reff value.")

reff_range <- range(polys_reff$Reff, na.rm = TRUE)
pal <- colorRampPalette(c("#2c7bb6", "#ffffbf", "#d7191c"))(100)
breaks <- seq(reff_range[1], reff_range[2], length.out = 101)
poly_cols  <- ifelse(is.na(polys_reff$Reff), "grey85",
                      pal[pmin(100, pmax(1, findInterval(polys_reff$Reff, breaks, all.inside = TRUE)))])
point_cols <- ifelse(is.na(points_reff$Reff), "grey60",
                      pal[pmin(100, pmax(1, findInterval(points_reff$Reff, breaks, all.inside = TRUE)))])

png("PAI_map.png", width = 1800, height = 1500, res = 170)
par(mar = c(1, 1, 3, 1))
plot(st_geometry(study_area_map), col = "grey96", border = "grey70",
     main = "Protected Area Isolation (Circuitscape Effective Resistance)\nSouth Africa -- Naidoo-style regional approximation")
plot(st_geometry(polys_reff), col = poly_cols, border = "grey30", lwd = 0.3, add = TRUE)
plot(st_geometry(points_reff), col = point_cols, pch = 21, bg = point_cols, cex = 0.8, add = TRUE)

legend_vals <- round(seq(reff_range[1], reff_range[2], length.out = 5), 2)
legend("bottomleft", legend = legend_vals,
       fill = pal[round(seq(1, 100, length.out = 5))],
       title = "Reff (higher = more isolated)", bty = "n", cex = 0.85)
legend("topleft", legend = "no Reff (rasterize collision at coarse res)",
       fill = "grey85", bty = "n", cex = 0.75)
dev.off()
message("wrote PAI_map.png")
  