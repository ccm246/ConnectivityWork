# Manual: Calculating Protected Area Isolation (PAI)

This manual describes how to calculate Protected Area Isolation (PAI), a functional connectivity indicator based on circuit theory, following the methodology of Brennan et al. (2022, *Science*) and its subsequent application in Naidoo et al. (2025, *PNAS*). It assumes you are starting with a shapefile of all protected areas (PAs) in your landscape of interest.

Two complete workflows are provided:
- **Part A: ArcGIS Pro** — step-by-step tool instructions.
- **Part B: R** — equivalent scripted workflow.

Both parts follow the same 10 steps and produce the same outputs, so you can mix and match tools if needed (e.g., prepare layers in ArcGIS and run Circuitscape in R).

---

# PART A: ArcGIS Pro Workflow

## Step 1: Create a Rectangular Study Area

**1a)** Open the **Minimum Bounding Geometry** tool.
- Input Features: your PA shapefile
- Output Feature Class: choose a name (e.g., `study_area_rect`)
- Geometry Type: **Rectangle By Area**
- Run the tool.

**1b)** Open the **Buffer** tool.
- Input Features: the rectangle created in 1a
- Output Feature Class: choose a name (e.g., `study_area_buffered`)
- Distance: **50 Kilometers**
- End Type: **Flat**
- Run the tool.

This buffered rectangle is your Study Area — all subsequent layers are clipped to this extent.

## Step 2: Remove PAs Smaller Than 35 km² (Optional)

This threshold was used in the original PAI paper and its PNAS follow-up. You may lower it for smaller landscapes if appropriate, but be consistent and document your choice.

**2a)** Open the **Select by Attributes** tool.
- Input Rows: your PA shapefile
- Selection Type: **New Selection**
- Field: the field containing PA area
- Operator: **is greater than**
- Value: `35000000` (assuming the area field is in m²; adjust if your field uses a different unit)
- Run the tool, then export the selected features to a new shapefile (e.g., `PAs_filtered.shp`).

## Step 3: Download and Prepare the Human Footprint and Slope Layers

**3a)** Download the Human Footprint (HFP) layer for your year(s) of interest from:
https://figshare.com/articles/figure/An_annual_global_terrestrial_Human_Footprint_dataset_from_2000_to_2018/16571064
Add the raster to your map.

**3b)** In ArcGIS Pro, go to **Add Data → Portal → ArcGIS Online**, and search for **"World Slope GMTED"**. Add this layer to your map.

**3c)** Use the **Extract by Mask** tool to clip each raster to your Study Area (run once per raster):
- Input Raster: HFP layer (or Slope layer)
- Feature Mask Data: your buffered study area rectangle
- Output Raster: choose a name (e.g., hfp_clip)
- In the **Environments** tab, set Output Coordinate System to match your PA shapefile.
- Run the tool for each layer separately.

**3d)** Resample the Slope layer to match the HFP raster's resolution and alignment.
- Open the **Resample** tool.
- Input Raster: clipped Slope layer
- Output Raster: choose a name (e.g., slope_resampled)
- Output Cell Size: set to match the HFP raster
- In the **Environments** tab: set Output Coordinate System to match the PA shapefile, and set **Snap Raster** to the clipped HFP layer.
- Run the tool.

## Step 4: Build the Resistance-to-Movement Surface (HFP → Permeability → Resistance)

**4a)** Use the **Raster Calculator** tool to convert HFP to a permeability surface:

```
Permeability = (Power(Con(hfp_clip == 0, 0.1, hfp_clip), -0.014) - Power(<HFP_max>, -0.014)) / (Power(<HFP_min>, -0.014) - Power(<HFP_max>, -0.014))
```

- Replace `<HFP_max>` and `<HFP_min>` with the actual min/max values of your clipped HFP raster. Find these via **Layer Properties → Source → Statistics**, or the **Raster Properties** geoprocessing tool.
- The `Con(hfp_clip == 0, 0.1, hfp_clip)` portion avoids undefined behavior from raising zero to a negative exponent.
- Name the output raster `Permeability`.

**4b)** Use **Raster Calculator** again:
```
1 - Permeability
```
Name the output `Resistance_raw`.

**4c)** Use **Raster Calculator** to replace zero values (Circuitscape cannot process zero-resistance cells):
```
Con(Resistance_raw == 0, 0.0001, Resistance_raw)
```
Name the output `Resistance_noZero`.

## Step 5: Modify Resistance by Slope

The published equation adjusting resistance (M) by percent slope (s) is:

```
M̂ = M ^ (1 - (s / max(s)))
```

**5a)** Find the maximum slope value in your resampled Slope raster: check **Layer Properties → Source → Statistics** or the **Raster Properties** tool, and note the Maximum value.

**5b)** Use **Raster Calculator**, substituting `<slope_max>` with your actual maximum slope value:
```
Power(Resistance_noZero, (1 - (Slope_resampled / <slope_max>)))
```
Name the output `Resistance_slopeAdj`. **This is your final resistance-to-movement surface.**

## Step 6: Resample to Coarser Resolution (Optional)

Only do this if your landscape is large enough that Circuitscape run-time becomes impractical at native resolution (the original global PAI paper resampled from 1 km² to ~70 km² for this reason; smaller regional applications, such as the Naidoo et al. demonstration landscapes, kept the native 1 km resolution throughout).

**6a)** Open the **Resample** tool.
- Input Raster: `Resistance_slopeAdj`
- Output Cell Size: e.g., ~8,367 m per side (≈70 km² per cell)
- Resampling Technique: **Bilinear** (appropriate for continuous data)
- In the **Environments** tab, set Output Coordinate System to an equal-area projection (e.g., Mollweide).
- Run the tool. This becomes your final resistance surface for Circuitscape. If you skip this step, use `Resistance_slopeAdj` directly.

## Step 7: Rasterize PA Centroids

Using PA centroids, rather than entire PA polygons, as the source and ground of electrical current allows current-flow estimates within PAs rather than assuming uniform flow throughout each PA's boundary.

**7a)** Use the **Feature to Point** tool on your filtered PA shapefile (from Step 2).
- Set **Inside** = True, to force centroids to fall within irregularly-shaped polygons.

**7b)** Use **Add Field** and **Calculate Field** to assign each centroid a unique integer identifier (e.g., a field named `PA_ID`). Circuitscape requires unique integer values to distinguish source/ground nodes.

**7c)** Use the **Point to Raster** tool.
- Input Features: your PA centroid points
- Value Field: `PA_ID`
- Cellsize: match your final resistance surface (from Step 5 or 6)
- In the **Environments** tab, set **Snap Raster** to your resistance surface.
- Run the tool. This produces your PA source/ground raster.

## Step 8: Export Layers to ASCII for Circuitscape

**8a)** Use the **Raster to ASCII** tool separately on:
- Your final resistance surface
- Your PA centroid raster

Verify both outputs have **identical extent, cell size, and number of rows/columns** — use **Raster Properties** or the **Describe** geoprocessing tool to confirm. Mismatches will cause Circuitscape to fail or produce misaligned results.

## Steps 9–10: Run Circuitscape (in R)

Circuitscape is implemented in Julia and does not have a native ArcGIS tool. Continue to **Part B, Steps 9–10** below to run Circuitscape and process results, using the ASCII files exported in Step 8. You can complete Steps 1–8 in ArcGIS and hand off directly to Step 9 without repeating the earlier R steps.

---

# PART B: R Workflow

This section replicates Steps 1–10 entirely in R, using the `sf` and `terra` packages for spatial data handling.

### Required packages
```r
library(sf)      # vector data
library(terra)   # raster data
library(lwgeom)  # minimum rotated rectangle
library(elevatr) # download elevation data for slope calculation
```

## Step 1: Create a Rectangular Study Area

```r
pas <- st_read("PAs.shp")

# Minimum-area rotated bounding rectangle around all PAs
study_area_rect <- st_minimum_rotated_rectangle(st_union(pas))

# Buffer by 50 km with flat (square) end caps
study_area <- st_buffer(study_area_rect, dist = 50000, endCapStyle = "FLAT")

st_write(study_area, "study_area.shp")
```

## Step 2: Remove PAs Smaller Than 35 km² (Optional)

```r
# If an area field already exists in the shapefile attribute table:
pas_filtered <- pas[pas$Area_m2 > 35000000, ]

# Recommended: calculate area directly from geometry to avoid relying on
# a potentially outdated attribute field
pas$area_m2 <- as.numeric(st_area(pas))
pas_filtered <- pas[pas$area_m2 > 35000000, ]

st_write(pas_filtered, "PAs_filtered.shp")
```

## Step 3: Download and Prepare the Human Footprint and Slope Layers

Download HFP manually from figshare (link in Part A, Step 3a). For the slope layer, download a DEM using `elevatr` and derive slope from it.

```r
hfp <- rast("HFP_2018.tif")
study_area_vect <- vect("study_area.shp")
study_area_sf <- st_read("study_area.shp")

# Download a DEM covering the study area using elevatr
# z = zoom level; higher = finer resolution (z = 9 is roughly ~300m at the equator)
dem <- get_elev_raster(locations = study_area_sf, z = 9, clip = "bbox")
dem <- rast(dem)  # convert from raster package format to terra

# Derive slope (in degrees) from the DEM
slope <- terrain(dem, v = "slope", unit = "degrees")

# Clip both HFP and slope to the study area
hfp_clip <- crop(hfp, study_area_vect) |> mask(study_area_vect)
slope_clip <- crop(slope, study_area_vect) |> mask(study_area_vect)

# Resample slope to match HFP resolution and alignment
slope_resampled <- resample(slope_clip, hfp_clip, method = "bilinear")

writeRaster(hfp_clip, "hfp_clip.tif", overwrite = TRUE)
writeRaster(slope_resampled, "slope_resampled.tif", overwrite = TRUE)
```

## Step 4: Build the Resistance-to-Movement Surface

```r
hfp_vals <- values(hfp_clip, na.rm = TRUE)
hfp_min <- min(hfp_vals)
hfp_max <- max(hfp_vals)

# Avoid zero HFP before the power transform
hfp_adj <- app(hfp_clip, fun = function(x) ifelse(x == 0, 0.1, x))

# Convert to permeability using the power-law relationship
permeability <- app(hfp_adj, fun = function(x) {
  (x^(-0.014) - hfp_max^(-0.014)) / (hfp_min^(-0.014) - hfp_max^(-0.014))
})

resistance_raw <- 1 - permeability

# Replace zero-resistance cells (Circuitscape cannot process these)
resistance_noZero <- app(resistance_raw, fun = function(x) ifelse(x == 0, 0.0001, x))

writeRaster(resistance_noZero, "resistance_noZero.tif", overwrite = TRUE)
```

## Step 5: Modify Resistance by Slope

```r
slope_max <- max(values(slope_resampled, na.rm = TRUE))

resistance_slopeAdj <- resistance_noZero^(1 - (slope_resampled / slope_max))

writeRaster(resistance_slopeAdj, "resistance_slopeAdj.tif", overwrite = TRUE)
```

This is your final resistance-to-movement surface.

## Step 6: Resample to Coarser Resolution (Optional)

Only necessary for large landscapes where Circuitscape run-time is a concern.

```r
resistance_final <- project(resistance_slopeAdj, "ESRI:54009")  # Mollweide equal-area

# Aggregate factor depends on your starting resolution;
# e.g., factor = 8 for 1km cells to approximate ~70 km2 cells
resistance_final <- aggregate(resistance_final, fact = 8, fun = "mean")

writeRaster(resistance_final, "resistance_final.tif", overwrite = TRUE)
```

If skipping this step, treat `resistance_slopeAdj` as your final surface going forward.

## Step 7: Rasterize PA Centroids

Brennan et al. used PA centroids, rather than entire PA polygons, as the source and ground of electrical current, allowing current-flow estimates within PAs rather than assuming uniform flow throughout each PA's boundary.

```r
pas_filtered$PA_ID <- seq_len(nrow(pas_filtered))

# st_point_on_surface guarantees the point falls inside the polygon,
# even for irregularly-shaped PAs
centroids <- st_point_on_surface(pas_filtered)

pa_raster <- rasterize(vect(centroids), resistance_slopeAdj, field = "PA_ID")

writeRaster(pa_raster, "pa_centroids.tif", overwrite = TRUE)
```

## Step 8: Export Layers to ASCII for Circuitscape

```r
writeRaster(resistance_slopeAdj, "resistance.asc", filetype = "AAIGrid",
            overwrite = TRUE, NAflag = -9999)
writeRaster(pa_raster, "pa_centroids.asc", filetype = "AAIGrid",
            overwrite = TRUE, NAflag = -9999)

# Sanity check: confirm both rasters have identical dimensions
identical(dim(resistance_slopeAdj), dim(pa_raster))
```

## Step 9: Run Circuitscape

First, write the Circuitscape configuration file (this step is the same regardless of which method you use to launch Julia below):

```r
ini_content <- "
[Circuitscape mode]
data_type = raster
scenario = one-to-all

[Habitat raster or graph]
habitat_file = resistance.asc
habitat_map_is_resistances = True

[Short circuit regions (aka polygons)]
point_file = pa_centroids.asc

[Output options]
write_cur_maps = False
output_file = pai_results
"
writeLines(ini_content, "pai_config.ini")
```

### Option 1: Call Julia from R

```r
# Requires Julia and Circuitscape.jl installed
# (in Julia: using Pkg; Pkg.add("Circuitscape"))
system("julia -e 'using Circuitscape; compute(\"pai_config.ini\")'")
```

Circuitscape will automatically iterate over every PA_ID in the point file producing one Reff value per PA.

### Option 2: Run Circuitscape Directly in Julia

If calling Julia from R gives you trouble (e.g., `system()` can't find Julia on your PATH, or environment/package issues), run Circuitscape directly from a Julia session or terminal instead — outside of R entirely:

1. Open a terminal (or the Julia application) and launch Julia by typing `julia`.
2. At the Julia prompt, run:
```julia
cd("/Users/colleenmiller/Desktop/ConnectivityWork/PAI_replication_outputs")
using Circuitscape
compute("pai_config.ini")
```
   (Use the full file path to `pai_config.ini` if it isn't in Julia's current working directory — check with `pwd()` in Julia, or set the directory first with `cd("your/path/here")`.)
3. Alternatively, run it directly from the terminal without opening an interactive Julia session:
```bash
julia -e 'using Circuitscape; compute("pai_config.ini")'
```
   from within the folder containing your `.ini` file and ASCII rasters.
4. Once finished, return to R to read and process the output files as shown in Step 10 below — R doesn't need to have launched the Julia process to read files Julia produced.

## Step 10: Process Results and Derive PAI

```r
# Read Circuitscape's one-to-all output (per-PA effective resistance table)
# NOTE: verify the exact output filename/column names Circuitscape produces
# for your installed version by inspecting the output directory after a test run
pai_results <- read.csv("pai_results_effective_resistances.txt", sep = "\t")
names(pai_results) <- c("PA_ID", "Reff")

# Join per-PA isolation values back to the PA shapefile
pas_final <- merge(pas_filtered, pai_results, by = "PA_ID")
st_write(pas_final, "PAs_with_PAI.shp")

# Derive a single landscape-level PAI value as the median of per-PA values
# (analogous to how national-level PAI was derived from per-PA values
# in the original publication)
landscape_PAI <- median(pai_results$Reff, na.rm = TRUE)
landscape_PAI
```

The final results are 1) a per-PA isolation map (shapefile), a per-PA isolation table, and 3) a single landscape-level summary number for PAI.

---

## Final Notes

- **Verify Circuitscape output format before a full run.** Output file naming and column structure can vary slightly by Circuitscape version — run a quick test on a small subset of PAs first to confirm the output matches what this manual assumes.
- **Be consistent with the 35 km² PA size threshold** (Step 2) across time points or landscapes if you're making comparisons — changing this threshold changes which PAs are included as sources/destinations of movement.
- **Match resolution choices to landscape size.** Global-scale analyses resampled to ~70 km² for computational feasibility; smaller regional landscapes can typically remain at native (e.g., 1 km) resolution.
