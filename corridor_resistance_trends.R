##############################################################################
# Corridor resistance over time -- mean underlying (pre-corridor-discount)
# HFP+slope resistance per corridor polygon, per year.
#
# This is a standalone analysis on top of pai_wwf_workflow.r's multi-year
# output tree (WWF_PAI_outputs/<landscape>/<year>/) -- run it after Steps
# 1-8 of that script have prepped whichever (landscape, year) pairs you
# want covered. It does NOT need Circuitscape/Step 9 to have run: it reads
# resistance_preContext.tif (written by prep_landscape_year(), the resistance
# surface BEFORE the corridor_factor/barrier_factor burn-in is applied) and
# corridors.shp (written by prep_landscape_static(), the individual corridor
# polygons with their original identity) directly.
#
# "Underlying" resistance, not the value actually fed to Circuitscape: this
# reflects real landscape condition (HFP-derived permeability + slope)
# inside each corridor polygon as it changes year to year, independent of
# the fixed ~90% discount our own model applies to make corridors permeable
# in the Circuitscape surface. If you want the as-modeled (post-discount)
# value instead, multiply by whatever corridor_factor prep_landscape_year()
# was called with (default 0.1) -- it's a flat per-cell multiplier, so the
# trend shape is identical either way, just the ratio changes.
##############################################################################
suppressMessages({
  library(sf)
  library(terra)
})

base_dir <- path.expand("~/Desktop/ConnectivityWork")
out_root <- file.path(base_dir, "WWF_PAI_outputs")  # pai_wwf_workflow.r's multi-year tree
years <- seq(2000, 2018, by = 3)  # must match pai_wwf_workflow.r's `years`

landscape_names <- basename(list.dirs(out_root, recursive = FALSE))

results <- list()
for (name in landscape_names) {
  corridor_path <- file.path(out_root, name, "corridors.shp")
  if (!file.exists(corridor_path)) {
    message(name, ": no corridors.shp (no corridor_files for this landscape, or static prep hasn't run yet) -- skipping.")
    next
  }
  corridors <- st_read(corridor_path, quiet = TRUE)

  for (year in years) {
    resistance_path <- file.path(out_root, name, as.character(year), "resistance_preContext.tif")
    if (!file.exists(resistance_path)) {
      message(name, " ", year, ": no resistance_preContext.tif yet -- run pai_wwf_workflow.r's Steps 1-8 for this year first.")
      next
    }
    r <- rast(resistance_path)
    corridors_vect <- project(vect(corridors), crs(r))
    mean_vals <- terra::extract(r, corridors_vect, fun = mean, na.rm = TRUE)

    results[[paste(name, year)]] <- data.frame(
      landscape = name,
      year = year,
      corridor_PA_ID = corridors$PA_ID,
      corridor_name = corridors$node_nm,
      mean_resistance = mean_vals[[2]]
    )
  }
}

if (length(results) == 0) {
  message("No (landscape, year) pairs with both corridors.shp and resistance_preContext.tif found -- ",
          "run pai_wwf_workflow.r's Steps 1-8 first.")
} else {
  combined <- do.call(rbind, results)
  out_path <- file.path(out_root, "corridor_resistance_trends.csv")
  write.csv(combined, out_path, row.names = FALSE)
  message("Wrote ", out_path, " -- ", nrow(combined), " (corridor, year) row(s) across ",
          length(unique(combined$landscape)), " landscape(s), ",
          length(unique(combined$year)), " year(s).")
}
