library(terra)

base_dir <- "D:/repositories/ConnectivityWork"
source_root <- file.path(base_dir, "WWF_PAI_outputs_all_years")
out_root <- file.path(base_dir, "WWF_PAI_outputs_all_years_nocorridors")
years <- 2000:2024
barrier_factor <- 10

dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

args <- commandArgs(trailingOnly = TRUE)
run_mode <- if (length(args) == 0) "prep" else args[1]

landscapes <- basename(list.dirs(source_root, recursive = FALSE, full.names = TRUE))
jobs <- expand.grid(landscape = landscapes, year = years, stringsAsFactors = FALSE)
jobs$source_year_dir <- file.path(source_root, jobs$landscape, jobs$year)
jobs$out_year_dir <- file.path(out_root, jobs$landscape, jobs$year)
jobs <- jobs[file.exists(file.path(jobs$source_year_dir, "resistance_preContext.tif")), ]

if (run_mode == "prep") {
  for (i in seq_len(nrow(jobs))) {
    source_year_dir <- jobs$source_year_dir[i]
    out_year_dir <- jobs$out_year_dir[i]
    config_path <- file.path(out_year_dir, "pai_config.ini")
    if (file.exists(config_path)) next

    dir.create(out_year_dir, recursive = TRUE, showWarnings = FALSE)
    resistance <- rast(file.path(source_year_dir, "resistance_preContext.tif"))
    barrier_path <- file.path(source_root, jobs$landscape[i], "barrier_mask.tif")
    if (file.exists(barrier_path)) {
      barrier_mask <- rast(barrier_path)
      resistance <- ifel(barrier_mask, resistance * barrier_factor, resistance)
    }

    resistance_path <- file.path(out_year_dir, "resistance.asc")
    writeRaster(resistance, resistance_path, filetype = "AAIGrid", overwrite = TRUE, NAflag = -9999)

    point_path <- file.path(source_root, jobs$landscape[i], "pa_centroids.asc")
    ini_content <- sprintf('
[Circuitscape mode]
data_type = raster
scenario = one-to-all

[Habitat raster or graph]
habitat_file = %s
habitat_map_is_resistances = True

[Short circuit regions (aka polygons)]
point_file = %s

[Output options]
write_cur_maps = False
output_file = %s
', resistance_path, point_path, file.path(out_year_dir, "pai_results"))
    writeLines(ini_content, config_path)
    message(jobs$landscape[i], " ", jobs$year[i], " no-corridor input ready.")
  }

  pairs_julia <- paste0(
    "[",
    paste0('("', jobs$landscape, '", ', jobs$year, ")", collapse = ", "),
    "]"
  )

  julia_script <- sprintf('
using Circuitscape, DelimitedFiles

pairs = %s

for (name, year) in pairs
    year_dir = joinpath("%s", name, string(year))
    cfg_path = joinpath(year_dir, "pai_config.ini")
    result_path = joinpath(year_dir, "pai_results_effective_resistances.txt")
    if isfile(result_path)
        println("skip (already done): ", name, " ", year)
        continue
    end
    try
        println("=== Running no-corridor Circuitscape for ", name, " ", year, " ===")
        result = compute(cfg_path)
        open(result_path, "w") do io
            println(io, "PA_ID\\tReff")
            writedlm(io, result, \'\\t\')
        end
        println("wrote ", result_path)
    catch e
        println("FAILED: ", name, " ", year, " -- ", e)
    end
end
', pairs_julia, gsub("\\\\", "/", out_root))

  writeLines(julia_script, file.path(out_root, "run_nocorridors_circuitscape.jl"))
}

if (run_mode == "results") {
  node_results <- list()
  landscape_results <- list()

  for (i in seq_len(nrow(jobs))) {
    with_path <- file.path(jobs$source_year_dir[i], "pai_results_effective_resistances.txt")
    without_path <- file.path(jobs$out_year_dir[i], "pai_results_effective_resistances.txt")
    if (!file.exists(with_path) || !file.exists(without_path)) next

    with_corridors <- read.delim(with_path)
    without_corridors <- read.delim(without_path)
    names(with_corridors) <- c("PA_ID", "Reff_with_corridors")
    names(without_corridors) <- c("PA_ID", "Reff_without_corridors")
    comparison <- merge(with_corridors, without_corridors, by = "PA_ID")
    comparison$landscape <- jobs$landscape[i]
    comparison$year <- jobs$year[i]
    comparison$Reff_change_with_minus_without <- comparison$Reff_with_corridors - comparison$Reff_without_corridors
    comparison$Reff_percent_change <- 100 * comparison$Reff_change_with_minus_without / comparison$Reff_without_corridors
    comparison <- comparison[, c("landscape", "year", "PA_ID", "Reff_with_corridors", "Reff_without_corridors", "Reff_change_with_minus_without", "Reff_percent_change")]

    pai_with <- median(comparison$Reff_with_corridors, na.rm = TRUE)
    pai_without <- median(comparison$Reff_without_corridors, na.rm = TRUE)
    landscape_comparison <- data.frame(
      landscape = jobs$landscape[i],
      year = jobs$year[i],
      n_nodes = nrow(comparison),
      PAI_with_corridors = pai_with,
      PAI_without_corridors = pai_without,
      PAI_change_with_minus_without = pai_with - pai_without,
      PAI_percent_change = 100 * (pai_with - pai_without) / pai_without
    )

    write.csv(comparison, file.path(jobs$out_year_dir[i], "node_score_comparison.csv"), row.names = FALSE)
    node_results[[length(node_results) + 1]] <- comparison
    landscape_results[[length(landscape_results) + 1]] <- landscape_comparison
  }

  write.csv(do.call(rbind, node_results), file.path(out_root, "corridor_node_score_comparison_all_years.csv"), row.names = FALSE)
  write.csv(do.call(rbind, landscape_results), file.path(out_root, "corridor_landscape_PAI_comparison_all_years.csv"), row.names = FALSE)
}
