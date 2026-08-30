base_dir <- "D:/repositories/ConnectivityWork"
input_file <- file.path(base_dir, "WWF_PAI_outputs_all_years_nocorridors", "corridor_landscape_PAI_comparison_all_years.csv")
output_dir <- file.path(base_dir, "WWF_PAI_outputs_all_years_nocorridors", "plots")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

results <- read.csv(input_file)
landscapes <- sort(unique(results$landscape))
colors <- setNames(hcl.colors(length(landscapes), "Dark 3"), landscapes)

png(file.path(output_dir, "current_PAI_score.png"), width = 1800, height = 1100, res = 160)
layout(matrix(c(1, 2), nrow = 1), widths = c(4.7, 1.5))
par(mar = c(5, 5, 4, 1))
plot(range(results$year), range(results$PAI_without_corridors), type = "n", xlab = "Year", ylab = "Current PAI score", main = "Current PAI score by landscape", xaxt = "n", las = 1, cex.lab = 1.2, cex.main = 1.35)
axis(1, at = seq(min(results$year), max(results$year), 2))
grid(col = "grey90")
for (landscape in landscapes) {
  x <- results[results$landscape == landscape, ]
  lines(x$year, x$PAI_without_corridors, col = colors[landscape], lwd = 2.5)
}
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", legend = landscapes, col = colors, lwd = 2.5, title = "Landscape", bty = "n", cex = 1.05)
dev.off()

png(file.path(output_dir, "potential_corridor_improvement_PAI_difference.png"), width = 1800, height = 1100, res = 160)
layout(matrix(c(1, 2), nrow = 1), widths = c(4.7, 1.5))
par(mar = c(5, 5, 4, 1))
plot(range(results$year), range(c(0, results$PAI_change_with_minus_without)), type = "n", xlab = "Year", ylab = "Potential corridor improvement (PAI difference)", main = "Potential corridor improvement by landscape", xaxt = "n", las = 1, cex.lab = 1.2, cex.main = 1.35)
axis(1, at = seq(min(results$year), max(results$year), 2))
grid(col = "grey90")
abline(h = 0, col = "grey45", lty = 2)
for (landscape in landscapes) {
  x <- results[results$landscape == landscape, ]
  lines(x$year, x$PAI_change_with_minus_without, col = colors[landscape], lwd = 2.5)
}
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", legend = landscapes, col = colors, lwd = 2.5, title = "Landscape", bty = "n", cex = 1.05)
dev.off()

png(file.path(output_dir, "potential_corridor_improvement_PAI_percent_difference.png"), width = 1800, height = 1100, res = 160)
layout(matrix(c(1, 2), nrow = 1), widths = c(4.7, 1.5))
par(mar = c(5, 5, 4, 1))
percent_ticks <- pretty(range(c(0, results$PAI_percent_change)))
plot(range(results$year), range(c(0, results$PAI_percent_change)), type = "n", xlab = "Year", ylab = "Potential corridor improvement (PAI percent difference)", main = "Potential corridor improvement by landscape", xaxt = "n", yaxt = "n", cex.lab = 1.2, cex.main = 1.35)
axis(1, at = seq(min(results$year), max(results$year), 2))
axis(2, at = percent_ticks, labels = paste0(percent_ticks, "%"), las = 1)
grid(col = "grey90")
abline(h = 0, col = "grey45", lty = 2)
for (landscape in landscapes) {
  x <- results[results$landscape == landscape, ]
  lines(x$year, x$PAI_percent_change, col = colors[landscape], lwd = 2.5)
}
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", legend = landscapes, col = colors, lwd = 2.5, title = "Landscape", bty = "n", cex = 1.05)
dev.off()
