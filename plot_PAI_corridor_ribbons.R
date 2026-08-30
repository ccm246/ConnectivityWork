base_dir <- "D:/repositories/ConnectivityWork"
input_file <- file.path(base_dir, "WWF_PAI_outputs_all_years_nocorridors", "corridor_landscape_PAI_comparison_all_years.csv")
output_file <- file.path(base_dir, "WWF_PAI_outputs_all_years_nocorridors", "PAI_current_and_corridor_improvement_inverted.png")

results <- read.csv(input_file)
landscapes <- sort(unique(results$landscape))
colors <- setNames(hcl.colors(length(landscapes), "Dark 3"), landscapes)
plot_range <- range(c(results$PAI_without_corridors, results$PAI_with_corridors))

png(output_file, width = 1900, height = 1150, res = 160)
layout(matrix(c(1, 2), nrow = 1), widths = c(4.8, 1.5))
par(mar = c(5, 5, 5, 1))
plot(range(results$year), rev(plot_range), type = "n", xlab = "Year", ylab = "PAI score (lower isolation at top)", main = "Current PAI and potential corridor improvement", xaxt = "n", las = 1, cex.lab = 1.2, cex.main = 1.35)
axis(1, at = seq(min(results$year), max(results$year), 2))
grid(col = "grey90")
for (landscape in landscapes) {
  x <- results[results$landscape == landscape, ]
  polygon(c(x$year, rev(x$year)), c(x$PAI_without_corridors, rev(x$PAI_with_corridors)), col = adjustcolor(colors[landscape], alpha.f = 0.2), border = NA)
  lines(x$year, x$PAI_without_corridors, col = colors[landscape], lwd = 2.7)
}
mtext("Solid lines show current PAI; shaded bands show potential improvement from reduced corridor resistance", side = 3, line = 0.5, cex = 0.9, col = "grey35")
par(mar = c(0, 0, 0, 0))
plot.new()
legend("center", legend = landscapes, col = colors, lwd = 2.7, title = "Landscape", bty = "n", cex = 1.05)
dev.off()
