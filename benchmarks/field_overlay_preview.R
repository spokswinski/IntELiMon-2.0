# Overlays a field stem map on a classified LAS (benchmarks/pipeline_classified_las.py). The field map is only given as distance and
# azimuth, and the scan is not north-aligned, so the map is drawn at the best three turns from benchmarks/field_overlay_turns.py, one
# panel each, with a fourth panel for the score of every turn (a plot with one clear peak has a reliable turn).
#
# Each panel: points 1.0-1.6 m above ground (grey; stem classes coloured), the pipeline's trees (black circles, to scale), the field
# stems (coloured circles at the field DBH, with a cross at the centre).
#
# Usage: Rscript benchmarks/field_overlay_preview.R <classified.las> <inventory csv> <turn dir> <out.png>
suppressMessages({library(lidR); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4)
scan <- sub("_classified[.]las$", "", basename(args[1]))
las <- readLAS(args[1], select = "xyzc", filter = "-keep_z 1.0 1.6")
d <- las@data
inv <- fread(args[2])
turns <- fread(file.path(args[3], paste0(scan, "_field_turns.csv")))
sc <- fread(file.path(args[3], paste0(scan, "_turn_scores.csv")))
cols <- c("2" = "#cdbf94", "20" = "#b2182b", "21" = "#ef8a62")
pt <- ifelse(d$Classification %in% c(20, 21), cols[as.character(d$Classification)], "#9a9a9a")
o <- order(d$Classification %in% c(20, 21))
th <- seq(0, 2 * pi, length.out = 40)
fcol <- c("#0072b2", "#009e73", "#cc79a7")
png(args[4], 2000, 2000, res = 150)
layout(matrix(1:4, 2, byrow = TRUE))
par(mar = c(4, 4, 3, 1))
for (r in 1:3) {
  f <- turns[rank == r]
  plot(d$X[o], d$Y[o], pch = ".", col = pt[o], asp = 1, xlim = c(-15, 15), ylim = c(-15, 15), xlab = "x (m)", ylab = "y (m)",
       main = sprintf("%s: field map turned %d degrees (score %d)", scan, f$turn[1], f$score[1]), cex.main = 0.8)
  lines(11.4 * cos(th), 11.4 * sin(th), lty = 2, col = "grey30")
  points(0, 0, pch = 17)
  tr <- inv[Class == "tree"]
  for (i in seq_len(nrow(tr))) lines(tr$X[i] + pmax(tr$Radius[i], 0.1) * cos(th), tr$Y[i] + pmax(tr$Radius[i], 0.1) * sin(th), col = "black", lwd = 1)
  for (i in seq_len(nrow(f))) {
    rr <- f$dbh_cm[i] / 200
    lines(f$x[i] + rr * cos(th), f$y[i] + rr * sin(th), col = fcol[r], lwd = 3)
    points(f$x[i], f$y[i], pch = 3, col = fcol[r], cex = 1.5, lwd = 2)
    text(f$x[i], f$y[i] + rr + 0.9, sprintf("%.0f cm, %.0f m", f$dbh_cm[i], f$height[i]), col = fcol[r], cex = 0.7, font = 2)
  }
  if (r == 1) legend("topleft", c("points 1.0-1.6 m", "stem class, tree", "stem class, sapling", "pipeline trees (black)", "field stems (coloured)"),
                     col = c("#9a9a9a", cols["20"], cols["21"], "black", fcol[1]), pch = c(15, 15, 15, 1, 1), cex = 0.65, bg = "white")
}
par(mar = c(4, 4, 3, 1))
plot(sc$turn, sc$score, type = "l", xlab = "turn applied to the field azimuths (degrees)", ylab = "score (field stems against stem-height points)",
     main = "score of every turn; a lone high peak means a reliable turn", cex.main = 0.8, ylim = c(0, max(sc$score) * 1.05))
abline(h = median(sc$score), lty = 3, col = "grey50")
t1 <- unique(turns[, .(rank, turn, score)])
points(t1$turn, t1$score, pch = 19, col = fcol[t1$rank], cex = 1.6)
text(t1$turn, t1$score, t1$turn, pos = 3, cex = 0.8)
invisible(dev.off())
cat("wrote", args[4], "\n")
