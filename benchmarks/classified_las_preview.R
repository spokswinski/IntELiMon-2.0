# Draws a preview of a classified LAS from benchmarks/pipeline_classified_las.py: two top views (the 0-3 m classes, and the stem
# points with the inventory's stems) and two side views of 3 m wide strips, coloured by class.
#
# Usage: Rscript benchmarks/classified_las_preview.R <classified.las> <inventory csv> <out.png> [plot radius to mark, m]
suppressMessages({library(lidR); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 3)
mark <- if (length(args) > 3) as.numeric(args[4]) else 11.4
las <- readLAS(args[1], select = "xyzc")
d <- las@data
names(d)[names(d) == "Classification"] <- "cls"
inv <- fread(args[2])
scan <- sub("_classified[.]las$", "", basename(args[1]))
cols <- c("2" = "#cdbf94", "20" = "#b2182b", "21" = "#ef8a62", "22" = "#8c8c8c", "23" = "#1a9850", "24" = "#a6d96a", "25" = "#2166ac",
          "26" = "#762a83", "27" = "#35978f", "1" = "#000000")
labels <- c("2" = "ground", "20" = "stem, tree", "21" = "stem, sapling", "22" = "0-3 m, set aside", "23" = "shrub", "24" = "fine fuel",
            "25" = "1-10 hr fuel", "26" = "100-1000 hr fuel", "27" = "3 m and up", "1" = "other")
# ground and the broad classes first, the stems last, so they are not hidden
order_of <- c(2, 27, 22, 24, 23, 25, 26, 21, 20, 1)
draw <- function(sel, x, y, n) {
  s <- d[sel]
  if (nrow(s) > n) {
    set.seed(1)
    s <- s[sort(sample(.N, n))]
  }
  s <- s[order(match(cls, order_of))]
  list(s = s, col = cols[as.character(s$cls)], x = s[[x]], y = s[[y]])
}
png(args[3], 2000, 1850, res = 150)
layout(matrix(c(1, 2, 3, 3, 4, 4), 3, byrow = TRUE), heights = c(2.3, 1, 1))
par(mar = c(4, 4, 3, 1))
circles <- function() {
  th <- seq(0, 2 * pi, length.out = 200)
  lines(mark * cos(th), mark * sin(th), lty = 2, col = "grey30")
  lines(10 * cos(th), 10 * sin(th), lty = 3, col = "grey50")
  points(0, 0, pch = 17, col = "black")
}
p <- draw(d$Z <= 3 & d$cls != 27, "X", "Y", 450000)
plot(p$x, p$y, pch = ".", col = p$col, asp = 1, xlim = c(-15, 15), ylim = c(-15, 15), xlab = "x (m)", ylab = "y (m)",
     main = paste(scan, ": points up to 3 m above ground"))
circles()
legend("topleft", paste(labels[as.character(order_of)], " (", order_of, ")", sep = ""), col = cols[as.character(order_of)], pch = 15, cex = 0.7, bg = "white")
p <- draw(d$cls %in% c(20, 21) & d$Z >= 0.5 & d$Z <= 2.5, "X", "Y", 300000)
plot(p$x, p$y, pch = ".", col = p$col, asp = 1, xlim = c(-15, 15), ylim = c(-15, 15), xlab = "x (m)", ylab = "y (m)",
     main = "stem points 0.5-2.5 m, with the inventory (circles: trees, to scale; dots: saplings)")
circles()
tr <- inv[Class == "tree"]
th <- seq(0, 2 * pi, length.out = 30)
for (i in seq_len(nrow(tr))) lines(tr$X[i] + pmax(tr$Radius[i], 0.1) * cos(th), tr$Y[i] + pmax(tr$Radius[i], 0.1) * sin(th), col = "black", lwd = 1.5)
sp <- inv[Class == "sapling"]
points(sp$X, sp$Y, pch = 3, cex = 0.4, col = "#4d4d4d")
par(mar = c(4, 4, 2, 1))
p <- draw(abs(d$Y) <= 1.5, "X", "Z", 350000)
plot(p$x, p$y, pch = ".", cex = 1.5, col = p$col, xlim = c(-15, 15), ylim = c(0, 35), xlab = "x (m)", ylab = "height (m)",
     main = "side view: strip 3 m wide along x (y within 1.5 m of the scanner)")
p <- draw(abs(d$X) <= 1.5, "Y", "Z", 350000)
plot(p$x, p$y, pch = ".", cex = 1.5, col = p$col, xlim = c(-15, 15), ylim = c(0, 35), xlab = "y (m)", ylab = "height (m)",
     main = "side view: strip 3 m wide along y (x within 1.5 m of the scanner)")
invisible(dev.off())
cat("wrote", args[3], "\n")
