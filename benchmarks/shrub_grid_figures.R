# Draws what the grid shrub prototype and the lidR shrub search mark on one captured scan: two plan views, and side views of
# 1 m wide strips with the points of the cells each method marks. Run benchmarks/shrub_grid_compare.R first.
#
# Usage: Rscript benchmarks/shrub_grid_figures.R <capture run dir> <scan> <png> [hit rate, 1/m]
# With a hit rate, the grid is rebuilt with beam tracing and the interception rule (benchmarks/shrub_trace.R first).
source("benchmarks/shrub_grid.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 3:4)
run <- args[1]
scan <- args[2]
cap <- readRDS(file.path(run, "capture", paste0(scan, ".rds")))
rate <- if (length(args) == 4) as.numeric(args[4]) else NA
inv <- fread(file.path(run, "Inventory", paste0(scan, "_inv.csv")))
p <- shrub_grid_params
if (is.na(rate)) {
  g <- readRDS(file.path(run, "grid", paste0(scan, ".rds")))
} else {
  p <- modifyList(p, list(fill = "interception", min_extinction = rate))
  g <- shrub_grid(cap$under, inv[Class == "tree", .(X, Y, Radius)], p, readRDS(file.path(run, "trace", paste0(scan, ".rds"))))
}
cells <- g$cells

pts <- cap$under[invStem == FALSE & X^2 + Y^2 <= p$radius^2]
cur <- cap$current[Classification == 21 & Z > 0 & X^2 + Y^2 <= p$radius^2]

# the two strips along x with the most grid shrub cells, at least 3 m apart
rows <- cells[, .(n = sum(shrub)), by = .(strip = floor(y))][order(-n)]
strips <- rows$strip[1]
strips <- c(strips, rows[abs(strip - strips) >= 3]$strip[1])

png(args[3], width = 2000, height = 1700, res = 150)
layout(matrix(c(1, 2, 3, 3, 4, 4), 3, byrow = TRUE), heights = c(2.4, 1, 1))
par(mar = c(4, 4, 3, 1))
shades <- hcl.colors(12, "viridis")
shade <- function(h) shades[pmin(12L, 1L + as.integer(h / 0.25))]
plan <- function(title) {
  plot(NA, xlim = c(-15, 15), ylim = c(-15, 15), asp = 1, xlab = "x (m)", ylab = "y (m)", main = title)
  s <- cells[seen == FALSE]
  rect(s$x - p$res / 2, s$y - p$res / 2, s$x + p$res / 2, s$y + p$res / 2, col = "grey80", border = NA)
}
mark <- function(d, col) rect(d$x - p$res / 2, d$y - p$res / 2, d$x + p$res / 2, d$y + p$res / 2, col = col, border = NA)
finish <- function() {
  t <- inv[Class == "tree"]
  points(t$X, t$Y, pch = 4, lwd = 2)
  points(0, 0, pch = 17, col = "red")
  abline(h = c(strips, strips + 1), lty = 3, col = "grey40")
}

plan(paste0("Grid shrub cells, shaded by connected height (0 to 3 m)", if (!is.na(rate)) sprintf(", hit rate %g per m", rate)))
s <- cells[shrub == TRUE]
mark(s, shade(s$height))
finish()
legend("topleft", c("unseen", "tree", "scanner", "0.3 m", "1.5 m", "3 m"), pch = c(15, 4, 17, 15, 15, 15),
  col = c("grey80", "black", "red", shade(c(0.3, 1.5, 2.9))), bg = "white", cex = 0.8)

plan("Cells holding the current step's shrub points")
cur[, `:=`(cx = as.integer(floor(X / p$res)), cy = as.integer(floor(Y / p$res)))]
mark(cells[unique(cur[, .(cx, cy)]), on = .(cx, cy), nomatch = NULL], "#d95f02")
finish()

par(mar = c(4, 4, 2, 1))
for (st in strips) {
  d <- pts[Y >= st & Y < st + 1]
  d[, `:=`(cx = as.integer(floor(X / p$res)), cy = as.integer(floor(Y / p$res)))]
  d[cells, on = .(cx, cy), `:=`(shrub = i.shrub, height = i.height)]
  d <- d[if (.N > 60000) sort(sample(.N, 60000)) else seq_len(.N)]
  in_grid <- d$shrub %in% TRUE & d$Z <= d$height
  plot(d$X, d$Z, pch = ".", cex = 2, col = ifelse(in_grid, "#1b7837", "grey60"), xlim = c(-15, 15), ylim = c(0, 3),
    xlab = "x (m)", ylab = "height (m)",
    main = sprintf("Strip y %g to %g m: grey points, green in grid shrub cells, orange rings current shrub points", st, st + 1))
  cc <- cur[Y >= st & Y < st + 1]
  cc <- cc[if (.N > 3000) sort(sample(.N, 3000)) else seq_len(.N)]
  points(cc$X, cc$Z, pch = 1, cex = 0.4, col = "#d95f0280")
  abline(h = c(p$min_height, 1.3), lty = c(2, 3))
}
invisible(dev.off())
