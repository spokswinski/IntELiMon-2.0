# Checks that IntELiMon's port of the TreeLS steps gives the same output as TreeLS, step by step, on one scan run the way
# production 1.2.1 runs it. Each step gets the same input in both, so a difference shows in the step that made it. Needs TreeLS
# installed.
#
# Usage: Rscript benchmarks/treels_port_check.R <input.las> [seed]

suppressMessages({library(lidR); library(TreeLS); library(IntELiMon); library(data.table)})
args <- commandArgs(trailingOnly = TRUE)
seed <- if (length(args) > 1) as.integer(args[2]) else 1L

same <- function(step, a, b) {
  a <- as.data.table(a); b <- as.data.table(b)
  ok <- identical(dim(a), dim(b)) && identical(names(a), names(b))
  diff <- if (ok) max(vapply(names(a), function(v) {
    x <- a[[v]]; y <- b[[v]]
    if (is.numeric(x) && is.numeric(y)) max(c(0, abs(x - y)), na.rm = TRUE) else as.numeric(!identical(x, y))
  }, numeric(1))) else NA
  cat(sprintf("%-28s rows %8d vs %8d  %s\n", step, nrow(a), nrow(b),
              if (!ok) "DIFFERENT SHAPE" else if (diff == 0) "identical" else sprintf("largest difference %.3g", diff)))
  invisible(isTRUE(diff == 0))
}
timed <- function(expr) {
  t0 <- Sys.time(); v <- force(expr)
  list(v = v, s = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

las <- readLAS(args[1])
las <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(las, res = .25, pkg = "terra")
las_norm <- filter_poi(normalize_height(las, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
rm(las)

a <- timed(tlsSample(las_norm, smp.voxelize(0.02))); b <- timed(tls_voxel_sample(las_norm, 0.02))
same("voxel thinning 2 cm", a$v@data[, .(X, Y, Z)], b$v@data[, .(X, Y, Z)]); thin <- a$v
cat(sprintf("  seconds TreeLS %.1f, port %.1f\n", a$s, b$s))

a <- timed(fastPointMetrics(thin, ptm.knn(25), fastPointMetrics.available()[c(16, 11)]))
b <- timed(tls_point_metrics(thin, 25, c(16, 11)))
same("point metrics (stems)", a$v@data[, .(Eigentropy, Verticality)], b$v@data[, .(Eigentropy, Verticality)])
cat(sprintf("  seconds TreeLS %.1f, port %.1f\n", a$s, b$s))
f <- filter_poi(a$v, Verticality > 80, Verticality < 95)
f <- filter_poi(f, Eigentropy < .03)

a <- timed(treeMap(f, map.hough(min_h = 2, max_h = 4, min_votes = 1), merge = 0))
b <- timed(tls_tree_map(f, min_h = 2, max_h = 4, min_votes = 1))
same("tree map", a$v@data, b$v@data)
cat(sprintf("  seconds TreeLS %.1f, port %.1f; object.size TreeLS %.0f, port %.0f (production skips stems at <= 20000)\n", a$s,
            b$s,
            as.numeric(object.size(a$v)), as.numeric(object.size(b$v))))
map <- a$v

a <- treePoints(las_norm, map, trp.crop()); b <- tls_tree_points(las_norm, map)
same("tree points", a@data[, .(TreeID)], b@data[, .(TreeID)]); tp <- a

hough <- list(h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
a <- timed(stemPoints(tp, do.call(stm.hough, hough))); b <- timed(do.call(tls_stem_points, c(list(tp), hough)))
same("stem points", a$v@data[, .(Stem, Segment, Radius, Votes)], b$v@data[, .(Stem, Segment, Radius, Votes)])
cat(sprintf("  seconds TreeLS %.1f, port %.1f; stem points %d\n", a$s, b$s, sum(a$v$Stem)))
sp <- a$v

set.seed(seed); a <- timed(as.data.table(tlsInventory(sp, d_method = shapeFit(shape = "circle", algorithm = "ransac"))))
set.seed(seed); b <- timed(tls_inventory(sp))
same("inventory (same seed)", a$v, b$v)
cat(sprintf("  seconds TreeLS %.1f, port %.1f; trees %d\n", a$s, b$s, nrow(a$v)))

veg <- filter_poi(sp, Z > 0L, Z < 3L)
a <- fastPointMetrics(veg, ptm.knn(25), fastPointMetrics.available()[c(6, 7, 17, 16,
                                                                       22)]); b <- tls_point_metrics(veg, 25, c(6, 7, 17, 16, 22))
v <- c("Linearity", "Planarity", "Verticality", "ZRange", "EigenRatio2d")
same("point metrics (fuels)", a@data[, ..v], b@data[, ..v])
