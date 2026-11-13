# Tests arbor stem finding with the production 1.2.1 DBH fit, on the production locked packages.
# Every variant starts from the production normalized cloud and ends with the same tlsInventory call:
#   production      production treeMap, treePoints and stemPoints
#   arbor_map       arbor stem positions replace treeMap, then production treePoints and stemPoints
#   arbor_hough     arbor instances replace treePoints, then production stemPoints
#   arbor_wood      arbor instances and wood points replace treePoints and stemPoints
# The fit is unseeded, so it repeats to show run-to-run spread. Exploratory only.
#
# Usage: Rscript benchmarks/arbor_own_dbh.R <input.las> <arbor.rds> <output_dir> [repeats]

suppressMessages({library(lidR); library(TreeLS); library(data.table); library(nabor)})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[3]
repeats <- if (length(args) > 3) as.integer(args[4]) else 5L
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
arb <- readRDS(args[2])

slice_lo <- 1.05 # tlsInventory defaults: dh = 1.3, dw = 0.5
slice_hi <- 1.55
label_tol <- 0.05
min_slice_points <- 10L # shapeFit samples 10 points per RANSAC draw
in_per_m <- 39.37
ft2_per_in2 <- 0.005454

timed <- function(label, expr) {
  t0 <- Sys.time()
  value <- force(expr)
  cat(sprintf("  %-28s %7.1f s\n", label, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  value
}

# Same as production nnFilter2
nn_filter <- function(las, d = 0.05, n = 2) {
  rnn <- knn(as.matrix(las@data[, .(X, Y, Z)]), k = n + 1)$nn.dists[, -1]
  filter_poi(las, rowSums(rnn >= d) == 0)
}

# Angle around the fitted centre covered by points on the circle, in degrees
arc_degrees <- function(x, y, cx, cy, r, tol = 0.02) {
  on_circle <- abs(sqrt((x - cx)^2 + (y - cy)^2) - r) < tol
  if (sum(on_circle) < 2) return(0)
  a <- sort(atan2(y[on_circle] - cy, x[on_circle] - cx))
  (2 * pi - max(diff(c(a, a[1] + 2 * pi)))) * 180 / pi
}

fit_runs <- function(las, variant) {
  slice <- las@data[Stem == TRUE & Z > slice_lo & Z < slice_hi & TreeID > 0, .(TreeID, X, Y)]
  rbindlist(lapply(seq_len(repeats), function(run) {
    inv <- as.data.table(tlsInventory(las, d_method = shapeFit(shape = "circle", algorithm = "ransac")))
    inv[, `:=`(variant = variant, run = run, DBH = Radius * in_per_m * 2)]
    inv[, BasalA := DBH^2 * ft2_per_in2]
    inv[, range_m := sqrt(X^2 + Y^2)]
    diag <- slice[inv[, .(TreeID, cx = X, cy = Y, r = Radius)], on = "TreeID"]
    diag <- diag[, .(n_slice = .N, arc = arc_degrees(X, Y, cx[1], cy[1], r[1])), by = TreeID]
    diag[inv, on = "TreeID"]
  }))
}

cat("Production cloud\n")
las <- timed("read", readLAS(args[1]))
lasCls <- timed("classify_ground", classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65)))
dtm <- timed("dtm", rasterize_terrain(lasCls, res = .25, pkg = "terra"))
lasCls <- timed("noise filter", nn_filter(lasCls))

# arbor labels go on the full-resolution points before normalization. PointSourceID holds the tree
# and UserData the wood flag, since both fields survive filtering and normalization.
pts <- arb$points
nearest <- timed("label from arbor", knn(as.matrix(pts[, .(X, Y, Z)]),
                                         as.matrix(lasCls@data[, .(X, Y, Z)]), k = 1))
hit <- as.vector(nearest$nn.idx)
close <- as.vector(nearest$nn.dists) <= label_tol
lasCls@data$PointSourceID <- fifelse(close, pts$treeID[hit], 0L)
lasCls@data$UserData <- as.integer(close & pts$foliage[hit] == 0L)
cat(sprintf("  within %.0f cm of an arbor point: %.1f%%\n", label_tol * 100, 100 * mean(close)))
rm(nearest, hit, close)

las_norm <- timed("normalize", tlsNormalize2(lasCls, dtm, min_res = 0.5, keep_ground = TRUE))
las_norm <- filter_poi(las_norm, Z >= 0L)
rm(las, lasCls); invisible(gc())
# The DBH slice lets the field map be aligned to the scan without using any stem finder's output
fwrite(unique(las_norm@data[Z > slice_lo & Z < slice_hi, .(X = round(X, 2), Y = round(Y, 2))]),
       file.path(out_dir, "dbh_slice.csv"))

hough <- function() stm.hough(h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
results <- list()

cat("production\n")
thin <- timed("thin", tlsSample(las_norm, smp.voxelize(0.02)))
Stems <- timed("point metrics", fastPointMetrics(thin, ptm.knn(25), fastPointMetrics.available()[c(16, 11)]))
tlsfilter <- filter_poi(Stems, Verticality > 80, Verticality < 95)
tlsfilter <- filter_poi(tlsfilter, Eigentropy < .03)
map <- timed("treeMap", treeMap(tlsfilter, map.hough(min_h = 2, max_h = 4, min_votes = 1), merge = 0))
rm(thin, Stems, tlsfilter); invisible(gc())
tp <- timed("treePoints", treePoints(las_norm, map, trp.crop()))
tp <- timed("stemPoints", stemPoints(tp, hough()))
results$production <- timed("fits", fit_runs(tp, "production"))
rm(tp); invisible(gc())

# arbor trees over 2 m with enough wood points in the DBH slice. Position is the median wood point,
# which sits on the scanner side of the stem by up to its radius.
las_norm@data$TreeID <- as.integer(las_norm$PointSourceID)
heights <- las_norm@data[TreeID > 0, .(H = max(Z)), by = TreeID]
wood_slice <- las_norm@data[TreeID > 0 & UserData == 1L & Z > slice_lo & Z < slice_hi,
                            .(X = median(X), Y = median(Y), n = .N), by = TreeID]
keep <- wood_slice[heights, on = "TreeID", nomatch = NULL][H >= 2 & n >= min_slice_points]
cat(sprintf("arbor instances: %d, over 2 m: %d, with %d+ wood points at DBH: %d\n",
            uniqueN(arb$points[treeID > 0]$treeID), sum(heights$H >= 2), min_slice_points, nrow(keep)))
fwrite(keep, file.path(out_dir, "arbor_positions.csv"))
las_norm@data$TreeID[!(las_norm$TreeID %in% keep$TreeID)] <- 0L

cat("arbor_map\n")
arbor_map <- TreeLS:::setAttribute(keep[, .(TreeID, X, Y)], "tree_map_dt")
tp <- timed("treePoints", treePoints(las_norm, arbor_map, trp.crop()))
tp <- timed("stemPoints", stemPoints(tp, hough()))
results$arbor_map <- timed("fits", fit_runs(tp, "arbor_map"))
rm(tp); invisible(gc())

cat("arbor_hough\n")
tp <- las_norm
tp <- timed("stemPoints", stemPoints(tp, hough()))
results$arbor_hough <- timed("fits", fit_runs(tp, "arbor_hough"))
rm(tp); invisible(gc())

cat("arbor_wood\n")
tp <- las_norm
tp@data$Stem <- tp$UserData == 1L & tp$TreeID > 0
results$arbor_wood <- timed("fits", fit_runs(tp, "arbor_wood"))

all_fits <- rbindlist(results, fill = TRUE)
fwrite(all_fits, file.path(out_dir, "fits.csv"))
cat("done\n")
