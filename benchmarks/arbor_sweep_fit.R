# Fits DBH on the instances from each arbor setting, using the arbor_hough steps from arbor_own_dbh.R, on the production
# locked packages. Settings that already have a result are skipped.
#
# Usage: Rscript benchmarks/arbor_sweep_fit.R <input.las> <dir holding the setting .rds files> [repeats]

suppressMessages({library(lidR); library(TreeLS); library(data.table); library(nabor)})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[2]
repeats <- if (length(args) > 2) as.integer(args[3]) else 5L
slice_lo <- 1.05
slice_hi <- 1.55
label_tol <- 0.05
min_slice_points <- 10L
in_per_m <- 39.37

arc_degrees <- function(x, y, cx, cy, r, tol = 0.02) {
  on_circle <- abs(sqrt((x - cx)^2 + (y - cy)^2) - r) < tol
  if (sum(on_circle) < 2) return(0)
  a <- sort(atan2(y[on_circle] - cy, x[on_circle] - cx))
  (2 * pi - max(diff(c(a, a[1] + 2 * pi)))) * 180 / pi
}

fit_runs <- function(las) {
  slice <- las@data[Stem == TRUE & Z > slice_lo & Z < slice_hi & TreeID > 0, .(TreeID, X, Y)]
  rbindlist(lapply(seq_len(repeats), function(run) {
    inv <- as.data.table(tlsInventory(las, d_method = shapeFit(shape = "circle", algorithm = "ransac")))
    inv[, `:=`(run = run, DBH = Radius * in_per_m * 2, range_m = sqrt(X^2 + Y^2))]
    diag <- slice[inv[, .(TreeID, cx = X, cy = Y, r = Radius)], on = "TreeID"]
    diag <- diag[, .(n_slice = .N, arc = arc_degrees(X, Y, cx[1], cy[1], r[1])), by = TreeID]
    diag[inv, on = "TreeID"]
  }))
}

las <- readLAS(args[1])
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
rnn <- knn(as.matrix(lasCls@data[, .(X, Y, Z)]), k = 3)$nn.dists[, -1]
lasCls <- filter_poi(lasCls, rowSums(rnn >= 0.05) == 0)
rm(las, rnn); invisible(gc())

for (path in Sys.glob(file.path(out_dir, "*.rds"))) {
  name <- sub("\\.rds$", "", basename(path))
  out <- file.path(out_dir, paste0(name, "_fits.csv"))
  if (file.exists(out)) next
  t0 <- Sys.time()
  pts <- readRDS(path)$points
  nearest <- knn(as.matrix(pts[, .(X, Y, Z)]), as.matrix(lasCls@data[, .(X, Y, Z)]), k = 1)
  hit <- as.vector(nearest$nn.idx)
  close <- as.vector(nearest$nn.dists) <= label_tol
  cloud <- lasCls
  cloud@data <- data.table::copy(lasCls@data)
  cloud@data$PointSourceID <- fifelse(close, pts$treeID[hit], 0L)
  cloud@data$UserData <- as.integer(close & pts$foliage[hit] == 0L)
  rm(nearest, hit, close, pts)
  norm <- filter_poi(tlsNormalize2(cloud, dtm, min_res = 0.5, keep_ground = TRUE), Z >= 0L)
  rm(cloud)
  norm@data$TreeID <- as.integer(norm$PointSourceID)
  heights <- norm@data[TreeID > 0, .(H = max(Z)), by = TreeID]
  wood <- norm@data[TreeID > 0 & UserData == 1L & Z > slice_lo & Z < slice_hi, .(n = .N), by = TreeID]
  keep <- wood[heights, on = "TreeID", nomatch = NULL][H >= 2 & n >= min_slice_points]
  # TreeLS dies without an error on a cloud with no trees
  if (!nrow(keep)) {
    cat("ERROR", name, "has no instance with enough wood at DBH height\n")
    next
  }
  norm@data$TreeID[!(norm$TreeID %in% keep$TreeID)] <- 0L
  fits <- fit_runs(stemPoints(norm, stm.hough(h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)))
  fwrite(fits, out)
  cat(sprintf("%-28s %4d fitted %6.1f s\n", name, uniqueN(fits$TreeID), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  rm(norm, fits); invisible(gc())
}
