# Runs production 1.2.1's stem, canopy and fuel steps on one scan, either as production does (mode "treels") or with no TreeLS
# calls (mode "lidr"), and writes the production metrics each mode gives, so the two can be compared. Run each mode as its own
# process, since TreeLS's stem step can crash R natively.
#
# What "lidr" replaces:
#   tlsSample(smp.voxelize(s))        -> the same rule in data.table (see voxel_sample: lidR 4.1.1's voxel decimation is broken)
#   fastPointMetrics(ptm.knn(25))     -> lidR point_eigenvalues(k = 26) for Linearity, Planarity, Eigentropy and Verticality,
#                                        with the same formulas as TreeLS's C++; ZRange and EigenRatio2d from the same 26
#                                        nearest points by nabor
#   treeMap, treePoints, stemPoints   -> arbor instances that reach 3 m; their wood points are the stem points
#   tlsInventory(shapeFit ransac)     -> a RANSAC circle fit to the instance's wood points 1.05-1.55 m up, refined by least
#                                        squares
# tlsNormalize2 in production is lidR's normalize_height already, so both modes share the normalized cloud. Production's fixed 5
# cm nnFilter2 is used in both, so only the TreeLS swap differs.
#
# Usage: Rscript benchmarks/treels_free.R <input.las> <arbor.rds> <IntELiMon_1_2_1.R> <production_helpers.R> <out_dir> <scan>
#   <treels|lidr>

suppressMessages({
  library(dplyr); library(data.table); library(rlas); library(lidR); library(nabor); library(terra); library(sf); library(e1071)
})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[5]; scan <- args[6]; mode <- args[7]
stopifnot(mode %in% c("treels", "lidr"))
if (mode == "treels") suppressMessages(library(TreeLS))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
source(args[4])
load_production(args[3], c("las2xyz", "nnFilter2", "nnFilter3", "toMetrics", "pointsByZSlice", "ladVoxels", "lad.profile", "lai",
                           "FHiD"))

timing <- list()
timed <- function(label, expr) {
  t0 <- Sys.time(); value <- force(expr)
  timing[[label]] <<- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  value
}
bMax <- 30; label_tol <- 0.05; slice_lo <- 1.05; slice_hi <- 1.55; tall_m <- 3
set.seed(1)

# lidR 4.1.1's decimate_points(random_per_voxel(s, 1)) keeps the right number of points but they fill only about a fifth of the
# voxels, so "lidr" uses this instead: TreeLS's rule written out, the first point in each voxel of a grid that starts at the first
# point
voxel_sample <- function(las, s) {
  if (mode == "treels") return(tlsSample(las, smp.voxelize(s)))
  d <- las@data
  filter_poi(las, !duplicated(data.table(floor((d$X - d$X[1]) / s), floor((d$Y - d$Y[1]) / s), floor((d$Z - d$Z[1]) / s))))
}

# TreeLS's point metrics without TreeLS: eigenvalues and the smallest eigenvector of the 26 nearest points (the point and 25
# others)
lidr_features <- function(las) {
  ev <- point_eigenvalues(las, k = 26, metrics = FALSE, coeffs = TRUE)
  e1 <- ev$eigen_largest; e2 <- ev$eigen_medium; e3 <- ev$eigen_smallest
  las@data$Linearity <- (e1 - e2) / e1
  las@data$Planarity <- (e2 - e3) / e1
  las@data$Eigentropy <- -(e1 * log(e1) + e2 * log(e2) + e3 * log(e3))
  las@data$Verticality <- acos(pmin(1, pmax(-1, ev$coeff22 / sqrt(ev$coeff02^2 + ev$coeff12^2 + ev$coeff22^2)))) * 180 / pi
  idx <- knn(las2xyz(las), k = 26)$nn.idx
  zr <- er <- numeric(npoints(las))
  for (s in split(seq_len(npoints(las)), ceiling(seq_len(npoints(las)) / 2e5))) {
    i <- idx[s, , drop = FALSE]; n <- ncol(i)
    X <- matrix(las@data$X[i], nrow(i)); Y <- matrix(las@data$Y[i], nrow(i)); Z <- matrix(las@data$Z[i], nrow(i))
    zr[s] <- do.call(pmax, as.data.frame(Z)) - do.call(pmin, as.data.frame(Z))
    mx <- rowMeans(X); my <- rowMeans(Y)
    sxx <- (rowSums(X^2) - n * mx^2) / (n - 1); syy <- (rowSums(Y^2) - n * my^2) / (n - 1)
    sxy <- (rowSums(X * Y) - n * mx * my) / (n - 1)
    tr <- sxx + syy; dt <- sqrt(pmax(0, (sxx - syy)^2 / 4 + sxy^2))
    er[s] <- (tr / 2 - dt) / (tr / 2 + dt)
  }
  las@data$ZRange <- zr
  las@data$EigenRatio2d <- er
  las
}

point_features <- function(las, which) {
  if (mode == "treels") fastPointMetrics(las, ptm.knn(25), fastPointMetrics.available()[which]) else lidr_features(las)
}

# Angle around the centre covered by points on the circle, in degrees
arc_degrees <- function(x, y, cx, cy, r, tol = 0.015) {
  on <- abs(sqrt((x - cx)^2 + (y - cy)^2) - r) < tol
  if (sum(on) < 2) return(0)
  a <- sort(atan2(y[on] - cy, x[on] - cx))
  (2 * pi - max(diff(c(a, a[1] + 2 * pi)))) * 180 / pi
}

# Least-squares circle (Kasa) through points
kasa <- function(x, y) {
  A <- cbind(x, y, 1); b <- x^2 + y^2
  p <- tryCatch(qr.solve(A, b), error = function(e) c(NA, NA, NA))
  cx <- p[1] / 2; cy <- p[2] / 2
  c(cx, cy, sqrt(p[3] + cx^2 + cy^2))
}

# RANSAC circle on one stem slice: three-point circles, keep the one with most points within tol, then refit to those points
ransac_circle <- function(x, y, draws = 300, tol = 0.015, r_min = 0.025, r_max = 0.75) {
  n <- length(x); best <- NULL; best_in <- 0L
  for (k in seq_len(draws)) {
    s <- sample.int(n, 3)
    f <- kasa(x[s], y[s])
    if (anyNA(f) || f[3] < r_min || f[3] > r_max) next
    inl <- abs(sqrt((x - f[1])^2 + (y - f[2])^2) - f[3]) < tol
    if (sum(inl) > best_in) { best_in <- sum(inl); best <- inl }
  }
  if (is.null(best)) return(NULL)
  f <- kasa(x[best], y[best])
  if (anyNA(f) || f[3] < r_min || f[3] > r_max) return(NULL)
  c(f, inliers = best_in / n, arc = arc_degrees(x, y, f[1], f[2], f[3]))
}

las <- timed("read", readLAS(args[1]))
lasCls <- timed("ground", classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65)))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
lasCls <- timed("noise filter", nnFilter2(lasCls))
rm(las)

arb <- readRDS(args[2]); pts <- arb$points
nearest <- knn(as.matrix(pts[, c("X", "Y", "Z")]), as.matrix(lasCls@data[, .(X, Y, Z)]), k = 1)
hit <- as.vector(nearest$nn.idx); close <- as.vector(nearest$nn.dists) <= label_tol
lasCls@data$PointSourceID <- fifelse(close, pts$treeID[hit], 0L)
lasCls@data$UserData <- as.integer(close & pts$foliage[hit] == 0L)
instances <- pts[treeID > 0, .(top = max(hag)), by = treeID]
rm(nearest, hit, close, pts, arb)

las_norm <- timed("normalize", normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE))
las_norm <- filter_poi(las_norm, Z >= 0L)
thin <- timed("thin 2 cm", voxel_sample(las_norm, 0.02))
chm <- rasterize_canopy(thin, res = .5, p2r(0.7))
chmScanarea <- 3600 - sum(is.na(values(chm)))

inv <- timed("stems", if (mode == "treels") {
  Stems <- fastPointMetrics(thin, ptm.knn(25), fastPointMetrics.available()[c(16, 11)])
  tlsfilter <- filter_poi(Stems, Verticality > 80, Verticality < 95)
  tlsfilter <- filter_poi(tlsfilter, Eigentropy < .03)
  map <- treeMap(tlsfilter, map.hough(min_h = 2, max_h = 4, min_votes = 1), merge = 0)
  if (object.size(map) > 20000L) {
    las_norm <- treePoints(las_norm, map, trp.crop())
    las_norm <- stemPoints(las_norm, stm.hough(h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1))
    as.data.table(tlsInventory(las_norm, d_method = shapeFit(shape = "circle",
                                                             algorithm = "ransac")))[, .(TreeID, X, Y, Radius, H)]
  } else {
    las_norm@data$Stem <- FALSE
    data.table(TreeID = integer(), X = numeric(), Y = numeric(), Radius = numeric(), H = numeric())
  }
} else {
  tall <- instances[top >= tall_m]
  slice <- las_norm@data[UserData == 1L & PointSourceID %in% tall$treeID & Z > slice_lo & Z < slice_hi,
                         .(TreeID = PointSourceID, X, Y)]
  fits <- slice[, if (.N >= 10L) {
    f <- ransac_circle(X, Y)
    if (!is.null(f) && f[["inliers"]] >= 0.5 && f[["arc"]] >= 90) list(X = f[[1]], Y = f[[2]], Radius = f[[3]])
  }, by = TreeID]
  if (!nrow(fits)) fits <- data.table(TreeID = integer(), X = numeric(), Y = numeric(), Radius = numeric())
  fits <- merge(fits, tall[, .(TreeID = treeID, H = top)], by = "TreeID")
  las_norm@data$Stem <- las_norm@data$UserData == 1L & las_norm@data$PointSourceID %in% fits$TreeID
  fits
})
inv[, DBH := Radius * 39.37 * 2]
inv[, BasalA := DBH^2 * 0.005454]

lad <- timed("LAI", if (max(thin$Z) > 2L) lad.profile(ladVoxels(thin)) else NULL)
LAI <- if (is.null(lad)) 0 else lai(lad); FHD <- if (is.null(lad)) 0 else FHiD(lad)

ground <- filter_poi(lasCls, Classification == 2L)
nonocarea <- 900 - sum(values(rasterize_density(voxel_sample(ground, 1), res = 1)) == 0)
# The same count on whole-metre columns, without the grid shift from the first point
nonocarea_aligned <- uniqueN(ground@data[abs(X) < 15 & abs(Y) < 15, .(floor(X), floor(Y))])
rm(lasCls, ground, thin); invisible(gc())

n_trees <- nrow(inv)
fem <- data.table(TreesN = n_trees, TBA = sum(inv$BasalA), Basalarea = sum(inv$BasalA) / (0.000247105 * nonocarea),
                  MDBH = if (n_trees) mean(inv$DBH) else 0, MeanTH = if (n_trees) mean(inv$H) else 0,
                  MaxTH = if (n_trees) max(inv$H) else 0,
                  nonocarea = nonocarea, nonocarea_aligned = nonocarea_aligned, LAI = LAI, FHD = FHD)

las_norm@data[Stem == TRUE, Classification := 20L]
justfuels <- filter_poi(las_norm, Classification < 18)
mVolvox <- timed("thin fuels 2 cm", voxel_sample(justfuels, 0.02))
thin2 <- voxel_sample(justfuels, 0.1)
cnt <- function(l, lo, hi) sum(l$Z > lo & l$Z <= hi)
fem[, `:=`(mGCvol = cnt(mVolvox, 0, 1) / nonocarea, mUSvol = cnt(mVolvox, 1, 3) / nonocarea,
           mMSvol = cnt(mVolvox, 3, 9) / nonocarea,
           mOSvol = cnt(mVolvox, 9, bMax) / nonocarea, GCvol = cnt(thin2, 0, 1) / 1000 / nonocarea,
           USvol = cnt(thin2, 1, 3) / 1000 / nonocarea,
           MSvol = cnt(thin2, 3, 9) / 1000 / nonocarea, OSvol = cnt(thin2, 9, bMax) / 1000 / nonocarea)]
CBH <- as.numeric(quantile(thin2$Z[thin2$Z > 1], 0.25))
chm[chm < CBH] <- 0; chm[chm > CBH] <- 1
fem[, `:=`(CBH = CBH, canopyCover = sum(values(chm), na.rm = TRUE) / chmScanarea)]
rm(mVolvox, thin2); invisible(gc())

veght0to3m <- filter_poi(justfuels, Z > 0L, Z < 3L)
out <- cbind(data.table(scan = scan, mode = mode), fem, toMetrics(veght0to3m, "fuel0_3"))
veght0to3m <- timed("fuel features", point_features(veght0to3m, c(6, 7, 17, 16, 22)))
veght0to3m <- filter_poi(veght0to3m, Verticality < 80)
veght0to3m <- filter_poi(veght0to3m, ZRange < 0.3)
vegrast <- grid_canopy(veght0to3m, res = .5, p2r(0.2))
vegrast <- raster::focal(vegrast, w = matrix(1, 3, 3), fun = mean, na.rm = TRUE)
veght2 <- tryCatch({
  ttops <- find_trees(vegrast, lmf(3, hmin = 1.3, shape = c("circular")))
  v <- segment_trees(veght0to3m, silva2016(vegrast, ttops))
  v@data[treeID < 200, Classification := 21L]
  v
}, error = function(e) { cat("no shrubs:", conditionMessage(e), "\n"); veght0to3m })
shrubs <- filter_poi(veght2, Z > 0L, Classification == 21L)
fuelht <- filter_poi(veght2, Z > 0L, Classification < 21L, Z < 3L)
CWD <- filter_poi(fuelht, Linearity < 0.5, Planarity > 0.47, EigenRatio2d < 0.4, Verticality < 68)
CWD <- tryCatch(nnFilter3(CWD), error = function(e) filter_poi(CWD, FALSE))
out <- cbind(out, toMetrics(shrubs, "shrubs_"), toMetrics(fuelht, "fine_"), toMetrics(filter_poi(fuelht, Linearity > 0.8),
                                                                                      "hr0_10_"),
             toMetrics(CWD, "hr100_1000_"))

# Fuel bed depth as in the classified point cloud: stems and arbor trees reaching 3 m removed, first connected run of 10 cm voxels
# up each 10 cm column under 2 m, 1-10 m from the scanner, columns seen with no fuel count as zero, 90th percentile in cm
d <- las_norm@data[sqrt(X^2 + Y^2) >= 1 & sqrt(X^2 + Y^2) <= 10 & Z < 6]
d <- d[, .(i = floor(X / 0.1), j = floor(Y / 0.1), k = floor(Z / 0.1), Z,
           fuel = Classification != 20L & !(PointSourceID %in% instances[top >= tall_m]$treeID))]
n_obs <- uniqueN(d[, .(i, j)])
vox <- unique(d[fuel == TRUE & Z < 2, .(i, j, k)]); setorder(vox, i, j, k)
vox[, run := cumsum(c(0L, diff(k) > 2L)), by = .(i, j)]
tops <- vox[run == 0L, .(h = (max(k) + 0.5) * 10), by = .(i, j)]$h
out[, fuelbed_p90_cm := quantile(c(tops, rep(0, max(n_obs - length(tops), 0))), 0.9)]
out[, stem_points := sum(las_norm$Stem, na.rm = TRUE)]
for (k in names(timing)) set(out, j = paste0("secs_", gsub(" ", "_", k)), value = round(timing[[k]], 1))

out <- as.data.table(lapply(out, function(v) if (is.numeric(v)) fifelse(is.finite(v), v, 0) else v))
fwrite(out, file.path(out_dir, paste0(scan, "_", mode, "_metrics.csv")))
fwrite(inv, file.path(out_dir, paste0(scan, "_", mode, "_inv.csv")))
cat(sprintf("%s %s: %d trees, BA %.1f, CBH %.2f, fuel bed p90 %.0f cm, stems %.0f s, features %.0f s\n", scan, mode, n_trees,
            out$Basalarea, CBH, out$fuelbed_p90_cm, timing$stems, timing[["fuel features"]]))
