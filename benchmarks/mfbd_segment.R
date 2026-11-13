# Labels every low point of one scan so fuel bed point clouds can be built from it without rerunning the lidar steps.
# Uses production 1.2.1's fuel steps with the two working 2.0 pieces: the range-adaptive noise filter in place of nnFilter2's
# fixed 5 cm, and arbor tree instances copied to the points. Run on the production locked packages, after arbor_export.R.
#
# Writes to <out_dir>: <scan>_points.csv.gz (points under 6 m above ground and their labels), <scan>_stems.csv (production stems),
# <scan>_instances.csv (arbor instances) and <scan>_info.csv.
#
# Usage: Rscript benchmarks/mfbd_segment.R <input.las> <arbor.rds> <IntELiMon_1_2_1.R> <production_helpers.R> <out_dir> <scan>
#   [stem seed, or skip for no production stems] [classified.las]

suppressMessages({
  library(dplyr); library(data.table); library(rlas); library(lidR); library(TreeLS); library(nabor); library(terra); library(sf)
})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[5]; scan <- args[6]
# A stem seed other than 1 is only for a scan whose native stem step crashes on the default
stem_seed <- if (length(args) > 6) suppressWarnings(as.integer(args[7])) else 1L
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
t0 <- Sys.time()

# Same substitution as run_production_filter.R; sub() changes only nnFilter2, which comes first in the script
src <- paste(readLines(args[3], warn = FALSE), collapse = "\n")
fixed <- "keep = keep & rnn[,i] < d"
if (!grepl(fixed, src, fixed = TRUE)) stop("Filter line not found")
adaptive <- paste0("keep = keep & rnn[,i] < d * (0.00225 + 0.0004 * sqrt(las@data$X^2 + las@data$Y^2 + las@data$Z^2)) / ",
                   "(0.00225 + 0.0004 * 5)")
patched <- tempfile(fileext = ".R")
writeLines(sub(fixed, adaptive, src, fixed = TRUE), patched)
source(args[4])
load_production(patched, c("las2xyz", "nnFilter2", "nnFilter3"))

label_tol <- 0.05
las <- readLAS(args[1])
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
lasCls <- nnFilter2(lasCls)
ground <- filter_poi(lasCls, Classification == 2L)
dens <- terra::values(rasterize_density(tlsSample(ground, smp.voxelize(1)), res = 1))
nonocarea <- 900 - sum(dens == 0)
rm(las, ground)

arb <- readRDS(args[2])
pts <- arb$points
nearest <- knn(as.matrix(pts[, c("X", "Y", "Z")]), as.matrix(lasCls@data[, .(X, Y, Z)]), k = 1)
hit <- as.vector(nearest$nn.idx)
close <- as.vector(nearest$nn.dists) <= label_tol
lasCls@data$PointSourceID <- fifelse(close, pts$treeID[hit], 0L)
lasCls@data$UserData <- as.integer(close & pts$foliage[hit] == 0L)
instances <- pts[treeID > 0, .(n = .N, top = max(hag), base = min(hag), wood = mean(foliage == 0), x = mean(X), y = mean(Y),
                               spread = sqrt(var(X) + var(Y))), by = treeID]
rm(nearest, hit, close, pts, arb)

las_norm <- tlsNormalize2(lasCls, dtm, min_res = 0.5, keep_ground = TRUE)
las_norm <- filter_poi(las_norm, Z >= 0L)
rm(lasCls); invisible(gc())
thin_all <- tlsSample(las_norm, smp.voxelize(0.02))

# Production's stems. A scan with none must still give fuel layers, as a fire-killed or open plot can.
set.seed(if (is.na(stem_seed)) 1L else stem_seed)
stems <- tryCatch({
  if (is.na(stem_seed)) stop("skipped for this scan: stemPoints crashes natively")
  m <- fastPointMetrics(thin_all, ptm.knn(25), fastPointMetrics.available()[c(16, 11)])
  f <- filter_poi(m, Verticality > 80, Verticality < 95)
  f <- filter_poi(f, Eigentropy < .03)
  map <- treeMap(f, map.hough(min_h = 2, max_h = 4, min_votes = 1), merge = 0)
  tp <- stemPoints(treePoints(las_norm, map, trp.crop()), stm.hough(h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1))
  inv <- as.data.table(tlsInventory(tp, d_method = shapeFit(shape = "circle", algorithm = "ransac")))
  list(cloud = tp, inv = inv[, .(TreeID, X, Y, Radius, H)], ok = TRUE)
}, error = function(e) {
  cat("no stems:", conditionMessage(e), "\n")
  list(cloud = NULL, inv = data.table(TreeID = integer(), X = numeric(), Y = numeric(), Radius = numeric(), H = numeric()),
       ok = FALSE)
})
cloud <- if (stems$ok) stems$cloud else las_norm
if (!stems$ok) cloud@data$Stem <- FALSE
rm(thin_all, las_norm); invisible(gc())
cloud@data[, pid := .I]
cloud@data[Stem == TRUE, Classification := 20L]

justfuels <- filter_poi(cloud, Classification < 18)
treefuels <- filter_poi(tlsSample(justfuels, smp.voxelize(0.1)), Z > 1L)
CBH <- if (npoints(treefuels)) as.numeric(quantile(treefuels$Z, 0.25)) else 0

# Production's 0-3 m layer, its shrub search, and its fine, 0-10 h and 100-1000 h filters
veg <- filter_poi(justfuels, Z > 0L, Z < 3L)
veg <- fastPointMetrics(veg, ptm.knn(25), fastPointMetrics.available()[c(6, 7, 17, 16, 22)])
geom <- veg@data[, .(pid, Linearity, Planarity, EigenRatio2d, Verticality, ZRange)]
kept <- filter_poi(veg, Verticality < 80, ZRange < 0.3)
shrub_pid <- tryCatch({
  r <- grid_canopy(kept, res = .5, p2r(0.2))
  r <- raster::focal(r, w = matrix(1, 3, 3), fun = mean, na.rm = TRUE)
  tt <- find_trees(r, lmf(3, hmin = 1.3, shape = c("circular")))
  s <- segment_trees(kept, silva2016(r, tt))
  s@data[treeID < 200, pid]
}, error = function(e) {
  cat("no shrubs:", conditionMessage(e), "\n")
  integer()
})
cwd <- filter_poi(kept, !(pid %in% shrub_pid), Linearity < 0.5, Planarity > 0.47, EigenRatio2d < 0.4, Verticality < 68)
cwd_pid <- tryCatch(nnFilter3(cwd)@data$pid, error = function(e) {
  cat("no coarse wood:", conditionMessage(e), "\n")
  integer()
})

out <- cloud@data[Z < 6, .(pid, X = round(X, 3), Y = round(Y, 3), Z = round(Z, 3), cls = Classification, arb = PointSourceID,
                           wood = UserData)]
out <- merge(out, geom, by = "pid", all.x = TRUE)
for (v in c("Linearity", "Planarity", "EigenRatio2d", "Verticality", "ZRange")) set(out, j = v, value = round(out[[v]], 3))
out[, kept := as.integer(pid %in% kept@data$pid)]
out[, shrub := as.integer(pid %in% shrub_pid)]
out[, cwd := as.integer(pid %in% cwd_pid)]
out[, pid := NULL]
fwrite(out, file.path(out_dir, paste0(scan, "_points.csv.gz")), na = "", compress = "gzip")
fwrite(stems$inv, file.path(out_dir, paste0(scan, "_stems.csv")))
fwrite(instances, file.path(out_dir, paste0(scan, "_instances.csv")))
if (length(args) > 7) {
  # Classified cloud of the whole scan. Tree: arbor instance reaching 3 m. Fuel bed: as tested in mfbd_fuelbed.py, the first
  # connected run of 10 cm voxels up each 10 cm column, under 2 m, with trees and stems removed. The lowest 10 cm of production's
  # ground class is ground rather than fuel bed. Z is height above ground. Classes: 1 other, 2 ground, 3 fuel bed, 5 tree leaf, 20
  # tree stem and wood.
  d <- cloud@data[, .(X, Y, Z, cls = Classification, arb = PointSourceID, wood = UserData)]
  tall <- instances[top >= 3]$treeID
  d[, tree := arb %in% tall]
  d[, cand := cls != 20L & !tree & Z < 2]
  d[, `:=`(i = floor(X / 0.1), j = floor(Y / 0.1), k = floor(Z / 0.1))]
  vox <- unique(d[cand == TRUE, .(i, j, k)])
  setorder(vox, i, j, k)
  vox[, run := cumsum(c(0L, diff(k) > 2L)), by = .(i, j)]
  d[, fuel := FALSE]
  d[vox[run == 0L], on = .(i, j, k), fuel := cand]
  d[, class := 1L]
  d[fuel == TRUE, class := 3L]
  d[cand == TRUE & cls == 2L & Z < 0.1, class := 2L]
  d[tree == TRUE & wood == 0L, class := 5L]
  d[tree == TRUE & wood == 1L, class := 20L]
  # Anything else this high is canopy that arbor did not place in a tree of at least 3 m
  d[cls != 20L & !tree & Z >= 3, class := 5L]
  d[cls == 20L, class := 20L]
  cat(sprintf("class 20: %d production stem points, %d more from arbor wood; arbor labels outside any instance: %d\n",
              sum(d$cls == 20L), sum(d$class == 20L & d$cls != 20L), sum(!(d$arb %in% c(0L, instances$treeID)))))
  writeLAS(LAS(d[, .(X, Y, Z, Classification = as.integer(class))]), args[8])
  back <- readLAS(args[8])
  print(back@data[, .(points = .N, share = round(.N / npoints(back), 4), top = round(max(Z), 2)), keyby = Classification])
  r <- back@data[sqrt(X^2 + Y^2) >= 1 & sqrt(X^2 + Y^2) <= 10]
  n_obs <- uniqueN(r[Z < 6, .(floor(X / 0.1), floor(Y / 0.1))])
  tops <- r[Classification %in% c(2L, 3L), .(h = (floor(max(Z) / 0.1) + 0.5) * 10), by = .(floor(X / 0.1), floor(Y / 0.1))]$h
  cat(sprintf("fuel bed 90th percentile from the written file: %.0f cm, %d of %d columns\n",
              quantile(c(tops, rep(0, n_obs - length(tops))), 0.9), length(tops), n_obs))
}
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
fwrite(data.table(scan = scan, nonocarea = nonocarea, CBH = CBH, stems_ok = stems$ok, n_stems = nrow(stems$inv),
                  n_instances = nrow(instances), points = nrow(out), secs = secs),
       file.path(out_dir, paste0(scan, "_info.csv")))
cat(sprintf("%s: %d points, %d stems, %d instances, CBH %.2f, %.0f s\n", scan, nrow(out), nrow(stems$inv), nrow(instances), CBH,
            secs))
