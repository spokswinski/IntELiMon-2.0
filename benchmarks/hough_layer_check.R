# Counts the trees whose highest point lands exactly on a layer boundary in TreeLS treeHough (stemPoints). treeHough makes
# ceil(zmax / h_step) layer rasters and puts each point in layer floor(z / h_step), so when zmax / h_step is a whole number the
# top point is written one past the end of the layer list. That is out-of-bounds memory access in TreeLS itself, and in the port.
#
# Rebuilds production 1.2.1's chain from a raw LAS written by the production script (outDir/las): ground, noise filter,
# normalisation, 2 cm thinning, point metrics, tree map and tree points.
#
# Usage: Rscript benchmarks/hough_layer_check.R <las_dir> <results.csv> [scan regex]

suppressMessages({library(lidR); library(data.table); library(IntELiMon)})
args <- commandArgs(trailingOnly = TRUE)
files <- list.files(args[1], "\\.las$", full.names = TRUE)
if (length(args) > 2) files <- grep(args[3], files, value = TRUE)
h_step <- 0.2

rows <- lapply(files, function(f) {
  las <- readLAS(f)
  lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
  rm(las)
  dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
  lasCls <- filter_poi(lasCls, IntELiMon:::.nn_within_keep(lasCls$X, lasCls$Y, lasCls$Z, 2L, 0.05, get_lidr_threads()))
  las_norm <- filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
  rm(lasCls)
  thin <- tls_voxel_sample(las_norm, 0.02)
  stems <- tls_point_metrics(thin, 25, IntELiMon:::TLS_POINT_METRICS[c(16, 11)])
  stems <- filter_poi(stems, Verticality > 80, Verticality < 95)
  stems <- filter_poi(stems, Eigentropy < .03)
  map <- tls_tree_map(stems, min_h = 2, max_h = 4, min_votes = 1)
  if (object.size(map) <= 20000L) {
    return(data.table(scan = basename(f), trees = 0L, on_boundary = 0L, within_2mm = 0L, nearest_miss_mm = NA_real_, ids = ""))
  }
  las_norm <- tls_tree_points(las_norm, map)
  d <- las_norm@data[Classification != 2 & TreeID > 0, .(zmax = max(Z)), by = TreeID]
  d[, hit := floor(zmax / h_step) >= ceiling(zmax / h_step)]
  # How far each top point is from the nearest boundary: a height a millimetre or two off can land on it on another platform
  d[, off_mm := abs(zmax / h_step - round(zmax / h_step)) * h_step * 1000]
  near <- d$off_mm < 2.5 & !d$hit
  cat(basename(f), nrow(d), "trees,", sum(d$hit), "with the top point on a layer boundary,", sum(near), "more within 2 mm\n")
  data.table(scan = basename(f), trees = nrow(d), on_boundary = sum(d$hit), within_2mm = sum(near),
             nearest_miss_mm = if (any(!d$hit)) round(min(d$off_mm[!d$hit]), 2) else NA_real_,
             ids = paste(d[hit == TRUE, TreeID], collapse = " "))
})
res <- rbindlist(rows)
print(res)
fwrite(res, args[2])
