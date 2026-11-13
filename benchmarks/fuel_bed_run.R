# Measures fuel bed depth with the package's fuel_bed_depth() on raw LAS files written by a production run (outDir/las), after
# production 1.2.1's chain: ground, fixed 5 cm noise filter, normalisation, and stems from the TreeLS port with seed 1.
#
# Variants: the default (stem points and 50 cm around each stem left out, 2 m cap), all points, stem points only left out, and
# caps of 1 m and 3 m. Scored against field values by benchmarks/fuel_bed_score.py.
#
# Usage: Rscript benchmarks/fuel_bed_run.R <las_dir> <results.csv> [scan regex]

suppressMessages({
  library(lidR); library(data.table); library(IntELiMon)
})
args <- commandArgs(trailingOnly = TRUE)
files <- list.files(args[1], "[.]las$", full.names = TRUE)
if (length(args) > 2) files <- grep(args[3], files, value = TRUE)
threads <- parallel::detectCores()

rows <- lapply(files, function(f) {
  set.seed(1)
  las <- readLAS(f)
  lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
  rm(las)
  dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
  lasCls <- filter_poi(lasCls, IntELiMon:::nn_keep(lasCls$X, lasCls$Y, lasCls$Z, 2L, 0.05, threads))
  las_norm <- filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
  rm(lasCls)
  thin <- tls_voxel_sample(las_norm, 0.02)
  stems <- tls_point_metrics(thin, 25, c(16, 11), threads)
  stems <- filter_poi(stems, Verticality > 80, Verticality < 95)
  stems <- filter_poi(stems, Eigentropy < .03)
  map <- tls_tree_map(stems, min_h = 2, max_h = 4, min_votes = 1)
  inv <- NULL
  if (object.size(map) > 20000L) {
    las_norm <- tls_tree_points(las_norm, map, threads = threads)
    las_norm <- tls_stem_points(las_norm, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1, threads = threads)
    inv <- tls_inventory(las_norm)
  }
  t0 <- Sys.time()
  out <- fuel_bed_depth(las_norm, inv)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  plain <- suppressMessages(LAS(las_norm@data[, .(X, Y, Z)]))
  flagged <- if ("Stem" %in% names(las_norm@data)) suppressMessages(LAS(las_norm@data[, .(X, Y, Z, Stem)])) else plain
  depth <- function(...) fuel_bed_depth(...)$fbd_cm
  row <- data.table(scan = sub("[.]las$", "", basename(f)), stems = if (is.null(inv)) 0L else nrow(inv), out,
                    secs = round(secs, 2), all_points_cm = depth(plain), no_stem_points_cm = depth(flagged),
                    cap1m_cm = depth(las_norm, inv, cap = 1), cap3m_cm = depth(las_norm, inv, cap = 3),
                    p75_cm = depth(las_norm, inv, prob = 0.75), p95_cm = depth(las_norm, inv, prob = 0.95))
  print(row)
  row
})
fwrite(rbindlist(rows), args[2])
