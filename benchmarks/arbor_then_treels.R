# Time and memory of two ways to the same stem inventory, and the fits they give, on one scan.
#   treels  The 2.0 stem stage: 2 cm voxels, point metrics, seeds, tls_tree_map, tls_tree_points, tls_stem_points and
#           tls_inventory (span rule and guards), on the noise-filtered, normalized cloud.
#   arbor   arbor first (homogenisation, ground, wood likelihood, semantic classes; no seeds, instances or QSM), then the same
#           TreeLS steps on arbor's wood points with arbor's height above ground. No voxel thinning or point metrics, because
#           arbor's wood classes already pick the stem points.
# Both run in one process, with arbor's library first (arbor needs lidR 4.2.2 or later) and a build of IntELiMon after it.
# Steps shared by the whole pipeline (reading the scan, ground, noise filter and normalization in "treels") are timed apart from
# the stem stage. Peak memory is this process's peak working set after each stage. Fits repeat with seeds 1 to "repeats" (not
# timed) and go to out_dir/fits.csv, in the format arbor_field_score.py reads (variant "port_rule_guard" for both modes, one
# run folder per mode).
#
# Usage: Rscript benchmarks/arbor_then_treels.R <input.las> <treels|arbor> <out_dir> <timing.csv> <IntELiMon_1_2_1.R>
#   <production_helpers.R> [repeats]
# Set the environment variable IEM_LIBS to the library folders to put first (separated by ";").

libs <- strsplit(Sys.getenv("IEM_LIBS"), ";")[[1]]
if (length(libs)) .libPaths(c(libs, .libPaths()))
suppressMessages({library(lidR); library(IntELiMon); library(data.table); library(nabor); library(dplyr)})
args <- commandArgs(trailingOnly = TRUE)
mode <- args[2]
out_dir <- args[3]
repeats <- if (length(args) > 6) as.integer(args[7]) else 5L
stopifnot(mode %in% c("treels", "arbor"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
scan <- sub("[.]las$", "", basename(args[1]))

peak_mb <- function() {
  cmd <- sprintf("(Get-Process -Id %d).PeakWorkingSet64", Sys.getpid())
  as.numeric(system2("powershell", c("-NoProfile", "-Command", shQuote(cmd)), stdout = TRUE)[1]) / 1024^2
}
log_env <- new.env()
log_env$rows <- list()
stage <- function(name, expr) {
  t0 <- Sys.time()
  value <- force(expr)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  log_env$rows[[length(log_env$rows) + 1]] <- data.table(scan = scan, mode = mode, stage = name, secs = round(secs, 1),
                                                         peak_mb = round(peak_mb()))
  value
}

# The stem steps shared by both modes: a normalized LAS with X, Y and Z (height above ground) in, the inventory out
stem_steps <- function(las_norm, wood_only) {
  map <- if (wood_only) {
    tls_tree_map(las_norm, min_h = 2, max_h = 4, min_votes = 1)
  } else {
    thin <- tls_voxel_sample(las_norm, 0.02)
    seeds <- tls_point_metrics(thin, 25, c("Verticality", "Eigentropy"))
    seeds <- filter_poi(seeds, Verticality > 80, Verticality < 95, Eigentropy < .03)
    tls_tree_map(seeds, min_h = 2, max_h = 4, min_votes = 1)
  }
  if (nrow(tls_map_positions(map)) == 0) return(NULL)
  tp <- tls_stem_points(tls_tree_points(las_norm, map), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  tp
}
inventory <- function(tp, run) {
  set.seed(run)
  tls_inventory(tp, span_rule = TRUE, min_points = 10L, merged_stems = TRUE)
}
arc_degrees <- function(x, y, cx, cy, r, tol = 0.02) {
  on <- abs(sqrt((x - cx)^2 + (y - cy)^2) - r) < tol
  if (sum(on) < 2) return(0)
  a <- sort(atan2(y[on] - cy, x[on] - cx))
  (2 * pi - max(diff(c(a, a[1] + 2 * pi)))) * 180 / pi
}

if (mode == "treels") {
  source(args[6])
  load_production(args[5], c("las2xyz", "nnFilter2"))
  las <- stage("read scan", readLAS(args[1]))
  lasCls <- stage("ground (CSF) and terrain", {
    l <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
    assign("dtm", rasterize_terrain(l, res = .25, pkg = "terra"), envir = globalenv())
    l
  })
  lasCls <- stage("noise filter", nnFilter2(lasCls))
  las_norm <- stage("normalize", filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L))
  rm(las, lasCls)
  invisible(gc())
  n_points <- npoints(las_norm)
  tp <- stage("stem stage: seeds, tree map, stem points", stem_steps(las_norm, FALSE))
} else {
  suppressMessages(library(arbor))
  params <- arbor_parameters_default
  las <- stage("read scan", readTLSLAS(args[1], select = "xyz"))
  las <- stage("arbor: homogenise", hybrid_homogeneization(las))
  las <- stage("arbor: ground", segment_ground(las, params))
  las <- stage("arbor: wood likelihood", wood_likelihood(las, params))
  las <- stage("arbor: semantic", segment_semantic(las, params))
  wood <- las@data[foliage == 0 & hag >= 0, .(X, Y, Z = hag)]
  n_points <- nrow(las@data)
  rm(las)
  invisible(gc())
  las_norm <- suppressMessages(lidR::LAS(wood))
  rm(wood)
  tp <- stage("stem stage: tree map, stem points", stem_steps(las_norm, TRUE))
}
inv1 <- stage("inventory (circle fit, span rule, guards)", if (is.null(tp)) NULL else inventory(tp, 1L))

# Repeats for the score, not timed: fits.csv as field_port_stems.R writes it
fits <- list()
if (!is.null(tp)) {
  slice <- tp@data[Stem == TRUE & Z > 1.05 & Z < 1.55 & TreeID > 0, .(TreeID, X, Y)]
  fwrite(unique(slice[, .(X = round(X, 2), Y = round(Y, 2))]), file.path(out_dir, "dbh_slice.csv"))
  for (run in seq_len(repeats)) {
    inv <- if (run == 1L) inv1 else inventory(tp, run)
    if (!nrow(inv)) next
    inv <- inv[, .(TreeID, X, Y, Radius, Error, H, h_radius)]
    inv[, `:=`(variant = "port_rule_guard", run = run)]
    diag <- slice[inv[, .(TreeID, cx = X, cy = Y, r = Radius)], on = "TreeID"]
    diag <- diag[, .(n_slice = .N, arc = arc_degrees(X, Y, cx[1], cy[1], r[1])), by = TreeID]
    fits[[run]] <- diag[inv, on = "TreeID"]
  }
}
fits <- rbindlist(fits)
if (!nrow(fits)) {
  fits <- data.table(TreeID = integer(), n_slice = integer(), arc = numeric(), X = numeric(), Y = numeric(), Radius = numeric(),
                     Error = numeric(), H = numeric(), h_radius = numeric(), variant = character(), run = integer())
}
fwrite(fits, file.path(out_dir, "fits.csv"))
log <- rbindlist(log_env$rows)
log[, points := n_points]
path <- args[4]
fwrite(log, path, append = file.exists(path))
stem_secs <- log[grepl("^arbor:|^stem stage|^inventory", stage), sum(secs)]
cat(sprintf("%s %s: %d trees fitted; arbor and stem stages %.1f s; peak %.0f MB\n", scan, mode, uniqueN(fits$TreeID), stem_secs,
            max(log$peak_mb)))
