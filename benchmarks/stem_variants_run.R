# Total basal area and mean diameter from the stem chain with and without the span rule, for several RANSAC seeds and with
# production's fixed 5 cm noise filter or the range-adaptive one, on raw LAS files a production run writes (outDir/las).
# Production's RANSAC circle fit is unseeded, so its own results change from run to run; the spread over seeds is that floor, and
# the paired change from the rule (same seed, rule on and off) or from the filter is measured against it.
# Units and formulas are production's: DBH = Radius * 39.37 * 2 (inches), TBA = sum(DBH^2 * 0.005454) (ft2). Basalarea divides TBA
# by the unoccluded area, so its relative change equals TBA's.
#
# Usage: Rscript benchmarks/stem_variants_run.R <las_dir> <results.csv> [scan regex] [seeds]

suppressMessages({
  library(lidR); library(data.table); library(IntELiMon)
})
args <- commandArgs(trailingOnly = TRUE)
files <- list.files(args[1], "[.]las$", full.names = TRUE)
if (length(args) > 2 && nzchar(args[3])) files <- grep(args[3], files, value = TRUE)
seeds <- if (length(args) > 3) seq_len(as.integer(args[4])) else 1:10
threads <- parallel::detectCores()

summarize <- function(inv) {
  dbh <- inv$Radius * 39.37 * 2
  data.table(trees = nrow(inv), TBA = sum((dbh * dbh) * 0.005454), MDBH = if (length(dbh)) mean(dbh) else 0)
}

# The stem chain on a cloud kept by one of the noise filters, then the inventory for each seed with the rule off and on
one_filter <- function(scan, lasCls, dtm, filter) {
  x <- lasCls$X
  y <- lasCls$Y
  z <- lasCls$Z
  limit <- if (filter == "fixed") 0.05 else noise_threshold(sqrt(x^2 + y^2 + z^2))
  kept <- filter_poi(lasCls, IntELiMon:::nn_keep(x, y, z, 2L, limit, threads))
  las_norm <- filter_poi(normalize_height(kept, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
  rm(kept)
  thin <- tls_voxel_sample(las_norm, 0.02)
  stems <- tls_point_metrics(thin, 25, c(16, 11), threads)
  stems <- filter_poi(stems, Verticality > 80, Verticality < 95)
  stems <- filter_poi(stems, Eigentropy < .03)
  map <- tls_tree_map(stems, min_h = 2, max_h = 4, min_votes = 1)
  if (object.size(map) <= 20000L) return(NULL)
  las_norm <- tls_tree_points(las_norm, map, threads = threads)
  las_norm <- tls_stem_points(las_norm, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1, threads = threads)
  rbindlist(lapply(seeds, function(seed) {
    set.seed(seed)
    plain <- tls_inventory(las_norm)
    set.seed(seed)
    ruled <- tls_inventory(las_norm, span_rule = TRUE)
    rbind(cbind(data.table(scan = scan, filter = filter, seed = seed, variant = "plain", flagged = 0L), summarize(plain)),
          cbind(data.table(scan = scan, filter = filter, seed = seed, variant = "span_rule", flagged = sum(ruled$SpanRule)),
                summarize(ruled)))
  }))
}

rows <- lapply(files, function(f) {
  scan <- sub("[.]las$", "", basename(f))
  las <- readLAS(f)
  lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
  rm(las)
  dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
  out <- rbindlist(lapply(c("fixed", "adaptive"), function(filter) one_filter(scan, lasCls, dtm, filter)))
  cat(scan, "done\n")
  out
})
fwrite(rbindlist(rows), args[2])
