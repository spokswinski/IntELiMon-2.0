# Hybrid stem finding on one field-matched scan: arbor finds the stems, and IntELiMon's ported TreeLS steps measure them.
# arbor_export.R must have run on the same LAS first. Two hybrids are fitted, each with the plain circle fit and with the span
# rule (arc limit 120 degrees, replaced diameters 1.2 times the visible stem width):
#   hybrid         arbor's stem positions replace the tree map, then tls_tree_points, tls_stem_points and tls_inventory
#   hybrid_labels  arbor's point labels replace the tree map and tls_tree_points, then tls_stem_points and tls_inventory
# Rows are appended to fits.csv in the output folder (the file field_port_stems.R wrote), with the same columns, so
# arbor_field_score.py scores them like the other variants.
#
# Usage: Rscript benchmarks/hybrid_stems.R <input.las> <arbor.rds> <IntELiMon_1_2_1.R> <production_helpers.R> <out_dir> [repeats]

suppressMessages({library(lidR); library(IntELiMon); library(data.table); library(nabor); library(dplyr)})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[5]
repeats <- if (length(args) > 5) as.integer(args[6]) else 5L
source(args[4])
load_production(args[3], c("las2xyz", "nnFilter2"))
t0 <- Sys.time()

slice_lo <- 1.05 # tlsInventory defaults: dh = 1.3, dw = 0.5
slice_hi <- 1.55
label_tol <- 0.05
min_slice_points <- 10L # shapeFit samples 10 points per RANSAC draw
arb <- readRDS(args[2])

las <- readLAS(args[1])
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
lasCls <- nnFilter2(lasCls)

# arbor labels go on the full-resolution points before normalization: PointSourceID holds the tree, UserData the wood flag
pts <- arb$points
nearest <- knn(as.matrix(pts[, .(X, Y, Z)]), as.matrix(lasCls@data[, .(X, Y, Z)]), k = 1)
hit <- as.vector(nearest$nn.idx)
close <- as.vector(nearest$nn.dists) <= label_tol
lasCls@data$PointSourceID <- fifelse(close, pts$treeID[hit], 0L)
lasCls@data$UserData <- as.integer(close & pts$foliage[hit] == 0L)
rm(nearest, hit, close)
las_norm <- filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
rm(las, lasCls)
invisible(gc())

# arbor trees of at least 2 m with enough wood points in the diameter slice; the position is the median wood point
d <- data.table(X = las_norm@data$X, Y = las_norm@data$Y, Z = las_norm@data$Z, TreeID = as.integer(las_norm@data$PointSourceID),
                wood = las_norm@data$UserData)
d <- d[TreeID > 0]
heights <- d[, .(H = max(Z)), by = TreeID]
wood_slice <- d[wood == 1L & Z > slice_lo & Z < slice_hi, .(X = median(X), Y = median(Y), n = .N), by = TreeID]
keep <- wood_slice[heights, on = "TreeID", nomatch = NULL][H >= 2 & n >= min_slice_points]
rm(d)
cat(sprintf("arbor instances: %d, over 2 m with %d or more wood points at breast height: %d\n",
            uniqueN(arb$points[treeID > 0]$treeID), min_slice_points, nrow(keep)))

# Angle around the fitted centre covered by stem points on the circle, in degrees
arc_degrees <- function(x, y, cx, cy, r, tol = 0.02) {
  on <- abs(sqrt((x - cx)^2 + (y - cy)^2) - r) < tol
  if (sum(on) < 2) return(0)
  a <- sort(atan2(y[on] - cy, x[on] - cx))
  (2 * pi - max(diff(c(a, a[1] + 2 * pi)))) * 180 / pi
}

fit_variants <- function(tp, prefix) {
  slice <- tp@data[Stem == TRUE & Z > slice_lo & Z < slice_hi & TreeID > 0, .(TreeID, X, Y)]
  variants <- list(list(name = prefix, args = list()), list(name = paste0(prefix, "_rule"), args = list(span_rule = TRUE)))
  one_fit <- function(v, run) {
    set.seed(run)
    inv <- do.call(tls_inventory, c(list(tp), v$args))
    if (!nrow(inv)) return(NULL)
    inv <- inv[, .(TreeID, X, Y, Radius, Error, H, h_radius)]
    inv[, `:=`(variant = v$name, run = run)]
    diag <- slice[inv[, .(TreeID, cx = X, cy = Y, r = Radius)], on = "TreeID"]
    diag <- diag[, .(n_slice = .N, arc = arc_degrees(X, Y, cx[1], cy[1], r[1])), by = TreeID]
    diag[inv, on = "TreeID"]
  }
  rbindlist(lapply(variants, function(v) rbindlist(lapply(seq_len(repeats), function(run) one_fit(v, run)))))
}

fits <- list()
if (nrow(keep)) {
  # Hybrid: arbor positions as the tree map
  pos <- keep[, .(TreeID, X, Y)]
  tp <- tls_stem_points(tls_tree_points(las_norm, pos), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  fits$hybrid <- fit_variants(tp, "hybrid")
  rm(tp)
  invisible(gc())
  # Hybrid with arbor's own point labels
  label <- as.integer(las_norm@data$PointSourceID)
  las_norm@data$TreeID <- fifelse(label %in% keep$TreeID, label, 0L)
  tp <- tls_stem_points(las_norm, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  fits$hybrid_labels <- fit_variants(tp, "hybrid_labels")
}
fits <- rbindlist(fits, fill = TRUE)
path <- file.path(out_dir, "fits.csv")
old <- if (file.exists(path)) fread(path) else NULL
if (!is.null(old)) old <- old[!grepl("^hybrid", variant)]
fwrite(rbindlist(list(old, fits), fill = TRUE), path)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("%s: %d hybrid trees fitted, %.0f s\n", basename(out_dir), uniqueN(fits$TreeID), secs))
