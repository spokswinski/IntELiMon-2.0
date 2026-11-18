# Runs IntELiMon's ported stem finding (the production 1.2.1 steps, without TreeLS) on one field-matched scan and writes the files
# arbor_field_score.py reads: fits.csv, one row per tree and repeat, with variant "port", and dbh_slice.csv for aligning the field
# map. The circle fit repeats with seeds 1 to n so the score can use each tree's median, as it does for the production runs. Also
# writes span.csv: each tree's widest distance between two stem points in the same 1.05-1.55 m slice the fit uses.
#
# With the sixth argument "adaptive", production's fixed 5 cm noise filter is replaced by the range-adaptive one
# (noise_threshold()), and the variants are named adaptive, adaptive_rule and adaptive_rule_arc.
#
# With an eighth argument (a min_density for tls_tree_map, 2.0's default is 0.1) the tree map uses it and the variants are named
# dens, dens_rule, dens_rule_arc, dens_guard and dens_rule_guard. Pass "-" as the seventh argument to keep the default arc limits.
#
# Usage: Rscript benchmarks/field_port_stems.R <input.las> <IntELiMon_1_2_1.R> <production_helpers.R> <out_dir> [repeats]
#   [fixed|adaptive] [max_arc values, comma separated] [tree map min_density]
# With a list of arc limits, the variants are port and port_rule<limit> for each limit (span rule with that arc limit), to see how
# sensitive the result is to the limit.

suppressMessages({library(lidR); library(IntELiMon); library(data.table); library(nabor); library(dplyr)})
args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[4]
repeats <- if (length(args) > 4) as.integer(args[5]) else 5L
noise <- if (length(args) > 5) args[6] else "fixed"
stopifnot(noise %in% c("fixed", "adaptive"))
arcs <- if (length(args) > 6 && args[7] != "-") as.numeric(strsplit(args[7], ",")[[1]]) else NULL
density <- if (length(args) > 7) as.numeric(args[8]) else NULL
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
source(args[3])
load_production(args[2], c("las2xyz", "nnFilter2"))
t0 <- Sys.time()

las <- readLAS(args[1])
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
if (noise == "adaptive") {
  x <- lasCls@data$X
  y <- lasCls@data$Y
  z <- lasCls@data$Z
  lasCls <- filter_poi(lasCls, IntELiMon:::nn_keep(x, y, z, 2L, noise_threshold(sqrt(x^2 + y^2 + z^2)), parallel::detectCores()))
} else {
  lasCls <- nnFilter2(lasCls)
}
las_norm <- filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)
rm(las, lasCls); invisible(gc())
fwrite(unique(las_norm@data[Z > 1.05 & Z < 1.55, .(X = round(X, 2), Y = round(Y, 2))]), file.path(out_dir, "dbh_slice.csv"))

thin <- tls_voxel_sample(las_norm, 0.02)
seeds <- tls_point_metrics(thin, 25, c("Verticality", "Eigentropy"))
seeds <- filter_poi(seeds, Verticality > 80, Verticality < 95, Eigentropy < .03)
map <- if (is.null(density)) tls_tree_map(seeds, min_h = 2, max_h = 4, min_votes = 1) else
  tls_tree_map(seeds, min_h = 2, max_h = 4, min_votes = 1, min_density = density)
rm(thin, seeds)
n_map <- nrow(tls_map_positions(map))

# Angle around the fitted centre covered by stem points on the circle, in degrees
arc_degrees <- function(x, y, cx, cy, r, tol = 0.02) {
  on <- abs(sqrt((x - cx)^2 + (y - cy)^2) - r) < tol
  if (sum(on) < 2) return(0)
  a <- sort(atan2(y[on] - cy, x[on] - cx))
  (2 * pi - max(diff(c(a, a[1] + 2 * pi)))) * 180 / pi
}

# Widest horizontal distance between two points, from the convex hull
max_span <- function(x, y) {
  if (length(x) < 2) return(0)
  h <- grDevices::chull(x, y)
  max(dist(cbind(x[h], y[h])))
}

span <- data.table(TreeID = integer(), span = numeric())
fits <- if (n_map > 0) {
  tp <- tls_stem_points(tls_tree_points(las_norm, map), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  slice <- tp@data[Stem == TRUE & Z > 1.05 & Z < 1.55 & TreeID > 0, .(TreeID, X, Y)]
  span <- slice[, .(span = max_span(X, Y)), by = TreeID]
  fwrite(slice[, .(TreeID, X = round(X, 3), Y = round(Y, 3))], file.path(out_dir, "slice_points.csv.gz"), compress = "gzip")
  # "port" is production's fit; "port_rule" and "port_rule_arc" are tls_inventory's span rule with and without the spread test
  variants <- list(port = list(), port_rule = list(span_rule = TRUE), port_rule_arc = list(span_rule = TRUE, min_spread = NULL),
                   port_guard = list(min_points = 10L, merged_stems = TRUE),
                   port_rule_guard = list(span_rule = TRUE, min_points = 10L, merged_stems = TRUE))
  if (!is.null(arcs)) {
    variants <- c(list(port = list()), stats::setNames(lapply(arcs, function(a) list(span_rule = TRUE, max_arc = a)),
                                                       paste0("port_rule", arcs)))
  }
  one_fit <- function(v, run) {
    set.seed(run)
    inv <- do.call(tls_inventory, c(list(tp), variants[[v]]))
    if (!nrow(inv)) return(NULL)
    inv <- inv[, .(TreeID, X, Y, Radius, Error, H, h_radius)]
    inv[, `:=`(variant = v, run = run)]
    diag <- slice[inv[, .(TreeID, cx = X, cy = Y, r = Radius)], on = "TreeID"]
    diag <- diag[, .(n_slice = .N, arc = arc_degrees(X, Y, cx[1], cy[1], r[1])), by = TreeID]
    diag[inv, on = "TreeID"]
  }
  # Variants in turn, each with seeds 1 to repeats, so the random draws come in the same order as before
  rbindlist(lapply(names(variants), function(v) rbindlist(lapply(seq_len(repeats), function(run) one_fit(v, run)))))
} else {
  NULL
}
if (is.null(fits) || !nrow(fits)) {
  fits <- data.table(TreeID = integer(), n_slice = integer(), arc = numeric(), X = numeric(), Y = numeric(), Radius = numeric(),
                     Error = numeric(), H = numeric(), h_radius = numeric(), variant = character(), run = integer())
}
if (noise == "adaptive") fits[, variant := sub("^port", "adaptive", variant)]
if (!is.null(density)) fits[, variant := sub("^port", "dens", variant)]
fwrite(fits, file.path(out_dir, "fits.csv"))
fwrite(span, file.path(out_dir, "span.csv"))
cat(sprintf("%s: %d map positions, %d trees fitted, %.0f s\n", basename(out_dir), n_map, uniqueN(fits$TreeID),
            as.numeric(difftime(Sys.time(), t0, units = "secs"))))
