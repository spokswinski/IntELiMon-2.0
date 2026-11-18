# Stem finding, point metrics and voxel thinning ported from TreeLS, so IntELiMon no longer depends on it.
#
# Source: TreeLS 2.0.5 as installed for production IntELiMon 1.2.1, https://github.com/spokswinski/TreeLS commit ffab91a (a fork
# of https://github.com/tiagodc/TreeLS). Copyright Tiago de Conto, 2020, under the GNU General Public License >= 3. Each function
# below repeats the TreeLS R code that production reaches, with TreeLS's defaults, and calls the C++ in src/treels_port.cpp.
# Results match TreeLS for the same input and the same R random seed.
#
# Production 1.2.1 call                                Port
#   tlsSample(las, smp.voxelize(s))                     tls_voxel_sample(las, s)
#   fastPointMetrics(las, ptm.knn(k), metrics)          tls_point_metrics(las, k, metrics)
#   treeMap(las, map.hough(...), merge = 0)             tls_tree_map(las, ...)
#   treePoints(las, map, trp.crop())                    tls_tree_points(las, map)
#   stemPoints(las, stm.hough(...))                     tls_stem_points(las, ...)
#   tlsInventory(las, d_method = shapeFit(shape = "circle", algorithm = "ransac"))    tls_inventory(las)
#   tlsNormalize2(las, dtm, ...)                        lidR::normalize_height(las, dtm, na.rm = TRUE, Wdegenerated = FALSE)

#' TreeLS point metric names, in the order its C++ returns them
#'
#' Positions in this vector are the numbers TreeLS's `fastPointMetrics.available()` uses.
#' @export
TLS_POINT_METRICS <- c(
  "N", "MinDist", "MaxDist", "MeanDist", "SdDist", "Linearity", "Planarity", "Scattering", "Omnivariance", "Anisotropy",
  "Eigentropy", "EigenSum", "Curvature", "KnnRadius", "KnnDensity", "Verticality", "ZRange", "ZSd", "KnnRadius2d", "KnnDensity2d",
  "EigenSum2d", "EigenRatio2d", "EigenValue1", "EigenValue2", "EigenValue3", "EigenVector11", "EigenVector21", "EigenVector31",
  "EigenVector12", "EigenVector22", "EigenVector32", "EigenVector13", "EigenVector23", "EigenVector33"
)

tls_xyz <- function(las) as.matrix(las@data[, c("X", "Y", "Z")])

# NA, NaN and infinite values become 0, or FALSE for logical columns, as TreeLS's cleanFields
tls_clean <- function(d, fields) {
  for (f in fields) {
    v <- d[[f]]
    v[is.na(v) | is.nan(v) | is.infinite(v)] <- if (is.logical(v)) FALSE else 0
    data.table::set(d, j = f, value = v)
  }
  d
}

#' Voxel thinning as TreeLS `tlsSample(las, smp.voxelize(spacing))`
#'
#' Keeps the first point in each voxel of a grid that starts at the first point.
#'
#' @param las A lidR LAS object.
#' @param spacing Voxel size in metres.
#' @return The thinned LAS.
#' @export
tls_voxel_sample <- function(las, spacing = 0.05) {
  d <- las@data
  lidR::filter_poi(las, .tls_thin_xyz(d$X, d$Y, d$Z, spacing))
}

#' Point neighbourhood metrics as TreeLS `fastPointMetrics(las, ptm.knn(k), metrics)`
#'
#' Each point's neighbourhood is the point and its `k` nearest neighbours. Gives TreeLS's numbers, computing only the requested
#' metrics. The neighbour search is nabor's (libnabo), run in blocks across threads, so no full neighbour table is held.
#'
#' @param las A lidR LAS object.
#' @param k Neighbours besides the point itself.
#' @param metrics Metric names or positions in `TLS_POINT_METRICS`, as from TreeLS `fastPointMetrics.available()`.
#' @param threads Threads for the metric computation.
#' @return `las` with one column added per metric.
#' @export
tls_point_metrics <- function(las, k = 20,
                              metrics = c("N", "Curvature", "Verticality", "MeanDist", "EigenVector13", "EigenVector23",
                                          "EigenVector33"),
                              threads = lidR::get_lidr_threads()) {
  if (is.numeric(metrics)) metrics <- TLS_POINT_METRICS[metrics]
  pick <- TLS_POINT_METRICS %in% metrics
  if (!any(pick)) stop("no valid metric in 'metrics'")
  d <- las@data
  n <- nrow(d)
  cols <- lapply(seq_len(sum(pick)), function(i) numeric(n))
  if (n > k + 1) {
    .tls_point_metrics_knn(d$X, d$Y, d$Z, k + 1L, pick, cols, threads)
  } else if (n > 0) {
    idx <- nabor::knn(tls_xyz(las), k = min(k + 1, n), radius = 0)$nn.idx
    .tls_point_metrics_fill(d$X, d$Y, d$Z, idx, 0L, pick, cols, threads)
  }
  for (j in seq_along(cols)) las <- lidR::add_attribute(las, cols[[j]], TLS_POINT_METRICS[pick][j])
  las
}

#' Tree map from stacked Hough circles, as TreeLS `treeMap(las, map.hough(...), merge = 0)`
#'
#' Ground points (class 2) are left out.
#'
#' @param las A normalized lidR LAS object.
#' @param min_h,max_h Height range of the stem slices, in metres.
#' @param h_step Slice thickness.
#' @param pixel_size Hough raster pixel size.
#' @param max_d Largest stem diameter searched.
#' @param min_density Smallest share of a circle's pixels that must hold points.
#' @param min_votes Smallest number of votes for a circle.
#' @return The tree map as a LAS, as TreeLS returns it; `tls_map_positions()` gives one row per tree.
#' @export
tls_tree_map <- function(las, min_h = 1, max_h = 3, h_step = 0.5, pixel_size = 0.025, max_d = 0.5, min_density = 0.1,
                         min_votes = 3) {
  if (max_h <= min_h) stop("max_h must be larger than min_h")
  if ("Classification" %in% names(las@data)) las <- lidR::filter_poi(las, Classification != 2)
  map <- .tls_stack_map(tls_xyz(las), min_h, max_h, h_step, pixel_size, max_d / 2, min_density, min_votes)
  map <- data.table::as.data.table(do.call(cbind, map))
  map$Intensity <- as.integer(map$Intensity)
  map$Keypoint_flag <- as.logical(map$Keypoint_flag)
  map$PointSourceID <- as.integer(map$PointSourceID)
  map$TreePosition <- as.logical(map$TreePosition)
  map <- suppressMessages(lidR::LAS(map))
  # TreeLS setHeaderTLS: scale factors no coarser than 0.0001
  h <- map@header@PHB
  suppressMessages(lidR::las_rescale(map, min(0.0001, h[["X scale factor"]]), min(0.0001, h[["Y scale factor"]]),
                                     min(0.0001, h[["Z scale factor"]])))
}

#' One position per tree from a tree map, as TreeLS `treeMap.positions(map, FALSE)`
#'
#' @param map Output of [tls_tree_map()].
#' @return A data.table of TreeID, X and Y.
#' @export
tls_map_positions <- function(map) {
  d <- map@data
  if ("TreePosition" %in% names(d)) d <- d[d$TreePosition == TRUE]
  pos <- d[, list(X = stats::median(X), Y = stats::median(Y)), by = "TreeID"]
  pos[order(pos$TreeID)]
}

#' Tree IDs in fixed patches around map positions, as TreeLS `treePoints(las, map, trp.crop(l, circle))`
#'
#' @param las A lidR LAS object.
#' @param map Output of [tls_tree_map()], or a data.table from [tls_map_positions()].
#' @param l Circle radius or square side.
#' @param circle Circles if `TRUE`, squares if `FALSE`.
#' @param threads Threads used.
#' @return `las` with a TreeID column, 0 outside every patch.
#' @export
tls_tree_points <- function(las, map, l = 1, circle = TRUE, threads = lidR::get_lidr_threads()) {
  pos <- if (inherits(map, "LAS")) tls_map_positions(map) else map
  if (anyDuplicated(pos$TreeID)) stop("input map must have unique TreeIDs")
  tree_ids <- as.double(as.integer(pos$TreeID))
  ids <- .tls_tree_ids_xy(las@data$X, las@data$Y, as.double(pos$X), as.double(pos$Y), tree_ids, l, circle, threads)
  tls_set_column(las, "TreeID", ids)
}

# Adds or replaces a column without copying the others
tls_set_column <- function(las, name, value) {
  if (name %in% names(las@data)) {
    las@data[[name]] <- value
    las
  } else {
    lidR::add_attribute(las, value, name)
  }
}

#' Stem points by Hough circles in each tree patch, as TreeLS `stemPoints(las, stm.hough(...))`
#'
#' Needs a TreeID column from [tls_tree_points()]. Ground points (class 2) and points outside any tree are not classified.
#'
#' @param las A normalized lidR LAS object with TreeID.
#' @param h_step Slice thickness.
#' @param max_d Largest stem diameter searched.
#' @param h_base Height range used to find each stem's base circle.
#' @param pixel_size Hough raster pixel size.
#' @param min_density Smallest share of a circle's pixels that must hold points.
#' @param min_votes Smallest number of votes for a circle.
#' @param threads Threads used.
#' @return `las` with Stem, Segment, Radius and Votes columns.
#' @export
tls_stem_points <- function(las, h_step = 0.5, max_d = 0.5, h_base = c(1, 2.5), pixel_size = 0.025, min_density = 0.1,
                            min_votes = 3, threads = lidR::get_lidr_threads()) {
  d <- las@data
  if (!("TreeID" %in% names(d))) stop("las has no TreeID column: run tls_tree_points() first")
  if (max(d$Z) < 0) stop("input Z coordinates are all negative")
  survey <- if ("Classification" %in% names(d)) d$Classification != 2 else rep(TRUE, nrow(d))
  survey <- which(survey & d$TreeID > 0)
  n <- nrow(d)
  stem <- logical(n)
  segment <- radius <- votes <- numeric(n)
  if (length(survey)) {
    res <- .tls_hough_stem_xyz(d$X[survey], d$Y[survey], d$Z[survey], d$TreeID[survey], h_base[1], h_base[2], h_step, max_d / 2,
                               pixel_size, min_density, min_votes, threads)
    stem[survey] <- res$Stem
    segment[survey] <- res$Segment
    radius[survey] <- res$Radius
    votes[survey] <- res$Votes
    rm(res)
  }
  # As TreeLS cleanFields and stemPoints: no NA, NaN or infinite values
  radius[!is.finite(radius)] <- 0
  votes[!is.finite(votes)] <- 0
  stem[is.na(stem)] <- FALSE
  las <- tls_set_column(las, "Stem", stem)
  las <- tls_set_column(las, "Segment", segment)
  las <- tls_set_column(las, "Radius", radius)
  tls_set_column(las, "Votes", votes)
}

# TreeLS circleFit: RANSAC, or a least-squares fit when there are no more points than a RANSAC sample
tls_circle_fit <- function(xyz, method = "ransac", n = 10, inliers = 0.9, conf = 0.95, n_best = 10) {
  if (nrow(xyz) < 3) return(NULL)
  if (method == "ransac" && nrow(xyz) <= n) method <- "qr"
  pars <- .tls_circle_fit(xyz, method, n, conf, inliers, n_best)
  data.table::data.table(X = pars[1], Y = pars[2], Radius = pars[3], Error = pars[4])
}

#' Stem diameter and tree height, as TreeLS `tlsInventory(las, d_method = shapeFit(shape = "circle", algorithm = "ransac"))`
#'
#' A circle is fitted to each tree's stem points between `dh - dw / 2` and `dh + dw / 2`. Height is the `hp` quantile of the
#' tree's points. The RANSAC draws use R's random number generator, so `set.seed()` makes results repeatable.
#'
#' @param las A normalized lidR LAS object with TreeID and Stem.
#' @param dh,dw Centre and width of the diameter slice, in metres.
#' @param hp Height quantile per tree.
#' @param n,conf,inliers,n_best RANSAC settings, with TreeLS `shapeFit` defaults.
#' @param span_rule Replace unreliable fits with `span_factor` times the stem's visible width. Off by default, which gives
#'   TreeLS's output exactly.
#' @param max_arc A fit is unreliable when its slice points cover less than this many degrees of the fitted circle...
#' @param min_spread ...and, unless `NULL`, the diameter moves more than this many cm across `spread_fits` RANSAC fits.
#' @param spread_fits Fits used for the spread, counting the reported one. The extra fits are drawn after all the reported fits,
#'   so the reported fits do not change.
#' @param span_factor,span_cell The visible width is the widest distance across the largest group of slice points connected
#'   through `span_cell` cells, times `span_factor`.
#' @param min_points Report only trees with at least this many slice points. A circle through fewer points is not a measurement:
#'   three nearly collinear points give a radius of metres. The default `0` keeps every tree, as TreeLS does. The result gains
#'   `NSlice` when this or `merged_stems` is used.
#' @param merged_stems Check each tree for stems merged by the tree map. A tree whose slice points form a second connected group
#'   (cells of `merge_cell` metres) with at least `max(n, merge_share * points)` points, and whose fit is at least `merge_ratio`
#'   times the fit of its largest group, is refitted to the largest group only. The result gains `Merged`, `TRUE` where that
#'   happened. The refits are drawn after all the reported fits, and the random number state is restored afterwards, so trees that
#'   are not refitted keep exactly their unguarded fit, and so do the spread fits of the span rule.
#' @param merge_share,merge_ratio,merge_cell See `merged_stems`.
#' @details With the rule on, the result gains `Arc` (degrees), `Spread` (cm, `NA` without a spread test), `Span` (m) and
#'   `SpanRule`, which is `TRUE` where the radius was replaced by `span_factor * Span / 2`. On the 18 field-matched plots the rule
#'   cut the mean basal area error from 5.7 to 2.5 m2/ha (docs/treels_port.md).
#' @return A data.table of TreeID, X, Y, Radius, Error, H and h_radius.
#' @export
tls_inventory <- function(las, dh = 1.3, dw = 0.5, hp = 1, n = 10, conf = 0.95, inliers = 0.9, n_best = 10, span_rule = FALSE,
                          max_arc = 120, min_spread = 10, spread_fits = 5, span_factor = 1.2, span_cell = 0.02, min_points = 0L,
                          merged_stems = FALSE, merge_share = 0.1, merge_ratio = 1.5, merge_cell = 0.02) {
  if (!("Stem" %in% names(las@data))) stop("las needs a Stem column: run tls_stem_points() first")
  fit <- function(X, Y, Z) {
    if (length(X) < 3) return(NULL)
    # TreeLS builds a LAS here, which puts the coordinates on a 1 mm grid
    l <- suppressMessages(lidR::LAS(data.table::data.table(X, Y, Z)))
    tls_circle_fit(tls_xyz(l), "ransac", n, inliers, conf, n_best)
  }
  d <- las@data
  slice <- d[d$Stem & d$Z > (dh - dw / 2) & d$Z < (dh + dw / 2)]
  h <- d[d$TreeID > 0, list(H = as.double(stats::quantile(Z, hp))), by = "TreeID"]
  fits <- slice[, fit(X, Y, Z), by = "TreeID"]
  if (!nrow(fits)) {
    fits <- data.table::data.table(TreeID = numeric(), X = numeric(), Y = numeric(), Radius = numeric(), Error = numeric())
  }
  out <- merge(fits, h, by = "TreeID")[order(TreeID)]
  out$h_radius <- rep(dh, nrow(out))
  if (min_points > 0 || merged_stems) {
    counts <- slice[, list(NSlice = .N), by = "TreeID"]
    out$NSlice <- counts$NSlice[match(out$TreeID, counts$TreeID)]
  }
  if (min_points > 0) {
    out <- out[out$NSlice >= min_points]
    slice <- slice[slice$TreeID %in% out$TreeID]
  }
  if (merged_stems) {
    merged <- tls_merged_stems(out, slice, fit, n, merge_share, merge_ratio, merge_cell)
    out <- merged$out
    slice <- merged$slice
  }
  if (span_rule) out <- tls_span_rule(out, slice, fit, max_arc, min_spread, spread_fits, span_factor, span_cell)
  out
}

# Refits trees whose slice points hold a second stem. A second connected group of points that is large enough, together with a
# fit much wider than the fit of the largest group, marks a merge: the tree keeps the fit of its largest group and only its points
tls_merged_stems <- function(out, slice, fit, n, merge_share, merge_ratio, merge_cell) {
  out$Merged <- FALSE
  rows <- split(seq_len(nrow(slice)), slice$TreeID)
  drop <- integer(0)
  rng <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv()) else NULL
  for (i in seq_len(nrow(out))) {
    idx <- rows[[as.character(out$TreeID[i])]]
    if (length(idx) < 2 * n) next
    p <- slice[idx]
    g <- .tls_cluster_groups(p$X, p$Y, merge_cell)
    if (sum(g == 2L) < max(n, merge_share * length(g))) next
    f <- fit(p$X[g == 1L], p$Y[g == 1L], p$Z[g == 1L])
    if (is.null(f) || out$Radius[i] < merge_ratio * f$Radius) next
    out$X[i] <- f$X
    out$Y[i] <- f$Y
    out$Radius[i] <- f$Radius
    out$Error[i] <- f$Error
    out$NSlice[i] <- sum(g == 1L)
    out$Merged[i] <- TRUE
    drop <- c(drop, idx[g != 1L])
  }
  if (!is.null(rng)) assign(".Random.seed", rng, envir = globalenv()) # nolint: object_name_linter.
  if (length(drop)) slice <- slice[-drop]
  list(out = out, slice = slice)
}

# Angle around a fitted circle covered by points within tol of it, in degrees
tls_arc <- function(x, y, cx, cy, r, tol = 0.02) {
  on <- abs(sqrt((x - cx)^2 + (y - cy)^2) - r) < tol
  if (sum(on) < 2) return(0)
  a <- sort(atan2(y[on] - cy, x[on] - cx))
  (2 * pi - max(diff(c(a, a[1] + 2 * pi)))) * 180 / pi
}

tls_span_rule <- function(out, slice, fit, max_arc, min_spread, spread_fits, span_factor, span_cell) {
  pts <- split(slice[, c("X", "Y", "Z")], slice$TreeID)
  key <- as.character(out$TreeID)
  out$Arc <- vapply(seq_len(nrow(out)), function(i) {
    p <- pts[[key[i]]]
    tls_arc(p$X, p$Y, out$X[i], out$Y[i], out$Radius[i])
  }, numeric(1))
  out$Spread <- NA_real_
  if (!is.null(min_spread) && spread_fits > 1) {
    # Extra fits only after every reported fit is done, so the reported ones keep their random draws
    extra_radius <- function(p) {
      f <- fit(p$X, p$Y, p$Z)
      if (is.null(f)) NA_real_ else f$Radius
    }
    radii <- lapply(key, function(k) vapply(seq_len(spread_fits - 1), function(j) extra_radius(pts[[k]]), numeric(1)))
    out$Spread <- vapply(seq_len(nrow(out)), function(i) {
      r <- c(out$Radius[i], radii[[i]])
      (max(r, na.rm = TRUE) - min(r, na.rm = TRUE)) * 200
    }, numeric(1))
  }
  out$Span <- vapply(key, function(k) .tls_cluster_span(pts[[k]]$X, pts[[k]]$Y, span_cell), numeric(1), USE.NAMES = FALSE)
  spread_ok <- if (!is.null(min_spread) && spread_fits > 1) !is.na(out$Spread) & out$Spread > min_spread else rep(TRUE, nrow(out))
  out$SpanRule <- out$Arc < max_arc & spread_ok & out$Span > 0
  out$Radius[out$SpanRule] <- span_factor * out$Span[out$SpanRule] / 2
  out
}

#' Occupied voxels at several voxel sizes
#'
#' The number of points [tls_voxel_sample()] keeps at each size, counted without building the thinned clouds and with
#' the sizes run in parallel. Production 1.2.1 uses it for the fractal dimension.
#'
#' @param las A lidR LAS object.
#' @param sizes Voxel sizes in metres.
#' @param threads Threads used.
#' @return An integer vector, one count per size.
#' @export
tls_voxel_counts <- function(las, sizes, threads = lidR::get_lidr_threads()) {
  d <- las@data
  .tls_voxel_counts(d$X, d$Y, d$Z, as.double(sizes), threads)
}
