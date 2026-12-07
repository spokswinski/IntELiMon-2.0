# Synthetic plot: two vertical stems with known positions and radii, a scatter of understorey points and a ground plane.
# Equality with TreeLS itself is checked on real scans by benchmarks/treels_port_check.R.
stem_plot <- function() {
  set.seed(42)
  stem <- function(x, y, r, n = 6000) {
    a <- stats::runif(n, 0, 2 * pi)
    cbind(x + r * cos(a) + stats::rnorm(n, 0, 0.002), y + r * sin(a) + stats::rnorm(n, 0, 0.002), stats::runif(n, 0, 6))
  }
  ground <- cbind(stats::runif(8000, -5, 5), stats::runif(8000, -5, 5), stats::rnorm(8000, 0, 0.005))
  shrub <- cbind(stats::runif(3000, -5, 5), stats::runif(3000, -5, 5), stats::runif(3000, 0.05, 1.5))
  xyz <- rbind(stem(-2, 1, 0.15), stem(2.5, -1.5, 0.10), ground, shrub)
  d <- data.table::data.table(X = xyz[, 1], Y = xyz[, 2], Z = xyz[, 3],
                              Classification = c(rep(1L, 12000), rep(2L, 8000), rep(1L, 3000)))
  suppressMessages(lidR::LAS(d))
}

test_that("voxel thinning keeps the first point of each voxel on a grid starting at the first point", {
  las <- suppressMessages(lidR::LAS(data.table::data.table(X = c(0.01, 0.02, 0.07, 0.011, 0.5), Y = 0, Z = 0)))
  # 0.01 starts the grid: 0.02 and 0.011 share its 5 cm voxel, 0.07 is the next voxel, 0.5 another
  expect_equal(tls_voxel_sample(las, 0.05)@data$X, c(0.01, 0.07, 0.5))
})

test_that("point metrics follow the TreeLS definitions", {
  las <- tls_point_metrics(stem_plot(), 25, c("Linearity", "Planarity", "Verticality", "Eigentropy", "ZRange", "EigenRatio2d"))
  d <- las@data
  expect_true(all(c("Linearity", "Planarity", "Verticality", "Eigentropy", "ZRange", "EigenRatio2d") %in% names(d)))
  expect_false(anyNA(d$Verticality))
  # Stem surfaces have horizontal normals, ground has vertical ones. The angle is not folded, so either sign of the normal can
  # show.
  stem_v <- d$Verticality[1:12000]
  ground_v <- d$Verticality[12001:20000]
  expect_gt(mean(abs(stem_v - 90) < 15), 0.9)
  expect_gt(mean(pmin(ground_v, 180 - ground_v) < 15), 0.9)
})

test_that("the tree map, stem points and inventory find both stems at the right size", {
  las <- stem_plot()
  thin <- tls_point_metrics(tls_voxel_sample(las, 0.02), 25, c(16, 11))
  seeds <- lidR::filter_poi(thin, Verticality > 80, Verticality < 95)
  map <- tls_tree_map(seeds, min_h = 2, max_h = 4, min_votes = 1)
  pos <- tls_map_positions(map)
  expect_equal(nrow(pos), 2L)
  tp <- tls_stem_points(tls_tree_points(las, map), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  expect_gt(mean(tp@data$Stem[1:12000]), 0.8)
  expect_false(any(tp@data$Stem[12001:20000]))
  set.seed(1)
  inv <- tls_inventory(tp)
  expect_equal(nrow(inv), 2L)
  inv <- inv[order(inv$X)]
  expect_equal(inv$X, c(-2, 2.5), tolerance = 0.02)
  expect_equal(inv$Y, c(1, -1.5), tolerance = 0.02)
  expect_equal(inv$Radius, c(0.15, 0.10), tolerance = 0.01)
  # The RANSAC draws come from R's generator, so the same seed repeats the fit exactly
  set.seed(7)
  a <- tls_inventory(tp)
  set.seed(7)
  b <- tls_inventory(tp)
  expect_identical(a, b)
})

test_that("a tree whose top point lies exactly on a stem layer boundary is handled as if that point were absent", {
  # TreeLS treeHough makes ceil(zmax / h_step) layers and writes each point to layer floor(z / h_step), so a top point at a whole
  # multiple of h_step went one past the end of its layer list (undefined behaviour, an occasional crash in parallel)
  las <- stem_plot()
  thin <- tls_point_metrics(tls_voxel_sample(las, 0.02), 25, c(16, 11))
  map <- tls_tree_map(lidR::filter_poi(thin, Verticality > 80, Verticality < 95), min_h = 2, max_h = 4, min_votes = 1)
  tp <- tls_tree_points(las, map)
  d <- data.table::copy(tp@data)
  top <- which(d$TreeID == d$TreeID[1])[1]
  d$Z[top] <- 6
  expect_true(floor(6 / 0.2) >= ceiling(6 / 0.2))
  with_top <- tls_stem_points(suppressMessages(lidR::LAS(d)), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)@data
  without <- tls_stem_points(suppressMessages(lidR::LAS(d[-top])), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)@data
  for (v in c("Stem", "Segment", "Radius", "Votes")) expect_identical(with_top[[v]][-top], without[[v]])
})

test_that("the least-squares circle fit, used when a slice has too few points for RANSAC, returns the circle", {
  # TreeLS reads the x centre from one element past the end of a vector; the port reads the element itself
  a <- seq(0.2, 2.4, length.out = 8)
  for (centre in list(c(2, 12), c(-7.5, 3.25))) {
    xyz <- cbind(centre[1] + 0.15 * cos(a), centre[2] + 0.15 * sin(a), 1.3)
    fit <- IntELiMon:::tls_circle_fit(xyz, "ransac", n = 10)
    expect_equal(c(fit$X, fit$Y, fit$Radius), c(centre, 0.15), tolerance = 1e-9)
  }
})

test_that("point metrics are the same whatever the number of threads", {
  las <- stem_plot()
  one <- tls_point_metrics(las, 25, seq_along(IntELiMon:::TLS_POINT_METRICS), threads = 1)@data
  four <- tls_point_metrics(las, 25, seq_along(IntELiMon:::TLS_POINT_METRICS), threads = 4)@data
  expect_identical(one, four)
  # Fewer points than neighbours asked for goes through the neighbour table instead of the block search
  few <- suppressMessages(lidR::LAS(las@data[1:20]))
  expect_false(anyNA(tls_point_metrics(few, 25, c(6, 16, 22))@data$Linearity))
})

test_that("the cluster span measures the largest connected group of points", {
  # A 20 cm wide arc of 400 points, and a separate pair 1 m away that must not count
  a <- seq(0, pi, length.out = 400)
  x <- c(0.1 * cos(a), 1.5, 1.52)
  y <- c(0.1 * sin(a), 0, 0)
  expect_equal(IntELiMon:::.tls_cluster_span(x, y, 0.02), 0.2, tolerance = 1e-6)
})

test_that("the span rule is off by default and only replaces flagged fits", {
  las <- stem_plot()
  thin <- tls_point_metrics(tls_voxel_sample(las, 0.02), 25, c(16, 11))
  map <- tls_tree_map(lidR::filter_poi(thin, Verticality > 80, Verticality < 95), min_h = 2, max_h = 4, min_votes = 1)
  tp <- tls_stem_points(tls_tree_points(las, map), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  set.seed(3)
  plain <- tls_inventory(tp)
  set.seed(3)
  ruled <- tls_inventory(tp, span_rule = TRUE)
  expect_true(all(c("Arc", "Spread", "Span", "SpanRule") %in% names(ruled)))
  # Full stems seen all round are not flagged, so the fits are unchanged
  expect_false(any(ruled$SpanRule))
  expect_identical(ruled[, names(plain), with = FALSE], plain)
})

guard_plot <- function() {
  set.seed(7)
  ring <- function(x, y, r, n) {
    a <- stats::runif(n, 0, 2 * pi)
    cbind(x + r * cos(a), y + r * sin(a))
  }
  xy <- rbind(ring(0, 0, 0.15, 400), # tree 1: one clean stem
              ring(5, 0, 0.15, 400), ring(5.45, 0, 0.05, 150), # tree 2: two stems under one tree id
              ring(10, 0, 0.1, 3)) # tree 3: three points only
  id <- rep(1:4, c(400, 400, 150, 3))
  id[id == 3L] <- 2L
  id[id == 4L] <- 3L
  d <- data.table::data.table(X = xy[, 1], Y = xy[, 2], Z = stats::runif(nrow(xy), 1.1, 1.5), TreeID = id, Stem = TRUE)
  las <- suppressMessages(lidR::LAS(d[, c("X", "Y", "Z")]))
  las@data$TreeID <- id
  las@data$Stem <- TRUE
  las
}

test_that("the cluster groups number connected points by group size", {
  a <- seq(0, pi, length.out = 400)
  x <- c(1.5, 1.52, 0.1 * cos(a), 3, 3.01, 3.02)
  y <- c(0, 0, 0.1 * sin(a), 0, 0, 0)
  g <- IntELiMon:::.tls_cluster_groups(x, y, 0.02)
  expect_equal(g, c(3L, 3L, rep(1L, 400), 2L, 2L, 2L))
})

test_that("the guards are off by default and leave unflagged trees as TreeLS fits them", {
  las <- guard_plot()
  set.seed(5)
  plain <- tls_inventory(las)
  expect_identical(names(plain), c("TreeID", "X", "Y", "Radius", "Error", "H", "h_radius"))
  set.seed(5)
  guarded <- tls_inventory(las, min_points = 10L, merged_stems = TRUE)
  expect_true(all(c("NSlice", "Merged") %in% names(guarded)))
  # The clean stem keeps its fit exactly
  expect_identical(guarded[TreeID == 1, names(plain), with = FALSE], plain[TreeID == 1])
})

test_that("a tree with too few slice points is not reported", {
  las <- guard_plot()
  set.seed(5)
  expect_equal(nrow(tls_inventory(las)), 3L)
  set.seed(5)
  guarded <- tls_inventory(las, min_points = 10L)
  expect_equal(guarded$TreeID, c(1L, 2L))
  expect_equal(guarded$NSlice, c(400L, 550L))
})

test_that("two stems under one tree id are refitted to the larger stem", {
  las <- guard_plot()
  set.seed(5)
  plain <- tls_inventory(las)
  set.seed(5)
  guarded <- tls_inventory(las, merged_stems = TRUE)
  expect_gt(plain[TreeID == 2]$Radius, 0.2)
  expect_equal(guarded[TreeID == 2]$Radius, 0.15, tolerance = 0.01)
  expect_equal(guarded[TreeID == 2]$X, 5, tolerance = 0.01)
  expect_equal(guarded$Merged, c(FALSE, TRUE, FALSE))
})

# ---- combined stem inventory (R/stem_inventory.R)
arbor_tree <- function(id, dbh_cm, x, y, H = 6) data.table::data.table(treeID = id, dbh_cm = dbh_cm, x = x, y = y, H = H)
tls_fit <- function(id, x, y, radius, h = 6, n = 50L) {
  data.table::data.table(TreeID = id, X = x, Y = y, Radius = radius, Error = 0, H = h, h_radius = 1.3, NSlice = n)
}

test_that("the combined list keeps TreeLS stems, adds unmatched arbor trees and flags mature stems", {
  inv_tls <- tls_fit(c(1, 2), c(-2, 2.5), c(1, -1.5), c(0.15, 0.10))
  trees <- rbind(arbor_tree(1L, 30, -2.1, 1.05), arbor_tree(2L, 20, 2.5, -1.5), arbor_tree(3L, 5, 4, 4, 3))
  s <- tls_combine_stems(inv_tls, NULL, trees)
  expect_equal(nrow(s), 3L)
  expect_equal(s$Source, c("treels", "treels", "arbor"))
  expect_equal(s$StemID, c(1L, 2L, 1003L))
  expect_equal(s$Arbor_ID[1:2], c(1L, 2L))
  expect_equal(s$DBH_cm, c(30, 20, 5))
  expect_equal(s$Mature, c("Y", "Y", "N"))
})

test_that("the inventory table keeps the 1.2.1 fields and gives saplings no diameter", {
  inv_tls <- tls_fit(c(1, 2, 3), c(-2, 2.5, 6), c(1, -1.5, 0), c(0.15, 0.10, 0.03))
  inv_tls$Error <- c(0.001, 0.002, 0.003)
  trees <- rbind(arbor_tree(1L, 30, -2.1, 1.05), arbor_tree(2L, 20, 2.5, -1.5), arbor_tree(3L, 5, 6, 0),
                 arbor_tree(4L, 5, 4, 4, 3))
  tab <- tls_inventory_table(tls_combine_stems(inv_tls, NULL, trees))
  expect_equal(names(tab)[1:9], c("TreeID", "X", "Y", "Radius", "Error", "H", "h_radius", "DBH", "BasalA"))
  expect_equal(names(tab)[10:13], c("Class", "Source", "Counts_in", "Flag"))
  expect_equal(tab$TreeID, c(1L, 2L, 3L, 1004L))
  expect_equal(tab$Class, c("tree", "tree", "sapling", "sapling"))
  expect_equal(tab$Counts_in, c("BA;TPA", "BA;TPA", "density", "density"))
  expect_equal(tab$DBH[1:2], c(0.30, 0.20) * 39.37, tolerance = 1e-6)
  expect_equal(tab$BasalA[1], tab$DBH[1]^2 * 0.005454)
  expect_equal(tab$Error[1:2], c(0.001, 0.002))
  expect_equal(tab$h_radius[1:2], c(1.3, 1.3))
  # a sapling has a position and a height, and no diameter, error or basal area
  expect_true(all(is.na(tab[3:4, c("Radius", "Error", "h_radius", "DBH", "BasalA")])))
  expect_equal(tab$H[3:4], c(6, 3))
  expect_equal(sum(tab$BasalA, na.rm = TRUE), sum(tab$BasalA[tab$Class == "tree"]))
})

test_that("an arbor id is offset by the next 1000 above the largest TreeLS id", {
  inv_tls <- tls_fit(c(1, 1200), c(0, 5), c(0, 0), c(0.2, 0.2))
  s <- tls_combine_stems(inv_tls, NULL, arbor_tree(7L, 20, 0, 9))
  expect_equal(s$StemID, c(1L, 1200L, 2007L))
})

test_that("an arbor stem of 10 cm or more takes the circle fit, or no diameter without one", {
  trees <- rbind(arbor_tree(1L, 5, 0, 5), arbor_tree(2L, 25, 5, 0), arbor_tree(3L, 40, -5, 0), arbor_tree(4L, 14, 0, -5))
  inv_arb <- tls_fit(c(1, 2), c(0, 5), c(5, 0), c(0.2, 0.08))
  s <- tls_combine_stems(NULL, inv_arb, trees)
  # tree 1: arbor's 5 cm kept although the fit says 40; tree 2: the fit, 16 cm; trees 3 and 4: no fit
  expect_equal(s$DBH_cm, c(5, 16, NA, NA))
  expect_equal(s$Mature, c("N", "Y", "N", "N"))
  expect_equal(s$Flag[3:4], rep("arbor DBH of 10 cm or more with no TreeLS fit", 2))
  expect_equal(s$Flag[1:2], c("", ""))
})

test_that("a diameter the height cannot support is dropped", {
  inv_arb <- tls_fit(1, 0, 5, 0.7, h = 3)
  s <- tls_combine_stems(NULL, inv_arb, arbor_tree(1L, 140, 0, 5, 3))
  expect_true(is.na(s$DBH_cm))
  expect_equal(s$Flag, "DBH not plausible for the height")
  expect_equal(s$Mature, "N")
})

test_that("the stem inventory of a cloud labels the points of the combined stems", {
  las <- stem_plot()
  d <- las@data
  thin <- tls_point_metrics(tls_voxel_sample(las, 0.02), 25, c(16, 11))
  map <- tls_tree_map(lidR::filter_poi(thin, Verticality > 80, Verticality < 95), min_h = 2, max_h = 4, min_votes = 1)
  tp <- tls_stem_points(tls_tree_points(las, map), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  set.seed(1)
  inv <- tls_inventory(tp, span_rule = TRUE, min_points = 10L, merged_stems = TRUE)
  # arbor sees both stems (points 1:6000 and 6001:12000) and a small tree no point of the cloud belongs to
  tp@data$PointSourceID <- c(rep(1L, 6000), rep(2L, 6000), rep(0L, nrow(d) - 12000))
  tp@data$UserData <- as.integer(tp@data$PointSourceID > 0L)
  trees <- rbind(arbor_tree(1L, 30, -2, 1), arbor_tree(2L, 20, 2.5, -1.5), arbor_tree(3L, 5, 4, 4, 3))
  set.seed(99)
  state <- get(".Random.seed", envir = globalenv())
  res <- tls_stem_inventory(tp, inv, trees)
  expect_equal(nrow(res$stems), 3L)
  expect_equal(sort(res$stems$Mature), c("N", "Y", "Y"))
  expect_equal(res$stems$Source[3], "arbor")
  p <- res$points
  expect_true(all(lengths(p) == nrow(d)))
  expect_true(all(p$stem_id[p$treels_id > 0] == p$treels_id[p$treels_id > 0]))
  expect_true(all(p$stem_mature[p$stem_id > 0] == 1L))
  expect_true(all(p$arbor_id[1:6000] %in% c(0L, 1L)))
  # the random number generator is where the call found it
  expect_identical(get(".Random.seed", envir = globalenv()), state)
})

test_that("a tree with no arbor diameter takes the circle fit", {
  trees <- rbind(arbor_tree(1L, NA_real_, 0, 5), arbor_tree(2L, NA_real_, 5, 0))
  s <- tls_combine_stems(NULL, tls_fit(1, 0, 5, 0.1), trees)
  expect_equal(s$DBH_cm, c(20, NA))
  expect_equal(s$Mature, c("Y", "N"))
  expect_equal(s$Flag, c("", "no arbor DBH and no TreeLS fit"))
})

test_that("the ported arbor steps find trees in a synthetic scan", {
  set.seed(42)
  stem <- function(x, y, r, n) {
    a <- stats::runif(n, 0, 2 * pi)
    cbind(x + r * cos(a) + stats::rnorm(n, 0, 0.002), y + r * sin(a) + stats::rnorm(n, 0, 0.002), stats::runif(n, 0, 8))
  }
  ground <- cbind(stats::runif(30000, -8, 8), stats::runif(30000, -8, 8), stats::rnorm(30000, 0, 0.005))
  xyz <- rbind(stem(-2, 3, 0.15, 20000), stem(3, -2, 0.12, 20000), ground)
  file <- tempfile(fileext = ".las")
  las <- suppressMessages(lidR::LAS(data.table::data.table(X = xyz[, 1], Y = xyz[, 2], Z = xyz[, 3])))
  lidR::writeLAS(las, file)
  res <- suppressMessages(tls_arbor_trees(file, qsm = FALSE))
  trees <- res$trees[order(res$trees$x)]
  expect_equal(nrow(trees), 2L)
  expect_equal(trees$x, c(-2, 3), tolerance = 0.02)
  expect_equal(trees$y, c(3, -2), tolerance = 0.02)
  expect_equal(trees$H, c(8, 8), tolerance = 0.05)
  expect_true(all(is.na(trees$dbh_cm)))
  # the cloud is thinned and reordered: the points are matched to the stems by position
  pts <- res$points
  axis <- pmin(sqrt((pts$X + 2)^2 + (pts$Y - 3)^2), sqrt((pts$X - 3)^2 + (pts$Y + 2)^2))
  expect_gt(mean(pts$treeID[axis < 0.3 & pts$Z > 1] > 0), 0.9)
  expect_gt(mean(pts$treeID[axis > 0.5] == 0), 0.99)
  # arbor's QSM of the same trees gives their diameters (30 and 24 cm) and the same positions and heights
  q <- suppressMessages(tls_arbor_trees(file))$trees
  q <- q[order(q$x)]
  expect_equal(nrow(q), 2L)
  expect_equal(q$dbh_cm, c(30, 24), tolerance = 0.1)
  expect_equal(q$x, c(-2, 3), tolerance = 0.02)
  expect_true(all(q$H > 7 & q$H < 8.05)) # the model stops a little below the top of the stem
})

test_that("the threaded nearest point search gives nabor's index and distance", {
  set.seed(3)
  ref <- matrix(stats::runif(9000, -10, 10), ncol = 3)
  # Rounded coordinates make some points equally far, to compare the choice between them too
  qry <- round(matrix(stats::runif(60000, -10, 10), ncol = 3), 1)
  ref <- round(ref, 1)
  expected <- nabor::knn(ref, qry, k = 1)
  for (threads in c(1L, 4L)) {
    got <- IntELiMon:::.tls_nearest(ref[, 1], ref[, 2], ref[, 3], qry[, 1], qry[, 2], qry[, 3], threads, 1000L)
    expect_identical(got$idx, as.vector(expected$nn.idx))
    expect_equal(got$dist, as.vector(expected$nn.dists))
  }
  none <- IntELiMon:::.tls_nearest(numeric(0), numeric(0), numeric(0), 1, 2, 3)
  expect_true(is.na(none$idx))
})
