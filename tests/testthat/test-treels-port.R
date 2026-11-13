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
