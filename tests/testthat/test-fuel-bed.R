# Ground everywhere from 1.5 to 9.5 m out, on a 5 cm lattice, so every 10 cm column is seen
ground_points <- function() {
  g <- expand.grid(X = seq(-9.475, 9.475, by = 0.05), Y = seq(-9.475, 9.475, by = 0.05))
  g <- g[sqrt(g$X^2 + g$Y^2) < 9.4 & sqrt(g$X^2 + g$Y^2) > 1.5, ]
  data.table::data.table(X = g$X, Y = g$Y, Z = 0.02)
}
as_las <- function(d) suppressMessages(lidR::LAS(d))
# Points filling a box at the given heights
box <- function(x, y, z) data.table::as.data.table(expand.grid(X = x, Y = y, Z = z))

test_that("bare ground reads half a voxel and an empty cloud reads zero", {
  out <- fuel_bed_depth(as_las(ground_points()))
  expect_equal(out$fbd_cm, 5)
  expect_equal(out$fbd_mean_cm, 5)
  expect_equal(out$fbd_cover_per, 100)
  expect_gt(out$fbd_columns, 20000)
  none <- fuel_bed_depth(as_las(data.table::data.table(X = 20, Y = 20, Z = 1)))
  expect_identical(unlist(none, use.names = FALSE), c(0, 0, 0, 0))
})

test_that("the depth is the top of the connected run, and the percentile follows the share of deep columns", {
  g <- ground_points()
  # Fuel 0 to 0.45 m deep over x 2 to 6, y -3 to 3: about 8.7% of the columns, so the 90th percentile stays at the ground
  # reading and the 95th reaches the fuel
  fuel <- box(seq(2.025, 5.975, by = 0.05), seq(-2.975, 2.975, by = 0.05), seq(0.05, 0.45, by = 0.05))
  las <- as_las(rbind(g, fuel))
  expect_equal(fuel_bed_depth(las)$fbd_cm, 5)
  expect_equal(fuel_bed_depth(las, prob = 0.95)$fbd_cm, 45)
  expect_equal(fuel_bed_depth(las, prob = 1)$fbd_cm, 45)
})

test_that("foliage above a gap is not fuel bed, but one empty voxel is bridged", {
  g <- ground_points()
  spot <- list(x = seq(3.025, 3.975, by = 0.05), y = seq(-0.475, 0.475, by = 0.05))
  hanging <- box(spot$x, spot$y, c(0.15, 1.05, 1.15))
  expect_equal(fuel_bed_depth(as_las(rbind(g, hanging)), prob = 1)$fbd_cm, 15)
  bridged <- box(spot$x, spot$y, c(0.15, 0.35, 0.45))
  expect_equal(fuel_bed_depth(as_las(rbind(g, bridged)), prob = 1)$fbd_cm, 45)
  expect_equal(fuel_bed_depth(as_las(rbind(g, bridged)), prob = 1, gap = 0L)$fbd_cm, 15)
})

test_that("the cap, the stems and the inner circle are left out", {
  g <- ground_points()
  tall <- box(seq(3.025, 3.975, by = 0.05), seq(-0.475, 0.475, by = 0.05), seq(0.05, 2.95, by = 0.05))
  las <- as_las(rbind(g, tall))
  expect_equal(fuel_bed_depth(las, prob = 1)$fbd_cm, 195)
  expect_equal(fuel_bed_depth(las, prob = 1, cap = 1)$fbd_cm, 95)
  # A stem at the middle of the block with a buffer that covers it removes the block and its ground
  stem <- data.frame(X = 3.5, Y = 0, Radius = 0.2)
  out <- fuel_bed_depth(las, stems = stem, stem_buffer = 0.6, prob = 1)
  expect_equal(out$fbd_cm, 5)
  expect_lt(out$fbd_cover_per, 100)
  # Stem points are dropped by their flag as well
  flagged <- rbind(cbind(g, Stem = FALSE), cbind(tall, Stem = TRUE))
  expect_equal(fuel_bed_depth(as_las(flagged), prob = 1)$fbd_cm, 5)
  # Fuel within 1 m of the scanner is not measured
  close <- box(seq(-0.475, 0.475, by = 0.05), seq(-0.475, 0.475, by = 0.05), seq(0.05, 0.95, by = 0.05))
  expect_equal(fuel_bed_depth(as_las(rbind(g, close)), prob = 1)$fbd_cm, 5)
})
