test_that("the threshold is the production value at 5 m and follows the beam footprint", {
  expect_equal(noise_threshold(5), 0.05)
  footprint <- function(r) 0.00225 + 0.0004 * r
  for (r in c(0.5, 1, 15, 40, 60)) expect_equal(noise_threshold(r), 0.05 * footprint(r) / footprint(5))
  expect_lt(noise_threshold(1), 0.05)
  expect_gt(noise_threshold(40), 0.05)
})

test_that("no divergence gives the fixed production filter", {
  expect_equal(noise_threshold(c(1, 5, 40), divergence = 0), rep(0.05, 3))
  set.seed(1)
  xyz <- matrix(stats::runif(6000, -20, 20), ncol = 3)
  expected <- nabor::knn(xyz, k = 3L)$nn.dists[, 3] < 0.05
  expect_identical(noise_filter_keep(xyz, divergence = 0), expected)
})

# A point at a range along x with two neighbours off to the side
trio <- function(range, gap) rbind(c(range, 0, 0), c(range, gap, 0), c(range, 0, gap))

test_that("the same neighbours pass far from the scanner and fail close to it", {
  # The farthest pair in a trio is the gap times sqrt(2). This one is 11 cm: over the threshold at 5 m, under it at 40 m
  expect_true(all(noise_filter_keep(trio(40, 0.08))))
  expect_false(all(noise_filter_keep(trio(5, 0.08))))
  # This one is 4.2 cm: under the threshold at 5 m, over it at 1 m
  expect_true(all(noise_filter_keep(trio(5, 0.03))))
  expect_false(all(noise_filter_keep(trio(1, 0.03))))
})

test_that("an isolated far point is still removed", {
  xyz <- rbind(trio(40, 0.08), c(40, 5, 5))
  expect_identical(noise_filter_keep(xyz), c(TRUE, TRUE, TRUE, FALSE))
})

test_that("a LAS object keeps its points and attributes", {
  xyz <- rbind(trio(40, 0.08), c(40, 5, 5))
  las <- suppressMessages(lidR::LAS(data.frame(X = xyz[, 1], Y = xyz[, 2], Z = xyz[, 3], Intensity = 1:4)))
  out <- range_noise_filter(las)
  expect_equal(lidR::npoints(out), 3L)
  expect_identical(as.integer(out$Intensity), 1:3)
})
