# A sparse scatter, a dense cluster, exact duplicates and points on a 1 mm lattice, where equal distances are common
grid_cloud <- function() {
  set.seed(11)
  scatter <- matrix(stats::runif(9000, -3, 3), ncol = 3)
  cluster <- matrix(stats::rnorm(6000, 0, 0.03), ncol = 3)
  lattice <- round(matrix(stats::runif(6000, 1, 1.2), ncol = 3), 3)
  rbind(scatter, cluster, lattice, scatter[1:50, ])
}

test_that("the grid noise test gives the neighbour search's answer", {
  xyz <- grid_cloud()
  for (n in c(1L, 2L, 15L)) {
    for (thr in c(0.004, 0.05, 0.3)) {
      by_search <- nabor::knn(xyz, k = n + 1L)$nn.dists[, n + 1L] < thr
      expect_identical(IntELiMon:::.nn_grid_keep(xyz[, 1], xyz[, 2], xyz[, 3], n, thr, 2L), by_search)
      expect_identical(IntELiMon:::.nn_within_keep(xyz[, 1], xyz[, 2], xyz[, 3], n, thr, 2L), by_search)
      expect_identical(IntELiMon:::nn_keep(xyz[, 1], xyz[, 2], xyz[, 3], n, thr, 2L), by_search)
    }
  }
})

test_that("the noise test with one threshold per point matches the neighbour search", {
  xyz <- grid_cloud()
  limit <- noise_threshold(sqrt(rowSums(xyz^2)))
  by_search <- rowSums(nabor::knn(xyz, k = 3L)$nn.dists[, -1L] >= limit) == 0L
  expect_identical(IntELiMon:::nn_keep(xyz[, 1], xyz[, 2], xyz[, 3], 2L, limit, 2L), by_search)
  expect_identical(noise_filter_keep(xyz), by_search)
})

test_that("the grid noise test declines what it cannot do, leaving the search to answer", {
  xyz <- grid_cloud()
  expect_identical(length(IntELiMon:::.nn_grid_keep(xyz[, 1], xyz[, 2], xyz[, 3], 2L, 0, 1L)), 0L)
  expect_identical(length(IntELiMon:::.nn_grid_keep(xyz[, 1] * 1e6, xyz[, 2] * 1e6, xyz[, 3], 2L, 0.01, 1L)), 0L)
  expect_identical(IntELiMon:::nn_keep(xyz[, 1] * 1e6, xyz[, 2] * 1e6, xyz[, 3], 2L, 0.01, 1L),
                   nabor::knn(cbind(xyz[, 1:2] * 1e6, xyz[, 3]), k = 3L)$nn.dists[, 3] < 0.01)
})

test_that("voxel counts equal the number of points voxel thinning keeps", {
  xyz <- grid_cloud()
  sizes <- c(0.02, 0.05, 0.1, 0.4, 1.6, 51.2)
  kept <- vapply(sizes, function(s) sum(IntELiMon:::.tls_thin_xyz(xyz[, 1], xyz[, 2], xyz[, 3], s)), numeric(1))
  expect_identical(as.numeric(IntELiMon:::.tls_voxel_counts(xyz[, 1], xyz[, 2], xyz[, 3], sizes, 2L)), kept)
})

test_that("nn_filter keeps the points production's nnFilter2 and nnFilter3 keep", {
  xyz <- grid_cloud()
  las <- suppressMessages(lidR::LAS(data.frame(X = xyz[, 1], Y = xyz[, 2], Z = xyz[, 3], Intensity = seq_len(nrow(xyz)))))
  # A LAS object rounds coordinates to its scale factor, so the reference uses the coordinates it holds
  xyz <- as.matrix(las@data[, c("X", "Y", "Z")])
  for (n in c(2L, 15L)) {
    near <- nabor::knn(xyz, k = n + 1L)$nn.dists[, -1L, drop = FALSE]
    expect_identical(as.integer(nn_filter(las, 0.05, n)$Intensity), which(rowSums(near >= 0.05) == 0L))
  }
  # Adaptive: the distance follows noise_threshold() with the scanner at the origin
  near <- nabor::knn(xyz, k = 3L)$nn.dists[, -1L]
  limit <- noise_threshold(sqrt(rowSums(xyz^2)))
  expect_identical(as.integer(nn_filter(las, adaptive = TRUE)$Intensity), which(rowSums(near >= limit) == 0L))
  expect_identical(nn_filter(las, threads = 1L)@data, nn_filter(las, threads = 3L)@data)
})

test_that("tls_voxel_counts equals the points tls_voxel_sample keeps", {
  xyz <- grid_cloud()
  las <- suppressMessages(lidR::LAS(data.frame(X = xyz[, 1], Y = xyz[, 2], Z = xyz[, 3])))
  sizes <- c(0.02, 0.1, 0.4, 3.2)
  kept <- vapply(sizes, function(s) lidR::npoints(tls_voxel_sample(las, s)), numeric(1))
  expect_identical(as.numeric(tls_voxel_counts(las, sizes, 2L)), kept)
})
