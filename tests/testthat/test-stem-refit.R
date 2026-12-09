stem_cloud <- function(x, y, r, n = 6000L, noise = 0.004, seed = 3L) {
  set.seed(seed)
  a <- stats::runif(n, 0, 2 * pi)
  z <- stats::runif(n, 0.8, 2.8)
  lidR::LAS(data.frame(X = x + (r + stats::rnorm(n, 0, noise)) * cos(a), Y = y + (r + stats::rnorm(n, 0, noise)) * sin(a), Z = z))
}

stem_table <- function(...) {
  data.frame(StemID = 1:2, X = c(0, 5), Y = c(0, 0), DBH_cm = c(24, NA), H_m = c(15, 6), Mature = c("Y", "N"),
             Flag = c("", ""), Source = c("treels", "arbor"), stringsAsFactors = FALSE)
}

test_that("a stem is refit to its true diameter, also when the earlier diameter is wrong", {
  cloud <- stem_cloud(0, 0, 0.15)
  stems <- stem_table()
  stems$DBH_cm[1] <- 60
  fit <- tls_stem_refit(cloud, stems)
  expect_equal(fit$Fit_DBH_cm[1], 30, tolerance = 0.03)
  expect_lt(fit$Fit_sd_cm[1], 2)
  expect_true(is.na(fit$Fit_DBH_cm[2]))
})

test_that("a stem measured too small is not cut by its own band", {
  cloud <- stem_cloud(0, 0, 0.15)
  stems <- stem_table()
  stems$DBH_cm[1] <- 10
  expect_equal(tls_stem_refit(cloud, stems)$Fit_DBH_cm[1], 30, tolerance = 0.05)
})

test_that("foliage around a stem does not move the fit much", {
  set.seed(5)
  cloud <- stem_cloud(0, 0, 0.15)
  noise <- data.frame(X = stats::rnorm(1500, 0, 0.25), Y = stats::rnorm(1500, 0, 0.25), Z = stats::runif(1500, 1, 2.6))
  cloud@data <- rbind(cloud@data, noise)
  fit <- tls_stem_refit(cloud, stem_table())
  expect_equal(fit$Fit_DBH_cm[1], 30, tolerance = 0.15)
})

test_that("refit diameters replace mature ones, demote poor fits and promote only tall clean ones", {
  stems <- data.frame(StemID = 1:4, X = 0, Y = 0, DBH_cm = c(24, 24, 6, 6), H_m = c(15, 15, 12, 3),
                      Mature = c("Y", "Y", "N", "N"), Flag = "", Source = "x", stringsAsFactors = FALSE)
  stems$Fit_DBH_cm <- c(30, 30, 14, 14)
  stems$Fit_sd_cm <- c(1, 6, 1, 1)
  stems$Fit_slices <- c(12L, 12L, 14L, 14L)
  out <- tls_refit_dbh(stems)
  expect_equal(out$DBH_cm, c(30, 24, 14, 6))
  expect_equal(out$Mature, c("Y", "N", "Y", "N"))
  expect_equal(out$DBH_prev_cm, stems$DBH_cm)
  off <- tls_refit_dbh(stems, promote_min_h = Inf, demote_sd = Inf)
  expect_equal(off$Mature, stems$Mature)
  expect_equal(off$DBH_cm, c(30, 24, 6, 6))
})
