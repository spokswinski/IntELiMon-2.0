everything_at <- function(range) function(az, el, col, row) rep(range, length(az))

test_that("counts place each pulse in its cell and shell", {
  path <- synthetic_ptx(function(az, el, col, row) ifelse(col < 10L & row < 10L, 3.5, 0))
  x <- ptx_counts(path)
  expect_equal(dim(x$hits), c(10L, 20L, 40L))
  expect_true(all(x$pulses == 100L))
  expect_equal(x$returns[1, 1], 100L)
  expect_equal(sum(x$returns), 100L)
  expect_equal(x$hits[1, 1, 4], 100L)
  expect_equal(sum(x$hits), 100L)
  expect_equal(x$per_gap, (1 - 100 / 20000) * 100)
})

test_that("a grid not divisible by the cell size keeps a short last cell", {
  path <- synthetic_ptx(everything_at(5), n_col = 25L, n_row = 15L, az_step = 14.4, el_step = 12)
  x <- ptx_counts(path)
  expect_equal(dim(x$pulses), c(2L, 3L))
  expect_equal(x$pulses[2, 3], 25L)
  expect_equal(sum(x$pulses), 375L)
})

test_that("returns past the last shell hit nothing but count as returned", {
  x <- ptx_counts(synthetic_ptx(everything_at(55)))
  expect_equal(sum(x$hits), 0L)
  expect_equal(x$per_gap, 0)
})

test_that("a file that disagrees with its header stops", {
  path <- synthetic_ptx(everything_at(5))
  lines <- readLines(path)
  writeLines(lines[-length(lines)], path)
  expect_error(ptx_counts(path), "header")
})

test_that("Windows and Unix line endings read the same", {
  path <- synthetic_ptx(everything_at(5))
  lines <- readLines(path)
  crlf <- tempfile(fileext = ".ptx")
  con <- file(crlf, "wb")
  writeBin(charToRaw(paste0(paste(lines, collapse = "\r\n"), "\r\n")), con)
  close(con)
  expect_identical(ptx_counts(path)$hits, ptx_counts(crlf)$hits)
})

test_that("the grid is measured in either azimuth direction and from any start", {
  for (case in list(list(az0 = 0, step = 1.8), list(az0 = 130, step = -1.8), list(az0 = -75, step = 1.6))) {
    path <- synthetic_ptx(everything_at(5), az0 = case$az0, az_step = case$step)
    grid <- scan_grid(ptx_counts(path))
    expect_equal(grid$az_step, case$step, tolerance = 1e-3)
    expect_equal(grid$el_step, 1.8, tolerance = 1e-3)
    start <- IntELiMon:::wrap_degrees(grid$az_col0 - (case$az0 + case$step / 2))
    expect_lt(abs(start), 0.05)
    expect_lt(abs(grid$el_row0 - (-90 + 0.9)), 0.05)
  }
})

test_that("cells without returns still get a true direction", {
  sky <- function(az, el, col, row) ifelse(el > 30, 0, 5)
  x <- ptx_counts(synthetic_ptx(sky, az0 = 40, az_step = -1.8))
  dirs <- cell_directions(x, scan_grid(x))
  row <- 8L
  col <- 6L
  expect_false(dirs$measured[row, col])
  az <- (40 - 1.8 * ((col - 1) * 10 + 5)) * pi / 180
  el <- (-90 + 1.8 * ((row - 1) * 10 + 5)) * pi / 180
  expect_equal(dirs$uz[row, col], sin(el), tolerance = 1e-3)
  expect_equal(atan2(dirs$uy[row, col], dirs$ux[row, col]), az, tolerance = 1e-3)
})

test_that("legacy proportions follow pulses outward and mark occlusion", {
  half_near <- function(az, el, col, row) ifelse(row %% 2L == 0L, 3.5, 8.5)
  shape <- legacy_proportions(ptx_counts(synthetic_ptx(half_near)))
  expect_equal(shape$prop[1, 1, 4], 0.5)
  expect_equal(shape$prop[1, 1, 5], 0)
  expect_equal(shape$prop[1, 1, 9], 1)
  expect_true(is.na(shape$prop[1, 1, 10]))
  expect_equal(shape$gaps[1, 1], 0)
})

test_that("legacy proportions flip rows to production raster order", {
  bottom_only <- function(az, el, col, row) ifelse(row < 10L, 3.5, 0)
  shape <- legacy_proportions(ptx_counts(synthetic_ptx(bottom_only)))
  expect_equal(shape$gaps[10, 1], 0)
  expect_equal(shape$gaps[1, 1], 1)
  expect_equal(shape$prop[10, 1, 4], 1)
})

test_that("voxels are placed where the points are, in either azimuth direction", {
  target <- function(az, el, col, row) {
    # One block of returns toward +y and above the horizon
    ifelse((az %% 360) > 80 & (az %% 360) < 100 & el > 10 & el < 30, 6.5, 0)
  }
  for (case in list(list(az0 = 0, step = 1.8), list(az0 = 360, step = -1.8))) {
    voxels <- sphere_voxels(ptx_counts(synthetic_ptx(target, az0 = case$az0, az_step = case$step)), flat_dtm())
    hit <- voxels[hits > 0]
    expect_gt(nrow(hit), 0)
    expect_true(all(abs(hit$X) < 1.5))
    expect_true(all(hit$Y > 5))
    expect_true(all(hit$Z > 0.5 & hit$Z < 4))
    expect_equal(unique(hit$shell), 7L)
  }
})

test_that("evidence falls behind an obstacle and pulses are not double counted", {
  half_near <- function(az, el, col, row) ifelse(row %% 2L == 0L, 3.5, 8.5)
  x <- ptx_counts(synthetic_ptx(half_near))
  voxels <- sphere_voxels(x, flat_dtm(-100), clip_radius = 100)
  first <- voxels[shell == 4 & row == 8 & col == 3]
  expect_equal(first$entering, 100L)
  expect_equal(first$hits, 50L)
  expect_equal(first$p, 0.5)
  second <- voxels[shell == 9 & row == 8 & col == 3]
  expect_equal(second$entering, 50L)
  expect_equal(second$p, 1)
  behind <- voxels[shell == 10 & row == 8 & col == 3]
  expect_equal(behind$entering, 0L)
  expect_equal(behind$status, "unobserved")
  expect_true(is.na(behind$p))
})

test_that("no-return pulses count as passing only above the horizon", {
  # Later columns return only from the first row, so they fired but read as no-return elsewhere
  x <- ptx_counts(synthetic_ptx(function(az, el, col, row) ifelse(col < 20L | row == 0L, 50, 0)))
  voxels <- sphere_voxels(x, flat_dtm(-100), clip_radius = 100)
  downward <- voxels[row > 1 & Z < -1 & col == 5 & shell == 3]
  upward <- voxels[Z > 0.1 & col == 5 & shell == 3]
  expect_gt(nrow(downward), 0)
  expect_gt(nrow(upward), 0)
  expect_true(all(downward$status == "unobserved"))
  expect_true(all(upward$status == "observed"))
})

test_that("voxel volumes add up to the sphere", {
  x <- ptx_counts(synthetic_ptx(everything_at(50), n_col = 200L, n_row = 100L))
  voxels <- sphere_voxels(x, flat_dtm(-100), clip_radius = 100)
  expect_equal(sum(voxels$volume), 4 / 3 * pi * 40^3, tolerance = 1e-6)
})

test_that("plant area density recovers a known extinction", {
  # 30 of each 100 pulses stop in shell 6, so p = 0.3
  thirty <- function(az, el, col, row) ifelse((row %% 10L) < 3L, 5.5, 0)
  x <- ptx_counts(synthetic_ptx(thirty))
  voxels <- sphere_voxels(x, flat_dtm(-100), clip_radius = 100)
  v <- voxels[shell == 6 & row == 8 & col == 3]
  expect_equal(v$p, 0.3)
  expect_equal(v$pad, -log(0.7) / 0.5)
  expect_lt(v$p_lo, 0.3)
  expect_gt(v$p_hi, 0.3)
})

test_that("a voxel that reaches the terrain is flagged, not read as vegetation", {
  ground <- function(az, el, col, row) ifelse(el < -5, pmin(2 / sin(-el * pi / 180), 60), 0)
  x <- ptx_counts(synthetic_ptx(ground))
  voxels <- sphere_voxels(x, flat_dtm(-2))
  metrics <- summarize_voxels(voxels)
  expect_gt(voxels[status == "ground", sum(hits)], 0)
  expect_equal(voxels[status != "ground", sum(hits)], 0)
  expect_equal(metrics$sv_all_occupied_per, 0)
  expect_equal(metrics$sv_all_pai, 0)
})

test_that("stratum shares sum to 100", {
  mixed <- function(az, el, col, row) ifelse(el < 0, 0, ifelse(row %% 3L == 0L, 6.5, 0))
  voxels <- sphere_voxels(ptx_counts(synthetic_ptx(mixed)), flat_dtm(-2))
  m <- summarize_voxels(voxels)
  expect_equal(m$sv_all_unobserved_per + m$sv_all_empty_per + m$sv_all_occupied_per, 100)
  expect_gt(m$sv_all_unobserved_per, 0)
})

test_that("corrected proportions use only observed voxels with hits", {
  voxels <- data.table::data.table(
    hag = 5, volume = c(1, 1, 2, 1), status = c("observed", "observed", "observed", "unobserved"),
    hits = c(0L, 1L, 1L, 0L), entering = c(10L, 5L, 5L, 0L), p = c(0, 0.2, 0.4, NA),
    p_lo = c(0, 0.1, 0.2, NA), p_hi = c(0.1, 0.3, 0.6, NA), pad = c(0, 0.4, 1, NA)
  )
  m <- summarize_voxels(voxels)
  expect_equal(m$sv_all_prop_mn, 1 / 3)
  expect_equal(m$sv_all_prop_sd, sqrt(((0.2 - 1 / 3)^2 + 2 * (0.4 - 1 / 3)^2) / 3))
  expect_equal(m$sv_all_p_mn, 0.25)
  empty <- summarize_voxels(voxels[hits == 0L])
  expect_equal(empty$sv_all_prop_mn, 0)
})

test_that("legacy metrics keep the production filter and scale", {
  # Must not change: zeros and occluded values stay in, and the divisor is 100 on a 1000 scale
  data <- c(0L, 500L, 11000L, 11000L)
  m <- IntELiMon:::legacy_summary_row(rep(5, 4), data)
  expect_equal(m$s_lng_prop_mn, mean(data / 100))
  expect_equal(m$s_lng_prop_sd, sd(data / 100))
  expect_equal(m$s_lng_na_per, 50)
  expect_equal(m$s_lng_zero_per, 25)
  expect_equal(m$s_l5_prop_mn, mean(data / 100))
})

test_that("statistics describe rays with returns", {
  # Above the horizon: half stop at 10 m and half never return. Below: all stop at 20 m.
  target <- function(az, el, col, row) ifelse(el < 0, 20, ifelse(row %% 2L == 0L, 10, 0))
  m <- pulse_length_metrics(ptx_counts(synthetic_ptx(target)))
  expect_equal(m$pl_max_distance, 20, tolerance = 1e-5)
  expect_equal(m$pl_30_60_ret_mean, 10, tolerance = 1e-5)
  expect_equal(m$pl_30_60_ret_sd, 0, tolerance = 1e-3)
  expect_equal(m$pl_30_60_ret_min, 10, tolerance = 1e-5)
  expect_equal(m$pl_30_60_ret_max, 10, tolerance = 1e-5)
  expect_equal(m$pl_30_60_return_per, 50, tolerance = 0.05)
})

test_that("only metrics that carry their own information are returned", {
  m <- pulse_length_metrics(ptx_counts(synthetic_ptx(function(az, el, col, row) rep(5, length(az)))))
  ret <- c("ret_mean", "ret_sd", "ret_mode", "ret_min", "ret_max")
  expected <- c("pl_max_distance", paste0("pl_", rep(c("0_30_", "30_60_", "60_90_", "90_120_"), each = 6), c(ret, "return_per")),
                paste0("pl_120_up_", ret))
  expect_setequal(names(m), expected)
})

test_that("rays with no return below the horizon are left out", {
  target <- function(az, el, col, row) ifelse(el < 0, ifelse(row %% 2L == 0L, 8, 0), 30)
  m <- pulse_length_metrics(ptx_counts(synthetic_ptx(target)))
  expect_equal(m$pl_90_120_ret_mean, 8, tolerance = 1e-5)
  expect_equal(m$pl_90_120_ret_max, 8, tolerance = 1e-5)
  expect_equal(m$pl_120_up_ret_mean, 8, tolerance = 1e-5)
  expect_equal(m$pl_90_120_return_per, 50, tolerance = 0.1)
})

test_that("mode finds the most common returned length", {
  target <- function(az, el, col, row) ifelse(el < 0, 25, ifelse(row %% 4L == 0L, 12, 6))
  m <- pulse_length_metrics(ptx_counts(synthetic_ptx(target)))
  expect_equal(m$pl_30_60_ret_mode, 6.05, tolerance = 0.02)
})

test_that("a band with no returns reads as open at the farthest return", {
  target <- function(az, el, col, row) ifelse(el < 0, 18, 0)
  m <- pulse_length_metrics(ptx_counts(synthetic_ptx(target)))
  for (stat in c("ret_mean", "ret_mode", "ret_min", "ret_max")) {
    expect_equal(m[[paste0("pl_0_30_", stat)]], 18, tolerance = 1e-5)
  }
  expect_equal(m$pl_0_30_ret_sd, 0)
  expect_equal(m$pl_0_30_return_per, 0)
})

test_that("a few stray returns do not decide a band", {
  target <- function(az, el, col, row) ifelse(el < 0, 18, ifelse(col == 3L & row == 75L, 9, 0))
  x <- ptx_counts(synthetic_ptx(target))
  sparse <- pulse_length_metrics(x)
  expect_gt(sparse$pl_30_60_return_per, 0)
  expect_equal(sparse$pl_30_60_ret_mean, 18, tolerance = 1e-5)
  expect_equal(sparse$pl_30_60_ret_sd, 0)
  kept <- pulse_length_metrics(x, min_return_per = 0)
  expect_equal(kept$pl_30_60_ret_mean, 9, tolerance = 1e-5)
})

test_that("metrics are always finite, so they can be model inputs", {
  open_top <- ptx_counts(synthetic_ptx(function(az, el, col, row) ifelse(el < 0, 18, 0)))
  expect_true(all(is.finite(unlist(pulse_length_metrics(open_top)))))
  voxels <- sphere_voxels(open_top, flat_dtm(-2))
  expect_true(all(is.finite(unlist(summarize_voxels(voxels)))))
  expect_true(all(is.finite(unlist(summarize_voxels(voxels[0])))))
  one_value <- data.table::data.table(
    hag = 5, volume = 1, status = "observed", hits = 2L, entering = 10L, p = 0.2, p_lo = 0.1, p_hi = 0.4, pad = 0.4
  )
  expect_true(all(is.finite(unlist(summarize_voxels(one_value)))))
})

test_that("rays are weighted toward the horizon", {
  # Rows at 2 m below 45 degrees of elevation and 4 m above
  split <- function(az, el, col, row) ifelse(el < 45, 2, 4)
  m <- pulse_length_metrics(ptx_counts(synthetic_ptx(split)))
  el <- -90 + 1.8 * (seq_len(100) - 0.5)
  el <- el[el > 30 & el <= 60]
  expect_equal(m$pl_30_60_ret_mean, stats::weighted.mean(ifelse(el < 45, 2, 4), cos(el * pi / 180)), tolerance = 0.01)
  expect_lt(m$pl_30_60_ret_mean, 3)
})

test_that("columns that did not fire are not counted as open", {
  # Half stop at 10 m above the horizon, and the last 40 columns never return in any direction
  target <- function(az, el, col, row) ifelse(col >= 160L, 0, ifelse(el < 0, 20, ifelse(row %% 2L == 0L, 10, 0)))
  x <- ptx_counts(synthetic_ptx(target, az_step = 2.25))
  m <- pulse_length_metrics(x)
  expect_equal(m$pl_30_60_return_per, 50, tolerance = 0.05)
  voxels <- sphere_voxels(x, flat_dtm(-100), clip_radius = 100)
  expect_equal(nrow(voxels[col > 16]), 0L)
  expect_equal(sum(voxels$volume), 4 / 3 * pi * 40^3, tolerance = 0.01)
})
