# Per-stem diameter refit. The trimmed circle fit per slice and the robust line of diameter against height follow the per-seed
# fit of the treeX fork (https://github.com/spokswinski/treeX, branch dev), which is built on the treeX idea of fitting slices
# of a stem and reading the diameter at breast height from them.

# Algebraic (Kasa) circle fit; c(x, y, r), or NAs when the points are collinear
kasa_circle <- function(x, y) {
  mx <- mean(x)
  my <- mean(y)
  u <- x - mx
  v <- y - my
  suu <- sum(u * u)
  svv <- sum(v * v)
  suv <- sum(u * v)
  b1 <- 0.5 * (sum(u^3) + sum(u * v * v))
  b2 <- 0.5 * (sum(v^3) + sum(u * u * v))
  det <- suu * svv - suv^2
  if (!is.finite(det) || abs(det) < 1e-12) return(c(NA_real_, NA_real_, NA_real_))
  uc <- (b1 * svv - b2 * suv) / det
  vc <- (b2 * suu - b1 * suv) / det
  c(uc + mx, vc + my, sqrt(uc^2 + vc^2 + (suu + svv) / length(x)))
}

# Circle fit that drops the points far from the circle and refits, and checks that the points go around enough of the stem.
# NULL when it cannot fit.
trimmed_circle <- function(x, y, iter = 4L, sectors = 12L, min_sectors = 4L, min_points = 15L) {
  keep <- rep(TRUE, length(x))
  f <- c(NA_real_, NA_real_, NA_real_)
  res <- numeric(length(x))
  for (i in seq_len(iter)) {
    if (sum(keep) < min_points) return(NULL)
    f <- kasa_circle(x[keep], y[keep])
    if (anyNA(f)) return(NULL)
    res <- abs(sqrt((x - f[1]) ^ 2 + (y - f[2]) ^ 2) - f[3])
    new <- res <= max(0.012, 2.5 * stats::mad(res[keep]))
    if (identical(new, keep)) break
    keep <- new
  }
  angle <- atan2(y[keep] - f[2], x[keep] - f[1])
  sector <- floor((angle + pi) / (2 * pi) * sectors) %% sectors
  filled <- sum(tabulate(sector + 1L, sectors) >= 3L)
  list(x = f[1], y = f[2], r = f[3], n = sum(keep), ok = filled >= min_sectors, rms = sqrt(mean(res[keep]^2)))
}

# fit_stem_slices() for the points within a square around the position
fit_at <- function(d, x0, y0, search, starts, thick, at, min_points, r_lim) {
  near <- d$X > x0 - search & d$X < x0 + search & d$Y > y0 - search & d$Y < y0 + search
  if (!any(near)) return(NULL)
  fit_stem_slices(d[near, ], x0, y0, search, starts, thick, at, min_points, r_lim)
}

# Diameter at height `at` and its scatter from the slices of one stem's points; NULL when too few slices fit
fit_stem_slices <- function(p, x0, y0, search, starts, thick, at, min_points, r_lim) {
  rows <- lapply(starts, function(z0) {
    s <- p[p$Z >= z0 & p$Z < z0 + thick & (p$X - x0)^2 + (p$Y - y0)^2 <= search^2, ]
    if (nrow(s) < min_points) return(NULL)
    f <- trimmed_circle(s$X, s$Y, min_points = min_points)
    if (is.null(f) || !f$ok || f$r < r_lim[1] || f$r > r_lim[2]) return(NULL)
    c(z = z0 + thick / 2, x = f$x, y = f$y, d = 200 * f$r)
  })
  g <- do.call(rbind, rows)
  if (is.null(g) || nrow(g) < 3L) return(NULL)
  if (nrow(g) >= 5L && diff(range(g[, "z"])) >= 0.6) {
    pr <- utils::combn(nrow(g), 2L)
    dz <- g[pr[2L, ], "z"] - g[pr[1L, ], "z"]
    ok <- abs(dz) > 0.05
    b <- stats::median((g[pr[2L, ], "d"] - g[pr[1L, ], "d"])[ok] / dz[ok])
    a <- stats::median(g[, "d"] - b * g[, "z"])
    list(dbh = a + b * at, sd = stats::mad(g[, "d"] - (a + b * g[, "z"])), n = nrow(g), x = stats::median(g[, "x"]),
         y = stats::median(g[, "y"]))
  } else {
    list(dbh = stats::median(g[, "d"]), sd = stats::mad(g[, "d"] - stats::median(g[, "d"])), n = nrow(g),
         x = stats::median(g[, "x"]), y = stats::median(g[, "y"]))
  }
}

#' Refit the diameter of every stem from the points around it
#'
#' For each stem of [tls_combine_stems()] the points within a band around its position are cut into slices from `bottom` to `top`
#' metres. Each slice gets a circle fit that drops the points off the circle and needs the points to go around part of the stem.
#' The diameter at `at` m is the robust (Theil-Sen) line of slice diameter against height. The band is a radius of
#' `band * r + margin` metres, where `r` is the stem's current radius (at least `min_r`), and it is grown once to the
#' fitted radius so a
#' stem that was measured too small is not cut by its own band. Nothing is chosen from the neighbours of a slice combination.
#' The fit is stored next to the diameter it may replace: [tls_refit_dbh()] decides which one is used.
#'
#' @param las A normalized lidR LAS object, thinned if the cloud is large (a 1.5 cm voxel keeps stems whole). Only the points
#'   between `bottom` and `top` are used.
#' @param stems The result of [tls_combine_stems()].
#' @param bottom,top,thick,step Height range, slice thickness and step of the slices, in metres.
#' @param at Height of the diameter, in metres.
#' @param band,margin,min_r How far from the stem's position the points are taken, in `band * r + margin` metres, with `r` at
#'   least `min_r`.
#' @param min_points Smallest number of points in a slice.
#' @param r_lim Smallest and largest radius of a slice fit, in metres.
#' @return `stems` with `Fit_DBH_cm`, `Fit_sd_cm` (scatter of the slice diameters from the line, in cm), `Fit_slices`, `Fit_X`
#'   and `Fit_Y`; `NA` where a stem has no fit.
#' @export
tls_stem_refit <- function(las, stems, bottom = 1, top = 2.6, thick = 0.2, step = 0.1, at = 1.3, band = 1.4, margin = 0.03,
                           min_r = 0.05, min_points = 15L, r_lim = c(0.02, 0.6)) {
  d <- las@data[las@data$Z >= bottom & las@data$Z <= top, c("X", "Y", "Z")]
  starts <- seq(bottom, top - thick + 1e-9, by = step)
  n <- nrow(stems)
  out <- data.frame(Fit_DBH_cm = rep(NA_real_, n), Fit_sd_cm = rep(NA_real_, n), Fit_slices = rep(NA_integer_, n),
                    Fit_X = rep(NA_real_, n), Fit_Y = rep(NA_real_, n))
  for (i in seq_len(n)) {
    r0 <- max(stems$DBH_cm[i] / 200, min_r, na.rm = TRUE)
    x0 <- stems$X[i]
    y0 <- stems$Y[i]
    f <- NULL
    # the stem's own radius first, then wider bands for a stem that was measured too small
    for (r in unique(c(r0, max(r0, 0.15), max(r0, 0.3)))) {
      f <- fit_at(d, x0, y0, band * r + margin, starts, thick, at, min_points, r_lim)
      if (!is.null(f)) break
    }
    if (!is.null(f)) {
      grown <- max(f$dbh / 200, min_r)
      if (grown > r * 1.05) {
        f2 <- fit_at(d, f$x, f$y, band * grown + margin, starts, thick, at, min_points, r_lim)
        if (!is.null(f2)) f <- f2
      }
    }
    if (!is.null(f)) {
      out$Fit_DBH_cm[i] <- f$dbh
      out$Fit_sd_cm[i] <- f$sd
      out$Fit_slices[i] <- f$n
      out$Fit_X[i] <- f$x
      out$Fit_Y[i] <- f$y
    }
  }
  cbind(stems, out)
}

#' Use the refit diameter where it is clean
#'
#' A mature stem (`Mature` is `Y`) whose fit has at least `min_slices` slices and a scatter of `max_sd` cm or less takes the fit
#' as its diameter (the earlier value is kept in `DBH_prev_cm`). It stays mature, so a fit never removes a tree from the list.
#' A stem that is not mature becomes mature only when its fit is `mature_cm` or more and is cleaner than the other fits: the
#' stem is at least `promote_min_h` m tall, the fit has `promote_min_slices` slices and a scatter of `promote_max_sd` cm or
#' less. Without the height, slice and scatter limits most small arbor stems with a clean fit of 10 cm or more are shrubs
#' and foliage (on the 18 MTSKT scans 15 of 385 matched a field tree); `promote_min_h = Inf` turns promotion off. A
#' diameter above `max_cm_per_m` cm per metre of height
#' is still dropped.
#'
#' @param stems The result of [tls_stem_refit()].
#' @param max_sd Largest scatter of the slice diameters, in cm.
#' @param min_slices Smallest number of slices.
#' @param mature_cm Diameter from which a stem is mature, in cm.
#' @param max_cm_per_m Largest plausible diameter per metre of height.
#' @param promote_min_h,promote_min_slices,promote_max_sd Limits for a stem that is not mature to become mature.
#' @param demote_sd A mature stem whose fit scatters by more than this many cm (a fit of at least `min_slices` slices) is set to
#'   not mature and flagged: the points around it are not a stem. `Inf` turns it off.
#' @return `stems` with the diameters set.
#' @export
tls_refit_dbh <- function(stems, max_sd = 5, min_slices = 3L, mature_cm = 10, max_cm_per_m = 5, promote_min_h = 5,
                          promote_min_slices = 12L, promote_max_sd = 3, demote_sd = 4) {
  clean <- !is.na(stems$Fit_DBH_cm) & !is.na(stems$Fit_sd_cm) & stems$Fit_sd_cm <= max_sd & stems$Fit_slices >= min_slices
  was <- stems$Mature == "Y"
  tall <- !is.na(stems$H_m) & stems$H_m >= promote_min_h
  promote <- !was & clean & tall & stems$Fit_DBH_cm >= mature_cm & stems$Fit_slices >= promote_min_slices &
    stems$Fit_sd_cm <= promote_max_sd
  use <- clean & (was | promote)
  stems$DBH_prev_cm <- stems$DBH_cm
  stems$DBH_cm[use] <- round(stems$Fit_DBH_cm[use], 2)
  stems$Flag[use & !is.na(stems$Flag) & stems$Flag != ""] <- ""
  silly <- use & !is.na(stems$H_m) & stems$DBH_cm > max_cm_per_m * stems$H_m
  stems$DBH_cm[silly] <- stems$DBH_prev_cm[silly]
  stems$Mature <- data.table::fifelse(was | (promote & !silly), "Y", "N")
  poor <- was & !is.na(stems$Fit_sd_cm) & stems$Fit_sd_cm > demote_sd & stems$Fit_slices >= min_slices
  stems$Mature[poor] <- "N"
  stems$Flag[poor] <- "poor circle fit, not a clean stem"
  stems
}
