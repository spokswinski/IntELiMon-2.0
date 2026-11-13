# Fuel bed depth measured from the point cloud. New in 2.0: production 1.2.1 has no such metric and predicts fuel bed depth
# from other metrics with site models. Method and field comparison: docs/fuel_bed_depth.md.

#' Fuel bed depth from a normalized point cloud
#'
#' The ground is divided into square columns. In each column the fuel bed is the first connected run of occupied voxels up
#' from the column's lowest voxel, so foliage hanging above a gap is not counted, and its depth is the height of the centre of
#' the run's top voxel. Columns that the scanner saw but that hold no fuel count as zero. The result is a high percentile of
#' the column depths, in centimetres.
#'
#' Stem points, and everything within `stem_buffer` of a stem's surface, are left out, so trunks and the litter mound at
#' their base do not read as fuel bed. Ground points are kept: a column of bare ground has one occupied voxel, so it reads
#' half a voxel (5 cm at the default size).
#'
#' @param las A lidR LAS object with Z as height above ground in metres and the scanner at the origin.
#' @param stems Stem positions as a data frame with `X`, `Y` and `Radius` in metres, such as the result of
#'   [tls_inventory()], or `NULL` for none.
#' @param cap Greatest fuel bed depth in metres. Voxels at or above it are ignored.
#' @param radius Columns whose centre is within this distance of the scanner are measured, in metres.
#' @param inner Points closer to the scanner than this are left out, in metres. The scanner cannot see beneath itself.
#' @param voxel Column width and voxel height in metres.
#' @param stem_buffer Distance from a stem's surface inside which points are left out, in metres.
#' @param prob Percentile of the column depths to report, as a share from 0 to 1.
#' @param gap Empty voxels allowed inside the connected run.
#' @param observed_below A column counts as seen by the scanner when it holds any point below this height, in metres.
#' @return A one-row data frame: `fbd_cm`, the fuel bed depth in centimetres; `fbd_mean_cm`, the mean column depth;
#'   `fbd_cover_per`, the percent of observed columns holding any fuel; and `fbd_columns`, the number of observed columns.
#'   All are 0 when no column is observed.
#' @export
fuel_bed_depth <- function(las, stems = NULL, cap = 2, radius = 10, inner = 1, voxel = 0.1, stem_buffer = 0.5, prob = 0.9,
                           gap = 1L, observed_below = 6) {
  d <- las@data
  x <- d$X
  y <- d$Y
  z <- d$Z
  near <- which(z >= 0 & z < observed_below & sqrt(x^2 + y^2) >= inner)
  x <- x[near]
  y <- y[near]
  z <- z[near]
  fuel <- rep(TRUE, length(near))
  if ("Stem" %in% names(d)) fuel <- fuel & !(d$Stem[near] %in% TRUE)
  if ("Classification" %in% names(d)) fuel <- fuel & d$Classification[near] != 20L
  if (!is.null(stems) && nrow(stems)) {
    for (i in seq_len(nrow(stems))) {
      fuel[(x - stems$X[i])^2 + (y - stems$Y[i])^2 <= (stems$Radius[i] + stem_buffer)^2] <- FALSE
    }
  }
  # Coordinates are stored to the millimetre, so many points lie exactly on a voxel boundary, where x / voxel can come out a hair
  # under the whole number (0.3 / 0.1 is 2.9999999999999996). The nudge puts every boundary point in the upper voxel.
  ix <- floor(x / voxel + 1e-6)
  iy <- floor(y / voxel + 1e-6)
  iz <- floor(z / voxel + 1e-6)
  inside <- sqrt(((ix + 0.5) * voxel)^2 + ((iy + 0.5) * voxel)^2) <= radius
  # One number per column: columns are at most a few thousand wide, so this cannot collide
  column <- (ix + 1e5) * 1e6 + (iy + 1e5)
  observed <- unique(column[inside])
  empty <- data.frame(fbd_cm = 0, fbd_mean_cm = 0, fbd_cover_per = 0, fbd_columns = length(observed))
  if (!length(observed)) return(empty)

  # Occupied fuel voxels under the cap, ordered up each column
  keep <- which(inside & fuel & iz < round(cap / voxel))
  v <- unique(data.table::data.table(column = column[keep], iz = iz[keep]))
  if (!nrow(v)) return(empty)
  data.table::setorderv(v, c("column", "iz"))
  n <- nrow(v)
  new_column <- c(TRUE, v$column[-1] != v$column[-n])
  # The run ends at the first jump over more than `gap` empty voxels
  jump <- c(FALSE, diff(v$iz) > gap + 1) & !new_column
  jumps <- cumsum(jump)
  in_first_run <- jumps == jumps[which(new_column)][cumsum(new_column)]
  last_of_run <- in_first_run & c(!in_first_run[-1] | new_column[-1], TRUE)
  depth <- (v$iz[last_of_run] + 0.5) * voxel
  # Observed columns with no fuel are zero depth
  depth <- c(depth, numeric(length(observed) - length(depth)))
  data.frame(fbd_cm = unname(stats::quantile(depth, prob)) * 100, fbd_mean_cm = mean(depth) * 100,
             fbd_cover_per = sum(new_column) / length(observed) * 100, fbd_columns = length(observed))
}
