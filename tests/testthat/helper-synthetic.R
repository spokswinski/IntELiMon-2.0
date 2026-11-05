# Writes a PTX file for a scanner on a known grid. `target(az, el, col, row)` gives each pulse's range
# in metres, with 0 for no return. Column 0 starts at az0 and row 0 at el0, both in degrees.
synthetic_ptx <- function(target, n_col = 200L, n_row = 100L, az0 = 0, az_step = 1.8, el0 = -90, el_step = 1.8) {
  col <- rep(seq_len(n_col) - 1L, each = n_row)
  row <- rep(seq_len(n_row) - 1L, times = n_col)
  az <- az0 + az_step * (col + 0.5)
  el <- el0 + el_step * (row + 0.5)
  range <- target(az, el, col, row)
  rad <- pi / 180
  xyz <- cbind(range * cos(el * rad) * cos(az * rad), range * cos(el * rad) * sin(az * rad), range * sin(el * rad))
  path <- tempfile(fileext = ".ptx")
  header <- c(n_col, n_row, "0 0 0", "1 0 0", "0 1 0", "0 0 1", "1 0 0 0", "0 1 0 0", "0 0 1 0", "0 0 0 1")
  lines <- sprintf("%.6f %.6f %.6f 0.5 100 100 100", xyz[, 1], xyz[, 2], xyz[, 3])
  writeLines(c(header, lines), path)
  path
}

flat_dtm <- function(height = -2) {
  terra::rast(xmin = -60, xmax = 60, ymin = -60, ymax = 60, resolution = 1, vals = height)
}
