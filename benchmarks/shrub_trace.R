# Beam tracing for the grid shrub prototype. Every return of the PTX file is traced from the scanner, however far away it
# is, because a beam that ends outside the plot still crosses it. Pulses with no return (0 0 0 in the file, mostly sky)
# have no direction in the file's points and are not traced. The scanner is the origin of the file's coordinates, as the
# pipeline takes it to be.
#
# Usage: Rscript benchmarks/shrub_trace.R <ptx dir> <capture run dir>
# writes <capture run dir>/trace/<scan>.rds, one row per voxel some beam entered: cx, cy, k, entered, path (m)
suppressMessages({
  library(data.table)
  library(terra)
})

compile_tracer <- function(file = "benchmarks/shrub_trace.cpp") Rcpp::sourceCpp(file, env = globalenv())

# x, y, z: return positions seen from the scanner. dtm: SpatRaster of terrain heights in the same coordinates
trace_beams <- function(x, y, z, dtm, res = 0.25, radius = 15, layer = 0.1, top = 3, step = 0.025) {
  stopifnot(abs(terra::xres(dtm) - terra::yres(dtm)) < 1e-8)
  half <- ceiling(radius / res)
  nlayers <- as.integer(round(top / layer))
  out <- trace_beams_cpp(x, y, z, terra::values(dtm, mat = FALSE), terra::nrow(dtm), terra::ncol(dtm), terra::xmin(dtm),
    terra::ymax(dtm), terra::xres(dtm), res, half, layer, nlayers, radius, step)
  i <- which(out$entered > 0L)
  side <- 2L * half
  data.table(cx = as.integer((i - 1L) %% side - half), cy = as.integer(((i - 1L) %/% side) %% side - half),
    k = as.integer((i - 1L) %/% (side * side)), entered = out$entered[i], path = out$path[i])
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  stopifnot(length(args) == 2)
  compile_tracer()
  run <- args[2]
  dir.create(file.path(run, "trace"), showWarnings = FALSE)
  for (f in list.files(args[1], pattern = "\\.ptx$", ignore.case = TRUE, full.names = TRUE)) {
    scan <- sub("\\.ptx$", "", basename(f), ignore.case = TRUE)
    head <- readLines(f, n = 10)
    # the traced origin is only the scanner if the header holds no shift or rotation
    transform <- as.numeric(unlist(strsplit(trimws(head[7:10]), "\\s+")))
    stopifnot(all(abs(transform - c(diag(4))) < 1e-9))
    pts <- fread(f, skip = 10, header = FALSE, select = 1:3, col.names = c("X", "Y", "Z"))
    pts <- pts[X != 0 | Y != 0 | Z != 0]
    secs <- system.time(
      v <- trace_beams(pts$X, pts$Y, pts$Z, rast(file.path(run, "dtm", paste0(scan, "_dtm.tif"))))
    )[["elapsed"]]
    saveRDS(v, file.path(run, "trace", paste0(scan, ".rds")))
    cat(sprintf("%s: %d returns traced in %.0f s\n", scan, nrow(pts), secs))
  }
}
