# Time and memory of the pipeline's shrub step, the grid shrub prototype, and the grid with beam tracing, on the points
# benchmarks/shrub_capture.R saved. One method and one scan per R process, so that no method's memory counts for another.
#
# current     the pipeline's shrub step in two parts. "features" (the point features and their two filters) also feeds the
#             fine fuel, 1-10 hr and 100-1000 hr layers. "shrubs" (canopy surface, tree tops, Silva2016, shrub table and
#             raster) is the part that only the shrub results need. Metric summaries and file writing are left out
# grid        shrub_grid(), patches included
# grid_trace  reading every PTX return again, tracing the beams, then shrub_grid() with the hit rate rule. The one-time
#             compile of the tracer is left out
#
# Memory is the process's peak working set during the method, less its working set once the inputs were loaded.
#
# Usage: Rscript benchmarks/shrub_cost.R <method> <capture run dir> <ptx dir> <scan> <csv to append to>
suppressMessages({
  library(data.table)
  library(lidR)
  library(sf)
  library(IntELiMon)
})
source("benchmarks/shrub_grid.R")
source("benchmarks/shrub_trace.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5, args[1] %in% c("current", "grid", "grid_trace"))
method <- args[1]
run <- args[2]
scan <- args[4]
threads <- parallel::detectCores()

cap <- readRDS(file.path(run, "capture", paste0(scan, ".rds")))
under <- cap$under
rm(cap)
trees <- fread(file.path(run, "Inventory", paste0(scan, "_inv.csv")))[Class == "tree", .(X, Y, Radius)]
if (method == "current") {
  las <- suppressMessages(LAS(data.frame(X = under$X, Y = under$Y, Z = under$Z, Classification = 0L)))
  rm(under)
}
if (method == "grid_trace") compile_tracer()
invisible(gc())
before <- ps::ps_memory_info()[["wset"]]

parts <- c()
timed <- function(name, expr) {
  parts[[name]] <<- system.time(expr)[["elapsed"]]
}

if (method == "current") {
  timed("features", {
    veg <- tls_point_metrics(las, 25, c("Linearity", "Planarity", "ZRange", "Verticality", "EigenRatio2d"), threads)
    veg <- filter_poi(veg, Verticality < 80)
    veg <- filter_poi(veg, ZRange < 0.3)
  })
  timed("shrubs", {
    vegrast <- grid_canopy(veg, res = .5, p2r(0.2))
    vegrast <- raster::focal(vegrast, w = matrix(1, 3, 3), fun = mean, na.rm = TRUE)
    ttops <- find_trees(vegrast, lmf(3, hmin = 1.3, shape = c("circular")))
    seg <- segment_trees(veg, silva2016(vegrast, ttops))
    seg@data[treeID < 200, Classification := 21L]
    shrubs <- filter_poi(seg, Z > 0L, Classification == 21L)
    if (npoints(shrubs) > 100L) {
      shrublist <- crown_metrics(shrubs, func = .stdtreemetrics, geom = "convex")
      st_agr(shrublist) <- "constant"
      centres <- st_centroid(shrublist)
      apart <- st_distance(shrublist)
      shm <- grid_canopy(shrubs, res = 1, p2r(0.7))
    }
  })
} else if (method == "grid") {
  timed("grid", g <- shrub_grid(under, trees))
} else {
  timed("read_ptx", {
    pts <- fread(file.path(args[3], paste0(scan, ".ptx")), skip = 10, header = FALSE, select = 1:3,
      col.names = c("X", "Y", "Z"))
    pts <- pts[X != 0 | Y != 0 | Z != 0]
  })
  timed("trace", beams <- trace_beams(pts$X, pts$Y, pts$Z, terra::rast(file.path(run, "dtm", paste0(scan, "_dtm.tif")))))
  rm(pts)
  timed("grid", g <- shrub_grid(under, trees, modifyList(shrub_grid_params, list(fill = "interception")), beams))
}

peak <- ps::ps_memory_info()[["peak_wset"]]
fwrite(data.table(scan = scan, method = method, part = names(parts), secs = unlist(parts),
  added_peak_mb = round(max(0, peak - before) / 2^20), loaded_mb = round(before / 2^20)), args[5], append = TRUE)
