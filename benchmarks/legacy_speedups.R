# Tries faster, leaner versions of production 1.2.1's heavy non-TreeLS steps on one scan and checks each gives production's
# output. Each pair runs on the same input; time and the R heap high-water mark (gc "max used", which misses C/C++ allocations)
# are recorded.
#
#   PTX to LAS          ptxToLas (dplyr, several full copies)        data.table, one filtered copy; LAS compared byte for byte
#   spherical voxels    fread + getDist ... summarizeSpheres          IntELiMon ptx_counts + legacy_sphere_metrics (streams PTX)
#   fractal dimension   boxcount (12 thinned LAS copies)              voxel counts only, same TreeLS voxel rule
#   noise filter        nnFilter2 (nabor, one thread)                 same search in parallel, no distance table
#   height bin metrics  heightBinMetrics (9 LAS copies)               same arithmetic on index subsets
#
# Usage: Rscript benchmarks/legacy_speedups.R <scan.ptx> <IntELiMon_1_2_1.R> <production_helpers.R> <work_dir> <results.csv>
#   [threads]

suppressMessages({
  library(nabor); library(dplyr); library(data.table); library(terra); library(rlas); library(lidR); library(e1071)
  library(geometry); library(sf); library(Morpho); library(TreeLS); library(IntELiMon)
})
args <- commandArgs(trailingOnly = TRUE)
ptx <- normalizePath(args[1], winslash = "/"); work <- args[4]; threads <- if (length(args) > 5) as.integer(args[6]) else 8L
dir.create(work, recursive = TRUE, showWarnings = FALSE)
source(args[3])
load_production(args[2], c("lasdata", "lhead", "ptxToLas", "las2xyz", "nnFilter2", "heightBinMetrics", "boxcount", "perGapFunc",
                           "ptx.header", "getDist", "binRad", "toRast", "toProportions", "summarizeSpheres"))
clipRadius <- 15; b1 <- 0.5; b2 <- 1; b3 <- 1.5; b4 <- 2; bMax <- 30; spacing <- 0.5; h1 <- 0.5; h2 <- 1; h3 <- 1.5; h4 <- 2
tempPath2 <- file.path(tempdir(), "cyl.las")
binMax <- 40; binRes <- 1; filename <- substring(basename(ptx), 0, 21); script_name <- "IntELiMon_1.2.1"
lengths <- c(0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6, 51.2)

rows <- list()
step <- function(part, version, expr) {
  invisible(gc(reset = TRUE)); before <- sum(gc()[, 2])
  t0 <- Sys.time(); value <- force(expr); secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  rows[[length(rows) + 1]] <<- data.table(part = part, version = version, secs = round(secs, 2),
                                          r_heap_peak_mb = round(sum(gc()[, 6]) - before))
  value
}
verdict <- list()
same <- function(part, ok) { verdict[[part]] <<- ok; cat(sprintf("%-20s %s\n", part, if (ok) "identical" else "DIFFERENT")) }

# --- PTX to LAS
ptx_to_las_dt <- function(ptx, outfile, header, radius) {
  dat <- fread(ptx, skip = 10, header = FALSE, col.names = c("X", "Y", "Z", "Intensity", "R", "G", "B"))
  dat <- dat[X != 0 & Y != 0 & Z != 0]
  dat[, `:=`(R = as.integer(R * 257), G = as.integer(G * 257), B = as.integer(B * 257))]
  max_value <- max(dat$Intensity)
  dat[, Intensity := round((Intensity - 0) / (max_value - 0) * 255)]
  dat[, intensity := pmax(0, pmin(255, Intensity))]
  dat[, Intensity := as.integer(Intensity)]
  dat[, dist := sqrt(X^2 + Y^2)]
  dat <- dat[dist <= radius]
  write.las(outfile, header, dat)
}
las_a <- file.path(work, "prod.las"); las_b <- file.path(work, "fast.las")
step("PTX to LAS", "production", ptxToLas(ptx, las_a, lhead, clipRadius))
step("PTX to LAS", "faster", ptx_to_las_dt(ptx, las_b, lhead, clipRadius))
same("PTX to LAS", unname(tools::md5sum(las_a)) == unname(tools::md5sum(las_b)))

las <- readLAS(las_a)
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
rm(las); invisible(gc())

# --- fractal dimension box counts
vc_a <- step("box counts", "production", boxcount(lasCls, lengths))
vc_b <- step("box counts", "faster", vapply(lengths, function(s) sum(IntELiMon:::.tls_thin_xyz(lasCls$X, lasCls$Y, lasCls$Z, s)),
                                            numeric(1)))
same("box counts", isTRUE(all.equal(as.numeric(vc_a), vc_b, tolerance = 0)))

# --- noise filter
keep_b <- step("noise filter", "faster", IntELiMon:::.nn_within_keep(lasCls$X, lasCls$Y, lasCls$Z, 2L, 0.05, threads))
f_a <- step("noise filter", "production", nnFilter2(lasCls))
f_b <- filter_poi(lasCls, keep_b)
same("noise filter", identical(f_a@data, f_b@data))
lasCls <- f_a; rm(f_a, f_b); invisible(gc())
las_norm <- filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)

# --- height bin metrics, same arithmetic on index subsets
hbm_fast <- function(la, circleRad, b1, b2, b3, b4, bMax) {
  laClip <- clip_circle(la, 0, 0, circleRad)
  lng <- filter_poi(laClip, Classification != 2)
  d <- laClip@data
  Z <- d$Z; R <- as.double(d$R); G <- as.double(d$G); B <- as.double(d$B)
  ground_cnt <- sum(d$Classification == 2)
  ng <- d$Classification != 2
  not_ground_cnt <- sum(ng)
  per_ground <- (ground_cnt / (not_ground_cnt + ground_cnt)) * 100
  tgi <- function(i) mean(((670 - 480) * (R[i] - G[i])) - ((670 - 550) * (R[i] - B[i])) / 2, na.rm = TRUE) / (2^15)
  vari <- function(i) mean((G[i] - R[i]) / (G[i] + R[i] - B[i] + 0.0001))
  bands <- list(l1 = c(0, b1), l2 = c(b1, b2), l3 = c(b2, b3), l4 = c(b3, b4), l5 = c(b4, bMax), GC = c(0, 1), US = c(1, 3),
                MS = c(3, 9),
                OS = c(9, bMax))
  out <- list(filename, script_name, ground_cnt, not_ground_cnt, per_ground)
  if (object.size(lng) > 20000L) {
    ngi <- which(ng)
    out <- c(out, tgi(ngi), vari(ngi))
    for (b in names(bands)) {
      i <- ngi[Z[ngi] > bands[[b]][1] & Z[ngi] <= bands[[b]][2]]
      z <- Z[i]
      out <- c(out, length(z), (length(z) / not_ground_cnt) * 100, mean(z), median(z), sd(z), tgi(i), vari(i), skewness(z),
               kurtosis(z))
    }
    std <- cloud_metrics(lng, .stdmetrics_z)
  } else {
    out <- c(out, 0L, 0L)
    for (b in names(bands)) {
      i <- which(Z > bands[[b]][1] & Z <= bands[[b]][2])
      partial <- b %in% c("l1", "GC")
      out <- c(out, 0L, 0L, 0L, 0L, 0L, if (partial) tgi(i) else 0L, if (partial) vari(i) else 0L, 0L, 0L)
    }
    std <- cloud_metrics(filter_poi(laClip, Classification == 2), .stdmetrics_z)
  }
  nm <- c("filename", "script_name", "ground_cnt", "not_ground_cnt", "per_ground", "ng_tgi", "ng_vari",
          as.vector(t(outer(names(bands), c("cnt", "per", "mean", "median", "std", "tgi", "vari", "skew", "kurt"), paste,
                            sep = "_"))))
  names(out) <- nm
  all_metrics <- base::as.data.frame(do.call(cbind, c(out, list(do.call("cbind", std)))))
  all_metrics <- all_metrics[, !(names(all_metrics) %in% "zentropy")]
  names(all_metrics) <- paste0("h_", names(all_metrics))
  all_metrics
}
h_a <- step("height bin metrics", "production", heightBinMetrics(las_norm, circleRad = clipRadius, b1, b2, b3, b4, bMax))
h_b <- step("height bin metrics", "faster", hbm_fast(las_norm, clipRadius, b1, b2, b3, b4, bMax))
same("height bin metrics", identical(h_a, h_b))
if (!identical(h_a, h_b)) print(rbind(h_a, h_b)[, which(unlist(h_a) != unlist(h_b)), drop = FALSE])
rm(las_norm, lasCls); invisible(gc())

# --- spherical voxels
sph_prod <- function() {
  dat <- fread(ptx, skip = 10, header = FALSE)
  colnames(dat)[1:4] <- c("x", "y", "z", "Intensity")
  per_gap <- perGapFunc(dat)
  header_info <- ptx.header(ptx)
  dat <<- dat  # getDist reads row names from a global dat
  dat2 <- getDist(dat)
  radii <- seq(1, binMax, by = binRes)
  dat3 <- binRad(dat2, radii)
  rm(dat2)
  rast_stack <- toRast(dat3, header_info, agg_factor = 10, radii)
  rm(dat3)
  prop_out <- toProportions(rast_stack, radii)
  out <- cbind(per_gap, summarizeSpheres(prop_out, dtm, radii, spacing, clipRadius, h1, h2, h3, h4, binMax))
  rm(dat, envir = globalenv())
  out
}
sph_fast <- function() {
  counts <- ptx_counts(ptx)
  cbind(data.frame(per_gap = counts$per_gap), legacy_sphere_metrics(counts, dtm))
}
s_b <- step("spherical voxels", "faster", sph_fast())
s_a <- step("spherical voxels", "production", sph_prod())
common <- intersect(names(s_a), names(s_b))
d <- abs(unlist(s_a[common]) - unlist(s_b[common]))
same("spherical voxels", length(common) == ncol(s_a) && isTRUE(all(d == 0)))
if (!isTRUE(all(d == 0)) || length(common) != ncol(s_a)) {
  cat("columns only in production:", setdiff(names(s_a), names(s_b)), "\n")
  print(data.frame(production = unlist(s_a[common]), faster = unlist(s_b[common]))[is.na(d) | d != 0, ])
}

res <- rbindlist(rows)
res[, identical_output := unlist(verdict)[part]]
print(res)
fwrite(res, args[5])
