# Saves the intermediate values of the production 1.2.1 spherical stage, so a rewrite can be checked
# step by step. The production script is parsed rather than edited, except for two lines inserted
# into summarizeSpheres to keep its internals. Run on the production locked packages.
#
# Usage: Rscript benchmarks/sphere_reference.R <IntELiMon_1_2_1.R> <scan.ptx> <output.rds>

args <- commandArgs(trailingOnly = TRUE)
prod_script <- normalizePath(args[1], winslash = "/")
scan <- normalizePath(args[2], winslash = "/")
output <- file.path(normalizePath(dirname(args[3]), winslash = "/"), basename(args[3]))
work <- tempfile("sphere_ref")
dir.create(work)

src <- readLines(prod_script, warn = FALSE)
keep_grid <- paste0("assign('ref_grid', regPnts3[, c('centerX','centerY','centerZ','id','t','p','r','x','y','z','data')], ",
                    "envir = globalenv()); regPnts4 <- regPnts3[,c('x','y','z','data')]")
src <- sub("^\\s*regPnts4 <- regPnts3\\[.*", keep_grid, src)
src <- sub("^\\s*l1 <- lng %>% filter\\(Z > 0 & Z <= h1\\).*",
           "assign('ref_lng', lng, envir = globalenv()); l1 <- lng %>% filter(Z > 0 & Z <= h1)", src)
exprs <- parse(text = src, keep.source = FALSE)

script_args <- c(scan, work)
commandArgs <- function(trailingOnly = FALSE) {
  if (trailingOnly) script_args else c("R", "", "", "--file=x")
}
is_loop <- vapply(exprs, function(e) is.call(e) && identical(e[[1]], as.name("for")), logical(1))
for (i in which(!is_loop)) eval(exprs[[i]], envir = globalenv())

inputPtx <- files[1]
ptxToLas(inputPtx, tempPath, lhead, clipRadius)
las <- readLAS(tempPath)
lasCls <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")

t0 <- Sys.time()
dat <- fread(file.path(inDir, inputPtx), skip = 10, header = FALSE)
colnames(dat)[1:4] <- c("x", "y", "z", "Intensity")
per_gap <- perGapFunc(dat)
header_info <- ptx.header(file.path(inDir, inputPtx))
dat2 <- getDist(dat)
radii <- seq(1, binMax, by = binRes)
dat3 <- binRad(dat2, radii)
rast_stack <- toRast(dat3, header_info, agg_factor = 10, radii)
prop_out <- toProportions(rast_stack, radii)
sph_summary <- summarizeSpheres(prop_out, dtm, radii, spacing, clipRadius, h1, h2, h3, h4, binMax)
secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

saveRDS(list(
  scan = basename(scan), secs = secs, dtm = terra::wrap(dtm), per_gap = per_gap,
  counts = as.array(rast_stack), counts_names = names(rast_stack),
  prop = as.array(prop_out), prop_names = names(prop_out),
  extent = as.vector(terra::ext(prop_out)), dim = dim(prop_out),
  grid = ref_grid, lng = ref_lng, metrics = sph_summary,
  versions = sapply(c("lidR", "terra", "rlas", "Morpho", "geometry", "e1071"),
                    function(p) as.character(packageVersion(p)))
), output)
cat(sprintf("%s: %.1f s, grid %d rows, lng %d rows\n", basename(scan), secs, nrow(ref_grid), nrow(ref_lng)))
