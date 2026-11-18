# One stem inventory from both finders, with a mature flag: the 2.0 TreeLS stem steps, arbor's instances, and the rules that
# combine them.
# Everything runs in one R session (lidR 4.3.3, arbor 1.1.5, IntELiMon). For one scan:
#   1 arbor: homogenisation, ground, wood likelihood, semantic classes, seeds, instances, QSM and DBH (each stage timed)
#   2 TreeLS: ground, noise filter and normalization as in the 2.0 pipeline; tree map, stem points and inventory (span rule and
#     guards) on the normalized cloud
#   3 arbor labels go on the normalized points, and the same stem points and inventory (span rule and guards) run on arbor's trees
#   4 rules: every TreeLS stem is kept. An arbor tree with no TreeLS stem within 0.5 m is added. Arbor's diameter is kept only
#     below 10 cm; at 10 cm or more the diameter is the circle fit of step 3 (the TreeLS value), and with no fit there is no DBH.
#     A diameter over 5 cm per metre of height is not plausible: the stem stays in the map with no DBH. Mature is Y at a
#     diameter of 10 cm or more. Basal area sums the Y stems only. The Flag column says why a stem has no DBH.
# Writes to <run_dir>: stem_map.csv (every stem: source, ids, position, DBH, height, mature), summary.csv (counts and basal area),
# fits.csv and dbh_slice.csv (what arbor_field_score.py reads, variants tls, arbor_labels, combined_all and combined_mature) and
# appends the stage times and peak memory to <timing.csv>. With an output path, also writes the normalized cloud as LAS with
#   treels_id, arbor_id, hybrid_id  the stem points of each finder (arbor wood points; the finders' own tree ids)
#   stem_id, stem_source, stem_mature  the combined stem map: its stem id, 1 = TreeLS or 2 = arbor, 1 = mature
# and Classification 20 for mature stem points, 21 for sapling stem points, 2 for ground.
#
# Usage: Rscript benchmarks/stem_inventory.R <input.las> <run_dir> <timing.csv> <output.las or -> [repeats]
# Set IEM_LIBS to library folders to put first, and IEM_LIBS_LAST to folders to put last (separated by ";").

libs_first <- strsplit(Sys.getenv("IEM_LIBS"), ";")[[1]]
libs_last <- strsplit(Sys.getenv("IEM_LIBS_LAST"), ";")[[1]]
.libPaths(c(libs_first, .libPaths(), libs_last))
suppressMessages({library(lidR); library(arbor); library(IntELiMon); library(data.table); library(nabor); library(dplyr)})
args <- commandArgs(trailingOnly = TRUE)
run_dir <- args[2]
las_out <- args[4]
repeats <- if (length(args) > 4) as.integer(args[5]) else 5L
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
scan <- sub("[.]las$", "", basename(args[1]))

MATURE_CM <- 10
ADD_DIST <- 0.5 # an arbor tree this close to a TreeLS stem is the same stem
RATIO <- 3 # a fit over this many times arbor's allometry diameter is not used
MAX_CM_PER_M <- 5 # an arbor-only DBH over this many cm per metre of height is dropped (99% of TreeLS stems are under 4.6)
PLOT_R <- 10
slice_lo <- 1.05 # tlsInventory defaults: dh = 1.3, dw = 0.5
slice_hi <- 1.55
label_tol <- 0.05
min_slice_points <- 10L # shapeFit samples 10 points per RANSAC draw

peak_mb <- function() {
  cmd <- sprintf("(Get-Process -Id %d).PeakWorkingSet64", Sys.getpid())
  as.numeric(system2("powershell", c("-NoProfile", "-Command", shQuote(cmd)), stdout = TRUE)[1]) / 1024^2
}
log_env <- new.env()
log_env$rows <- list()
stage <- function(name, expr) {
  t0 <- Sys.time()
  value <- force(expr)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  log_env$rows[[length(log_env$rows) + 1]] <- data.table(scan = scan, stage = name, secs = round(secs, 1),
                                                         peak_mb = round(peak_mb()))
  value
}
arc_degrees <- function(x, y, cx, cy, r, tol = 0.02) {
  on <- abs(sqrt((x - cx)^2 + (y - cy)^2) - r) < tol
  if (sum(on) < 2) return(0)
  a <- sort(atan2(y[on] - cy, x[on] - cx))
  (2 * pi - max(diff(c(a, a[1] + 2 * pi)))) * 180 / pi
}

# ---- 1 arbor
params <- arbor_parameters_default
a <- stage("arbor: read", readTLSLAS(args[1], select = "xyz"))
a <- stage("arbor: homogenise", hybrid_homogeneization(a))
a <- stage("arbor: ground", segment_ground(a, params))
a <- stage("arbor: wood likelihood", wood_likelihood(a, params))
a <- stage("arbor: semantic classes", segment_semantic(a, params))
seeds <- stage("arbor: seeds", find_seeds(a, params))
a <- stage("arbor: instances", segment_instance(a, seeds, params))
qsm <- stage("arbor: QSM and DBH", {
  q <- qsf(filter_poi(a, treeID > 0), min_height = 2)
  list(trees = as.data.table(qsm_dbh(q)), stats = as.data.table(qsm_stats(q)))
})
pts <- a@data[, .(X, Y, Z, hag, treeID, foliage)]
rm(a, seeds)
invisible(gc())
arbor_trees <- merge(qsm$trees[, .(treeID, dbh, x, y)], qsm$stats[, .(treeID, H, note)], by = "treeID")
arbor_trees[, direct := is.na(note) | note == ""]
arbor_trees[, dbh_cm := dbh * 100]
rm(qsm)

# ---- 2 TreeLS on the normalized cloud
las <- stage("TreeLS: read scan", readLAS(args[1]))
ground <- stage("TreeLS: ground (CSF) and terrain", {
  l <- classify_ground(las, csf(TRUE, 0.5, .25, time_step = .65))
  list(las = l, dtm = rasterize_terrain(l, res = .25, pkg = "terra"))
})
rm(las)
lasCls <- stage("TreeLS: noise filter", nn_filter(ground$las, d = 0.05, n = 2))
dtm <- ground$dtm
rm(ground)

# arbor labels go on the full-resolution points before normalization: PointSourceID holds the tree, UserData the wood flag
nearest <- stage("arbor labels to the TreeLS cloud",
                 knn(as.matrix(pts[, .(X, Y, Z)]), as.matrix(lasCls@data[, .(X, Y, Z)]), k = 1))
hit <- as.vector(nearest$nn.idx)
close <- as.vector(nearest$nn.dists) <= label_tol
lasCls@data$PointSourceID <- fifelse(close, pts$treeID[hit], 0L)
lasCls@data$UserData <- as.integer(close & pts$foliage[hit] == 0L)
rm(nearest, hit, close, pts)
las_norm <- stage("TreeLS: normalize", filter_poi(normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L))
rm(lasCls)
invisible(gc())
n <- npoints(las_norm)
label <- as.integer(las_norm@data$PointSourceID)
wood <- las_norm@data$UserData == 1L

tp_tls <- stage("TreeLS: seeds, tree map, stem points", {
  thin <- tls_voxel_sample(las_norm, 0.02)
  seeds <- tls_point_metrics(thin, 25, c("Verticality", "Eigentropy"))
  seeds <- filter_poi(seeds, Verticality > 80, Verticality < 95, Eigentropy < .03)
  map <- tls_tree_map(seeds, min_h = 2, max_h = 4, min_votes = 1)
  if (nrow(tls_map_positions(map)) == 0) {
    NULL
  } else {
    tls_stem_points(tls_tree_points(las_norm, map), h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  }
})

# ---- 3 the same steps on arbor's trees: trees of 2 m or more with enough wood points in the diameter slice
d <- data.table(X = las_norm@data$X, Y = las_norm@data$Y, Z = las_norm@data$Z, TreeID = label,
                wood = as.integer(wood))[TreeID > 0]
heights <- d[, .(H = max(Z)), by = TreeID]
wood_slice <- d[wood == 1L & Z > slice_lo & Z < slice_hi, .(X = median(X), Y = median(Y), n = .N), by = TreeID]
keep <- wood_slice[heights, on = "TreeID", nomatch = NULL][H >= 2 & n >= min_slice_points]
rm(d)
tp_arb <- stage("arbor labels: stem points", {
  if (nrow(keep) == 0) {
    NULL
  } else {
    las_norm@data$TreeID <- fifelse(label %in% keep$TreeID, label, 0L)
    tls_stem_points(las_norm, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)
  }
})
las_norm@data$TreeID <- NULL

inventory <- function(tp, run) {
  if (is.null(tp)) return(NULL)
  set.seed(run)
  inv <- tls_inventory(tp, span_rule = TRUE, min_points = 10L, merged_stems = TRUE)
  inv[, dbh_cm := Radius * 200]
  inv
}
# One fit per tree: the diameter slice points of each stem, for the arc
slice_arc <- function(tp, inv) {
  if (is.null(inv) || !nrow(inv)) return(inv)
  slice <- tp@data[Stem == TRUE & Z > slice_lo & Z < slice_hi & TreeID > 0, .(TreeID, X, Y)]
  diag <- slice[inv[, .(TreeID, cx = X, cy = Y, r = Radius)], on = "TreeID"]
  diag <- diag[, .(n_slice = .N, arc = arc_degrees(X, Y, cx[1], cy[1], r[1])), by = TreeID]
  diag[inv, on = "TreeID"]
}

# ---- 4 the rules
# rule "r1" is the one above. "r0" takes arbor's own diameter where arbor measured it, and the circle fit where arbor used
# allometry, unless the fit is over 3 times arbor's diameter. "r2" takes the circle fit whenever it is 10 cm or more, and arbor's
# diameter below that.
combine <- function(inv_tls, inv_arb, rule = "r1") {
  tls <- data.table()
  if (!is.null(inv_tls) && nrow(inv_tls)) {
    tls <- inv_tls[, .(src = "treels", tls_id = as.integer(TreeID), arbor_id = NA_integer_, X, Y, dbh_cm, H = H,
                       n_slice = n_slice, arc = arc)]
  }
  at <- copy(arbor_trees)
  at[, treeID := as.integer(treeID)]
  fit <- data.table(treeID = integer(), fit_cm = numeric(), fx = numeric(), fy = numeric(), fH = numeric(), n_slice = integer(),
                    arc = numeric())
  if (!is.null(inv_arb) && nrow(inv_arb)) {
    fit <- inv_arb[, .(treeID = as.integer(TreeID), fit_cm = dbh_cm, fx = X, fy = Y, fH = H,
                       n_slice = as.integer(n_slice), arc = arc)]
  }
  at <- fit[at, on = "treeID"]
  at[, `:=`(px = fifelse(is.na(fx), x, fx), py = fifelse(is.na(fy), y, fy))]
  # arbor's diameter, or the fit where arbor used allometry and the fit is not far above it
  at[, use_fit := !direct & !is.na(fit_cm) & fit_cm <= RATIO * dbh_cm]
  at[, dbh_final := fifelse(use_fit, fit_cm, dbh_cm)]
  if (rule == "r1") at[, dbh_final := fifelse(dbh_cm < MATURE_CM, dbh_cm, fit_cm)]
  if (rule == "r2") {
    at[, dbh_final := fifelse(!is.na(fit_cm) & fit_cm >= MATURE_CM, fit_cm, fifelse(dbh_cm < MATURE_CM, dbh_cm, NA_real_))]
  }
  near <- function(px, py) {
    if (!nrow(tls)) return(rep(NA_integer_, length(px)))
    vapply(seq_along(px), function(i) {
      dd <- sqrt((tls$X - px[i])^2 + (tls$Y - py[i])^2)
      if (min(dd) <= ADD_DIST) tls$tls_id[which.min(dd)] else NA_integer_
    }, integer(1))
  }
  at[, match_tls := near(px, py)]
  if (nrow(tls)) tls[, arbor_id := at$treeID[match(tls_id, at$match_tls)]]
  added <- at[is.na(match_tls), .(src = "arbor", tls_id = NA_integer_, arbor_id = treeID, X = px, Y = py, dbh_cm = dbh_final,
                                  H = fifelse(!is.na(fH), fH, H), n_slice = n_slice, arc = arc, arbor_dbh = dbh_cm)]
  added[, flag := fifelse(is.na(dbh_cm) & arbor_dbh >= MATURE_CM, "arbor DBH of 10 cm or more with no TreeLS fit", "")]
  # a diameter its height cannot support (130 cm on a 4 m tree) is dropped: the stem stays in the map, with no DBH
  added[!is.na(dbh_cm) & dbh_cm > MAX_CM_PER_M * H, `:=`(dbh_cm = NA_real_, flag = "DBH not plausible for the height")]
  added[, arbor_dbh := NULL]
  stems <- rbind(tls, added, fill = TRUE)
  stems[is.na(flag), flag := ""]
  stems[, id := fifelse(src == "treels", as.integer(tls_id), 100000L + as.integer(arbor_id))]
  stems[, mature := !is.na(dbh_cm) & dbh_cm >= MATURE_CM]
  stems
}

fits <- list()
final <- NULL
for (run in seq_len(repeats)) {
  timed <- run == 1L
  inv_tls <- if (timed) stage("TreeLS: inventory", inventory(tp_tls, run)) else inventory(tp_tls, run)
  inv_arb <- if (timed) stage("arbor labels: inventory", inventory(tp_arb, run)) else inventory(tp_arb, run)
  inv_tls <- slice_arc(tp_tls, inv_tls)
  inv_arb <- slice_arc(tp_arb, inv_arb)
  if (timed) {
    inv_tls1 <- inv_tls
    inv_arb1 <- inv_arb
  }
  stems <- if (timed) stage("rules: combine", combine(inv_tls, inv_arb)) else combine(inv_tls, inv_arb)
  as_fit <- function(df, variant, id) {
    if (is.null(df) || !nrow(df)) return(NULL)
    out <- data.table(TreeID = id, n_slice = df$n_slice, arc = df$arc, X = df$X, Y = df$Y, Radius = df$dbh_cm / 200, Error = 0,
                      H = df$H, h_radius = 1.3, variant = variant, run = run)
    out[!is.na(Radius)]
  }
  fits[[length(fits) + 1]] <- as_fit(inv_tls, "tls", inv_tls$TreeID)
  fits[[length(fits) + 1]] <- as_fit(inv_arb, "arbor_labels", inv_arb$TreeID)
  fits[[length(fits) + 1]] <- as_fit(stems, "combined_all", stems$id)
  m <- stems[mature == TRUE]
  fits[[length(fits) + 1]] <- as_fit(m, "combined_mature", m$id)
  for (rule in c("r0", "r2")) {
    alt <- combine(inv_tls, inv_arb, rule)
    fits[[length(fits) + 1]] <- as_fit(alt, paste0(rule, "_all"), alt$id)
    alt <- alt[mature == TRUE]
    fits[[length(fits) + 1]] <- as_fit(alt, paste0(rule, "_mature"), alt$id)
  }
  if (timed) final <- stems
}
fits <- rbindlist(fits, fill = TRUE)
fwrite(fits, file.path(run_dir, "fits.csv"))
stem_map <- copy(final)
stem_map[, `:=`(StemID = id, Mature = fifelse(mature, "Y", "N"), Source = src, TreeLS_ID = tls_id, Arbor_ID = arbor_id,
                DBH_cm = round(dbh_cm, 2), H_m = round(H, 2), X = round(X, 3), Y = round(Y, 3),
                Flag = flag)]
stem_map <- stem_map[, .(StemID, Source, TreeLS_ID, Arbor_ID, X, Y, DBH_cm, H_m, Mature, Flag, n_slice, arc)]
fwrite(stem_map, file.path(run_dir, "stem_map.csv"))
ba <- function(dbh) sum(pi * (dbh / 200)^2)
inplot <- sqrt(final$X^2 + final$Y^2) <= PLOT_R
plot_ha <- pi * PLOT_R^2 / 1e4
summary_row <- data.table(scan = scan, stems = nrow(final), mature = sum(final$mature), saplings = sum(!final$mature),
                          treels_stems = sum(final$src == "treels"), arbor_added = sum(final$src == "arbor"),
                          ba_mature_m2 = round(ba(final$dbh_cm[final$mature]), 3),
                          ba_mature_m2_ha_r10 = round(ba(final$dbh_cm[final$mature & inplot]) / plot_ha, 2),
                          saplings_r10 = sum(!final$mature & inplot), mature_r10 = sum(final$mature & inplot),
                          no_dbh = sum(is.na(final$dbh_cm)))
fwrite(summary_row, file.path(run_dir, "summary.csv"))

# the slice points, for aligning the field map
fwrite(unique(las_norm@data[Z > slice_lo & Z < slice_hi, .(X = round(X, 2), Y = round(Y, 2))]),
       file.path(run_dir, "dbh_slice.csv"))

# ---- LAS with the stems of each finder and of the combined map
if (las_out != "-") {
  invisible(stage("LAS: labels and write", {
    ids <- function(tp, trees) {
      id <- integer(n)
      if (!is.null(tp)) id <- fifelse(tp@data$Stem & tp@data$TreeID %in% trees, as.integer(tp@data$TreeID), 0L)
      id
    }
    treels_id <- ids(tp_tls, inv_tls1$TreeID)
    hybrid_id <- ids(tp_arb, inv_arb1$TreeID)
    arbor_id <- fifelse(wood & label %in% arbor_trees$treeID, label, 0L)
    # combined stems: TreeLS stem points for TreeLS stems, arbor's fitted stem points for added arbor stems, arbor wood otherwise
    stem_id <- integer(n)
    stem_source <- integer(n)
    stem_mature <- integer(n)
    mat <- setNames(final$mature, final$id)
    t_ids <- final[src == "treels"]$tls_id
    in_t <- treels_id > 0L & treels_id %in% t_ids
    stem_id[in_t] <- treels_id[in_t]
    stem_source[in_t] <- 1L
    a_ids <- final[src == "arbor"]$arbor_id
    in_a <- !in_t & hybrid_id > 0L & hybrid_id %in% a_ids
    stem_id[in_a] <- 100000L + hybrid_id[in_a]
    stem_source[in_a] <- 2L
    in_w <- !in_t & !in_a & arbor_id > 0L & arbor_id %in% a_ids
    stem_id[in_w] <- 100000L + arbor_id[in_w]
    stem_source[in_w] <- 2L
    has <- stem_id > 0L
    stem_mature[has] <- as.integer(mat[as.character(stem_id[has])])
    las_norm@data$PointSourceID <- 0L
    las_norm@data$UserData <- 0L
    for (f in list(list(treels_id, "treels_id", "TreeLS stem tree id"), list(arbor_id, "arbor_id", "arbor wood tree id"),
                   list(hybrid_id, "hybrid_id", "arbor+TreeLS fit tree id"),
                   list(stem_id, "stem_id", "combined stem map id"), list(stem_source, "stem_source", "1 TreeLS, 2 arbor"),
                   list(stem_mature, "stem_mature", "1 if DBH 10 cm or more"))) {
      las_norm <- add_lasattribute(las_norm, f[[1]], f[[2]], f[[3]])
    }
    cls <- las_norm@data$Classification
    las_norm@data$Classification <- fifelse(has & cls != 2L, fifelse(stem_mature == 1L, 20L, 21L), cls)
    writeLAS(las_norm, las_out)
    cat(sprintf("combined stem points %d (mature %d, saplings %d)\n", sum(has), sum(has & stem_mature == 1L),
                sum(has & stem_mature == 0L)))
  }))
}
log <- rbindlist(log_env$rows)
log[, points := n]
fwrite(log, args[3], append = file.exists(args[3]))
cat(sprintf(paste("%s: %d stems (%d mature, %d added from arbor); mature basal area %.2f m2/ha in %d m;",
                  "total %.0f s; peak %.0f MB\n"), scan,
            nrow(final), sum(final$mature), sum(final$src == "arbor"), summary_row$ba_mature_m2_ha_r10, PLOT_R, sum(log$secs),
            max(log$peak_mb)))
