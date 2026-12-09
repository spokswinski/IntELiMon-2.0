# One stem inventory from the TreeLS stem steps and arbor's tree instances, with a mature flag. Method, rules and field scores:
# docs/stem_inventory.md. arbor's steps, QSM included, are carried in src/arbor (see src/arbor/NOTICE).

#' Trees found by arbor's steps in one scan
#'
#' Runs [tls_arbor_segment()] (arbor's wood and instance steps, carried in this package) on the scan. The diameter at breast
#' height and the height of each tree come from arbor's QSM ([tls_arbor_qsm()]) when `qsm` is `TRUE`. Without it the trees have
#' no arbor diameter, and [tls_combine_stems()] uses the circle fit of their points.
#'
#' @param file A LAS file of the scan.
#' @param params Parameters from [tls_arbor_params()].
#' @param qsm Build arbor's QSM for the diameters and heights (slower), `TRUE` by default.
#' @return A list. `trees` is a data.table of `treeID`, `dbh_cm` (arbor's own diameter, `NA` with `qsm = FALSE`), `x`, `y` and `H`
#'   for the trees of 2 m or more. `points` is a data.table of the scan's `X`, `Y`, `Z`, the `treeID` of each point (0 for none)
#'   and `foliage` (0 for wood).
#' @export
tls_arbor_trees <- function(file, params = tls_arbor_params(), qsm = TRUE) {
  las <- lidR::readTLSLAS(file, select = "xyz")
  las <- tls_arbor_segment(las, params)
  d <- las@data
  tree <- data.table::fifelse(is.na(d$treeID), 0L, as.integer(d$treeID))
  points <- data.table::data.table(X = d$X, Y = d$Y, Z = d$Z, treeID = tree, foliage = as.integer(d$foliage))
  if (qsm) {
    trees <- tls_arbor_qsm(las[which(las@data$treeID > 0L)], params, min_height = 2)
  } else {
    t <- data.table::data.table(treeID = tree, X = d$X, Y = d$Y, hag = d$hag, wood = d$foliage == 0L)[tree > 0]
    heights <- t[, list(H = max(hag)), by = "treeID"]
    low <- t[t$wood & t$hag < 2, list(x = stats::median(X), y = stats::median(Y)), by = "treeID"]
    trees <- merge(heights, low, by = "treeID")
    trees <- trees[trees$H >= 2]
    trees$dbh_cm <- NA_real_
    trees <- trees[, c("treeID", "dbh_cm", "x", "y", "H")]
  }
  rm(las, d)
  list(trees = trees, points = points)
}

#' Give a cloud's points the tree of the nearest arbor point
#'
#' @param las A lidR LAS object, in the same coordinates as `arbor_points`.
#' @param arbor_points The `points` of [tls_arbor_trees()].
#' @param tol A point takes arbor's label only when the nearest arbor point is this close, in metres.
#' @param threads Threads for the search.
#' @return A list of two vectors, one value per point of `las`: `tree`, arbor's tree id (0 for none), and `wood`, `TRUE` where
#'   the point is arbor wood.
#' @export
tls_arbor_labels <- function(las, arbor_points, tol = 0.05, threads = 1L) {
  d <- las@data
  nearest <- .tls_nearest(arbor_points$X, arbor_points$Y, arbor_points$Z, d$X, d$Y, d$Z, threads)
  hit <- nearest$idx
  close <- nearest$dist <= tol
  list(tree = data.table::fifelse(close, arbor_points$treeID[hit], 0L), wood = close & arbor_points$foliage[hit] == 0L)
}

#' Stem points of arbor's trees
#'
#' Runs [tls_stem_points()] on the points arbor labelled, for the trees of `min_h` metres or more that have at least
#' `min_points` wood points in the diameter slice.
#'
#' @param las A normalized lidR LAS object whose `PointSourceID` holds arbor's tree id and `UserData` is 1 for arbor wood
#'   (see [tls_arbor_labels()]).
#' @param min_h Smallest tree height, in metres.
#' @param min_points Smallest number of wood points in the diameter slice.
#' @param dh,dw Height and thickness of the diameter slice, as in [tls_inventory()].
#' @return A list: `tp`, the labelled points of the kept trees with the columns of [tls_stem_points()] (`TreeID` is arbor's
#'   id), and `index`, their row numbers in `las`. `tp` is `NULL` when no tree qualifies.
#' @export
tls_arbor_stem_points <- function(las, min_h = 2, min_points = 10L, dh = 1.3, dw = 0.5) {
  d <- las@data
  label <- as.integer(d$PointSourceID)
  lab <- which(label > 0L)
  dd <- data.table::data.table(Z = d$Z[lab], TreeID = label[lab], wood = d$UserData[lab] == 1L)
  heights <- dd[, list(H = max(Z)), by = "TreeID"]
  in_slice <- dd$wood & dd$Z > (dh - dw / 2) & dd$Z < (dh + dw / 2)
  counts <- dd[in_slice, list(n = .N), by = "TreeID"]
  keep <- merge(counts, heights, by = "TreeID")
  keep <- keep$TreeID[keep$H >= min_h & keep$n >= min_points]
  if (!length(keep)) return(list(tp = NULL, index = integer(0)))
  index <- which(label %in% keep)
  sub <- lidR::filter_poi(las, label %in% keep)
  sub <- tls_set_column(sub, "TreeID", label[index])
  list(tp = tls_stem_points(sub, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1), index = index)
}

#' Combine TreeLS stems and arbor trees into one stem list
#'
#' Every TreeLS stem is kept. An arbor tree with no TreeLS stem within `add_dist` metres is added. Arbor's own diameter is kept
#' only below `mature_cm`; at `mature_cm` or more the diameter is the circle fit of the points arbor labelled (`inv_arb`), and
#' without a fit the stem has no diameter. A diameter above `max_cm_per_m` centimetres per metre of height is not plausible
#' and is dropped. A stem is mature when its diameter is `mature_cm` or more, and only mature stems belong in a basal area.
#'
#' @param inv_tls [tls_inventory()] of the TreeLS stem points, with `min_points` or `merged_stems` set so it has `NSlice`.
#'   `NULL` for none.
#' @param inv_arb [tls_inventory()] of [tls_arbor_stem_points()], or `NULL`.
#' @param arbor_trees The `trees` of [tls_arbor_trees()]. A tree with no arbor diameter takes the circle fit, which finds more
#'   mature stems and more that match no field tree (docs/stem_inventory.md, rule `r2`).
#' @param mature_cm Smallest diameter of a mature stem, in centimetres.
#' @param add_dist An arbor tree this close to a TreeLS stem is the same stem, in metres.
#' @param max_cm_per_m Greatest plausible diameter per metre of tree height, in centimetres. 99% of the TreeLS stems of the
#'   18 field plots are under 4.6.
#' @return A data.table, one row per stem: `StemID` (the TreeLS id, or 1000 plus the arbor id; the 1000 becomes the next
#'   multiple of 1000 above the largest TreeLS id when a scan has that many TreeLS stems), `Source`, `TreeLS_ID`, `Arbor_ID`,
#'   `X`, `Y`, `DBH_cm`, `H_m`, `Mature` (Y or N), `Flag` (why a stem has no diameter), `n_slice` and `Error` (the error of the
#'   circle fit the diameter comes from, `NA` for an arbor diameter).
#' @export
tls_combine_stems <- function(inv_tls, inv_arb, arbor_trees, mature_cm = 10, add_dist = 0.5, max_cm_per_m = 5) {
  n_tls <- if (is.null(inv_tls)) 0L else nrow(inv_tls)
  tls <- data.table::data.table(
    Source = rep("treels", n_tls), TreeLS_ID = integer(n_tls), Arbor_ID = rep(NA_integer_, n_tls), X = numeric(n_tls),
    Y = numeric(n_tls), DBH_cm = numeric(n_tls), H_m = numeric(n_tls), n_slice = integer(n_tls), Flag = character(n_tls),
    Error = rep(NA_real_, n_tls)
  )
  if (n_tls) {
    tls$TreeLS_ID <- as.integer(inv_tls$TreeID)
    tls$X <- inv_tls$X
    tls$Y <- inv_tls$Y
    tls$DBH_cm <- inv_tls$Radius * 200
    tls$H_m <- inv_tls$H
    tls$n_slice <- as.integer(inv_tls$NSlice)
    tls$Error <- inv_tls$Error
  }
  at <- arbor_trees
  fit <- if (is.null(inv_arb)) rep(NA_integer_, nrow(at)) else match(at$treeID, inv_arb$TreeID)
  from_fit <- function(column, scale = 1) if (is.null(inv_arb)) rep(NA_real_, nrow(at)) else inv_arb[[column]][fit] * scale
  fit_cm <- from_fit("Radius", 200)
  px <- data.table::fifelse(is.na(fit), at$x, from_fit("X"))
  py <- data.table::fifelse(is.na(fit), at$y, from_fit("Y"))
  h <- data.table::fifelse(is.na(fit), at$H, from_fit("H"))
  n_slice <- if (is.null(inv_arb)) rep(NA_integer_, nrow(at)) else as.integer(inv_arb$NSlice[fit])
  use_fit <- is.na(at$dbh_cm) | at$dbh_cm >= mature_cm
  dbh <- data.table::fifelse(use_fit, fit_cm, at$dbh_cm)
  fit_error <- data.table::fifelse(use_fit, from_fit("Error"), NA_real_)
  match_tls <- vapply(seq_len(nrow(at)), function(i) {
    if (!n_tls) return(NA_integer_)
    dd <- sqrt((tls$X - px[i])^2 + (tls$Y - py[i])^2)
    if (min(dd) <= add_dist) tls$TreeLS_ID[which.min(dd)] else NA_integer_
  }, integer(1))
  if (n_tls) tls$Arbor_ID <- at$treeID[match(tls$TreeLS_ID, match_tls)]
  add <- is.na(match_tls)
  added <- data.table::data.table(
    Source = rep("arbor", sum(add)), TreeLS_ID = rep(NA_integer_, sum(add)), Arbor_ID = at$treeID[add], X = px[add], Y = py[add],
    DBH_cm = dbh[add], H_m = h[add], n_slice = n_slice[add], Flag = character(sum(add)), Error = fit_error[add]
  )
  no_fit <- is.na(added$DBH_cm) & !is.na(at$dbh_cm[add]) & at$dbh_cm[add] >= mature_cm
  added$Flag[no_fit] <- "arbor DBH of 10 cm or more with no TreeLS fit"
  added$Flag[is.na(added$DBH_cm) & is.na(at$dbh_cm[add])] <- "no arbor DBH and no TreeLS fit"
  # a diameter its height cannot support (130 cm on a 4 m tree) is dropped: the stem stays in the list, with no diameter
  silly <- !is.na(added$DBH_cm) & !is.na(added$H_m) & added$DBH_cm > max_cm_per_m * added$H_m
  added$DBH_cm[silly] <- NA_real_
  added$Error[silly] <- NA_real_
  added$Flag[silly] <- "DBH not plausible for the height"
  stems <- rbind(tls, added)
  id_offset <- 1000L * (1L + (if (n_tls) max(tls$TreeLS_ID) else 0L) %/% 1000L)
  stems$StemID <- data.table::fifelse(stems$Source == "treels", stems$TreeLS_ID, id_offset + stems$Arbor_ID)
  stems$Mature <- data.table::fifelse(!is.na(stems$DBH_cm) & stems$DBH_cm >= mature_cm, "Y", "N")
  stems$DBH_cm <- round(stems$DBH_cm, 2)
  stems$H_m <- round(stems$H_m, 2)
  stems$X <- round(stems$X, 3)
  stems$Y <- round(stems$Y, 3)
  data.table::setcolorder(stems, c("StemID", "Source", "TreeLS_ID", "Arbor_ID", "X", "Y", "DBH_cm", "H_m", "Mature", "Flag",
                                   "n_slice", "Error"))
  stems
}

#' The combined stem inventory of one scan
#'
#' Fits arbor's trees with the same stem steps as the TreeLS stems ([tls_arbor_stem_points()] and [tls_inventory()] with the
#' span rule and guards), combines them with the TreeLS stems ([tls_combine_stems()]) and labels the points of the cloud.
#'
#' @param las A normalized lidR LAS object after [tls_tree_points()] and [tls_stem_points()] (or without them, when the tree
#'   map found no stem), with arbor's labels in `PointSourceID` and `UserData` (see [tls_arbor_labels()]).
#' @param inv_tls The [tls_inventory()] of `las` with `span_rule`, `min_points` and `merged_stems`, or `NULL` for none.
#' @param arbor_trees The `trees` of [tls_arbor_trees()].
#' @param seed Seed of the random number generator for the fits of arbor's trees. The generator's state is restored after.
#' @param ... Passed to [tls_combine_stems()].
#' @return A list. `stems` is the result of [tls_combine_stems()]. `points` holds one integer vector per point of `las`:
#'   `treels_id` and `hybrid_id` (the stem points of each finder, with its own tree ids), `arbor_id` (arbor wood), `stem_id`
#'   (the stem of the combined list, 0 for none), `stem_source` (1 TreeLS, 2 arbor) and `stem_mature` (1 when mature).
#' @export
tls_stem_inventory <- function(las, inv_tls, arbor_trees, seed = 1L, ...) {
  arb <- tls_arbor_stem_points(las)
  inv_arb <- NULL
  if (!is.null(arb$tp)) {
    rng <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv()) else NULL
    set.seed(seed)
    inv_arb <- tls_inventory(arb$tp, span_rule = TRUE, min_points = 10L, merged_stems = TRUE)
    if (!is.null(rng)) assign(".Random.seed", rng, envir = globalenv()) # nolint: object_name_linter.
  }
  stems <- tls_combine_stems(inv_tls, inv_arb, arbor_trees, ...)
  d <- las@data
  n <- nrow(d)
  treels_id <- integer(n)
  if (!is.null(inv_tls) && "Stem" %in% names(d)) {
    treels_id <- data.table::fifelse(d$Stem & d$TreeID %in% inv_tls$TreeID, as.integer(d$TreeID), 0L)
  }
  hybrid_id <- integer(n)
  if (!is.null(inv_arb)) {
    t <- arb$tp@data
    hybrid_id[arb$index] <- data.table::fifelse(t$Stem & t$TreeID %in% inv_arb$TreeID, as.integer(t$TreeID), 0L)
  }
  label <- as.integer(d$PointSourceID)
  arbor_id <- data.table::fifelse(d$UserData == 1L & label %in% arbor_trees$treeID, label, 0L)
  stem_id <- stem_source <- stem_mature <- integer(n)
  # TreeLS stem points for TreeLS stems, arbor's fitted stem points for added arbor stems, arbor wood otherwise
  in_t <- treels_id > 0L & treels_id %in% stems$TreeLS_ID
  stem_id[in_t] <- treels_id[in_t]
  stem_source[in_t] <- 1L
  added <- stems$Arbor_ID[stems$Source == "arbor"]
  id_offset <- if (length(added)) stems$StemID[stems$Source == "arbor"][1L] - added[1L] else 1000L
  in_a <- !in_t & hybrid_id > 0L & hybrid_id %in% added
  stem_id[in_a] <- id_offset + hybrid_id[in_a]
  stem_source[in_a] <- 2L
  in_w <- !in_t & !in_a & arbor_id > 0L & arbor_id %in% added
  stem_id[in_w] <- id_offset + arbor_id[in_w]
  stem_source[in_w] <- 2L
  has <- stem_id > 0L
  mature <- stats::setNames(stems$Mature == "Y", stems$StemID)
  stem_mature[has] <- as.integer(mature[as.character(stem_id[has])])
  list(stems = stems, points = list(treels_id = treels_id, arbor_id = arbor_id, hybrid_id = hybrid_id, stem_id = stem_id,
                                    stem_source = stem_source, stem_mature = stem_mature))
}

#' The inventory table of one scan
#'
#' Writes the stems of [tls_combine_stems()] with the fields of the 1.2.1 inventory table (`TreeID`, `X`, `Y`, `Radius`, `Error`,
#' `H`, `h_radius`, `DBH`, `BasalA`; `DBH` in inches and `BasalA` in square feet, as in 1.2.1) followed by `Class`, `Source`,
#' `Counts_in` and `Flag`, and `Fit_DBH_cm`, `Fit_sd_cm` and `Fit_slices` when the stems were refit
#' ([tls_stem_refit()]). A stem of 10 cm or more is a tree: its diameter is the guarded one of the combined list, and it feeds
#' the basal area and the stem count (`Counts_in` is `BA;TPA`). Any other stem is a sapling: it has a position and a height
#' only, and its diameter fields are `NA` so that it cannot enter a basal area or a mean diameter (`Counts_in` is `density`).
#'
#' @param stems The result of [tls_combine_stems()].
#' @param bh Height of the diameter fit, in metres, written to `h_radius` for trees.
#' @return A data.frame, one row per stem.
#' @export
tls_inventory_table <- function(stems, bh = 1.3) {
  tree <- stems$Mature == "Y"
  radius <- ifelse(tree, stems$DBH_cm / 200, NA_real_)
  dbh <- radius * 39.37 * 2
  out <- data.frame(
    TreeID = stems$StemID, X = stems$X, Y = stems$Y, Radius = radius, Error = ifelse(tree, stems$Error, NA_real_),
    H = stems$H_m, h_radius = ifelse(tree, bh, NA_real_), DBH = dbh, BasalA = (dbh * dbh) * 0.005454,
    Class = ifelse(tree, "tree", "sapling"), Source = stems$Source, Counts_in = ifelse(tree, "BA;TPA", "density"),
    Flag = stems$Flag, stringsAsFactors = FALSE
  )
  # the refit of every stem ([tls_stem_refit()]), for saplings too, after the 1.2.1 fields
  fit <- intersect(c("Fit_DBH_cm", "Fit_sd_cm", "Fit_slices"), names(stems))
  if (length(fit)) out <- cbind(out, as.data.frame(stems)[, fit, drop = FALSE])
  out
}
