# Prototype: shrub cover and height on a grid, in place of the lidR (Silva2016) shrub search. Not part of the pipeline.
#
# Each cell of the plot is first judged seen or unseen: seen if it has any return from 0 to 3 m, ground included. In a seen
# cell, the points that are not stem points are put in 10 cm height layers. Vegetation is followed up from the ground,
# crossing at most max_gap of empty or nearly empty layers, so a branch hanging over open space is not counted. The cell is
# a shrub cell if that connected vegetation includes a filled layer starting at min_height or higher. A cell's height is the
# top of its highest connected layer, so a shrub cell's height is at least one layer above min_height. Heights are above the pipeline's terrain model, and the CSF
# ground class is ignored, because it holds many points well above the ground. Cover is shrub cells over seen cells.
# Shrub cells that touch (corners included) form a patch. Nothing here is random.
#
# With beams (benchmarks/shrub_trace.R) a cell is seen if at least min_beams traced beams entered it in the band from one
# layer below min_height to two above (20 to 50 cm by default). With fill = "interception" as well, a layer is filled if its
# vegetation returns per metre of beam inside it reach min_extinction, with at least min_hits returns.
#
# The method does not tell shrubs from tall grass, young trees without a stem in the inventory, or piled debris.
suppressMessages({
  library(data.table)
  library(terra)
})

shrub_grid_params <- list(
  radius = 15,        # plot radius, m
  res = 0.25,         # cell size, m
  layer = 0.1,        # height layer, m
  min_voxels = 3,     # distinct 2 cm voxels for a layer of a cell to count as filled
  max_gap = 0.3,      # largest empty stretch crossed when following vegetation up, m
  min_height = 0.3,   # a shrub cell has a connected filled layer starting at this height or higher, m
  top = 3,            # height limit of the understory, m
  trunk_buffer = 0.05, # points this close to a tree's trunk circle are left out, m
  min_patch = 0.25,   # smallest patch listed in the patch table, m2 (cover counts every shrub cell)
  min_seen = 1,       # without beams: distinct 2 cm voxels of returns, ground included, for a cell to count as seen
  min_beams = 20,     # with beams: beams entering the cell's band around min_height for it to count as seen
  fill = "voxels",    # "voxels" (min_voxels) or "interception" (needs beams)
  min_extinction = 0.5, # interception: vegetation returns per metre of beam for a filled layer, 1/m
  min_hits = 3        # interception: fewest vegetation returns for a filled layer
)

# under: data.table X, Y, Z, invStem. trees: data.frame X, Y, Radius of the inventory's trees (may have no rows).
# beams: NULL, or trace_beams() of the same scan with the same res, layer, radius and top
shrub_grid <- function(under, trees = NULL, p = shrub_grid_params, beams = NULL) {
  stopifnot(p$fill %in% c("voxels", "interception"), p$fill == "voxels" || !is.null(beams))
  d <- under[X^2 + Y^2 <= p$radius^2 & Z >= 0 & Z < p$top, .(X, Y, Z, invStem)]

  # every cell whose centre is in the plot
  n <- ceiling(p$radius / p$res)
  cells <- CJ(cx = -n:(n - 1L), cy = -n:(n - 1L))
  cells <- cells[((cx + 0.5) * p$res)^2 + ((cy + 0.5) * p$res)^2 <= p$radius^2]
  d[, `:=`(cx = as.integer(floor(X / p$res)), cy = as.integer(floor(Y / p$res)))]
  cells[, seen := FALSE]
  if (is.null(beams)) {
    returns <- unique(d[, .(cx, cy, vx = as.integer(floor(X / 0.02)), vy = as.integer(floor(Y / 0.02)),
      vz = as.integer(floor(Z / 0.02)))])[, .(n = .N), by = .(cx, cy)]
    cells[returns[n >= p$min_seen], on = .(cx, cy), seen := TRUE]
  } else {
    first <- as.integer(round(p$min_height / p$layer)) - 1L
    reached <- beams[k >= first & k <= first + 2L, .(n = sum(entered)), by = .(cx, cy)]
    cells[reached[n >= p$min_beams], on = .(cx, cy), seen := TRUE]
  }

  # vegetation: inventory stem points and the points on tree trunks left out
  veg <- d[invStem == FALSE]
  if (!is.null(trees) && nrow(trees)) {
    trunk <- logical(nrow(veg))
    for (i in seq_len(nrow(trees))) {
      trunk <- trunk | (veg$X - trees$X[i])^2 + (veg$Y - trees$Y[i])^2 <= (trees$Radius[i] + p$trunk_buffer)^2
    }
    veg <- veg[!trunk]
  }

  # filled layers: enough distinct 2 cm voxels, so the count does not follow the point density near the scanner
  if (p$fill == "voxels") {
    vox <- unique(veg[, .(cx, cy, k = as.integer(floor(Z / p$layer)), vx = as.integer(floor(X / 0.02)),
      vy = as.integer(floor(Y / 0.02)), vz = as.integer(floor(Z / 0.02)))])
    layers <- vox[, .(n = .N), keyby = .(cx, cy, k)][n >= p$min_voxels]
  } else {
    layers <- veg[, .(n = .N), keyby = .(cx, cy, k = as.integer(floor(Z / p$layer)))]
    layers[beams, on = .(cx, cy, k), path := i.path]
    layers <- layers[n >= p$min_hits & !is.na(path) & n / path >= p$min_extinction]
    setkey(layers, cx, cy, k)
  }

  # follow each cell's filled layers up from the ground until the first gap wider than max_gap
  gap_layers <- as.integer(round(p$max_gap / p$layer))
  layers[, gap := k - data.table::shift(k, fill = -1L) - 1L, by = .(cx, cy)]
  layers[, connected := cumsum(gap > gap_layers) == 0L, by = .(cx, cy)]
  column <- layers[connected == TRUE, .(height = (max(k) + 1L) * p$layer,
    filled = sum(k >= 1L)), by = .(cx, cy)]

  cells[column, on = .(cx, cy), `:=`(height = i.height, filled = i.filled)]
  # height is a layer's top: the layer must start at min_height or higher, or vegetation just below it would count
  cells[, shrub := seen & !is.na(height) & height - p$layer >= p$min_height - 1e-9]
  cells[, `:=`(x = (cx + 0.5) * p$res, y = (cy + 0.5) * p$res)]

  # patches of touching shrub cells
  r <- rast(xmin = -n * p$res, xmax = n * p$res, ymin = -n * p$res, ymax = n * p$res, resolution = p$res)
  values(r) <- NA
  r[cellFromXY(r, as.matrix(cells[shrub == TRUE, .(x, y)]))] <- 1
  cells[, patch := NA_integer_]
  if (any(cells$shrub)) {
    pr <- patches(r, directions = 8)
    cells[shrub == TRUE, patch := as.integer(pr[cellFromXY(pr, cbind(x, y))][, 1])]
  }
  area <- p$res^2
  patch_table <- cells[shrub == TRUE, .(area_m2 = .N * area, X = mean(x), Y = mean(y), max_height_m = max(height),
    mean_height_m = mean(height), filled_m3 = sum(filled) * area * p$layer), by = patch][area_m2 >= p$min_patch]

  list(cells = cells, patches = patch_table, metrics = shrub_grid_metrics(cells, patch_table, p))
}

shrub_grid_metrics <- function(cells, patch_table, p) {
  area <- p$res^2
  seen <- sum(cells$seen)
  s <- cells[shrub == TRUE]
  cover <- function(sel) if (seen) 100 * sum(sel) / seen else 0
  # the height classes go by where the highest connected layer starts, as the shrub rule does
  base <- cells$height - p$layer
  data.frame(
    seen_pct = 100 * seen / nrow(cells),
    cover_pct = cover(cells$shrub),
    cover_03_05_pct = cover(cells$shrub & base < 0.5 - 1e-9),
    cover_05_1_pct = cover(cells$shrub & base >= 0.5 - 1e-9 & base < 1 - 1e-9),
    cover_1_2_pct = cover(cells$shrub & base >= 1 - 1e-9 & base < 2 - 1e-9),
    cover_2_3_pct = cover(cells$shrub & base >= 2 - 1e-9),
    mean_height_m = if (nrow(s)) mean(s$height) else 0,
    p95_height_m = if (nrow(s)) unname(quantile(s$height, 0.95)) else 0,
    filled_m3_per_m2 = if (seen) sum(s$filled) * area * p$layer / (seen * area) else 0,
    patches_n = nrow(patch_table)
  )
}
