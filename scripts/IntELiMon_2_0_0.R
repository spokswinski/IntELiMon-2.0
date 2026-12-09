# ##################################################################################################################
#
#
#
#                                        IntELiMon_2_0_0 Automated
#                                      Lidar Point Cloud Processing
#
#
#
# Products: ---------------------------------------------------------------------------------------------------
# Canopy Height Model (TIF) - Raster image of the height of the normalized and cropped scan
#
# Digital Terrain Model (DTM) - Raster image of the digital terrain model
#
# Classified point cloud (LAS) - The cropped scan with ground classified
# ---------------------------------------------------------------------------------------------------
# Inventory Table (CSV)- Table used to identify location of each tree (center of point cloud
#                        is projected at (0,0)), the radius of the trunk at 1.3m height (DBH) in meters,
#                        and the tree height (H) in meters
#
# Shrub Inventory Table (CSV)- Table used to identify the location of each shrub, it's convex hull area
# ---------------------------------------------------------------------------------------------------
# Segmented understory (shrub) fuels raster (TIF) - canopy height model of shrubs segmented from the 0-3m fuel height
#                                point cloud. Segmented using the treetops algorithm.
#
# ---------------------------------------------------------------------------------------------------
# Metrics file (CSV)- Table of directly measured and applied predictive modeled metrics. Every IntELiMon 1.2.1 column
#                     is kept, with the same name and meaning, and the 2.0 columns follow them:
#                       sv_*        corrected spherical voxel metrics, by stratum
#                       pl_*        ray length by polar angle band
#                       TBA_span, Basalarea_span, MDBH_span, n_span_rule
#                                   stem metrics with the span rule for stems seen from one side only
#                       fbd_*       fuel bed depth measured from the point cloud
#
# Inventory (CSV) - Inventory/<scan>_inv.csv, one row per stem of the combined stem inventory (TreeLS stems plus arbor trees the
#                  TreeLS steps missed). The 1.2.1 fields keep their names, order and units (TreeID, X, Y, Radius, Error, H,
#                  h_radius, DBH in inches, BasalA in square feet); the DBH is the guarded one (span rule, merged stems). Class,
#                  Source, Counts_in and Flag follow them. A stem of 10 cm or more is a tree (Class tree, Counts_in BA;TPA); any
#                  other stem is a sapling (Class sapling, Counts_in density) with a position and a height only, and no Radius,
#                  Error, DBH or BasalA. TBA, Basalarea, MeanTH, MDBH, TreesN, MaxTH, SDHT and StemsPacre are from the trees only.
#                  Metrics columns stems_n, stems_mature, stems_sapling, TBA_stems, Basalarea_stems and MDBH_stems summarise it.
#                  TreeID is the TreeLS id for TreeLS stems and 1000 plus the arbor id for the stems arbor added.
#                  arbor's wood, instance and QSM steps are part of the IntELiMon package (the arbor package is not needed). Set
#                  stemInventory to FALSE to skip the whole inventory.
# Stem LAS (optional, writeClassifiedLas) - las/<scan>_stems.las: the normalized cloud with the stems of each finder and of the combined map, and
#                  Classification 20 for mature stem points and 21 for sapling stem points.
#
# Voxel grid (CSV.GZ, optional) - The corrected spherical voxels, one row per voxel (writeVoxels below)
#
# Run log (CSV) - One row per scan: status, seconds, peak memory so far, and the error message of a failed scan
# ---------------------------------------------------------------------------------------------------
# Contacts:  Scott Pokswinski, Aaron Maxwell (UWV), Emily Link (USFWS)
#
# Install all packages through CRAN, then the IntELiMon package from this repository (R CMD INSTALL).
# TreeLS and the other GitHub packages are no longer needed: the stem finding steps are in the IntELiMon package.
#
# Usage:   Rscript IntELiMon_2_0_0.R <input_file or input_dir> <output_dir>
#
# License: IntELiMon is free software, licensed under the GNU General Public License, version 3 (see COPYING).
#          This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the
#          implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
#          Parts are adapted from TreeLS (Tiago de Conto, GPL >= 3) and leafR, and use libnabo (BSD 3-clause).
#
####################################################################################################################

# User Inputs:

####################################################################################################################
{
  # Process command-line arguments
  args <- commandArgs(trailingOnly = TRUE)

  script_name <- "IntELiMon_2.0.0-dev"

  if (length(args) != 2) {
    stop("usage: IntELiMon_2_0_0.R <input_file or input_dir> <output_dir>")
  }

  inputData <- args[1]
  outDir <- args[2]

  if (file_test("-f", inputData)) {
    inDir <- dirname(inputData)
    files <- c(basename(inputData))
  } else if (file_test("-d", inputData)) {
    inDir <- inputData
    files <- list.files(inputData, pattern = "\\.ptx$", ignore.case = TRUE)
  } else {
    stop("not a valid input file or directory")
  }
  if (length(files) == 0) stop("no .ptx files found in ", inDir)

  # Set parameters for processing (the values of 1.2.1)
  clipRadius <- 15      # Plot radius around the scanner, in m
  b1 <- 0.5             # Height bin limits for the point count metrics, in m
  b2 <- 1
  b3 <- 1.5
  b4 <- 2
  bMax <- 30
  spacing <- .5         # Spacing of the legacy spherical voxel query points, in m
  binMax <- 40          # Range of the spherical voxel shells, in m
  binRes <- 1           # Width of a spherical voxel shell, in m
  agg_factor <- 10      # Scan pulses per spherical voxel cell along each axis
  characters <- 21      # Number of characters of the PTX file name that name the scan
  boxLengths <- c(0.02, 0.05, 0.1, 0.2, 0.4, 0.8, 1.6, 3.2, 6.4, 12.8, 25.6, 51.2)   # Voxel sizes for the fractal dimension, in m
  boxVolumes <- c(0.000008, 0.000125, 0.001, 0.008, 0.064, 0.512, 4.096, 32.768, 262.144, 2097.152, 16777.216, 134217.728)

  # Set options new in 2.0
  noiseFilter <- "fixed"  # "fixed": production's 5 cm nearest-neighbour noise filter. "adaptive": the distance grows with
  # range from the scanner, following the laser footprint (changes most metrics a little, and
  # tree detection on some scans; see docs/v2_estimates.md)
  fuelBedCap <- 2         # Greatest fuel bed depth measured, in m
  seed <- 1               # Seed of the random number generator at the start of each scan, so the stem fits repeat exactly
  # (1.2.1 had none, and its stem results changed from run to run)
  threads <- parallel::detectCores()  # Threads for the IntELiMon steps. Use fewer on a shared computer
  stemInventory <- TRUE   # TRUE: also run arbor and write the combined stem map (about 20 s and 1.5 GB
  # more per scan, docs/stem_inventory.md). FALSE: only the 1.2.1 and span rule stem columns
  refitDbh <- FALSE       # TRUE: refit the diameter of every stem from the points around it (a trimmed circle in 0.2 m slices from 1 to
  # 2.6 m, read at 1.3 m), drop mature stems that do not fit a clean circle and add tall, clean ones (about 0.3 s per scan, little
  # memory; docs/stem_refit.md). Needs stemInventory. FALSE: the TreeLS and arbor diameters as they are
  backgroundArbor <- FALSE # TRUE: run arbor in a second R process while the first does the CSF ground, DTM and spherical voxel
  # steps, which saves 16-21% of a scan's time when cores are free (needs the callr package and about 1.5 GB more memory at the
  # same time). It gains nothing when several scans already run side by side on all the cores. FALSE: arbor runs on its own,
  # after the DTM
  skipFinished <- FALSE   # TRUE: skip scans whose metrics file already exists in outDir, to resume an interrupted run
  writeLasFiles <- TRUE   # Write the point cloud of each scan (about 200 MB)
  writeClassifiedLas <- FALSE # TRUE: also write las/<scan>_stems.las, the cloud with stem classes (about 250 MB; needs writeLasFiles and stemInventory)
  writeVoxels <- FALSE    # Write the spherical voxel grid of each scan (about 35 MB)

  ####################################################################################################################

  # preliminary steps:

  ####################################################################################################################
  # Load required libraries
  needed <- c("dplyr", "data.table", "terra", "rlas", "lidR", "e1071", "sf", "raster", "IntELiMon")
  missingPackages <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missingPackages) > 0) stop("required packages are not installed: ", paste(missingPackages, collapse = ", "))
  stopifnot(noiseFilter %in% c("fixed", "adaptive"))
  backgroundArbor <- backgroundArbor && stemInventory && requireNamespace("callr", quietly = TRUE)

  library(dplyr) # required
  library(data.table) # required
  library(terra) # required
  library(rlas) # required
  library(lidR) # required
  library(e1071) # required
  library(sf) # required
  # stars is attached by some of the packages above; loading it quietly hides the harmless "S3 method overwritten" notice
  if (requireNamespace("stars", quietly = TRUE)) suppressMessages(library(stars))
  library(IntELiMon) # required

  # Create output folders
  outDir <- normalizePath(outDir, winslash = "/", mustWork = FALSE)
  inDir <- normalizePath(inDir, winslash = "/", mustWork = TRUE)
  for (folder in c("las", "metrics", "dtm", "chm", "Fuels", "Shrubs", "Inventory", if (writeVoxels) "voxels")) {
    dir.create(file.path(outDir, folder), recursive = TRUE, showWarnings = FALSE)
  }

  # Create a LAS header
  lasdata <- data.frame(X = c(0.001, 0.001, 0.001),
    Y = c(0.001, 0.001, 0.001),
    Z = c(0.001, 0.001, 0.001),
    R = c(0.001, 0.001, 0.001),
    G = c(0.001, 0.001, 0.001),
    B = c(0.001, 0.001, 0.001),
    I = c(0.001, 0.001, 0.001),
    gpstime = c(0L, 0L, 0L),
    Intensity = c(0L, 0L, 0L),
    ReturnNumber = c(0L, 0L, 0L),
    NumberOfReturns = c(0L, 0L, 0L),
    ScanDirectionFlag = c(0L, 0L, 0L),
    EdgeOfFlightline = c(0L, 0L, 0L),
    Classification = c(0L, 0L, 0L),
    ScanAngleRank = c(0L, 0L, 0L),
    UserData = c(0L, 0L, 0L),
    PointSourceID = c(0L, 0L, 0L))

  lhead <- header_create(lasdata)

  # Create a temporary location for the ephemeral LAS file
  tempPath  <- file.path(tempdir(), "temp.las")

  # The run log, one row per scan, and the counts for the summary at the end
  logFile <- file.path(outDir, "run_log.csv")
  nDone <- 0L
  nFailed <- 0L
  nSkipped <- 0L

  # The large objects each scan leaves behind. They are removed between scans, or the next scan starts with them still held
  scanObjects <- c(
    "las", "lasCls", "dtm", "counts", "sv_vox", "sv_summary", "pl_summary", "sph_summary", "las_norm", "thin", "thin2",
    "chm", "Stems", "tlsfilter", "map", "inv", "inv_span", "ladVox", "ladPro", "fbd", "ground", "dtmn", "dtm2",
    "unoccl", "justfuels", "mVolvox", "treefuels", "veght0to3m", "vegrast", "ttops", "veght2", "shrubs", "shrublist",
    "stlocdf", "shm", "fuelht", "lin2", "CWD", "metricsOut",
    "arborScan", "arborLabels", "stemInv", "stemMap", "invOut", "treeRows", "stemMetrics", "matureDbh", "classes0", "p", "has"
  )
}

####################################################################################################################

# ================================Functions================================

####################################################################################################################

{
  # Convert PTX files to LAS files
  ptxToLas <- function(ptx, outfile, header, radius) {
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

  # Triangular greenness index and visible atmospherically resistant index from RGB data
  tgi <- function(r, g, b) mean(((670 - 480) * (r - g)) - ((670 - 550) * (r - b)) / 2, na.rm = TRUE) / (2^15)
  vari <- function(r, g, b) mean((g - r) / (g + r - b + 0.0001))

  # toMetrics function to establish output metrics DF and output initial metrics
  toMetrics <- function(l1, prefix) {
    l1_cnt <- length(l1@data$Z)
    l1_mean <- mean(l1@data$Z)
    l1_median <- median(l1@data$Z)
    l1_std <- sd(l1@data$Z)
    l1_tgi <- tgi(as.double(l1@data$R), as.double(l1@data$G), as.double(l1@data$B))
    l1_vari <- vari(as.double(l1@data$R), as.double(l1@data$G), as.double(l1@data$B))
    l1_skew <- skewness(l1@data$Z)
    l1_kurt <- kurtosis(l1@data$Z)

    # Merge metrics to dataframe
    all_metrics <- as.data.frame(cbind(l1_cnt, l1_mean, l1_median, l1_std, l1_tgi, l1_vari, l1_skew, l1_kurt))

    # Rename all columns
    cNames <- names(all_metrics)
    cNames2 <- paste0(prefix, cNames)
    names(all_metrics) <- cNames2
    return(all_metrics)
  }

  # Calculate metrics for height bins. The values are those of the 1.2.1 function. The points are not copied once per bin:
  # each bin takes its statistics from the columns of the points inside the plot circle.
  heightBinMetrics <- function(la, circleRad, b1, b2, b3, b4, bMax, filename, script_name) {
    # The points clip_circle(la, 0, 0, circleRad) keeps
    d <- la@data
    inside <- which((d$X - 0)^2 + (d$Y - 0)^2 <= circleRad^2)
    cls <- d$Classification[inside]
    Z <- d$Z[inside]
    R <- as.double(d$R[inside])
    G <- as.double(d$G[inside])
    B <- as.double(d$B[inside])
    rm(d, inside)
    ground_cnt <- sum(cls == 2)
    ng <- cls != 2
    not_ground_cnt <- sum(ng)
    # 1.2.1 builds the not-ground cloud and tests whether its object size is over 20000 bytes. Over 2500 points always is,
    # because the X column alone is that large; below that the cloud is built and measured as 1.2.1 does.
    large <- not_ground_cnt > 2500
    if (!large) {
      laClip <- clip_circle(la, 0, 0, circleRad)
      large <- object.size(filter_poi(laClip, Classification != 2)) > 20000L
    }
    per_ground <- (ground_cnt / (not_ground_cnt + ground_cnt)) * 100
    bands <- list(l1 = c(0, b1), l2 = c(b1, b2), l3 = c(b2, b3), l4 = c(b3, b4), l5 = c(b4, bMax), GC = c(0, 1), US = c(1, 3),
      MS = c(3, 9), OS = c(9, bMax))
    out <- list(filename, script_name, ground_cnt, not_ground_cnt, per_ground)
    if (large) {
      # The not-ground points' columns, taken once
      Z <- Z[ng]
      R <- R[ng]
      G <- G[ng]
      B <- B[ng]
      out <- c(out, tgi(R, G, B), vari(R, G, B))
      for (b in names(bands)) {
        i <- which(Z > bands[[b]][1] & Z <= bands[[b]][2])
        z <- Z[i]
        r <- R[i]
        g <- G[i]
        bl <- B[i]
        out <- c(out, length(z), (length(z) / not_ground_cnt) * 100, mean(z), median(z), sd(z), tgi(r, g, bl), vari(r, g, bl),
          skewness(z), kurtosis(z))
      }
      # Cloud-level metrics from the lidR package, on the not-ground heights
      std <- stdmetrics_z(Z)
    } else {
      out <- c(out, 0L, 0L)
      for (b in names(bands)) {
        i <- which(Z > bands[[b]][1] & Z <= bands[[b]][2])
        partial <- b %in% c("l1", "GC")
        out <- c(out, 0L, 0L, 0L, 0L, 0L, if (partial) tgi(R[i], G[i], B[i]) else 0L,
          if (partial) vari(R[i], G[i], B[i]) else 0L, 0L, 0L)
      }
      std <- cloud_metrics(filter_poi(laClip, Classification == 2), .stdmetrics_z)
    }
    stats <- c("cnt", "per", "mean", "median", "std", "tgi", "vari", "skew", "kurt")
    nm <- c("filename", "script_name", "ground_cnt", "not_ground_cnt", "per_ground", "ng_tgi", "ng_vari",
      as.vector(t(outer(names(bands), stats, paste, sep = "_"))))
    names(out) <- nm
    all_metrics <- base::as.data.frame(do.call(cbind, c(out, list(do.call("cbind", std)))))

    # Remove entropy metric
    all_metrics <- all_metrics[, !(names(all_metrics) %in% "zentropy")]

    # Rename all columns
    names(all_metrics) <- paste0("h_", names(all_metrics))
    all_metrics
  }

  # leafR functions updated for terra compatibility
  # Points by Z slice creates a dataframe of height point densities by height bin
  pointsByZSlice <- function(Z, maxZ) {
    heightSlices <- as.integer(Z) # Round down
    zSlice <- data.table::data.table(Z = Z, heightSlices = heightSlices) # Create a data.table (Z, slices))
    sliceCount <- stats::aggregate(list(V1 = Z), list(heightSlices = heightSlices), length) # Count number of returns by slice

    colRange <- 0:maxZ
    addToList <- setdiff(colRange, sliceCount$heightSlices)
    n <- length(addToList)
    if (n > 0) {
      bindDt <- data.frame(heightSlices = addToList, V1 = integer(n))
      sliceCount <- rbind(sliceCount, bindDt)
      # Order by height
      sliceCount <- sliceCount[order(sliceCount$heightSlices), ]
    }

    colNames <- as.character(sliceCount$heightSlices)
    colNames[1] <- "ground_0_1m"
    colNames[-1] <- paste0("pulses_", colNames[-1], "_", sliceCount$heightSlices[-1] + 1, "m")
    metrics <- list()
    metrics[colNames] <- sliceCount$V1

    return(metrics)
  }

  # LAI/LAD prep altered from leafR, voxelizes zslice data
  ladVoxels <- function(las, grain.size = 1, k = 1) {
    # empty list object that will be fueling with binneds data.frames
    LAD_VOXELS <- list()
    Z <- NA

    # convert normalized las cloud
    las@data$Z[las@data$Z < 0] <- 0

    maxZ <- floor(max(las@data$Z))

    func <- formula(paste0("~pointsByZSlice(Z, ", maxZ, ")"))

    t.binneds     <- lidR::pixel_metrics(las, func, res = grain.size,
      start = c(min(las@data$X), max(las@data$Y)))
    t.binneds    <- data.frame(terra::crds(t.binneds, na.rm = FALSE, na.all = FALSE), terra::values(t.binneds))
    names(t.binneds)[1:2] <- c("X", "Y")

    # select ground returns
    ground.returns <- t.binneds[, grep("ground", names(t.binneds))]

    # select columns vegetation above 1m:
    if (nrow(t.binneds) != 1) { # this if is necessary when grain size is the whole plot
      pulses.profile.dz1 <- t.binneds[, c(grep("pulses", names(t.binneds)))]
    } else {
      pulse_columns <- grep("pulses", names(t.binneds))
      pulses.profile.dz1 <- data.frame(matrix(as.numeric(as.character(t.binneds[, pulse_columns])), ncol = length(pulse_columns)))
      names(pulses.profile.dz1) <- names(t.binneds)[c(grep("pulses", names(t.binneds)))]
    }

    # invert data.frames for the sky be first
    pulses.profile.dz1 <- pulses.profile.dz1[, length(pulses.profile.dz1):1] # invert columns

    # add grounds returns (0-1m)
    pulses.profile.dz1 <- cbind(pulses.profile.dz1, ground.returns)
    rm(ground.returns)

    # total matriz and cumsum.matrix:
    total.pulses.matrix.dz1 <- matrix(apply(pulses.profile.dz1, 1, sum), ncol = length(pulses.profile.dz1),
      nrow = nrow(pulses.profile.dz1))
    cumsum.matrix.dz1 <- matrix(apply(pulses.profile.dz1, 1, cumsum), ncol = length(pulses.profile.dz1),
      nrow = nrow(pulses.profile.dz1), byrow = TRUE)

    rm(pulses.profile.dz1)

    # Pulses out for each voxel
    pulse.out.dz1 <- total.pulses.matrix.dz1 - cumsum.matrix.dz1

    # The pulses.out of voxel 1 is the pulses.in of voxel 2 and so on...
    # Therefore, pulse.in is pulse.out without the last line and adding in the
    # first line the total pulses:
    if (nrow(t.binneds) != 1) { # if used when grain size of the whole plot
      pulse.in.dz1 <- cbind(total.pulses.matrix.dz1[, 1], pulse.out.dz1[, -c(ncol(pulse.out.dz1))])
    } else {
      pulse.in.dz1 <- c(total.pulses.matrix.dz1[, 1], pulse.out.dz1[, -c(ncol(pulse.out.dz1))])
    } # enf if

    rm(total.pulses.matrix.dz1, cumsum.matrix.dz1)

    # MacArthur-Horn eqquation
    # LAD is the log of pulses in over pulses out, divided by k times dz
    # k value for LAD equation
    dz <- 1

    LAD.dz1 <- log(pulse.in.dz1 / pulse.out.dz1) * 1 / k * 1 / dz

    rm(pulse.in.dz1, pulse.out.dz1)

    # Remove infinite and NaN values
    LAD.dz1[is.infinite(LAD.dz1)] <- NA
    LAD.dz1[is.nan(LAD.dz1)] <- NA

    # Remove the first 1 meter close to the ground (and the ground too)
    LAD.dz1 <- LAD.dz1[, -c(ncol(LAD.dz1))]

    # Fuel list object
    LAD_VOXELS[["LAD"]] <- LAD.dz1
    LAD_VOXELS[["coordenates"]] <- t.binneds[, c("X", "Y")]

    rm(LAD.dz1, t.binneds)

    return(LAD_VOXELS)
  }

  # l adprofile more prep for leafR calculations

  lad.profile <- function(VOXELS_LAD) {

    t.lad.profile <- apply(VOXELS_LAD$LAD, 2, mean, na.rm = TRUE)

    max_height <- ncol(VOXELS_LAD[[1]]) + .5

    t.lad.profile <- data.frame(height = seq(1.5, max_height), lad = t.lad.profile[length(t.lad.profile):1])

    return(t.lad.profile)

  }


  # leaf area index function
  lai <- function(lad_profile, min = 1, max = 65) {
    lai <- sum(lad_profile$lad[(min):(max)], na.rm = TRUE)
    return(lai)
  }

  # Foliage height diversity function
  FHiD <- function(lad_profile, evenness = FALSE, LAD.threshold = -1) {
    # Applying threshold
    if (LAD.threshold == -1) LAD.threshold <- 1 / length(lad_profile$height)
    lad_profile <- lad_profile[lad_profile$lad >= LAD.threshold, ]

    lad_profile$lad <- lad_profile$lad / 100

    # Calculating FHD
    if (evenness) {
      FHD <- -sum(lad_profile$lad * log(lad_profile$lad)) / log(length(lad_profile$height))
    } else {
      FHD <- -sum(lad_profile$lad * log(lad_profile$lad))
    }

    return(FHD)
  }

  # Gini-Simpson foliage function
  GS <- function(lad_profile, evenness = FALSE, LAD.threshold = -1) {
    # applying threshold
    if (LAD.threshold == -1) LAD.threshold <- 1 / length(lad_profile$height)
    lad_profile <- lad_profile[lad_profile$lad >= LAD.threshold, ]

    lad_profile$lad <- lad_profile$lad / 100

    # Calculating FHD
    if (evenness) {
      GS <- (1 - sum(lad_profile$lad^2)) / (1 - (1 / length(lad_profile$height)))
    } else {
      GS <- 1 - sum(lad_profile$lad^2)
    }

    return(GS)

  }

  # Leaf area height volume calculation function
  LAHiV <- function(lad_profile, LAI.weighting = FALSE, height.weighting = FALSE) {
    # LAI.weighting
    if (LAI.weighting) {
      LAHV <- sum(lad_profile$height * lad_profile$lad) / sum(lad_profile$lad)
    } else {
      LAHV <- sum(lad_profile$height * lad_profile$lad)
    } # end if else

    # height.weighting
    if (height.weighting) {
      LAHV <- LAHV / max(lad_profile$height)
    } # enf if

    return(LAHV)

  }

  # Remove the large objects of the last scan and give the memory back to R
  clearScan <- function() {
    rm(list = intersect(scanObjects, ls(globalenv())), envir = globalenv())
    invisible(gc())
  }

  # Highest memory the R process has used so far, in MB (NA where it cannot be read)
  peakMemoryMb <- function() {
    if (file.exists("/proc/self/status")) {
      line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
      return(as.numeric(gsub("[^0-9]", "", line)) / 1024)
    }
    if (.Platform$OS.type == "windows") {
      command <- sprintf("(Get-Process -Id %d).PeakWorkingSet64", Sys.getpid())
      out <- tryCatch(system2("powershell", c("-NoProfile", "-Command", shQuote(command)), stdout = TRUE),
        error = function(e) NA_character_, warning = function(w) NA_character_)
      return(suppressWarnings(as.numeric(out[1])) / 2^20)
    }
    NA_real_
  }

  # Add one row to the run log
  logScan <- function(scan, status, secs, message = "") {
    row <- data.frame(scan = scan, status = status, secs = round(secs, 1), peak_mb = round(peakMemoryMb()),
      message = substr(gsub("[\r\n]+", " ", message), 1, 500), script = script_name,
      package = as.character(packageVersion("IntELiMon")), seed = seed, noise_filter = noiseFilter,
      stringsAsFactors = FALSE)
    write.table(row, logFile, sep = ",", row.names = FALSE, col.names = !file.exists(logFile), append = file.exists(logFile),
      qmethod = "double")
  }
}
#######################################################################################################################

# =================Use Functions======================================================================

#######################################################################################################################

# Start the for loop
for (file in files)
{
  # Remove the suffix to rename the files
  filename <-  substring(file, 0, characters)

  if (skipFinished && file.exists(file.path(outDir, "metrics", paste0(filename, "_metrics.csv")))) {
    message(filename, ": already processed, skipped")
    nSkipped <- nSkipped + 1L
    next
  }
  message(filename, ": processing")
  clearScan()
  scanStart <- Sys.time()
  set.seed(seed)

  # A scan that fails is logged and the next one is processed
  failure <- tryCatch(
    {
      # Convert PTX to LAS and clip to radius
      ptxToLas(file.path(inDir, file), tempPath, lhead, clipRadius)
      # arbor reads only this LAS, so it can start now and run beside the steps that follow
      arborJob <- NULL
      if (backgroundArbor) arborJob <- callr::r_bg(function(f) IntELiMon::tls_arbor_trees(f), args = list(tempPath))

      # Classify and normalize point cloud

      # Prep TLS Data for segmentation and metric calculation
      las <- readLAS(tempPath)
      mycsf <- csf(TRUE, 0.5, .25, time_step = .65)
      lasCls <- classify_ground(las, mycsf)
      dtm <- rasterize_terrain(lasCls, res = .25, pkg = "terra")
      writeRaster(dtm, filename = file.path(outDir, "dtm", paste0(filename, "_dtm.tif")), overwrite = TRUE)
      if (writeLasFiles) writeLAS(las, file.path(outDir, "las", paste0(filename, ".las")))
      rm(las)
      invisible(gc())

      # arbor's trees from the same cloud, while little else is held. Only its points and trees are kept
      if (stemInventory && !backgroundArbor) arborScan <- tls_arbor_trees(tempPath)
      invisible(gc())

      # Count pulses and returns of the spherical voxels from the PTX file, and calculate the 1.2.1 spherical metrics. These
      # need only the PTX and the DTM, and take most memory, so they are done while little else is held
      counts <- ptx_counts(file.path(inDir, file), agg_factor = agg_factor, bin_res = binRes, max_range = binMax)
      per_gap <- data.frame(per_gap = counts$per_gap)
      sph_summary <- legacy_sphere_metrics(counts, dtm, clip_radius = clipRadius, spacing = spacing)
      # Corrected spherical voxel metrics (sv_*) and ray length by polar angle (pl_*)
      sv_vox <- sphere_voxels(counts, dtm, clip_radius = clipRadius)
      sv_summary <- summarize_voxels(sv_vox)
      if (writeVoxels) write_voxels(sv_vox, file.path(outDir, "voxels", paste0(filename, ".csv.gz")))
      pl_summary <- pulse_length_metrics(counts)
      rm(counts, sv_vox)
      invisible(gc())

      # calculate fractal dimension using box count method
      vcount <- tls_voxel_counts(lasCls, boxLengths, threads)
      dimension <- lm(log10(vcount) ~ log10(1 / (boxVolumes)))
      fDim <- as.numeric(dimension$coefficients[2])
      fInt <- as.numeric(dimension$coefficients[1])
      dimensioanlity <- data.frame(fDim, fInt)

      # Remove noise points, then normalize heights
      lasCls <- nn_filter(lasCls, d = 0.05, n = 2, adaptive = (noiseFilter == "adaptive"), threads = threads)
      if (stemInventory) {
        if (backgroundArbor) {
          arborJob$wait()
          arborScan <- arborJob$get_result()
          arborJob <- NULL
        }
        # arbor's tree id goes in PointSourceID and its wood flag in UserData, which nothing else here reads
        arborLabels <- tls_arbor_labels(lasCls, arborScan$points, threads = threads)
        lasCls@data$PointSourceID <- arborLabels$tree
        lasCls@data$UserData <- as.integer(arborLabels$wood)
        rm(arborLabels)
        arborScan$points <- NULL
      }
      las_norm <- normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE)
      las_norm <- filter_poi(las_norm, Z >= 0L)
      thin <- tls_voxel_sample(las_norm, 0.02)

      # Calculate metrics by height bin
      metricsOut <- heightBinMetrics(las_norm, circleRad = clipRadius, b1, b2, b3, b4, bMax, filename, script_name)
      metricsOut <- bind_cols(metricsOut, dimensioanlity)

      # Use spherical voxels to characterize areas of gaps and occlusions.
      metricsOut <- bind_cols(metricsOut, per_gap)
      metricsOut <- bind_cols(metricsOut, sph_summary)
      metricsOut <- bind_cols(metricsOut, sv_summary, pl_summary)

      # Create metrics of voxelized point cloud
      voxmetrics <- toMetrics(thin, "vox_")
      metricsOut <- bind_cols(metricsOut, voxmetrics)

      # Create Canopy Height Model
      chm <- rasterize_canopy(thin, res = .5, p2r(0.7))
      chmNa_count <- sum(is.na(values(chm)))
      chmScanarea <- 3600 - chmNa_count
      writeRaster(chm, filename = file.path(outDir, "chm", paste0(filename, "_chm.tif")), overwrite = TRUE)

      # Tree Segmentation
      Stems <- tls_point_metrics(thin, 25, c("Verticality", "Eigentropy"), threads)

      tlsfilter <- filter_poi(Stems, Verticality > 80, Verticality < 95)
      tlsfilter <- filter_poi(tlsfilter, Eigentropy < .03)
      map <- tls_tree_map(tlsfilter, min_h = 2, max_h = 4, min_votes = 1)
      rm(Stems, tlsfilter)
      invisible(gc())

      # Classify stem points only if trees were found in "map". Otherwise, create a blank tree inventory and add a "Stem"
      # attribute
      inv_span <- NULL
      if (object.size(map) > 20000L) {
        las_norm <- tls_tree_points(las_norm, map, threads = threads)

        las_norm <- tls_stem_points(las_norm, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1, threads = threads)

        # get dbh and height. The inventory is made twice from the same random draws: once as in 1.2.1, and once with the span
        # rule, which replaces the fit of a stem seen from one side only with its visible width
        seed_state <- get(".Random.seed", envir = globalenv())
        inv <- tls_inventory(las_norm)
        assign(".Random.seed", seed_state, envir = globalenv())
        inv_span <- tls_inventory(las_norm, span_rule = TRUE, min_points = 10L, merged_stems = TRUE)

        inv <- mutate(inv, DBH = (inv$Radius * 39.37) * 2)
        inv <- mutate(inv, BasalA = (DBH * DBH) * 0.005454)
      } else {
        inv  <- data.frame(TreeID = c(0L),
          X = c(0L),
          Y = c(0L),
          Radius = c(0L),
          Error = c(0L),
          H = c(0L),
          h_radius = c(0L),
          BasalA = c(0L),
          DBH = c(0L))

        las_norm <- add_lasattribute(las_norm, 0, "Stem", "tree stem point")
      }

      if (max(thin$Z) > 2L) {
        ladVox <- ladVoxels(thin)
        ladPro <- lad.profile(ladVox)
        LAI <- lai(ladPro)
        ULAI <- lai(ladPro, min = 1, max = 3)
        MLAI <- lai(ladPro, min = 3, max = 9)
        OLAI <- lai(ladPro, min = 9, max = binMax)
        FHD <- FHiD(ladPro)
        GiSimp <- GS(ladPro)
        LAHV <-  LAHiV(ladPro, LAI.weighting = TRUE, height.weighting = TRUE)
      } else {
        LAI <- c(0L)
        ULAI <- c(0L)
        MLAI <- c(0L)
        OLAI <- c(0L)
        FHD <- c(0L)
        GiSimp <- c(0L)
        LAHV <- c(0L)
      }

      # Fuel bed depth from the point cloud, with the stems left out
      fbd <- fuel_bed_depth(las_norm, inv, cap = fuelBedCap)

      ground <- filter_poi(lasCls, Classification == 2L)
      rm(lasCls, thin)
      invisible(gc())
      dtmn <- tls_voxel_sample(ground, 1)
      dtm2 <- rasterize_density(dtmn, res = 1)
      unoccl <- values(dtm2)
      NAs <- sum(unoccl == 0)
      nonocarea <- 900 - NAs

      # The combined stem inventory: TreeLS stems, plus arbor's trees they missed (none with stemInventory off), with the
      # guarded diameter. A stem of 10 cm or more is a tree; every other stem is a sapling and has no diameter
      stemMetrics <- data.frame(stems_n = 0L, stems_mature = 0L, stems_sapling = 0L, TBA_stems = 0, Basalarea_stems = 0,
        MDBH_stems = 0)
      if (stemInventory) {
        stemInv <- tls_stem_inventory(las_norm, inv_span, arborScan$trees, seed = seed)
        stemMap <- stemInv$stems
        if (refitDbh) {
          # Only the points between 1 and 2.6 m, thinned to 1.5 cm, are kept for the fits
          refitLas <- tls_voxel_sample(filter_poi(las_norm, Z >= 1, Z <= 2.6), 0.015)
          stemMap <- tls_refit_dbh(tls_stem_refit(refitLas, stemMap))
          rm(refitLas)
        }
      } else {
        stemMap <- tls_combine_stems(inv_span, NULL,
          data.frame(treeID = integer(), x = numeric(), y = numeric(), H = numeric(), dbh_cm = numeric()))
      }
      # The inventory table: the 1.2.1 fields, then Class, Source, Counts_in and Flag
      invOut <- tls_inventory_table(stemMap)

      # fuel ecology tree metrics, from the trees only. Saplings are counted in stems_sapling and have no basal area
      treeRows <- invOut[invOut$Class == "tree", ]
      TBA <- sum(treeRows$BasalA)
      Basalarea <- TBA / (0.000247105 * nonocarea)
      MeanTH <- if (nrow(treeRows)) mean(treeRows$H) else 0
      MDBH <- if (nrow(treeRows)) mean(treeRows$DBH) else 0
      TreesN <- nrow(treeRows)
      MaxTH <- if (nrow(treeRows)) max(treeRows$H) else 0
      SDHT <- sd(treeRows$H)
      area_acres <- nonocarea / 4046.86
      StemsPacre <- TreesN / area_acres

      if (stemInventory) {
        # Basal area from the mature stems only, in the units of TBA
        matureDbh <- stemMap$DBH_cm[stemMap$Mature == "Y"] / 2.54
        TBA_stems <- sum((matureDbh * matureDbh) * 0.005454)
        stemMetrics <- data.frame(stems_n = nrow(stemMap), stems_mature = length(matureDbh),
          stems_sapling = sum(stemMap$Mature == "N"), TBA_stems = TBA_stems,
          Basalarea_stems = TBA_stems / (0.000247105 * nonocarea),
          MDBH_stems = if (length(matureDbh)) mean(matureDbh) else 0)
        if (writeLasFiles && writeClassifiedLas) {
          # Stem classes on the cloud for the file only: the classification is put back for the fuel steps below
          classes0 <- las_norm@data$Classification
          p <- stemInv$points
          descriptions <- c(treels_id = "TreeLS stem tree id", arbor_id = "arbor wood tree id",
            hybrid_id = "arbor+TreeLS fit tree id", stem_id = "combined stem map id", stem_source = "1 TreeLS, 2 arbor",
            stem_mature = "1 if DBH 10 cm or more")
          for (f in names(descriptions)) las_norm <- add_lasattribute(las_norm, p[[f]], f, descriptions[[f]])
          has <- p$stem_id > 0L & classes0 != 2L
          las_norm@data$Classification <- ifelse(has, ifelse(p$stem_mature == 1L, 20L, 21L), classes0)
          writeLAS(las_norm, file.path(outDir, "las", paste0(filename, "_stems.las")))
          las_norm@data$Classification <- classes0
          for (f in names(descriptions)) las_norm <- remove_lasattribute(las_norm, f)
          rm(classes0, p, has, descriptions)
        }
        rm(stemInv)
        arborScan <- NULL
        invisible(gc())
      }

      # The same stem metrics with the span rule
      if (is.null(inv_span)) inv_span <- inv
      span_dbh <- inv_span$Radius * 39.37 * 2
      TBA_span <- sum((span_dbh * span_dbh) * 0.005454)
      Basalarea_span <- TBA_span / (0.000247105 * nonocarea)
      MDBH_span <- mean(span_dbh)
      n_span_rule <- sum(inv_span$SpanRule %in% TRUE)

      # extract stem points and create a point cloud of non-stem points
      las_norm@data[Stem == TRUE, Classification := 20]
      justfuels <- filter_poi(las_norm, Classification < 18)
      rm(las_norm)
      invisible(gc())

      # calculate corrected volume metrics at 2cm scale (m for micro voxel)
      mVolvox <- tls_voxel_sample(justfuels, 0.02)
      mGCvol <- length(filter_poi(mVolvox, Z > 0 & Z <= 1)$Z) / nonocarea
      mUSvol <- length(filter_poi(mVolvox, Z > 1 & Z <= 3)$Z) / nonocarea
      mMSvol <- length(filter_poi(mVolvox, Z > 3 & Z <= 9)$Z) / nonocarea
      mOSvol <- length(filter_poi(mVolvox, Z > 9 & Z <= bMax)$Z) / nonocarea
      rm(mVolvox)
      invisible(gc())

      # calculate corrected volume metrics at 10cm scale
      thin2 <- tls_voxel_sample(justfuels, 0.1)
      GCvol <- length(filter_poi(thin2, Z > 0 & Z <= 1)$Z) / 1000 / nonocarea
      USvol <- length(filter_poi(thin2, Z > 1 & Z <= 3)$Z) / 1000 / nonocarea
      MSvol <- length(filter_poi(thin2, Z > 3 & Z <= 9)$Z) / 1000 / nonocarea
      OSvol <- length(filter_poi(thin2, Z > 9 & Z <= bMax)$Z) / 1000 / nonocarea

      treefuels <- filter_poi(thin2, Z > 1L)
      CBH <- quantile(treefuels$Z, 0.25)
      chm[chm < CBH] <- 0
      chm[chm > CBH] <- 1
      cover <- sum(values(chm), na.rm = TRUE)
      canopyCover <- cover / chmScanarea

      fem <- data.frame(
        TBA, Basalarea, MeanTH, MDBH, TreesN, MaxTH, SDHT, nonocarea, StemsPacre, CBH, LAI, ULAI, MLAI, OLAI, FHD, GiSimp, LAHV,
        mGCvol, mUSvol, mMSvol, mOSvol, GCvol, USvol, MSvol, OSvol, canopyCover
      )
      metricsOut <- bind_cols(metricsOut, fem)
      metricsOut <- bind_cols(metricsOut, data.frame(TBA_span, Basalarea_span, MDBH_span, n_span_rule), fbd)
      if (stemInventory) metricsOut <- bind_cols(metricsOut, stemMetrics)

      write.csv(invOut, file.path(outDir, "Inventory", paste0(filename, "_inv.csv")))

      # Height Segmentation
      veght0to3m <- filter_poi(justfuels, Z > 0L, Z < 3L)
      rm(justfuels, thin2)
      invisible(gc())
      fuelmetrics <- toMetrics(veght0to3m, "fuel0_3")
      metricsOut <- bind_cols(metricsOut, fuelmetrics)

      # Call the nearest neighbor metrics remove missed tree points
      fuelMetricNames <- c("Linearity", "Planarity", "ZRange", "Verticality", "EigenRatio2d")
      veght0to3m <- tls_point_metrics(veght0to3m, 25, fuelMetricNames, threads)
      veght0to3m <- filter_poi(veght0to3m, Verticality < 80)
      veght0to3m <- filter_poi(veght0to3m, ZRange < 0.3)

      # Run algorithm to classify shrubs
      vegrast <- grid_canopy(veght0to3m, res = .5, p2r(0.2))
      ker <- matrix(1, 3, 3)
      vegrast <- raster::focal(vegrast, w = ker, fun = mean, na.rm = TRUE)
      ttops <- find_trees(vegrast, lmf(3, hmin = 1.3, shape = c("circular")))

      # run conditional handling function(try()) to ignore errors if there are no shrubs detected with the algorithm
      veght2 <- try(segment_trees(veght0to3m, silva2016(vegrast, ttops)))
      veght2@data[treeID < 200, Classification := 21]
      shrubs <- filter_poi(veght2, Z > 0L, Classification == 21L)
      shrubmetrics <- toMetrics(shrubs, "shrubs_")
      metricsOut <- bind_cols(metricsOut, shrubmetrics)

      if
      (shrubmetrics$shrubs_l1_cnt > 100L) {
        shrublist <- crown_metrics(shrubs, func = .stdtreemetrics, geom = "convex")
        # each row is one shrub and its attributes describe that whole shrub, so they are constant over its geometry
        sf::st_agr(shrublist) <- "constant"
        stlocdf <- st_centroid(shrublist)
        STLOC <- data.frame(st_coordinates(stlocdf[, 1]))
        shrubim <- st_drop_geometry(stlocdf)
        shrubinv <- cbind(shrubim, STLOC)
        shrubArea <- sum(shrublist$convhull_area)
        scaledShrubArea <- shrubArea / (0.000247105 * nonocarea)
        MeanSH <- mean(shrublist$Z)
        MeanSA <- mean(shrublist$convhull_area)
        ShrubsN <- length(shrublist$treeID)
        MaxSH <- max(shrublist$Z)
        SDSHT <- sd(shrublist$Z)
        shdist <- st_distance(shrublist)
        MeanSD <- mean(shdist)
        MaxSD <- max(shdist)
        MinSD <- min(shdist)
        SDSD <- sd(shdist)
        shm <- grid_canopy(shrubs, res = 1, p2r(0.7))
        terra::writeRaster(shm, filename = file.path(outDir, "Fuels", paste0(filename, ".tif")), overwrite = TRUE)
      } else {
        ShrubsN <- c(0L)
        shrubArea <- c(0L)
        scaledShrubArea <- c(0L)
        MeanSH <- c(0L)
        MeanSA <- c(0L)
        MaxSH <- c(0L)
        SDSHT <- c(0L)
        MeanSD <- c(0L)
        MaxSD <- c(0L)
        MinSD <- c(0L)
        SDSD <- c(0L)
        shrubinv  <- data.frame(treeID = c(0L),
          Z = c(0L),
          npoints = c(0L),
          convhull_area = c(0L),
          X = c(0L),
          Y = c(0L))
        extrast <- ext(-15, 15, -15, 15)
        res <- 1
        shm <- rast(extent = extrast, resolution = res)
        values(shm) <- NA
        terra::writeRaster(shm, filename = file.path(outDir, "Fuels", paste0(filename, ".tif")), overwrite = TRUE)

      }

      write.csv(shrubinv, file.path(outDir, "Shrubs", paste0(filename, ".csv")))
      SFM <- data.frame(ShrubsN, shrubArea, scaledShrubArea, MeanSH, MeanSA, MaxSH, SDSHT, MeanSD, MaxSD, MinSD, SDSD)
      metricsOut <- bind_cols(metricsOut, SFM)

      # Fine Fuels Layer
      fuelht <- filter_poi(veght2, Z > 0L, Classification < 21L, Z < 3L)
      finemetrics <- toMetrics(fuelht, "fine_")
      metricsOut <- bind_cols(metricsOut, finemetrics)

      # Filter 1-10hr fuels
      lin2 <- filter_poi(fuelht, Linearity > 0.8)
      hr0_10_metrics <- toMetrics(lin2, "hr0_10_")
      metricsOut <- bind_cols(metricsOut, hr0_10_metrics)

      # Filter 100-1000hr fuels
      CWD <- filter_poi(fuelht, Linearity < 0.5)
      CWD <- filter_poi(CWD, Planarity > 0.47)
      CWD <- filter_poi(CWD, EigenRatio2d < 0.4)
      CWD <- filter_poi(CWD, Verticality < 68)
      CWD <- nn_filter(CWD, d = 0.05, n = 15, threads = threads)
      hr100_1000_metrics <- toMetrics(CWD, "hr100_1000_")
      metricsOut <- bind_cols(metricsOut, hr100_1000_metrics)

      # Replace NAs with 0 and write out final table
      metricsOut <- replace(metricsOut, is.na(metricsOut), 0)
      write.csv(metricsOut, file.path(outDir, "metrics", paste0(filename, "_metrics.csv")))

      NULL
    },
    error = function(e) e)

  if (inherits(failure, "error")) {
    if (exists("arborJob", inherits = FALSE) && !is.null(arborJob)) arborJob$kill()
    message(filename, ": FAILED, ", conditionMessage(failure))
    logScan(filename, "failed", difftime(Sys.time(), scanStart, units = "secs"), conditionMessage(failure))
    nFailed <- nFailed + 1L
  } else {
    logScan(filename, "done", difftime(Sys.time(), scanStart, units = "secs"))
    nDone <- nDone + 1L
  }
  clearScan()
}

# Summary of the run
unlink(tempPath)
message(sprintf("%d scan(s) processed, %d failed, %d skipped. Log: %s", nDone, nFailed, nSkipped, logFile))
if (nFailed > 0 && !interactive()) quit(save = "no", status = 1)
