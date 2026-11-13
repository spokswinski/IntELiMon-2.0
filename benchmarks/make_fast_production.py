"""Writes two scripts from the production IntELiMon 1.2.1 script, by substitutions that must each match exactly as many times as
expected, so the rest of the script stays production's own code:

  reference   production, plus set.seed(1) at the start of each scan (production's RANSAC circle fit is unseeded, so its own
              inventory changes between runs) and a line recording each scan's time and process peak memory
  fast        the reference, with every heavy step swapped for a version that gives the same output: IntELiMon's TreeLS port, its
              legacy spherical voxels, grid noise filter and parallel box counts, and leaner PTX to LAS and height bin
              metrics. Large point clouds are also dropped after their last use, which lowers the peak memory.

  full        optional, with a fourth output path: the fast script plus everything planned for the next release, with the new metrics
              added after the legacy ones: the corrected spherical voxel metrics (sv_*), ray lengths by polar angle (pl_*), fuel bed
              depth (fbd_*) and the stem metrics with the span rule (TBA_span, Basalarea_span, MDBH_span, n_span_rule). The noise
              filter stays production's fixed 5 cm, so every legacy column is as in 1.2.1; setting noise_filter <- "adaptive" at the
              top of the script switches to the range-adaptive filter (see docs/v2_estimates.md for what that changes). Each new
              step's time goes to outDir/timing2.

  dual        optional, with a fifth output path (measured for docs/v2_estimates.md, not the planned release): the legacy columns are computed exactly as in the fast script (fixed 5 cm noise
              filter), so models fitted on them see the same inputs, and a second pass with the range-adaptive filter makes only the
              new columns that depend on the cloud: the fuel bed depth and the stem metrics with the span rule.

Usage: python benchmarks/make_fast_production.py <IntELiMon_1_2_1.R> <reference_out.R> <fast_out.R> [<full_out.R> [<dual_out.R>]]
"""
import re
import sys

src_path, ref_path, fast_path = sys.argv[1:4]
full_path = sys.argv[4] if len(sys.argv) > 4 else None
dual_path = sys.argv[5] if len(sys.argv) > 5 else None
src = open(src_path, encoding="utf-8").read()


def sub(text, old, new, count=1, regex=False):
    found = len(re.findall(old, text)) if regex else text.count(old)
    if found != count:
        sys.exit(f"expected {count} match(es), found {found}: {old[:80]!r}")
    return re.sub(old, new, text) if regex else text.replace(old, new)


# --- harness, in both scripts
ref = sub(src, "    inputPtx <- file\n", "    inputPtx <- file\n    set.seed(1)\n    scan_start <- Sys.time()\n")
ref = sub(ref, '    write.csv(metricsOut, file.path(outDir, "metrics", paste0(filename, "_metrics.csv")))\n',
          '    write.csv(metricsOut, file.path(outDir, "metrics", paste0(filename, "_metrics.csv")))\n'
          '    peak_cmd <- sprintf("(Get-Process -Id %d).PeakWorkingSet64", Sys.getpid())\n'
          '    peak_mb <- as.numeric(system2("powershell", c("-NoProfile", "-Command", shQuote(peak_cmd)), stdout = TRUE)) / 2^20\n'
          '    dir.create(file.path(outDir, "timing"), showWarnings = FALSE)\n'
          '    write.csv(data.frame(scan = filename, secs = as.numeric(difftime(Sys.time(), scan_start, units = "secs")), peak_mb = peak_mb),\n'
          '              file.path(outDir, "timing", paste0(filename, ".csv")), row.names = FALSE)\n')

# --- fast
fast = sub(ref, "  library(TreeLS)# required\n", "  library(IntELiMon)# replaces TreeLS\n")

overrides = r'''
  # ---- Faster versions with the same output (benchmarks/legacy_speedups.R checks each against the definitions above)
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

  # IntELiMon's own parallel steps give the same result on any number of threads, so they take every logical core. lidR keeps
  # its own thread setting, as in production.
  nn_threads <- parallel::detectCores()
  nnFilter2 = function(las, d = 0.05, n = 2){
    filter_poi(las, IntELiMon:::nn_keep(las@data$X, las@data$Y, las@data$Z, n, d, nn_threads))
  }
  nnFilter3 = function(las, d = 0.05, n = 15){
    filter_poi(las, IntELiMon:::nn_keep(las@data$X, las@data$Y, las@data$Z, n, d, nn_threads))
  }

  boxcount <- function(las, lengths) {
    IntELiMon:::.tls_voxel_counts(las@data$X, las@data$Y, las@data$Z, lengths, nn_threads)
  }

  heightBinMetrics = function(la, circleRad, b1, b2, b3, b4, bMax){
    # clip_circle(la, 0, 0, circleRad) keeps the points passing this test; only their columns are taken, not a copy of the cloud
    d <- la@data
    inside <- which((d$X - 0)^2 + (d$Y - 0)^2 <= circleRad^2)
    cls <- d$Classification[inside]
    Z <- d$Z[inside]; R <- as.double(d$R[inside]); G <- as.double(d$G[inside]); B <- as.double(d$B[inside])
    rm(d, inside)
    ground_cnt <- sum(cls == 2)
    ng <- cls != 2
    not_ground_cnt <- sum(ng)
    # Production tests object.size(lng) > 20000 on the non-ground cloud. Its X column alone passes that with over 2500 points;
    # below that the cloud is built and measured as production does.
    large <- not_ground_cnt > 2500
    if (!large) {
      laClip <- clip_circle(la, 0, 0, circleRad)
      large <- object.size(filter_poi(laClip, Classification != 2)) > 20000L
    }
    per_ground <- (ground_cnt / (not_ground_cnt + ground_cnt)) * 100
    tgi <- function(r, g, b) mean(((670 - 480) * (r - g)) - ((670 - 550) * (r - b)) / 2, na.rm = TRUE) / (2^15)
    vari <- function(r, g, b) mean((g - r) / (g + r - b + 0.0001))
    bands <- list(l1 = c(0, b1), l2 = c(b1, b2), l3 = c(b2, b3), l4 = c(b3, b4), l5 = c(b4, bMax), GC = c(0, 1), US = c(1, 3),
                  MS = c(3, 9), OS = c(9, bMax))
    out <- list(filename, script_name, ground_cnt, not_ground_cnt, per_ground)
    if (large) {
      # the non-ground points' columns, taken once
      Z <- Z[ng]; R <- R[ng]; G <- G[ng]; B <- B[ng]
      out <- c(out, tgi(R, G, B), vari(R, G, B))
      for (b in names(bands)) {
        i <- which(Z > bands[[b]][1] & Z <= bands[[b]][2])
        z <- Z[i]; r <- R[i]; g <- G[i]; bl <- B[i]
        out <- c(out, length(z), (length(z) / not_ground_cnt) * 100, mean(z), median(z), sd(z), tgi(r, g, bl), vari(r, g, bl),
                 skewness(z), kurtosis(z))
      }
      std <- stdmetrics_z(Z)  # what cloud_metrics(lng, .stdmetrics_z) evaluates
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
    nm <- c("filename", "script_name", "ground_cnt", "not_ground_cnt", "per_ground", "ng_tgi", "ng_vari",
            as.vector(t(outer(names(bands), c("cnt", "per", "mean", "median", "std", "tgi", "vari", "skew", "kurt"), paste, sep = "_"))))
    names(out) <- nm
    all_metrics <- base::as.data.frame(do.call(cbind, c(out, list(do.call("cbind", std)))))
    all_metrics <- all_metrics[, !(names(all_metrics) %in% "zentropy")]
    names(all_metrics) <- paste0("h_", names(all_metrics))
    all_metrics
  }

'''
fast = sub(fast, "  # Start the for loop\n", overrides + "  # Start the for loop\n")

fast = sub(fast, "las_norm = tlsNormalize2(lasCls,dtm, min_res = 0.5, keep_ground = T)",
           "las_norm = normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE)")
fast = sub(fast, r"tlsSample\((\w+), smp\.voxelize\(([\d.]+)\)\)", r"tls_voxel_sample(\1, \2)", count=4, regex=True)

sphere_old = re.search(r"    dat <- fread\(file\.path\(inDir, inputPtx\), skip = 10, header = FALSE\)\n.*?"
                       r"    sph_summary <- summarizeSpheres\(prop_out, dtm, radii, spacing, clipRadius, h1, h2, h3, h4, binMax\)\n",
                       fast, re.S)
if not sphere_old:
    sys.exit("spherical voxel block not found")
# The spherical voxel metrics need only the PTX and the DTM, and their nearest-point search takes over 1 GB, so they are computed
# early (sphere_early, placed below once the raw cloud is dropped), when little else is in memory, and joined here
fast = fast.replace(sphere_old.group(0), "    metricsOut <- bind_cols(metricsOut, per_gap)\n")
sphere_early = ("    counts <- ptx_counts(file.path(inDir, inputPtx))\n"
                "    per_gap <- data.frame(per_gap = counts$per_gap)\n"
                "    sph_summary <- legacy_sphere_metrics(counts, dtm)\n"
                "    rm(counts); invisible(gc())\n")

# --- large clouds dropped after their last use; nothing below reads them again (checked by the loop over names further down)
drops = [
    ('    writeLAS(las, file.path(outDir, "las", paste0(filename, ".las")))\n', "las"),
    ("    map = tls_tree_map(tlsfilter, min_h = 2, max_h = 4, min_votes = 1)\n", "Stems, tlsfilter"),
    ("    ground<- filter_poi(lasCls, Classification== 2L)\n", "lasCls, thin"),
    ("    justfuels<- filter_poi(las_norm, Classification < 18)\n", "las_norm"),
    ("      mOSvol<- length(filter_poi(mVolvox, Z > 9 & Z <= bMax)$Z)/nonocarea\n", "mVolvox"),
    ("    veght0to3m <- filter_poi(justfuels, Z > 0L, Z < 3L)\n", "justfuels, thin2"),
]

fast = sub(fast, "all_metrics = fastPointMetrics.available()", "all_metrics = IntELiMon:::TLS_POINT_METRICS")
fast = sub(fast, "fastPointMetrics(thin, ptm.knn(25), my_metrics)", "tls_point_metrics(thin, 25, my_metrics, nn_threads)")
fast = sub(fast, "fastPointMetrics(veght0to3m, ptm.knn(25), my_metrics2)",
           "tls_point_metrics(veght0to3m, 25, my_metrics2, nn_threads)")
fast = sub(fast, "treeMap(tlsfilter, map.hough(min_h = 2, max_h= 4, min_votes = 1), merge = 0)",
           "tls_tree_map(tlsfilter, min_h = 2, max_h = 4, min_votes = 1)")
fast = sub(fast, "treePoints(las_norm, map, trp.crop())", "tls_tree_points(las_norm, map, threads = nn_threads)")
fast = sub(fast, r"stemPoints\(las_norm, stm\.hough\(\s*h_step = 0\.2,\s*h_base = c\(0\.05, 2\.05\),\s*min_votes = 1\s*\)\)",
           "tls_stem_points(las_norm, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1, threads = nn_threads)", regex=True)
fast = sub(fast, "tlsInventory(las_norm, d_method = shapeFit(shape = 'circle', algorithm = 'ransac'))", "tls_inventory(las_norm)")

for anchor, names in drops:
    fast = sub(fast, anchor, anchor + f"    rm({names}); invisible(gc())\n")
    for name in names.split(", "):
        after = fast[fast.index(anchor) + len(anchor):].split("\n", 1)[1]
        used = [l for l in after.splitlines() if re.search(rf"(?<![\w.]){name}(?![\w.])", l.split("#")[0])]
        if used:
            sys.exit(f"{name} is still used after it is dropped: {used[0].strip()[:90]}")

fast = sub(fast, "    rm(las); invisible(gc())\n", "    rm(las); invisible(gc())\n" + sphere_early)

for name in ("tlsSample", "fastPointMetrics(", "treeMap(", "treePoints(", "stemPoints(", "tlsInventory(", "tlsNormalize2(", "getDist(dat)"):
    left = [l for l in fast.splitlines() if name in l and not l.strip().startswith("#")]
    left = [l for l in left if "<- function" not in l and "= function" not in l]
    if name == "tlsSample":
        left = [l for l in left if "voxel_size" not in l]
    if left:
        print("note: still calls", name, "in", len(left), "line(s), e.g.", left[0].strip()[:90])

if full_path:
    full = fast
    full = sub(full, """  nnFilter2 = function(las, d = 0.05, n = 2){
    filter_poi(las, IntELiMon:::nn_keep(las@data$X, las@data$Y, las@data$Z, n, d, nn_threads))
  }
""", """  noise_filter <- "fixed"  # "adaptive": the threshold follows the laser footprint with range (IntELiMon::noise_threshold)
  nnFilter2 = function(las, d = 0.05, n = 2){
    x <- las@data$X; y <- las@data$Y; z <- las@data$Z
    limit <- if (noise_filter == "adaptive") IntELiMon::noise_threshold(sqrt(x^2 + y^2 + z^2), d_ref = d) else d
    filter_poi(las, IntELiMon:::nn_keep(x, y, z, n, limit, nn_threads))
  }
""")
    full = sub(full, "    sph_summary <- legacy_sphere_metrics(counts, dtm)\n    rm(counts); invisible(gc())\n",
               "    sph_summary <- legacy_sphere_metrics(counts, dtm)\n"
               "    t_sv <- system.time({ sv_vox <- sphere_voxels(counts, dtm); sv_summary <- summarize_voxels(sv_vox) })[['elapsed']]\n"
               "    t_pl <- system.time(pl_summary <- pulse_length_metrics(counts))[['elapsed']]\n"
               "    rm(counts, sv_vox); invisible(gc())\n")
    full = sub(full, "    metricsOut <- bind_cols(metricsOut, sph_summary)\n",
               "    metricsOut <- bind_cols(metricsOut, sph_summary)\n    metricsOut <- bind_cols(metricsOut, sv_summary, pl_summary)\n")
    full = sub(full, "    if (object.size(map) > 20000L)\n", "    inv_span <- NULL; t_span <- 0\n    if (object.size(map) > 20000L)\n")
    full = sub(full, "inv = tls_inventory(las_norm)\n",
               "seed_state <- get('.Random.seed', envir = globalenv())\n"
               "      inv = tls_inventory(las_norm)\n"
               "      assign('.Random.seed', seed_state, envir = globalenv())  # same draws, so the reported fits are the same\n"
               "      t_span <- system.time(inv_span <- tls_inventory(las_norm, span_rule = TRUE))[['elapsed']]\n")
    full = sub(full, "    ground<- filter_poi(lasCls, Classification== 2L)\n",
               "    t_fbd <- system.time(fbd <- fuel_bed_depth(las_norm, inv))[['elapsed']]\n"
               "    ground<- filter_poi(lasCls, Classification== 2L)\n")
    full = sub(full, "    StemsPacre<- TreesN / area_acres\n",
               "    StemsPacre<- TreesN / area_acres\n"
               "    if (is.null(inv_span)) inv_span <- inv\n"
               "    span_dbh <- inv_span$Radius * 39.37 * 2\n"
               "    TBA_span <- sum((span_dbh * span_dbh) * 0.005454)\n"
               "    Basalarea_span <- TBA_span / (0.000247105 * nonocarea)\n"
               "    MDBH_span <- mean(span_dbh)\n"
               "    n_span_rule <- sum(inv_span$SpanRule %in% TRUE)\n")
    full = sub(full, "    metricsOut <- bind_cols(metricsOut, fem)\n",
               "    metricsOut <- bind_cols(metricsOut, fem)\n"
               "    metricsOut <- bind_cols(metricsOut, data.frame(TBA_span, Basalarea_span, MDBH_span, n_span_rule), fbd)\n")
    full = sub(full, '    dir.create(file.path(outDir, "timing"), showWarnings = FALSE)\n',
               '    dir.create(file.path(outDir, "timing"), showWarnings = FALSE)\n'
               '    dir.create(file.path(outDir, "timing2"), showWarnings = FALSE)\n'
               '    write.csv(data.frame(scan = filename, sphere_voxels = t_sv, ray_lengths = t_pl, span_inventory = t_span, fuel_bed = t_fbd),\n'
               '              file.path(outDir, "timing2", paste0(filename, ".csv")), row.names = FALSE)\n')
    open(full_path, "w", encoding="utf-8", newline="\n").write(full)
    print("written", full_path)

if dual_path:
    dual = fast
    dual = sub(dual, "    sph_summary <- legacy_sphere_metrics(counts, dtm)\n    rm(counts); invisible(gc())\n",
               "    sph_summary <- legacy_sphere_metrics(counts, dtm)\n"
               "    t_sv <- system.time({ sv_vox <- sphere_voxels(counts, dtm); sv_summary <- summarize_voxels(sv_vox) })[['elapsed']]\n"
               "    t_pl <- system.time(pl_summary <- pulse_length_metrics(counts))[['elapsed']]\n"
               "    rm(counts, sv_vox); invisible(gc())\n")
    dual = sub(dual, "    metricsOut <- bind_cols(metricsOut, sph_summary)\n",
               "    metricsOut <- bind_cols(metricsOut, sph_summary)\n    metricsOut <- bind_cols(metricsOut, sv_summary, pl_summary)\n")
    second_pass = (
        "    lasRaw <- lasCls\n"
        "    lasCls <- nnFilter2(lasCls)\n"
        "    # Second pass with the range-adaptive noise filter, for the new cloud-dependent columns only. The random number state is\n"
        "    # put back afterwards, so the legacy inventory draws what it would without this pass.\n"
        "    seed_state <- get('.Random.seed', envir = globalenv())\n"
        "    t_pass2 <- system.time({\n"
        "      limit <- IntELiMon::noise_threshold(sqrt(lasRaw@data$X^2 + lasRaw@data$Y^2 + lasRaw@data$Z^2))\n"
        "      ad_las <- filter_poi(lasRaw, IntELiMon:::nn_keep(lasRaw@data$X, lasRaw@data$Y, lasRaw@data$Z, 2L, limit, nn_threads))\n"
        "      rm(lasRaw, limit); invisible(gc())\n"
        "      ad_norm <- filter_poi(normalize_height(ad_las, dtm, na.rm = TRUE, Wdegenerated = FALSE), Z >= 0L)\n"
        "      rm(ad_las)\n"
        "      ad_thin <- tls_voxel_sample(ad_norm, 0.02)\n"
        "      ad_stems <- tls_point_metrics(ad_thin, 25, c(16, 11), nn_threads)\n"
        "      rm(ad_thin)\n"
        "      ad_stems <- filter_poi(ad_stems, Verticality > 80, Verticality < 95)\n"
        "      ad_stems <- filter_poi(ad_stems, Eigentropy < .03)\n"
        "      ad_map <- tls_tree_map(ad_stems, min_h = 2, max_h = 4, min_votes = 1)\n"
        "      rm(ad_stems)\n"
        "      ad_inv <- NULL\n"
        "      if (object.size(ad_map) > 20000L) {\n"
        "        ad_norm <- tls_tree_points(ad_norm, ad_map, threads = nn_threads)\n"
        "        ad_norm <- tls_stem_points(ad_norm, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1, threads = nn_threads)\n"
        "        ad_inv <- tls_inventory(ad_norm, span_rule = TRUE)\n"
        "      }\n"
        "      fbd <- fuel_bed_depth(ad_norm, ad_inv)\n"
        "      rm(ad_norm, ad_map)\n"
        "    })[['elapsed']]\n"
        "    assign('.Random.seed', seed_state, envir = globalenv())\n"
        "    invisible(gc())\n")
    dual = sub(dual, "    lasCls <- nnFilter2(lasCls)\n", second_pass)
    dual = sub(dual, "    StemsPacre<- TreesN / area_acres\n",
               "    StemsPacre<- TreesN / area_acres\n"
               "    span_dbh <- if (is.null(ad_inv)) 0 else ad_inv$Radius * 39.37 * 2\n"
               "    TBA_span <- sum((span_dbh * span_dbh) * 0.005454)\n"
               "    Basalarea_span <- TBA_span / (0.000247105 * nonocarea)\n"
               "    MDBH_span <- mean(span_dbh)\n"
               "    n_span_rule <- if (is.null(ad_inv)) 0L else sum(ad_inv$SpanRule %in% TRUE)\n")
    dual = sub(dual, "    metricsOut <- bind_cols(metricsOut, fem)\n",
               "    metricsOut <- bind_cols(metricsOut, fem)\n"
               "    metricsOut <- bind_cols(metricsOut, data.frame(TBA_span, Basalarea_span, MDBH_span, n_span_rule), fbd)\n")
    dual = sub(dual, '    dir.create(file.path(outDir, "timing"), showWarnings = FALSE)\n',
               '    dir.create(file.path(outDir, "timing"), showWarnings = FALSE)\n'
               '    dir.create(file.path(outDir, "timing2"), showWarnings = FALSE)\n'
               '    write.csv(data.frame(scan = filename, sphere_voxels = t_sv, ray_lengths = t_pl, span_inventory = t_pass2,\n'
               '                         fuel_bed = 0), file.path(outDir, "timing2", paste0(filename, ".csv")), row.names = FALSE)\n')
    open(dual_path, "w", encoding="utf-8", newline="\n").write(dual)
    print("written", dual_path)

open(ref_path, "w", encoding="utf-8", newline="\n").write(ref)
open(fast_path, "w", encoding="utf-8", newline="\n").write(fast)
print("written", ref_path, fast_path)
