"""Writes a copy of scripts/IntELiMon_2_0_0.R that times each step of the per-scan loop, and optionally leaves out the steps that
only exist to make the 1.2.1 metric columns. Every edit must match exactly once, so the rest stays the pipeline's own code.

Each step writes one row to the file named by the TICK_FILE environment variable: scan, variant, step, secs, and the process's
working set and peak working set in MB after the step (read with the ps package). A step's time is from the end of the step
before it, so each step holds the statements between two timers.

Variants (TICK_VARIANT names the one run):
  full             the script as it is, with timers
  no_legacy_calc   leaves out the steps that only make 1.2.1 metric columns and no product file: the legacy spherical s_*
                   metrics, the box-count fractal dimension, the height bin (h_*) metrics, the 2 cm voxel (vox_*) metrics, leaf
                   area (LAI and the like), the 2 cm and 10 cm volumes and the canopy base height and cover. Where later
                   statements use a result, it is set to 0 or NULL, so the script still runs to the end
  no_legacy_all    also leaves out the fuel, shrub and debris layer steps, which make 1.2.1 columns and the Shrubs and Fuels
                   outputs

The leaner variants are for timing only: their metrics file is missing or zeroing columns.

Usage: python profile_pipeline.py <variant> <IntELiMon_2_0_0.R> <out.R>
"""
import sys

variant, src_path, out_path = sys.argv[1:4]
assert variant in ("full", "no_legacy_calc", "no_legacy_all")
text = open(src_path, encoding="utf-8", newline="").read().replace("\r\n", "\n")


def once(old):
    n = text.count(old)
    if n != 1:
        sys.exit(f"expected 1 match, found {n}: {old[:90]!r}")


def replace(old, new):
    global text
    once(old)
    text = text.replace(old, new)


def after(line, step):
    """Puts a timer after the line, which must end its statement."""
    global text
    once(line)
    indent = " " * (len(line) - len(line.lstrip()))
    i = text.index(line) + len(line)
    text = text[:i] + f"\n{indent}.tick(\"{step}\")" + text[i:]


def before(line, step):
    global text
    once(line)
    indent = " " * (len(line) - len(line.lstrip()))
    i = text.index(line)
    text = text[:i] + f"{indent}.tick(\"{step}\")\n" + text[i:]


def between(start, end, new):
    """Replaces from the start text up to, not including, the end text."""
    global text
    once(start)
    once(end)
    a, b = text.index(start), text.index(end)
    assert a < b, (start, end)
    text = text[:a] + new + text[b:]


# ---- timers
after("  scanStart <- Sys.time()", "scan_start_reset")
text = text.replace("  scanStart <- Sys.time()\n  .tick(\"scan_start_reset\")", "  scanStart <- Sys.time()\n  .tick_reset()")
after("      ptxToLas(file.path(inDir, file), tempPath, lhead, clipRadius)", "ptx_to_las")
after("      lasCls <- classify_ground(las, mycsf)", "read_las_csf_ground")
after("      dtm <- rasterize_terrain(lasCls, res = .25, pkg = \"terra\")", "terrain_model")
after("      writeRaster(dtm, filename = file.path(outDir, \"dtm\", paste0(filename, \"_dtm.tif\")), overwrite = TRUE)", "write_dtm")
after("      if (writeLasFiles) writeLAS(las, file.path(outDir, \"las\", paste0(filename, \".las\")))", "write_las_raw")
after("      if (stemInventory && !backgroundArbor) arborScan <- tls_arbor_trees(tempPath)", "arbor_wood_instances_if_not_background")
after("      counts <- ptx_counts(file.path(inDir, file), agg_factor = agg_factor, bin_res = binRes, max_range = binMax)", "ptx_counts")
after("      sph_summary <- legacy_sphere_metrics(counts, dtm, clip_radius = clipRadius, spacing = spacing)", "legacy_spherical_s_metrics")
after("      sv_vox <- sphere_voxels(counts, dtm, clip_radius = clipRadius)", "sphere_voxels")
after("      sv_summary <- summarize_voxels(sv_vox)", "summarize_voxels")
after("      pl_summary <- pulse_length_metrics(counts)", "pulse_length_metrics")
after("      dimensioanlity <- data.frame(fDim, fInt)", "fractal_box_counts")
after("      lasCls <- nn_filter(lasCls, d = 0.05, n = 2, adaptive = (noiseFilter == \"adaptive\"), threads = threads)", "noise_filter")
before("      las_norm <- normalize_height(lasCls, dtm, na.rm = TRUE, Wdegenerated = FALSE)", "arbor_labels")
after("      las_norm <- filter_poi(las_norm, Z >= 0L)", "normalize_height")
after("      thin <- tls_voxel_sample(las_norm, 0.02)", "voxel_sample_2cm")
after("      metricsOut <- heightBinMetrics(las_norm, circleRad = clipRadius, b1, b2, b3, b4, bMax, filename, script_name)", "height_bin_metrics")
after("      metricsOut <- bind_cols(metricsOut, voxmetrics)", "voxel_metrics_vox")
after("      writeRaster(chm, filename = file.path(outDir, \"chm\", paste0(filename, \"_chm.tif\")), overwrite = TRUE)", "canopy_height_model")
after("      Stems <- tls_point_metrics(thin, 25, c(\"Verticality\", \"Eigentropy\"), threads)", "stem_point_features")
after("      map <- tls_tree_map(tlsfilter, min_h = 2, max_h = 4, min_votes = 1)", "stem_tree_map")
before("      if (max(thin$Z) > 2L) {", "stem_points_and_inventory")
before("      # Fuel bed depth from the point cloud, with the stems left out", "leaf_area_lad")
after("      fbd <- fuel_bed_depth(las_norm, inv, cap = fuelBedCap)", "fuel_bed_depth")
after("      nonocarea <- 900 - NAs", "unoccluded_area")
after("      invOut <- tls_inventory_table(stemMap)", "combined_stem_inventory")
before("        rm(stemInv)", "stem_metrics_and_stem_las")
after("      justfuels <- filter_poi(las_norm, Classification < 18)", "span_metrics_and_non_stem_points")
after("      rm(mVolvox)", "volume_2cm")
after("      OSvol <- length(filter_poi(thin2, Z > 9 & Z <= bMax)$Z) / 1000 / nonocarea", "volume_10cm")
after("      canopyCover <- cover / chmScanarea", "canopy_base_height_and_cover")
after("      write.csv(invOut, file.path(outDir, \"Inventory\", paste0(filename, \"_inv.csv\")))", "assemble_metrics_write_inventory")
after("      metricsOut <- bind_cols(metricsOut, fuelmetrics)", "fuel_layer_metrics")
after("      veght0to3m <- filter_poi(veght0to3m, ZRange < 0.3)", "fuel_point_features")
after("      ttops <- find_trees(vegrast, lmf(3, hmin = 1.3, shape = c(\"circular\")))", "shrub_surface_and_tops")
after("      veght2 <- try(segment_trees(veght0to3m, silva2016(vegrast, ttops)))", "shrub_silva2016")
after("      metricsOut <- bind_cols(metricsOut, SFM)", "shrub_tables_and_raster")
after("      metricsOut <- bind_cols(metricsOut, finemetrics)", "fine_fuel_layer")
after("      metricsOut <- bind_cols(metricsOut, hr0_10_metrics)", "hr0_10_layer")
after("      CWD <- nn_filter(CWD, d = 0.05, n = 15, threads = threads)", "hr100_1000_filters")
after("      metricsOut <- bind_cols(metricsOut, hr100_1000_metrics)", "hr100_1000_layer")
after("      write.csv(metricsOut, file.path(outDir, \"metrics\", paste0(filename, \"_metrics.csv\")))", "write_metrics")

# ---- the timer itself, at the top of the file
header = '''.tick_state <- new.env()
.tick_reset <- function() .tick_state$last <- proc.time()[["elapsed"]]
.tick <- function(step) {
  now <- proc.time()[["elapsed"]]
  m <- ps::ps_memory_info()
  data.table::fwrite(data.frame(scan = get("filename", globalenv()), variant = Sys.getenv("TICK_VARIANT"), step = step,
    secs = now - .tick_state$last, wset_mb = m[["wset"]] / 2^20, peak_mb = m[["peak_wset"]] / 2^20),
    Sys.getenv("TICK_FILE"), append = TRUE)
  .tick_state$last <- proc.time()[["elapsed"]]
}
'''

# ---- steps left out for the variants
if variant in ("no_legacy_calc", "no_legacy_all"):
    replace("      sph_summary <- legacy_sphere_metrics(counts, dtm, clip_radius = clipRadius, spacing = spacing)",
            "      sph_summary <- NULL")
    between("      vcount <- tls_voxel_counts(lasCls, boxLengths, threads)", "      dimensioanlity <- data.frame(fDim, fInt)",
            "      dimensioanlity <- NULL\n      ")
    replace("      dimensioanlity <- data.frame(fDim, fInt)", "      ")
    replace("      metricsOut <- heightBinMetrics(las_norm, circleRad = clipRadius, b1, b2, b3, b4, bMax, filename, script_name)",
            "      metricsOut <- data.frame(h_filename = filename, h_script_name = script_name)")
    replace("      voxmetrics <- toMetrics(thin, \"vox_\")", "      voxmetrics <- NULL")
    between("      if (max(thin$Z) > 2L) {", "      .tick(\"leaf_area_lad\")",
            "      LAI <- ULAI <- MLAI <- OLAI <- FHD <- GiSimp <- LAHV <- 0\n\n")
    between("      # calculate corrected volume metrics at 2cm scale (m for micro voxel)",
            "      # calculate corrected volume metrics at 10cm scale",
            "      mGCvol <- mUSvol <- mMSvol <- mOSvol <- 0\n      .tick(\"volume_2cm\")\n\n")
    between("      # calculate corrected volume metrics at 10cm scale", "      fem <- data.frame(",
            "      GCvol <- USvol <- MSvol <- OSvol <- 0\n      .tick(\"volume_10cm\")\n      thin2 <- NULL\n"
            "      CBH <- 0\n      canopyCover <- 0\n      .tick(\"canopy_base_height_and_cover\")\n\n")
if variant == "no_legacy_all":
    between("      # Height Segmentation", "      # Replace NAs with 0 and write out final table",
            "      rm(justfuels, thin2)\n      invisible(gc())\n      .tick(\"fuel_and_shrub_steps_left_out\")\n\n")

open(out_path, "w", encoding="utf-8", newline="").write(header + text)
print("written", out_path, variant)
