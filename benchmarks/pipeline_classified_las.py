"""Writes a copy of scripts/IntELiMon_2_0_0.R that also writes las/<scan>_classified.las: every point of the normalised cloud with one
class for the stem and fuel steps the pipeline already runs. Nothing else in the script is changed.

Classification (user classes above 19, as the pipeline's stem LAS uses):
   2  ground (the CSF ground class), whatever the fuel steps did with the point
  20  stem point of a tree (10 cm or more), from the combined stem inventory, or a TreeLS stem point
  21  stem point of a sapling (under 10 cm)
  22  0-3 m point the fuel steps set aside before the shrub step: vertical (Verticality 80 or more) or in a tall linear group
      (ZRange 0.3 m or more), which the pipeline treats as a missed stem
  23  shrub: the Silva2016 shrub step's class 21 (ground points under a shrub are class 2)
  24  fine fuel layer, 0-3 m, not shrub, 1-10 hr or 100-1000 hr
  25  1-10 hr fuel (fine fuel with Linearity above 0.8)
  26  100-1000 hr fuel (the pipeline's debris filters, then its noise filter)
  27  3 m and above, not stem
   1  anything else (no point in a normal run)
Extra attributes: pipeline_layer (what the fuel steps said, ground included: 0 none, 1 shrub, 2 fine, 3 1-10 hr, 4 100-1000 hr,
5 set aside, 6 3 m and up) and stem_id (the TreeID of the combined inventory in Inventory/<scan>_inv.csv; 0 for no stem).

Usage: python benchmarks/pipeline_classified_las.py <IntELiMon_2_0_0.R> <out.R>
Then run the written script as the pipeline: Rscript <out.R> <input.ptx> <output dir>
"""
import sys

src_path, out_path = sys.argv[1:3]
text = open(src_path, encoding="utf-8", newline="").read().replace("\r\n", "\n")


def after(line, new):
    global text
    n = text.count(line)
    if n != 1:
        sys.exit(f"expected 1 match, found {n}: {line[:90]!r}")
    i = text.index(line) + len(line)
    text = text[:i] + "\n" + new + text[i:]


after("      las_norm <- filter_poi(las_norm, Z >= 0L)", "      las_norm@data$pid <- seq_len(nrow(las_norm@data))")
after("        stemMap <- stemInv$stems", "        .stem_pts <- stemInv$points")
after("      justfuels <- filter_poi(las_norm, Classification < 18)", "      .las_full <- las_norm")
after("      veght0to3m <- filter_poi(justfuels, Z > 0L, Z < 3L)", "      .pid03 <- veght0to3m@data$pid")
after("      CWD <- nn_filter(CWD, d = 0.05, n = 15, threads = threads)", '''      {
        # one class per point, from the sets the steps above made. pid is the point's row in the normalised cloud
        d <- .las_full@data
        n <- nrow(d)
        stopifnot(identical(d$pid, seq_len(n)), length(.stem_pts$stem_id) == n)
        layer <- integer(n)
        layer[d$Classification < 18 & d$Z >= 3] <- 6L
        layer[.pid03] <- 5L
        layer[veght2@data$pid] <- 2L
        layer[veght2@data$pid[veght2@data$Classification == 21L]] <- 1L
        layer[lin2@data$pid] <- 3L
        layer[CWD@data$pid] <- 4L
        cls <- rep(1L, n)
        cls[layer == 6L] <- 27L
        cls[layer == 5L] <- 22L
        cls[layer == 2L] <- 24L
        cls[layer == 3L] <- 25L
        cls[layer == 4L] <- 26L
        cls[layer == 1L] <- 23L
        cls[d$Classification == 2L] <- 2L
        cls[d$Classification == 20L] <- 20L
        has <- .stem_pts$stem_id > 0L & d$Classification != 2L
        cls[has] <- ifelse(.stem_pts$stem_mature[has] == 1L, 20L, 21L)
        .las_full@data$Classification <- cls
        .las_full@data$pid <- NULL
        .las_full <- add_lasattribute(.las_full, as.integer(layer), "pipeline_layer",
          "0 none, 1 shrub, 2 fine, 3 1-10 hr, 4 100-1000 hr, 5 set aside, 6 3 m and up")
        .las_full <- add_lasattribute(.las_full, as.integer(.stem_pts$stem_id), "stem_id", "combined stem inventory id")
        writeLAS(.las_full, file.path(outDir, "las", paste0(filename, "_classified.las")))
        cat("classified", filename, ":", paste(names(table(cls)), as.vector(table(cls)), sep = "=", collapse = " "), "\\n")
        rm(.las_full, .stem_pts, .pid03, d, layer, cls, has)
      }''')
open(out_path, "w", encoding="utf-8", newline="").write(text)
print("written", out_path)
