# The 2.0 pipeline script (2026-11-13)

`scripts/IntELiMon_2_0_0.R` is IntELiMon 2.0 as an automated script, laid out like 1.2.1: user inputs, preliminary steps, functions, and a loop over scans. The heavy steps are calls into the
`IntELiMon` package, so the script reads as the sequence of steps and the package holds the code behind them.

```
R CMD INSTALL .
Rscript scripts/IntELiMon_2_0_0.R <input_file or input_dir> <output_dir>
```

The command line is the same as 1.2.1's: one PTX file, or a folder of them. The package is licensed under GPL-3 (`COPYING`).

## Layout of the script

| Section | Contents |
|---|---|
| User inputs | The two command-line arguments, the processing parameters of 1.2.1 with the same values, and the options new in 2.0 |
| Preliminary steps | Checks that every package is installed, loads them, creates the output folders and the LAS header |
| Functions | `ptxToLas`, `toMetrics`, `heightBinMetrics`, the LAD functions (`pointsByZSlice`, `ladVoxels`, `lad.profile`, `lai`, `FHiD`, `GS`, `LAHiV`), the run log and memory helpers |
| Loop | The steps of 1.2.1 in the same order, then the 2.0 steps beside them |

## Options

| Option | Default | Meaning |
|---|---|---|
| `noiseFilter` | `"fixed"` | Production's 5 cm nearest-neighbour filter. `"adaptive"` lets the distance grow with range (changes tree detection on some scans; see `v2_estimates.md`) |
| `fuelBedCap` | 2 | Greatest fuel bed depth measured, in m |
| `seed` | 1 | Random number seed at the start of each scan, so the stem fits repeat exactly. 1.2.1 had none |
| `threads` | all cores | Threads for the IntELiMon steps. Use fewer on a shared computer |
| `skipFinished` | `FALSE` | Skip scans whose metrics file exists, to resume an interrupted run |
| `writeLasFiles` | `TRUE` | Write the point cloud of each scan (about 200 MB) |
| `writeClassifiedLas` | `FALSE` | With `writeLasFiles` and `stemInventory`, also write the classified cloud `las/<scan>_stems.las` (about 250 MB) |
| `stemInventory` | `TRUE` | Run arbor and add its trees to the one inventory file (`Inventory/<scan>_inv.csv`, trees and saplings), the stem metrics columns and, with `writeClassifiedLas`, `las/<scan>_stems.las`. arbor's steps are part of the IntELiMon package, so the `arbor` package is not needed; `FALSE` skips them. See [stem_inventory.md](stem_inventory.md) |
| `writeVoxels` | `FALSE` | Write the spherical voxel grid of each scan (about 35 MB) |

The 1.2.1 parameters (`clipRadius`, the height bins, `binMax`, `binRes`, `agg_factor`, `characters`) are unchanged. The legacy spherical strata stay fixed so the `s_*` metrics keep their 1.2.1 values.

## Outputs

The same folders as 1.2.1: `metrics`, `Inventory`, `Shrubs`, `Fuels`, `dtm`, `chm` and `las`, plus `voxels` when asked for and `run_log.csv`.

- **Metrics:** every 1.2.1 column in its place, then 122 new ones: `sv_*` (84), `pl_*` (30), `TBA_span`, `Basalarea_span`, `MDBH_span`, `n_span_rule` and `fbd_*` (4). None is NaN or infinite.
- **Run log:** one row per scan with status, seconds, the process's peak memory so far, the error message of a failed scan, the script and package versions, the seed and the noise filter.

## What changed from 1.2.1

| 1.2.1 | 2.0 |
|---|---|
| TreeLS (`tlsSample`, `fastPointMetrics`, `treeMap`, `treePoints`, `stemPoints`, `tlsInventory`) | `tls_voxel_sample`, `tls_point_metrics`, `tls_tree_map`, `tls_tree_points`, `tls_stem_points`, `tls_inventory` |
| `nnFilter2`, `nnFilter3` (nabor, one thread) | `nn_filter`, a parallel search with the same neighbours |
| `boxcount` (twelve thinned clouds) | `tls_voxel_counts` |
| Spherical voxels: `getDist`, `binRad`, `toRast`, `toProportions`, `summarizeSpheres` | `ptx_counts`, `legacy_sphere_metrics` (the same `s_*` values), and `sphere_voxels`, `summarize_voxels`, `pulse_length_metrics` for the new metrics |
| `heightBinMetrics` copied the cloud nine times | The same values from column subsets |
| `ptxToLas` through dplyr | The same LAS with data.table |
| One failed scan stopped the batch | A failed scan is logged and the next is processed; the exit status is 1 if any failed |
| The RANSAC fit had no seed | Seeded |
| Large objects stayed in memory between scans | Removed between scans |

## Checks

All against the fast script that matches production 1.2.1 in every output (`results/fast_pipeline_final_27.csv`), comparing the metrics, inventory and shrub tables cell by cell, the rasters value by value and the LAS byte for byte.

- **32 scans** (the 27 MFBD scans, one more MFBD scan with no field data, and the 4 NJPIP scans) ran in two batches, each in one R process, with no failure. The 4 NJPIP scans and 23 of the 27 MFBD scans matched in every output.
  The other 4 differed only in the shrub, fine and coarse-debris columns and the fuels raster, which is the shrub step's run-to-run variation. A rerun of 3 of them matched, and the fourth (FLSMR_0210) differs only in its shrub ID labels, as it does between runs of production.
- **After the final formatting**, 7 more scans (including SCFMF_1005, which has no trees) matched in every output.
- **Per scan, in a batch:** a median of 34 s (25-47 s). After 28 scans in one process the peak was 3.9 GB, against 4.7 GB before large objects were removed between scans (`results/pipeline_run_log_mfbd_batch.csv` and `results/pipeline_run_log_before_cleanup.csv`).
- **Failures:** a text file and a truncated PTX among good scans were both logged as failed with the reason, and the good scan was processed. `skipFinished` skipped the finished scan and retried the failed ones.
- **Options:** `noiseFilter = "adaptive"`, `writeVoxels = TRUE` and `writeLasFiles = FALSE` ran, and gave the tree counts and metrics expected from earlier measurements.
- **Code quality:** lintr reports no lints under `scripts/.lintr`, which relaxes only the style rules that conflict with styler's formatting and with the legacy functions kept as in 1.2.1.

## Limits

- Run on Windows only, with the production package set. Linux and EROS hardware are untested, and the memory figure is Windows's process peak.
- The LAD functions are adapted from leafR, which was archived from CRAN on 2026-03-21. I could not confirm its licence from CRAN (its page no longer lists it), so confirm it is GPL-compatible before release.
- The pipeline still needs the `raster` package for one step, `raster::focal`, as 1.2.1 does.
- **Combined stem inventory:** on SCSRF_2455 the run took 44 s and peaked at 3,294 MB with `stemInventory` on, against 28 s and 2,830 MB with it off. The 1.2.1 columns, the span columns and `_inv.csv` were identical in both runs. 28 shrub and fine fuel columns (`shrubs_l1_*`, `fine_l1_*`, `hr0_10_l1_*` and a few more) differ by about 0.5%, and they differ by the same amount between two runs with it off, so that is the existing run to run noise of the shrub step. The map holds 43 stems (12 mature). The stem LAS read back with classes 20 (537,077 points) and 21 (146,851).
- **Combined stem inventory on the 18 field plots:** `IntELiMon_2_0_0.R` with `stemInventory` on processed all 18 scans with none failed, in 43.9 s per scan on average (35-60 s). The run log's peak memory is the process peak so far, 3,739 MB for the GAFSQ run and 3,259 MB for the SCSRF run. The 18 stem maps match those of `benchmarks/stem_inventory.R` (rule `r1`) exactly: 943 stems, 352 mature, the same stem ids and no diameter differing by more than 1 cm. The output is in `field-tls data\pipeline_run` on the Desktop.
