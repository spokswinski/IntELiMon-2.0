# Per-scan time and memory

Production 1.2.1 on FLSMR_0249 (13.2 M pulses, 9.2 M points within 15 m) takes **213 s** of processing and peaks at **11 GB**. The profile is in `results/production_profile_FLSMR_0249_20210719_1.csv`, made with `benchmarks/profile_production.R`, which times each statement of the production loop and reads the process peak after each.

| Part | Production | Faster version, same output | Where it is |
|---|---|---|---|
| TreeLS steps: point metrics, stem finding, thinning | 103.5 s | 9.5 s (16 threads) | package `tls_*`, see `treels_port.md` |
| Spherical voxels | 59.9 s, sets the 11 GB peak | 2.2 s | package `ptx_counts` + `legacy_sphere_metrics` |
| Noise filter (`nnFilter2`) | 8.4 s | 2.4 s | package `.nn_within_keep` |
| Fractal box counts (`boxcount`) | 7.6 s | 2.7 s | voxel counts only, in `benchmarks/legacy_speedups.R` |
| Height bin metrics | 7.5 s | 4.9 s | index subsets, in `benchmarks/legacy_speedups.R` |
| PTX to LAS | 5.2 s | 2.2 s | data.table, in `benchmarks/legacy_speedups.R` |
| DTM, read/write LAS, everything else | 20.6 s | unchanged | |
| **Total** | **213 s** | **49.7 s measured** | |

The total is FLSMR_0249's time in the end-to-end run below.

## End-to-end: all faster parts together

`benchmarks/make_fast_production.py` writes two scripts from production 1.2.1:

- **reference:** production plus `set.seed(1)` and a timing line.
- **fast:** the same script with every heavy step swapped for the faster version. Each swap must match its expected place in the script exactly.

`benchmarks/fast_compare_run.sh` runs both on each of the 27 MFBD scans, one process at a time. `benchmarks/fast_compare.R` then compares every output: the metrics, inventory and shrub tables cell by cell, the DTM, CHM and fuels rasters value by value, and the LAS byte for byte. Results are in `results/fast_pipeline_27.csv`.

| Per scan, 27 scans | Production | Fast |
|---|---|---|
| Median time | 160.6 s | 36.5 s (4.3×, range 3.9-4.8×) |
| Slowest scan | 212.3 s | 50.3 s |
| Median peak memory | 11.7 GB | 4.3 GB |
| Largest peak memory | 12.1 GB | 6.0 GB |
| All 27 scans | 72 min | 17 min |

- **Outputs:** 23 scans were identical in every output on the first run.
- **Shrub step:** three scans (AZCNF_0607, FLSMR_0249, SCFMF_3009) differed only in shrub-step outputs: the shrub metric columns, the shrub table and the fuels raster.
  - Rerun, all three were identical in every output.
  - Between its two runs, production itself changed its shrub table on FLSMR_0249 and SCFMF_3009, and the fast script changed on AZCNF_0607. That is production's run-to-run shrub variation (below), not the new code.
- **Crash:** one fast run of FLSMR_0210 crashed without a message during stem finding.
  - The crash did not recur in four more runs. The likely cause is a TreeLS out-of-bounds write, which parallel stem finding makes more likely to crash (see `treels_port.md`). A build with bounds checking stops at that write every time on this scan, and runs clean with the fix. That it caused this particular crash is inferred from where the run stopped.
  - Fixed in the port. FLSMR_0210 and FLSMR_0249, the two scans found to trigger it, are identical to production in every output with the fix.
  - Of the five fast runs of FLSMR_0210 before the fix, the other four finished and matched production.
- **Inventories:** identical on every run of every scan.

## Second pass: further speed and memory

A statement-by-statement profile of the fast script on FLSMR_0249 (`results/fast_profile_before_FLSMR_0249_20210719_1.csv`) showed what was left. These changes followed, each giving the same output:

| Change | Effect on FLSMR_0249 | Check |
|---|---|---|
| Noise filter by counting points on a grid (`.nn_grid_keep`), not a neighbour search | 3.5 s to 1.6 s | point-by-point on 27 scans, four settings each |
| Box counts with the 12 voxel sizes in parallel (`.tls_voxel_counts`) | 2.7 s to 1.0 s | counts equal on 27 scans |
| Height bin metrics from column subsets, with no copies of the cloud | 5.6 s to about 3 s, 1.4 GB less | all outputs, 27 scans |
| Point metrics with reused working memory per thread | 6.3 s to 5.3 s on the fuel points | all 34 metrics identical on 1.1 M points |
| IntELiMon's parallel steps on all logical cores (lidR's setting unchanged) | about 1 s | all outputs, 27 scans |
| Spherical voxel metrics computed early, when little else is in memory | lower peak | all outputs, 27 scans |
| Large clouds dropped after their last use | lower peak | all outputs, 27 scans |

- **Noise filter:** production keeps a point when its 2 nearest other points are both within 5 cm. That is true exactly when at least 3 points, itself included, lie within 5 cm, so the points only need counting. `nn_keep()` uses the grid for a single threshold and the parallel search for per-point thresholds.
- **Point metrics:** every point made dozens of small memory allocations, so the threads queued for the allocator. The same Armadillo routines now run in the same order on reused matrices, and the projection of the points, which TreeLS never reads, is left out.
- **Checks:** `benchmarks/grid_steps_check.R` (`results/grid_steps_27.csv`) and `benchmarks/point_metrics_compare.R`.

End to end on the 27 scans (`results/fast_pipeline_v2_27.csv`):

| Per scan, 27 scans | Production | First fast script | Now |
|---|---|---|---|
| Median time | 160.6 s | 36.5 s | 32.1 s (4.9×, range 4.5-5.5×) |
| Slowest scan | 212.3 s | 50.3 s | 43.7 s |
| Median peak memory | 11.7 GB | 4.3 GB | 3.4 GB |
| Largest peak memory | 12.1 GB | 6.0 GB | 3.9 GB |
| All 27 scans | 72 min | 17 min | 15 min |

- **Outputs:** every scan matches a production run in every output.
  - 23 scans matched the stored production run on this run.
  - FLSMR_0249 and SCFMF_3009 matched production's second run of those scans; the stored first run was the one that had varied.
  - AZCNF_0607 and FLSMR_0210 differed in shrub outputs only (on FLSMR_0210 only the shrub ID labels). Rerun twice with the same script, both matched production in every output. Other work was running on the machine during the 27-scan run, which is when the shrub step varies.
- **Inventories:** identical on every run of every scan.

## 1.2.1 against the current 2.0 pipeline (2026-11-30)

`benchmarks/version_compare_run.sh` ran both on the 18 field-matched scans (GAFSQ and SCSRF), one process per scan and
version, one at a time, the versions taking turns on each scan. This is the like-for-like comparison with 2.0's new steps
included. The tables above are of a faster rewrite of production on 27 other scans.

- **1.2.1:** production plus `set.seed(1)` and a timing line (`make_fast_production.py`'s reference), in the locked library
  (R 4.4.0, lidR 4.1.1).
- **2.0:** `scripts/IntELiMon_2_0_0.R` at commit `7c744ee` with default options, so the combined stem inventory and LAS files
  were on (R 4.6.2, lidR 4.3.3).
- **Machine:** a Windows laptop (i7-1360P, 16 GB), one completed run per scan and version.

| Per scan, 18 scans | 1.2.1 | 2.0 |
|---|---:|---:|
| Processing time, median (range) | 117.4 s (99.2-146.8) | 43.7 s (34.4-59.4) |
| Whole process with R startup, median | 126.8 s | 49.6 s |
| Peak memory, median (range) | 11.1 GB (10.5-11.9) | 3.2 GB (3.0-4.0) |
| All 18 scans, processing | 35.5 min | 13.4 min |
| Failed attempts | 1 of 19 | 0 of 18 |

- 2.0 was faster on all 18. Per scan, 1.2.1 took a median 2.7 times as long (2.2 to 3.2) and had 3.4 times the peak memory
  (2.8 to 3.8).
- **The failure:** 1.2.1 stopped on GAFSQ_8729 with no error message after writing the inventory. The retry finished. This
  resembles the silent TreeLS crash in "End-to-end" above, but its cause was not checked.
- **Memory:** 7.2 GB was free before the first run and a median 10.9 GB before the others, close to or below 1.2.1's peak.
  Paging may have slowed 1.2.1 and capped its measured working set. Neither was checked.
- The two versions' outputs were not compared in this run. Times are in `results/version_compare_18.csv`.

## Time by step in the 2.0 pipeline (2026-12-02)

`benchmarks/profile_pipeline.py` puts a timer between the steps of `scripts/IntELiMon_2_0_0.R` at commit `7c744ee`, and
`benchmarks/profile_pipeline_run.sh` runs it on the 18 field-matched scans, one process each, with the default options
(combined stem inventory and LAS files on). Medians over 18 scans, on the laptop of the section above. The step times add up
to the pipeline's own time to within 0.6% on every scan. The total is a median of 43.1 s (34.5-60.4 s) and a peak of 3.2 GB.

| Group | Median s | Share |
|---|---:|---:|
| arbor stems | 14.9 | 35% |
| Core | 14.7 | 34% |
| 1.2.1 only | 6.5 | 15% |
| New in 2.0 | 3.1 | 7% |
| Fuel and shrub layers | 2.5 | 6% |
| Ray counts | 0.8 | 2% |
| File writing | 0.5 | 1% |
| Total | 43.1 | 100% |

- **arbor stems:** the arbor wood and instance steps, labelling the points, the combined stem inventory, and the stem metrics
  with the stem LAS file written. arbor's steps alone take 10.5 s, a quarter of the run.
- **Core:** converting the PTX, ground, terrain model, noise filter, normalising, thinning, the TreeLS stem steps, the
  canopy height model and the unoccluded area. The terrain model is the largest at 4.6 s.
- **1.2.1 only:** steps whose only output is 1.2.1 metric columns: the legacy spherical `s_*` metrics, box counts, height bin
  metrics, 2 cm voxel metrics, leaf area, the 2 cm and 10 cm volumes and canopy base height.
- **New in 2.0:** corrected spherical voxels (`sv_*`, `pl_*`) and fuel bed depth. `ptx_counts` feeds both the legacy and the
  new spherical metrics, so it is listed apart.
- **Fuel and shrub layers:** the point features, the shrub search and the fine fuel and debris layers. They make 1.2.1
  columns and the Shrubs and Fuels outputs. The shrub search itself (surface, tree tops, Silva2016, table and raster) is
  0.3 s.

| # | Step | Group | Median s | Range | Share |
|---:|---|---|---:|---|---:|
| 1 | `ptx_to_las` | Core | 2.92 | 2.71-3.60 | 6.8% |
| 2 | `read_las_csf_ground` | Core | 1.29 | 0.80-1.81 | 3.0% |
| 3 | `terrain_model` | Core | 4.57 | 3.24-5.30 | 10.6% |
| 4 | `write_dtm` | Core | 0.03 | 0.01-0.05 | 0.1% |
| 5 | `write_las_raw` | File writing | 0.53 | 0.42-0.88 | 1.2% |
| 6 | `arbor_wood_instances` | arbor stems | 10.50 | 6.86-14.20 | 24.4% |
| 7 | `ptx_counts` | Ray counts | 0.83 | 0.78-0.94 | 1.9% |
| 8 | `legacy_spherical_s_metrics` | 1.2.1 only | 1.96 | 1.72-2.17 | 4.5% |
| 9 | `sphere_voxels` | New in 2.0 | 1.34 | 1.03-1.88 | 3.1% |
| 10 | `summarize_voxels` | New in 2.0 | 1.22 | 1.15-1.83 | 2.8% |
| 11 | `pulse_length_metrics` | New in 2.0 | 0.01 | 0.00-0.02 | 0.0% |
| 12 | `fractal_box_counts` | 1.2.1 only | 0.91 | 0.71-1.25 | 2.1% |
| 13 | `noise_filter` | Core | 0.42 | 0.31-0.69 | 1.0% |
| 14 | `arbor_labels` | arbor stems | 1.80 | 1.24-3.22 | 4.2% |
| 15 | `normalize_height` | Core | 1.06 | 0.74-1.45 | 2.5% |
| 16 | `voxel_sample_2cm` | Core | 0.66 | 0.36-1.40 | 1.5% |
| 17 | `height_bin_metrics` | 1.2.1 only | 0.87 | 0.29-1.89 | 2.0% |
| 18 | `voxel_metrics_vox` | 1.2.1 only | 0.11 | 0.06-0.41 | 0.3% |
| 19 | `canopy_height_model` | Core | 0.22 | 0.14-0.32 | 0.5% |
| 20 | `stem_point_features` | Core | 0.97 | 0.58-1.48 | 2.3% |
| 21 | `stem_tree_map` | Core | 0.30 | 0.14-0.67 | 0.7% |
| 22 | `stem_points_and_inventory` | Core | 1.06 | 0.73-2.61 | 2.5% |
| 23 | `leaf_area_lad` | 1.2.1 only | 1.03 | 0.86-1.28 | 2.4% |
| 24 | `fuel_bed_depth` | New in 2.0 | 0.55 | 0.26-2.73 | 1.3% |
| 25 | `unoccluded_area` | Core | 0.63 | 0.56-0.89 | 1.5% |
| 26 | `combined_stem_inventory` | arbor stems | 1.51 | 0.68-3.52 | 3.5% |
| 27 | `stem_metrics_and_stem_las` | arbor stems | 1.05 | 0.42-1.58 | 2.4% |
| 28 | `span_metrics_and_non_stem_points` | Core | 0.56 | 0.42-0.78 | 1.3% |
| 29 | `volume_2cm` | 1.2.1 only | 1.11 | 0.70-1.76 | 2.6% |
| 30 | `volume_10cm` | 1.2.1 only | 0.50 | 0.43-0.61 | 1.2% |
| 31 | `canopy_base_height_and_cover` | 1.2.1 only | 0.03 | 0.01-0.05 | 0.1% |
| 32 | `assemble_metrics_write_inventory` | Core | 0.00 | 0.00-0.02 | 0.0% |
| 33 | `fuel_layer_metrics` | Fuel and shrub layers | 0.57 | 0.48-0.64 | 1.3% |
| 34 | `fuel_point_features` | Fuel and shrub layers | 1.42 | 1.26-1.64 | 3.3% |
| 35 | `shrub_surface_and_tops` | Fuel and shrub layers | 0.11 | 0.09-0.14 | 0.3% |
| 36 | `shrub_silva2016` | Fuel and shrub layers | 0.07 | 0.06-0.13 | 0.2% |
| 37 | `shrub_tables_and_raster` | Fuel and shrub layers | 0.14 | 0.04-0.31 | 0.3% |
| 38 | `fine_fuel_layer` | Fuel and shrub layers | 0.08 | 0.05-0.13 | 0.2% |
| 39 | `hr0_10_layer` | Fuel and shrub layers | 0.02 | 0.00-0.04 | 0.1% |
| 40 | `hr100_1000_filters` | Fuel and shrub layers | 0.11 | 0.07-0.17 | 0.3% |
| 41 | `hr100_1000_layer` | Fuel and shrub layers | 0.00 | 0.00-0.02 | 0.0% |
| 42 | `write_metrics` | Core | 0.00 | 0.00-0.03 | 0.0% |

Where a step name covers several statements: `terrain_model` is `rasterize_terrain`; `stem_metrics_and_stem_las` includes
writing the stem LAS file; `volume_2cm` includes the memory clean-up after the non-stem points are taken out.

### Leaving out the 1.2.1 metrics

The same script with the steps that only make 1.2.1 columns left out, and where later code needs a result it is set to 0 (the
variants are for timing only, so their metrics files are incomplete). Six scans, each run in turn with the full script:

| Version | Median time | Saving | Speed-up | Peak memory (median) |
|---|---:|---:|---:|---:|
| Full | 46.4 s | | | 3.3 GB |
| Without the 1.2.1-only steps | 38.9 s | 7.3 s (15%, range 13-17%) | 1.18x | 2.8 GB |
| Also without the fuel and shrub layers | 36.9 s | 9.2 s (20%, range 18-23%) | 1.25x | 2.8 GB |

- **The savings match the steps removed:** the 1.2.1-only steps took 6.7 s on these scans and the saving was 7.3 s, so the
  steps are close to additive.
- **Memory:** the legacy spherical `s_*` step sets the peak of the whole run, raising it by 1.0 GB to 3.2 GB. Without the
  1.2.1-only steps the peak is 2.8 GB, reached in the combined stem inventory.
- **Only the legacy spherical `s_*` metrics:** their step takes 2.0 s (4.5%). A run without just that step was not
  timed, so its effect on the peak is not known.
- **Removing these steps removes 1.2.1 columns,** including those that predictive models use, and the Shrubs and Fuels
  outputs in the second version. The size of the saving does not depend on whether the new columns replace them.
- The shrub search is cheap here because the process has already loaded what it needs. The shrub timings under "Cost" in
  [shrub_grid.md](shrub_grid.md) came from fresh processes and include that loading.

Results are in `results/pipeline_steps_18.csv`, `pipeline_steps_totals.csv` and `pipeline_step_summary.csv`.

## Why production is slow and large

- **Spherical voxels**
  - The whole PTX is read into R a second time, after the PTX-to-LAS step has already read it.
  - `binRad` adds one double column per 1 m shell, 40 in all, for every pulse: about 4 GB for 13 M pulses.
  - `toRast` turns each column into a full-resolution raster before aggregating.
  - `ptx_counts` reads the file once in C++ and keeps only the per-cell counts.
- **TreeLS**
  - It computes every point metric for every point and returns one R vector per point.
  - `stemPoints` rewrites the whole point table four times.
- **Height bin metrics** copies the point cloud nine times, once per height band, to take a few statistics from each.
- **Box counts** builds 12 thinned point clouds only to count their points.
- **Noise filter** keeps a full neighbour-distance table and runs on one thread.
- **PTX to LAS** goes through several full dplyr copies of all pulses.

## Checks

`benchmarks/legacy_speedups.R` runs each pair on the same input and compares:

- the LAS files byte for byte;
- the box counts, the filtered point table, the height bin data frame, `per_gap` and all 36 `s_*` metrics with no tolerance.

All five parts were identical on FLSMR_0249 (5514 × 2700 grid), SCSRF_1030 (5280 × 2500) and AZCNF_0214 (5508 × 2700). Results are in `results/legacy_speedups_*.csv`.

Two fixes were needed in the legacy sphere path for that:

- **Grids not a multiple of 10:** production's terra 1.7.78 returns NaN when it sums a partial 10 × 10 block at the grid edge, so production treats the last cell column (or row) as unobserved. `legacy_proportions` now does the same. 22 of the 46 local scans have such grids, and before this fix their `s_*` spread and kurtosis metrics differed by up to 1.6.
- **`per_gap`:** now uses production's formula (gaps ÷ pulses × 100), so it matches to the last bit.

## Still open

- **DTM:** `rasterize_terrain` (6.4 s) is lidR's TIN on 3.4 M ground points. It is now the largest single step, and thinning its input would change the DTM.
- **Point metrics:** 5 to 6 s on the fuel points. About 2.4 s is the neighbour search, of which the kd-tree build runs on one thread. The rest is two decompositions per point, and any faster decomposition would change the last digits.
- **Temporary LAS:** the PTX-to-LAS step writes a LAS file that is read straight back in (about 3 s). Building the LAS in memory would save that, but the 1 mm quantization on writing would have to be matched exactly.
- **Shrub step:** production's lidR shrub segmentation is not repeatable (see `treels_port.md`). Even with scans run one at a time, production gave a different shrub table on a second run of 2 of 3 scans, so shrub, fine and fuel-class metrics can change between runs of the same scan.
