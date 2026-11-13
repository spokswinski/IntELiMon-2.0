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
