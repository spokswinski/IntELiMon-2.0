# TreeLS port

IntELiMon 1.2.1 calls six TreeLS functions. They are now ported into the package, so 2.0 doesn't need TreeLS.

The source is the TreeLS 2.0.5 fork that production installs: <https://github.com/spokswinski/TreeLS>, commit `ffab91a`.

| Production 1.2.1 | IntELiMon 2.0 |
|---|---|
| `tlsSample(las, smp.voxelize(s))` | `tls_voxel_sample(las, s)` |
| `fastPointMetrics(las, ptm.knn(25), fastPointMetrics.available()[i])` | `tls_point_metrics(las, 25, i)` |
| `treeMap(las, map.hough(min_h = 2, max_h = 4, min_votes = 1), merge = 0)` | `tls_tree_map(las, min_h = 2, max_h = 4, min_votes = 1)` |
| `treePoints(las, map, trp.crop())` | `tls_tree_points(las, map)` |
| `stemPoints(las, stm.hough(h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1))` | `tls_stem_points(las, h_step = 0.2, h_base = c(0.05, 2.05), min_votes = 1)` |
| `tlsInventory(las, d_method = shapeFit(shape = "circle", algorithm = "ransac"))` | `tls_inventory(las)` |
| `tlsNormalize2(las, dtm, min_res = 0.5, keep_ground = TRUE)` | `lidR::normalize_height(las, dtm, na.rm = TRUE, Wdegenerated = FALSE)`, which is what the fork's `tlsNormalize2` calls |

How the code was ported:

- `src/treels_port.cpp` holds TreeLS's own C++, copied unchanged into `namespace treels` and cut down to what these calls use.
- The functions doing the heavy work call TreeLS's own helpers for every number, so the results are the same. Those are point metrics, thinning, tree IDs and stem points, and they are described under Speed and memory below.
- `R/treels_port.R` repeats TreeLS's R code and defaults.
- The RANSAC circle fit draws from R's random number generator, as TreeLS does, so `set.seed()` gives the same diameters as TreeLS.

## Licences

- TreeLS is licensed under GPL >= 3. Both ported files carry its copyright notice. Any IntELiMon build that includes them must be distributed under GPL >= 3, so the package `License` field needs to be compatible with that before release.
- The neighbour search is libnabo, copied unchanged from the R package nabor 0.5.0. It is licensed under BSD 3-clause; see `src/LIBNABO_LICENSE`.

## Span rule for one-sided stems

A circle fitted to a flattened or one-sided stem can come out far too large, while the scan still sees the stem's real edges. With `tls_inventory(las, span_rule = TRUE)`:

- A fit is flagged when its slice points cover less than `max_arc` (120°) of the fitted circle.
- It must also move more than `min_spread` (10 cm) across `spread_fits` (5) fits. Set `min_spread = NULL` to test arc alone, which needs only one fit.
- A flagged fit's diameter becomes 1.2 × the widest distance across the largest group of slice points connected through 2 cm cells, taken as the visible bark.
- The span uses only that connected group because TreeLS's stem points for a bad fit include everything inside the oversized Hough circle. Using all of them repeats the error.

The extra fits for the spread test are drawn after all the reported fits, so the reported fits are unchanged. With the rule off, the default, the output is TreeLS's exactly.

On the 18 field-matched plots (`results/field_rule/summary.csv`):

| | Fit as in production | Arc + spread rule | Arc-only rule |
|---|---|---|---|
| DBH bias | +1.5 cm | +0.5 cm | +0.6 cm |
| DBH mean absolute error | 3.6 cm | 2.6 cm | 2.7 cm |
| Basal area mean absolute error | 5.7 m²/ha | 2.3 m²/ha | 2.4 m²/ha |

The thresholds were chosen on these same plots. The result held across arc limits of 110–150° and spread limits of 5–10 cm (`results/field_span`, `results/field_arc_sweep.csv`). With the range-adaptive noise filter instead of the fixed 5 cm one, one stem in plot 8715 (arc 122°) falls just over the 120° limit, and the basal area error is 3.9 m²/ha at 120° and 2.5 m²/ha at 130° or more (`docs/v2_estimates.md`).

## Speed and memory

Timed on FLSMR_0249 (7.2 M normalized points) with `benchmarks/stem_chain_profile.R`. It covers every ported step, the inventory with and without the span rule, and both point-metric sets. Every output is identical to the straight port.

| Step | Straight port | Now (16 threads) |
|---|---|---|
| Thinning, 2 cm | 1.4 s | 1.3 s |
| Point metrics, stems (2.0 M points) | 23.4 s | 1.6 s |
| Tree map | 0.4 s | 0.3 s |
| Tree points | 0.6 s | 0.06 s |
| Stem points | 4.5 s | 0.35 s |
| Inventory, plus inventory with rule | 0.7 s | 0.8 s |
| Point metrics, fuels (4.7 M points) | 56.6 s | 5.2 s |
| **Total** | **87.6 s** | **9.5 s** (8 threads: 15.8 s) |
| Process peak memory | 8.3 GB | 2.8 GB, set before these steps by reading, ground classification and the noise filter |

What changed:

- **Point metrics**
  - Only the requested metrics are computed. TreeLS computed both eigen decompositions and 650 pairwise distances for every point and kept a handful of the results.
  - Each neighbourhood is passed to TreeLS's own eigen and distance helpers, so the numbers don't change.
  - The neighbour search is nabor's own libnabo search, the same type and flags as `nabor::knn()`, so the neighbours are the same. It runs in blocks across threads, with each block's metrics computed straight away, so no full neighbour table (1.5 GB for the fuel layer) is ever held.
  - Results go straight into the output columns instead of one R vector per point.
- **Stem points and tree points**
  - The coordinate columns are read directly instead of copying the point table.
  - Trees and points are processed in parallel. Each point still takes the first tree in map order that claims it, so results don't depend on threads.
  - Each new column is added once instead of rewriting the table four times.
- **Thinning** reads the coordinate columns directly.

`threads` defaults to `lidR::get_lidr_threads()` in the parallel functions.

## Checks

- `benchmarks/treels_port_check.R` runs each step through TreeLS and through the port on the same input.
  - On FLSMR_0249 every step gave identical output: thinning (2.17 M points), both point-metric sets, the tree map, tree points, stem points (7.4 M points), and the inventory under the same seed.
  - It was rerun after the speed changes, with the same result.
- After the speed changes, the 27-scan run was repeated for the port (`results/treels_port_fast_27.csv`).
  - All 27 inventories are again identical to TreeLS, and 24 scans match TreeLS in all 61 metrics.
  - On three scans the shrub split differed, by up to 31,000 points (3%) on FLSMR_0249. Every metric before the shrub step matched, including the fuel point features.
  - This run shared the machine with another job. Rerun alone, FLSMR_0249 gave TreeLS's exact shrub, fine and 100-1000 h counts twice with the port and once with TreeLS. Production's lidR shrub segmentation varies with machine load; the port does not change it.
  - The timed TreeLS steps take a median of 9.7 s per scan, against 62.7 s for the straight port and 71.8 s for TreeLS.
- `benchmarks/treels_port_run.R` and `treels_port_run.sh` run production's stem, canopy and fuel steps both ways on the 27 MFBD scans. A summary is in `results/treels_port_27.csv`.
  - All 27 inventories are identical.
  - 25 scans are identical in all 61 metrics.
  - On the other two, a few hundred points moved between the shrub and fine layers. That step is lidR's shrub segmentation, which neither version changes, and it isn't repeatable even under TreeLS. Two fresh TreeLS runs of AZCNF_0610 agreed with the port and not with the first TreeLS run.
- `tests/testthat/test-treels-port.R` checks the port, the span rule and the cluster span on synthetic data. It does not need TreeLS installed.

## Known behaviour carried over

- Production skips stem finding when `object.size(map) <= 20000`. The port's map is 232 bytes smaller than TreeLS's, because it lacks TreeLS's class tag, so the guard behaves the same. In 2.0, `nrow(tls_map_positions(map)) == 0` is the clearer test.
- The voxel grid starts at the first point in the cloud, not at a whole-metre origin. At 1 m this undercounts the unoccluded area by about 11% compared with whole-metre columns (median 588 vs 664 cells on the 27 scans).

## TreeLS bugs fixed in the port

- **Hough layer overrun:** `treeHough`, used by `stemPoints`, makes `ceil(zmax / h_step)` layer rasters and puts each point in layer `floor(z / h_step)`. When a tree's top point is an exact multiple of `h_step`, that point is written one past the end of the list.
  - This is undefined behaviour in TreeLS too, so production makes the same stray write.
  - It happens on real scans. `benchmarks/hough_layer_check.R` found one such tree on FLSMR_0210 and one on FLSMR_0249, out of 134 trees on five scans (`results/hough_layer_boundary.csv`).
  - Serial TreeLS usually gets away with it. With trees in parallel it is the likely cause of a silent crash in one of five fast runs of FLSMR_0210, during stem finding.
  - The port now skips that point. No layer ever held it, so the output is TreeLS's whenever its stray write did no harm. Both scans are identical to production in every output with the fix, and a test covers it.
  - Confirmed with a copy of the package built with bounds checking on (`-UNDEBUG -D_GLIBCXX_ASSERTIONS`, see `benchmarks/stem_bounds_check.R`). Without the fix, FLSMR_0210 stops every time at this index. With it, the scan runs clean.
  - Older benchmark notes already recorded that TreeLS's stem step "can crash R natively" on some scans, which fits this bug.
- **Fallback circle fit reads past a vector:** `eigenCircle`, used when a diameter slice has too few points for RANSAC, returns `xyr(0,1)` from a 3 x 1 vector as the x centre.
  - FLSMR_0420 and SCSRF_1030 each have a tree that takes this path.
  - In TreeLS's build and in the port's, that read returns the correct x centre, so production's numbers are right. The port now reads `xyr(0,0)`, the same number without the undefined behaviour. Checked on known circles against TreeLS and on both scans' full outputs.
- **Vector resized with three columns:** the circle fits call `rhsVector.resize(n, 3)` on a one-column vector, which only over-allocates. Now `resize(n, 1)`; same numbers.
- **Values read before they are set:** `HoughCircle` and the layer rasters' `min_z` and `max_z` have no starting values.
  - `treeHough` reads `min_z` for every layer that holds no points (hundreds of times per scan) to decide whether the stem circle moves up from the layer below. What it reads is whatever was in memory, so the stem points could differ between platforms.
  - On the scans checked with an instrumented build, the unset value was never above the 2.05 m test height, so it had no effect. The port now starts these at zero, which gives the same result here and the same result everywhere.
  - A slice with no circle candidate would return an unset circle. That did not occur on any scan checked. The port starts the circle at zero votes, so it fails the vote test.
- **Bounds-checked run:** all 27 scans run through the stem chain, noise test, box counts and fuel point metrics with every check on and no out-of-range access (`benchmarks/stem_bounds_check_run.sh`).

## The four NJPIP scans that fail at EROS

NJPIP_0037, NJPIP_0157, NJPIP_0273 and NJPIP_0552 fail every time in production at EROS, all inside `stemPoints`: a segfault in `houghStemPlot`, a segfault in the first data.table copy after it, or `recursive gc invocation` in `cleanFields`. Results are in `results/njpip_fast_pipeline.csv` and `results/njpip_hough_layer.csv`.

| Scan | Trees | Top point on a layer boundary | Nearest miss |
|---|---|---|---|
| NJPIP_0037 | 25 | 2 | 4 mm |
| NJPIP_0157 | 55 | 1 | 1 mm |
| NJPIP_0273 | 37 | 2 | 4 mm |
| NJPIP_0552 | 44 | 0 | under 0.005 mm |

- **Cause:** the Hough layer overrun above. Three scans have trees that trigger it here. The stray write lands in memory the next allocation or garbage collection uses, which fits all three tracebacks.
- **NJPIP_0552:** no tree triggers it on this machine, but one tree's top is within rounding error of a boundary, so a one-bit difference in normalised height on EROS's platform would. Its traceback, a null-address segfault inside `houghStemPlot`, is what the overrun gives when the memory past the list reads as an empty raster. This scan's cause is inferred, not reproduced.
- **Production here:** all four finish on this Windows machine. Whether the stray write crashes depends on what sits next to the list in memory, which differs by platform.
- **With the port:** all four finish in 28 to 38 s at 2.9 to 3.5 GB (production: 134 to 179 s, about 11 GB), match local production in every output, and pass the bounds-checked build. The fix guards the index itself, so it holds on any platform.
