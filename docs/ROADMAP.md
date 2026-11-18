# IntELiMon 2.0 roadmap (draft)

Status: proposal for review. Targets below are proposed, not yet measured. Method changes go to
the IntELiMon Science Advisory Panel before release.

## Where 1.2.0 stands

### Speed and memory

One scan on the laptop (i7-1360P, 16 GB RAM): `CORMP_0026_20241003_2.ptx`, 421 MB, 5280 x 2500.
Single run with a warm file cache, using `benchmarks/profile_legacy.R`. Step detail is in
`benchmarks/results/legacy_CORMP_0026.csv`.

| Stage | Time (s) | Peak R heap (GB) |
|---|---:|---:|
| PTX to LAS, ground, DTM, box count, noise filter, normalize, thin | 25.2 | 2.7 |
| Height-bin metrics | 5.0 | 3.5 |
| Spherical voxels | 48.5 | **16.2** |
| Stem map and inventory | 37.8 | 5.2 |
| LAD, area, fuel volumes | 3.5 | 3.0 |
| Fuel and shrub segmentation, CWD | 32.8 | 3.7 |
| **Total** | **152.8** | **16.2** |

- Memory is the main limit. The spherical stage peaks at about the laptop's whole RAM.
- Two `fastPointMetrics(ptm.knn(25))` calls take 58 s, 38% of the run.
- `binRad` and `toRast` take 34 s and cause the memory peak.
- One timed scan does not represent the range of sites. Benchmark a varied set before setting
  final targets.

### Defects

| # | Issue | Location in legacy script | Evidence | Affects |
|---|---|---|---|---|
| 1 | `data != 0 \| data != 11000` is always true, and the divisor is 100 on a 1000 scale | `summarizeSpheres` | r = 0.9999 with `s_*_na_per` across 42 scans | `s_*_prop_mn`, `_sd`, `_sk`, `_ku` |
| 2 | Unqualified `knn()` resolves to `lidR::knn`, so the script stops | `nnFilter3` | Reproduced with lidR 4.2.1 | Home version and public release |
| 3 | `tlsNormalize()` does not exist in the `spokswinski/TreeLS` fork | Main loop | Reproduced with fork 2.0.5 | Home version and public release on the fork |
| 4 | Volumes divide by 10, not 1000 | `GCvol`, `USvol`, `MSvol`, `OSvol` | `GCvol` = 9.81 in the benchmark run; past outputs are about 0.11 | Home version and public release |
| 5 | `gaps` layer duplicates the r = 0.5 shell | `summarizeSpheres` | Code reading | Spherical values in the first metre |
| 6 | Areas use fixed 3600 and 900 cell counts | Main loop | `canopyCover` reaches 1.012 | `canopyCover`, `nonocarea`, per-area metrics; any other radius |
| 7 | Sky-first MacArthur-Horn on a voxel-thinned TLS cloud | `ladVoxels` | Code reading | LAI family |
| 8 | Layer ranges overlap at index 3 and 9 | `lai()` calls | Code reading | `ULAI`, `MLAI`, `OLAI` |
| 9 | FHD and Gini-Simpson use `lad/100`, which does not sum to 1 | `FHiD`, `GS` | FHD range 0.004-0.198 | `FHD`, `GiSimp` |
| 10 | Ground points stay in fuel strata (`Classification < 18`) | Main loop | Code reading; confirm intent | `GCvol`, `fuel0_3*`, downstream fuels |
| 11 | Hard-coded FOV (-60 to 90) and layer count (3:42) | `toRast`, `toProportions` | Code reading | Other scanners, other `binMax` |
| 12 | Fixed 5 cm noise threshold regardless of range | `nnFilter2` | 11 scans: removes 7-13% of points at 10-30 m, against 1-2% with a threshold that follows the beam. See [noise_filter.md](noise_filter.md) | Far points and upper canopy |
| 13 | One failed scan stops the batch; no resume | Main loop | Code reading | Batch runs |
| 14 | RANSAC DBH fit runs with no fixed seed, so repeat runs differ | `tlsInventory` | 3 runs: stem DBH differs by up to 2.8 in; `Basalarea` by 1.4% | `TBA`, `Basalarea`, `MDBH`, inventory |
| 15 | Stem results do not reproduce across environments | Production 1.2.1 with locked packages on Windows vs EROS API | Everything up to the stem map is exact, but the API has 48 stems vs a stable 51 locally. EROS has also documented that it cannot reproduce values exactly; Linux is more consistent, but stem finding still varies | Stem and fuel metrics |
| 16 | A large circle can fit the near side of a small stem, and `Error` does not flag it | `tlsInventory` | API tree 19: 49.05 in, `Error` 0.0004; the same stem fits about 6-7 in locally | `TBA`, `Basalarea`, `MDBH` |
| 17 | Voxel directions assume a fixed azimuth and an elevation of -60 to 90, which do not match the scans | `toRast`, `summarizeSpheres` | 11 scans: median direction error 59-84° on 5280 x 2500 grids and 15-19° on about 5480 x 2700 grids. See [spherical_voxels.md](spherical_voxels.md) | All `s_*` metrics |

Defects 2-4 and the normalization difference are fixed in
`fws-lidar-development/scripts/IntELiMon_1_2_0.R`. The rest are in all copies read so far.

## Implementation decision

2.0 stays in R, with Rcpp for the slow routines (decided 2026-11-02). Rewrite the spherical voxel
engine, neighbour features and stem steps, which are about 30% of the 1.2.1 script and 76% of its
runtime, and replace TreeLS. Timings from `benchmarks/python_kernels.py` show what the improved
data flow can achieve, but they are not targets for the R code until measured there.

## Design principles

1. Every published metric has a test on a synthetic scan with a known answer.
2. New and legacy values are compared on the same scans, and every change is explained.
3. The pipeline is staged, restartable and independent per scan.
4. Output is typed and versioned, with no parameters or units hidden in code.
5. The same scan, version and configuration give the same results on repeat runs and across
   supported operating systems, within a stated tolerance.

## Phase 0: Foundations

- Choose the baseline and implementation language (see Open decisions).
- Assemble a reference scan set covering forest types, densities, slope, and sparse or no-tree
  cases. The existing `.ptx` files can seed it, including `OKTLA_0155` for low stem counts.
- Build synthetic scans with known stems, gaps and voxel densities.
- Build a regression report comparing any two versions, scan by scan and metric by metric.
- Use the production script and locked packages (`fws-lidar-development (3).zip`) as the baseline.
  EROS cannot rerun scans, so API values are the only production record and repeat runs must be
  local.
- Set comparison rules by metric group:
  - Metrics upstream of the stem map must match the API exactly on the locked packages.
  - Stem-dependent metrics are compared to a noise floor measured from repeat runs across the
    reference set, since production cannot serve as an exact reference for them.
- Run the 2.0 test suite on both Linux and Windows from the start.

## Phase 1: Spherical voxel engine

Addresses speed and accuracy together, and is the best first target.

**Status:** first version in `R/` and `src/`, with results in [spherical_voxels.md](spherical_voxels.md).
The `s_*` metrics reproduce production exactly on 4 scans. Corrected metrics need field checks, a Linux
run and connection to a full pipeline. Peak memory is 1.32 GB, against the target below.

- Replace the 40 per-pulse columns and raster stack with one pass over pulses: compute a
  (azimuth, elevation, range) bin for each pulse, then accumulate hits and pulses entering.
- Read FOV and grid from the scan, and handle the transformation matrix in the PTX header.
- Replace the k-d tree lookup with a direct Cartesian-to-spherical index calculation. Verify
  azimuth alignment against real points, because the current sign flips are untested.
- Report the pulses behind every estimate. Replace "occluded only if p == 1" with a minimum
  pulse count and a Beta-Binomial credible interval, so one pulse does not read as certainty.
- Derive plant area density from transmission with path length (Beer-Lambert), and use it to
  replace the current LAD. Account for no-return pulses, which may be sky or lost signal.
- Weight by true voxel volume rather than equal-angle cells.
- Write the voxel grid as a product, not only plot summaries.

Proposed target: under 1 GB peak for this stage, and under 10 s on the benchmark scan.

## Phase 2: Stem segmentation

Measure first, then change the method.

- **Scoring:** match detected stems to field trees. Report recall, precision, DBH bias and RMSE,
  and height error, split by distance from scanner and by DBH class. Single-scan detection
  falls with distance, so plot-wide averages would hide the main failure.
- **Baseline:** score the current method, including the effect of `min_votes = 1` and the 50 cm
  Hough limit. Score repeat runs, so the baseline is a range and not one result.
- **Repeatability:** fixed seeds, results independent of thread count, and no dependence on
  hash-table or platform ordering. Trace why the stem map differs across environments, since a
  fixed seed alone will not settle that.
- **Improved geometric method, without TreeLS:**
  - Range-adaptive filtering and vertical-feature detection.
  - Fits across several heights, tied together by a taper model, so shrubs at 1.3 m do not
    decide DBH.
  - Arc-coverage limits, because a single scan sees under half of a stem.
  - A per-tree confidence score and reason for rejection.
- **Implementation:** an Rcpp stem map and fitting routines that replace the TreeLS calls.
  Deep learning segmentation is out of scope for 2.0.
- **arbor as a candidate:** score its stem finding and wood/foliage separation on the same
  field-matched scans, but not its DBH on single scans without changes. See
  [arbor_evaluation.md](arbor_evaluation.md).
- **Stand estimates:** correct stems per area and basal area for non-detection, using
  distance-sampling and shadow-area methods (e.g. Ducey and Astrup 2013; Seidel and Ammer 2014;
  check citations before use).

Proposed target: no regression against baseline at any distance class, with the specific accuracy
goal set after the baseline is scored.

## Phase 3: Metric pipeline

- Replace the copy-pasted stratum blocks with one configured function.
- Share one ground model across all stages, computed once per scan.
- Reduce the two kNN passes to one shared feature computation, compute it only where needed, and
  parallelize it. Read each PTX once.
- Fix defects 5-13 with tests. Compute areas from the actual plot geometry.
- Add a per-scan QC record and failure isolation. Failed scans are logged and the batch continues.

Proposed target for the whole pipeline: under 60 s and 4 GB on the benchmark scan.

## Phase 4: Paths to predictive modeling

Goal: better prediction without adding many metrics. Current held-out skill and a proposal for a smaller metric set
are in [metric_strategy.md](metric_strategy.md).

- **Feature table:** Parquet with typed columns, units, method version and QC flags, joinable by
  a parsed plot ID and date. The current wide CSV stores values through a character matrix.
- **Three levels of data:** plot metrics, per-tree tables with confidence, and 3D voxel grids
  with uncertainty.
- **Training framework:** leave-site-out and repeated-visit-aware cross-validation. Random row
  splits, as in `GBM_IntELiMon.R`, can leak when one plot appears at several dates.
- **Model registry:** each model records training data, feature version, validation scores and
  valid range. Prediction warns outside that range.
- **Prediction uncertainty:** prediction intervals carried through to fuel loads.
- **Fire model handoff:** direct voxel export to FastFuels and QUIC-Fire, building on
  `intelimon_surface_fuels.R`. Canopy bulk density from measured voxels could replace the
  currently absent value, subject to validation.
- **Migration:** existing models use affected metrics, so audit the Dashboard and DST models for
  defects 1 and 4 and retrain them on 2.0 features.

## Phase 5: Release

- Containerize for the WIFIRE Commons deployment, and update the Dashboard and DST data contracts.
- Publish a 1.x-to-2.0 crosswalk showing which metrics changed and by how much on the reference set.
- Panel review, then release as 2.0.0 under the existing versioning rules, since the schema changes.

## Open decisions

1. **Starting code:** production 1.2.1 is the comparison baseline; confirm it also replaces the
   home version as the code that 2.0 starts from.
2. **TreeLS replacement:** write new stem code, or adapt fork code and accept its license terms.
3. **Field data:** location of measured trees for stem validation.
4. **Public 1.2.0:** whether to patch defects 2 and 4 in the released scripts ahead of 2.0.
5. **Backward compatibility:** decided 2026-11-02: 2.0 outputs the `s_*` metrics unchanged as legacy
   metrics with their existing descriptions, and all fixes go in the new `sv_*` metrics. Still open:
   when legacy metrics can be retired, which depends on retraining the models that use them.
6. **Scanner scope:** local scans fall into at least two grids (5280 x 2500 and about 5480 x 2700);
   confirm which scanners and formats (such as E57) 2.0 must support.
7. **Voxel geometry in production:** how and when to raise defect 17 with EROS and the Science
   Advisory Panel, given that 60 of 123 production models use `s_*` metrics.
8. **Noise filter and legacy metrics:** a range-adaptive filter changes predictors in all 123 production
   models, so decide whether legacy metrics keep the fixed filter. See [noise_filter.md](noise_filter.md).
9. **Metric set and retraining:** whether to recalculate all models and publish a smaller core set, which would
   replace decisions 5 and 8. See [metric_strategy.md](metric_strategy.md).
10. **Package license:** decided 2026-11-13: GPL-3, because the ported TreeLS code is GPL >= 3. See `COPYING`. The leafR-derived LAD functions in the pipeline script need their original licence confirmed (leafR was archived on CRAN on 2026-03-21).
