# Spherical voxel engine (2026-11-02)

Phase 1 work, in `R/` and `src/` as the `IntELiMon` package. It has two paths:

- **Legacy:** `legacy_sphere_metrics()` reproduces the production 1.2.1 `s_*` metrics, including their
  known defects, so existing models keep working. These names, values and descriptions
  (`metrics_descriptions.csv`) stay frozen, and defects are not fixed in them.
- **Corrected:** `sphere_voxels()` and `summarize_voxels()` give a voxel product and new `sv_*` metrics,
  described in `sv_metrics_descriptions.csv`. All method fixes go here.

A stratum with the same label is not the same variable in the two families, so no `s_*` value should be
expected to match its `sv_*` counterpart.

The corrected values have not been checked against field data.

## Finding: production places voxels in the wrong directions

Production assumes every scan has azimuth -180° to 180° across columns (then negates x and y) and
elevation -60° to 90° up the rows. Measured from the returned points in 11 local scans
(`benchmarks/ptx_geometry.py`, `benchmarks/results/ptx_geometry.csv`):

| Grid | Scans | Azimuth | Elevation | Median direction error in production |
|---|---:|---|---|---:|
| 5280 x 2500 | 6 | Runs opposite to the assumption, with a different start on each scan | About -87° or -79° to 90° | 59-84° |
| About 5480 x 2700 | 5 | Close to the assumption | About -90° to 90° | 15-19° |

The error is the angle between each cell's production direction and the mean direction of its points.

- This has no effect on the proportions themselves, only on where they are placed. Production then
  assigns them to the wrong height strata and positions.
- The 5280 x 2500 azimuth depends on the scan, so production's voxels on those scans do not line up
  between visits or with the point cloud.
- All PTX transforms in these scans are identity, so the header does not correct this.
- 60 of the 123 production models use at least one `s_*` metric. They were trained on values with
  this error, so they may still predict well, but the metrics do not mean what their names say.

Effect of changing only the positions, on the same production proportions
(`benchmarks/results/sphere_geometry_effect.csv`):

| Metric | CORMP_0026 | TRAIN_0001 | AZCNF_0601 2022 | OKTLA_0155 |
|---|---:|---:|---:|---:|
| `s_lng_zero_per` | 94.7 to 93.7 | 96.0 to 95.5 | 98.3 to 98.5 | 98.9 to 99.1 |
| `s_l1_zero_per` | 90.1 to 73.3 | 91.6 to 67.2 | 93.5 to 55.3 | 98.9 to 55.3 |
| `s_l1_na_per` | 3.9 to 1.7 | 6.7 to 1.3 | 5.3 to 0.0 | 0.1 to 0.0 |
| `s_l5_prop_mn` | 1.21 to 1.03 | 0.52 to 0.41 | 0.05 to 0.01 | 0.03 to 0.01 |

The largest change is in the lowest stratum. Correct positions bring ground returns into it, which
the corrected path handles separately (see below).

## Legacy path

Checked against saved production intermediates (`benchmarks/sphere_reference.R`,
`benchmarks/sphere_compare.R`) on `CORMP_0026`, `TRAIN_0001`, `AZCNF_0601` 2022 and `OKTLA_0155`, which
cover both grids and include a grid not divisible by 10:

- `per_gap`, the gaps layer and all 40 proportion layers are identical.
- All 36 `s_*` metrics are exact on the locked packages. On `CORMP_0026` they are also exact on the
  current packages (lidR 4.2.1, terra 1.8-60), given the same DTM.
- `CORMP_0026` agrees with the live API to within 5e-13, which is the API's rounding.

Production's first-shell ties depend on its k-d tree, so this path keeps `Morpho::mcNNindex` for that
search. It is the only reason the kd-tree remains.

## Corrected path

- **Counts:** one pass over the file, without holding pulses in memory.
- **Geometry:** a cell with at least 5 returns uses the mean direction of its points. Other cells take
  azimuth from their column's points and elevation from a fitted grid. On cells with points, that
  fallback is 0.9-2.4° off at the median and 1.2-3.9° at the 95th percentile, on four scans tested.
- **Lost pulses:** a no-return pulse passes through every shell only at or above the horizon. Below it,
  the pulse should have reached the ground, so its return was lost. This also stops rows outside the
  scanner's field of view from reading as empty space.
- **Evidence:** every voxel keeps `entering` and `hits`, a Jeffreys 95% credible interval, and a status.
  Fewer than 5 entering pulses is `low_evidence`, none is `unobserved`.
- **Ground:** a voxel whose cell can reach the terrain has status `ground` and is left out of the
  vegetation metrics.
- **Volume:** weights use true voxel volume from the measured steps.
- **Density:** plant area density uses Beer-Lambert over the radial path, with G = 0.5.

Stratum metrics include `unobserved_per`, `empty_per`, `occupied_per`, `p_mn`, `pad_mn`, `pai`,
`ci_width` and `ground_excluded_per` (`benchmarks/results/sphere_voxel_metrics.csv`).

| `sv_all_*` | CORMP_0026 | TRAIN_0001 | AZCNF_0601 2022 | OKTLA_0155 |
|---|---:|---:|---:|---:|
| `unobserved_per` | 7.8 | 2.2 | 0.8 | 0.2 |
| `empty_per` | 86.6 | 93.7 | 98.2 | 99.4 |
| `occupied_per` | 5.6 | 4.1 | 1.1 | 0.4 |
| `pai` | 3.06 | 1.94 | 1.14 | 0.21 |

`CORMP_0026` has a production `LAI` of 2.35 from a different method, so the two are not directly
comparable.

## What the `s_*` strata actually sample

Traced on 4 scans with `benchmarks/sphere_meaning.R` (`benchmarks/results/sphere_meaning.csv`):

| Stratum | True pulse elevation, median | Read at true range, median | Truly below ground | Truly in the named stratum |
|---|---:|---:|---:|---:|
| `l1` to `l4` | -9.5° to -26° | 10.5-11.5 m | 53-100% | 0-4% |
| `l5` | 58-59° | 22.5-23.5 m | 2-8% | 87-94% |

- `l1` to `l4` are not height strata. They mostly read pulses aimed 10-26° below horizontal, at a range
  beyond where those pulses reach the ground. Except on `CORMP_0026`, 80-100% of their proportion comes
  from voxels within 0.5 m of the terrain, and on `CORMP_0026` it is 46-56%.
- `l5` is close to its name, and works as interception in an upward cone. On sparse scans much of its
  small proportion still comes from near the terrain (38% and 69% on `AZCNF_0601` and `OKTLA_0155`).

**Proposed definition, not yet tested:** treat them as directional interception statistics, by true
elevation band and range, with no height claim. This does not depend on the DTM or the azimuth, so it
should hold across scanners and visits. Whether it predicts as well as `s_*` needs refitting the
models on sites held out of the fit.

## Corrected `prop` metrics

The legacy descriptions say `prop_*` covers locations "not zero or occluded", but a filter error keeps
both, and on 21 stratum values from 4 scans the four statistics largely follow `na_per` (rank
correlation 0.99-1.00 in size). `sv_*_prop_*` applies the stated definition: observed voxels with at
least one hit, on a 0-1 scale, weighted by volume. 44 of 123 production models use the legacy version.

On 24 stratum values from 4 scans, rank correlation with `occupied_per` is 0.05-0.17 in size, and with
`unobserved_per` 0.38-0.73, so they are no longer a restatement of occlusion.

`sv_l5_prop_mn` is 0.333-0.339 on all 4 scans, although occupied volume differs about 23-fold, so it may
carry little stand-level signal. It is not a low-pulse artifact on `CORMP_0026`: only 6.9% of hit voxels
above 2 m have a single hit, and the mean rises with entering pulses (0.40 at 80 or more). It may reflect
how much of a cell one object fills, which has not been tested. `sv_*_p_mn` includes empty voxels and
does vary with stand density.

## Ray length by polar angle band

`pulse_length_metrics()` gives the `pl_*` metrics: an occlusion measure over the whole scan, with no plot
clip. `sv_*` and `s_*` keep the 15 m clip. Polar angle is 0 at the zenith and 90 at the horizon. Results for
11 scans are in `benchmarks/results/pulse_length.csv`, and descriptions are in `sv_metrics_descriptions.csv`.

There are 30 metrics: `pl_max_distance`, then for each band `ret_mean`, `ret_sd`, `ret_mode`, `ret_min` and
`ret_max`, plus `return_per` for every band except over 120. That band has none because how far it extends
depends on the scanner: returns end near 135 on 5280 x 2500 grids and near 152 on the others.

- **Weights:** each degree of elevation is weighted by its cosine, because equal rows cover less of the
  sphere toward the zenith.
- **Unfired columns:** columns with no returns at all are not counted. There are 126-198 on the 5280 x 2500
  grids and 1 on the others. Voxels in them are dropped too.
- **Bands with under 0.1% returns:** nothing stops their rays, so `ret_mean`, `ret_mode`, `ret_min` and
  `ret_max` read as the farthest return in the scan, and `ret_sd` as 0.

**All `pl_*` and `sv_*` metrics are finite, so they can be model inputs** (decided 2026-11-02). `sv_*` strata
with no observed voxels read 100 for `unobserved_per`, 1 for `ci_width` and 0 for the rest. The voxel product
itself still uses `NA` for a voxel with no pulses, and legacy `s_*` values are left as production gives them.

Removed, decided 2026-11-02: all `ray_*` metrics, which closely followed `return_per` (rank correlation -0.97
to -1.00 for `ray_mean` on 11 scans) and also took on the noise of the farthest return.

What the results show on the 11 scans:

- **`ret_mean` and `return_per` overlap more once filled:** rank correlation is 0.19-0.71 in size on scans with
  returns, and 0.68-0.79 with filled bands included.
- **Filled bands sit far from the rest:** in the 0-30 and 30-60 bands, 3 of 11 scans are filled and read 53.3-56.6 m,
  while the other 8 read 5.9-18.9 m. Such a gap can have a large effect on a linear fit. On these scans, `return_per`
  in the upper bands is either 0.0 or at least 15, so none sit near the 0.1% threshold.
- **Filled values carry the noise of the farthest return,** which is set by very few points: it is 47.0-58.4 m,
  while 99.9% of returns fall within 31.7-52.6 m. `AZCNF_0601` has no returns in its top two bands at either
  visit, but `ret_mean` there reads 53.3 m in 2022 and 54.7 m in 2025.
- **`ret_max` often equals the farthest return in 60-90:** on 8 of 11 scans.
- **The bands below the horizon track scanner height:** `ret_mean` rank correlation is 0.72 at 90-120 and 0.86
  over 120.
- **Predictive value is untested.**

## Speed and memory

`CORMP_0026`, laptop with a warm file cache. Process peak includes about 0.25 GB for loading packages.

| | Production | Legacy | Corrected | Proposed target |
|---|---:|---:|---:|---:|
| Time for the stage (s) | 53.6 | 3.2 | 2.9 | under 10 |
| Peak resident memory (GB) | 11.0 | 1.84 | 1.32 | under 1 |

The production memory figure is from the whole reference script, and its peak is in the spherical
stage. Earlier profiling reported 16.2 GB from R's own `gc()` counters, which measure something
different. Times across the four scans are similar (`benchmarks/results/sphere_time.csv`). A compressed
voxel file is about 30 MB per scan.

## Tests

`tests/testthat/test-sphere.R` builds PTX files with known answers: 27 test groups and 110 checks, all
passing on Windows with current packages. One test pins the legacy filter and scale so they cannot be
fixed by accident. They cover counts, line endings, malformed files, both
azimuth directions, placement against known targets, occlusion, lost pulses, total volume against the
sphere, known extinction and ground handling. One of them found a real gap during development:
terrain hits were escaping the ground flag at grazing angles.

## Limits

- No field or independent check of `sv_*` values yet. The tests show the arithmetic and geometry are
  right, not that the estimates match real vegetation.
- Only one return per pulse is available, and lost returns above the horizon read as sky.
- The 1 m shells are coarse for the 0.5 m strata. About half of the lowest stratum's volume is left out
  as `ground` (47-57% on these scans), so finer shells near the ground are worth testing.
- Direction fits assume a regular grid, and tilt is only captured where cells have points.
- G = 0.5 is an assumption, and density includes wood.
- Not yet run on Linux, which the roadmap requires, and not yet connected to a full 2.0 pipeline. The
  DTM here still comes from production code.
- Peak memory is above the proposed 1 GB target.
