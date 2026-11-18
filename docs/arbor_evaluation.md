# arbor evaluation (2026-11-02)

Evaluated [r-lidar/arbor](https://github.com/r-lidar/arbor) as a stem-finding option for IntELiMon 2.0.

**Status:** field results are under [Field test](#field-test-2026-11-03). Earlier sections use one scan
(`CORMP_0026_20241003_2`) compared with production 1.2.1 and no field measurements, so they show
differences, not which method is more accurate.

Versions: stock runs used arbor 1.1.3 from r-universe. The patched run used the 1.1.4 source
(commit a81fc09). Both used lidR 4.3.3.9000, in isolated libraries.

## Recommendation

Do not use arbor as a replacement for stem DBH yet, or adopt its stem finding without a way to
reject false stems. Keep it as a Phase 2 candidate for stem finding and wood/foliage separation,
and score it on field-matched scans. Do not tune arbor from the current `fDim`.

## Results

| | Production 1.2.1 | arbor stock | arbor patched |
|---|---:|---:|---:|
| Trees reported (>= 2 m) | 51 | 121 | 121 |
| Production stems with an arbor tree nearby | n/a | 47 of 51 | 47 of 51 |
| Trees with a direct DBH measurement | 51 | 17 | 33 |
| Trees from allometry only | 0 | 103 | 86 |
| Largest DBH within 15 m (in) | 20.9-24.4 | 12.2 | 13.7 |
| Basal area within 15 m (ft²) | 27.7-28.6 | 13.2 | 21.6 |
| Run time (s) | 37.8, stem stage only | about 21, whole pipeline | 18.8, whole pipeline |

For stems measured by both, patched arbor differed from production by a median of +0.55 in, with
a mean absolute difference of 2.27 in. Production's own run-to-run mean absolute difference was
0.56 in.

The patch lowered the fit arc limit from 180° to 120°, and the seed limits from 130° and 140° to
100°. These values were chosen to test the idea and have not been calibrated.

## Why stock arbor struggles with single scans

- `FitQuality::standard_preset()` requires more than 180° of arc for a direct radius measurement.
  One scan position generally cannot see that much of a stem.
- Trees without a measurement get a DBH from an allometry, by default `Griese2025`.
- Some large production stems are short in arbor. Stem 52 is 26.9 m tall in production and 5.0 m
  in arbor, so segmentation may be losing the upper stem. Patching did not change this.
- The package was designed for mobile scanning, which sees stems from many sides.

## Tuning

Every pipeline function takes `params = arbor_parameters_default`, a nested list of about 40
values. They are deliberately undocumented, but they work. A sweep of `min_passage`, `max_gap`,
`k_neighborhood_connectivity`, `cut_above_ground` and `slice_at` moved the tree count between 205
and 256, and basal area only between 12.8 and 14.3 ft².

Limits that are not parameters, and need a fork or upstream change:

- Arc and inlier limits in `fitting_quality.h` and `is_valid_circle()`
- RANSAC tolerances
- The 50-point minimum for a measurement
- `safe_zone`, which exists as a parameter but is overridden by a local constant

## fDim as a tuning input

The current `fDim` mostly tracks how many points a scan captured:

- Rank correlation with occupied 2 cm voxels across 42 scans: 0.91
- Rank correlation with point count across 8 scans: 0.90
- Rank correlation with `TreesN`: 0.38
- Range across 42 scans: 0.562-0.608

The fit includes boxes up to 51.2 m. TreeLS anchors its grid on the scanner, so the largest boxes
mainly count how the plot splits around the origin.

A better design, if field data supports it:

1. Use direct inputs: point density by range, and a box-count slope limited to about 0.1-1.6 m.
2. Choose among a few fixed parameter tiers, rather than a continuous adjustment per scan.
3. Fit the tiers on field-matched scans and test them on sites left out of the fit.
4. Write the tier into the output.

Per-scan tuning has a monitoring cost. If the parameters change between visits to a plot, part of
any measured change may come from the settings.

On the later field scans `fDim` follows stem density much more closely than the `TreesN` figure above suggests. See
[Setting class limits from fDim and fInt](#setting-class-limits-from-fdim-and-fint).

## Other considerations

- **Speed:** arbor replaces the stem stage but not the fuel neighbour pass (30 s) or the spherical
  stage, which sets the 16.2 GB memory peak. Memory use of arbor itself was not measured.
- **Repeatability:** two stock runs gave identical DBH. Its code avoids platform-dependent
  shuffling. Thread-count and cross-platform results are untested, because
  `set_lidr_threads()` did not change arbor's thread count.
- **Dependencies:** requires lidR >= 4.2.2. This was a conflict while production was locked to lidR 4.1.1; the project now
  targets lidR 4.3.3 (DESCRIPTION), so arbor can run in the same session. It installs from r-universe, and it imports `rgl`.
- **License:** GPL-3, the same as TreeLS and lidR.
- **Stability:** one maintainer and frequent releases, so 2.0 should pin a version.

## arbor stem finding with the production DBH fit

Same scan and same caveat: production is the comparison, not the truth. `benchmarks/arbor_export.R`
runs stock arbor to tree instances. `benchmarks/arbor_own_dbh.R` copies its labels to the production
normalized cloud on the locked packages, then runs the unmodified `tlsInventory` fit 5 times. Each
stem's DBH below is its median across runs, and stems match production within 0.5 m. Results are in
`benchmarks/results/arbor_own_dbh_*_CORMP_0026.csv`.

| Within 15 m unless noted | Production | `arbor_map` | `arbor_hough` | `arbor_wood` |
|---|---:|---:|---:|---:|
| arbor replaces | nothing | `treeMap` | `treeMap`, `treePoints` | also `stemPoints` |
| Stems | 50 | 88 | 104 | 104 |
| Basal area, per run (ft²) | 27.5-30.4 | 92.5-121.2 | 80.8-96.0 | 246.2-306.0 |
| Largest DBH, per run (in) | 23.7-31.2 | 60.1-82.8 | 51.7-82.2 | 159.9-185.1 |
| Production stems matched, of 51 (all ranges) | n/a | 45 | 44 | 44 |
| Extra stems (all ranges) | n/a | 44 | 61 | 61 |
| DBH mean absolute difference from production (in) | 0.64 run to run | 1.04 | 1.15 | 2.76 |
| Height mean absolute difference from production (m) | n/a | 0.41 | 3.89 | 3.89 |
| Run-to-run DBH mean absolute difference (in) | 0.64 | 1.25 | 1.00 | 1.70 |

- **Shared stems agree.** `arbor_hough` differs from production by 0.67 in without production stem
  36, close to production's own run-to-run difference. That stem fits 24.7 in on an 18.6° arc in
  production and 3.1 in on a 246.5° arc in `arbor_hough`, which suggests the production value is the
  false fit in defect 16. A field measurement is needed to confirm it.
- **Measured DBH improves over arbor's own fit.** All 105 `arbor_hough` candidates get a DBH without
  changing arbor's code, against 17 measured by stock arbor and 33 patched.
- **False or unverified stems are the blocker.** The extra stems account for most basal area. One
  `arbor_hough` fit (74.6 in, no arc on the circle) contributes 30.3 ft². 39 of its 61 extras have
  another stem centre within 1 m, so some may be duplicates or branches, but others may be real
  stems that production misses.
- **No screen tested separates them cleanly.** In `arbor_hough`, requiring height of at least 5 m
  gives 66 stems and 34.7 ft², and keeps 41 of 43 matched stems and 25 of 61 extras. An arc of at
  least 60° keeps 59 of the 61 extras. These screens were picked on this scan and are not validated.
- **Height needs another source.** arbor instances are short for many stems (`arbor_hough`: 20
  matched stems differ by more than 2 m). The 1 m crop in `arbor_map` restores height, but neighbours
  can overwrite a crop and it fits false stems more often.
- **Repeatability is only partly fixed.** Two arbor runs gave identical labels, but the unseeded fit
  still varies, and more than in production because of the poorly constrained stems.
- **Speed:** the stem stage takes about 26 s for `arbor_hough` against about 38 s for production.
  That includes 2.4 s to copy labels, and it needs two package libraries in this test.

## Field test (2026-11-03, rerun 2026-11-04)

18 scans at two sites (GAFSQ, SCSRF), three density classes, 181 inventoried stems of at least 10.1 cm
in 10 m plots. `benchmarks/arbor_field_run.sh` runs the variants, `benchmarks/arbor_field_score.py` and
`benchmarks/arbor_field_screen.py` score them, and results are in `benchmarks/results/arbor_field/`.

Scans are not north-aligned, so each field map is rotated onto its scan using DBH-height points, with
no method's stems involved. Stems match one to one within 1 m. "Patched" arc limits were not calibrated.

**Correction.** The first run of this test built its clouds with a 1 µm LAS scale and an offset, where production uses
`lhead` with a 1 mm scale and no offset. Everything below was rerun with production's own `ptxToLas`, and a baseline
built this way matches locked production on CORMP for 66 of 69 metrics. The other 3 (TBA, Basalarea, MDBH) depend on
the unseeded fit. The largest effect was on production:

| Production, no screen | First run (1 µm) | Rerun (1 mm) |
|---|---:|---:|
| Largest fit within 10 m, per fit (cm) | 269-293 | 84-120 |
| DBH mean absolute error (cm) | 5.03 | 3.50 |
| Plot basal area mean absolute error (m²/ha) | 21.00 | 5.81 |

So the earlier finding that production's basal area error was about the same as unscreened `arbor_hough` came from this
defect. Why so small a change in the cloud moves the worst fits this much was not investigated. Plot 8715 still
ranges by 36.7 m²/ha across 5 fits of the same cloud, so these fits are fragile on either cloud.

| | Field | Production | `arbor_hough` | Stock arbor | Patched arbor |
|---|---:|---:|---:|---:|---:|
| Field stems found | 181 | 159 | 173 | 175 | 175 |
| Found if the map is turned away from its true rotation (chance) | | 20% | 29% | 31% | 31% |
| Found within 0.5 m | | 80% | 89% | 89% | 89% |
| Stems reported within 10 m | 181 | 202 | 419 | 472 | 472 |
| DBH mean absolute error (cm) | | 3.50 | 3.26 | 7.22 | 3.89 |
| DBH bias (cm) | | +1.45 | +0.84 | -7.21 | -2.54 |
| Height mean absolute error (m) | | 1.96 | 2.55 | 2.44 | 2.44 |
| Plot basal area mean absolute error (m²/ha) | | 5.81 | 23.90 | 6.75 | 1.92 |
| Plot stem count mean absolute error | | 1.61 | 13.22 | 16.17 | 16.17 |

- **Detection improves, especially for small stems.** Stems of 10-20 cm are found 95% of the time by
  `arbor_hough` and 83% by production.
- **Extra stems remain the blocker.** `arbor_hough` reports 2.3 times the field count, and worst in low
  density (72 reported, 18 inventoried). Stock and patched extras are mostly under 10 cm, so they could be
  real stems below the field limit, but those DBH values are mostly allometry.
- **Production's basal area error comes from two dense plots.** Its median plot error is 1.43 m²/ha, while plots 8715
  and 8714 report 59 against 11 and 49 against 18. The supplied IntELiMon list has the same problem on other
  plots (2462: 147 against 21; 8715: 109 against 11).
- **Measured DBH in patched arbor is the most accurate:** 1.83 cm mean absolute error on 131 stems, against
  10.02 cm on the 44 from allometry. Using measured trees alone finds only 72% of stems.

### False-stem screens

Each screen was picked from a grid on one site and scored on the other, then the two were pooled.

| Held-out result | Production | `arbor_hough` |
|---|---:|---:|
| Field stems found | 84% | 82% |
| Stems reported (181 in field) | 178 | 176 |
| DBH mean absolute error (cm) | 2.88 | 2.47 |
| Plot basal area mean absolute error (m²/ha) | 4.27 | 4.36 |
| Plot basal area bias (m²/ha) | +1.74 | +0.52 |
| Plot stem count mean absolute error | 0.83 | 1.50 |

The selected screens require a height of at least 8 m (one `arbor_hough` screen uses 5 m), and all but that one an arc of
at least 90°, so they would reject real stems shorter than that. Field stems go down to 4.4 m.

### Limits

- Two sites and 18 plots, with screens picked on a single other site. This is not enough to set final values.
- Matching at 1 m favours methods reporting more stems, which is why the chance row is shown.
- Rotations are weak on plots with few stems: 8726 has one stem and 2452 has almost no margin.
- Field distances may be to the stem face or centre, and scanner and plot centres may differ slightly.
- The field date and scan date differ by up to 2 days, and 3 of 181 stems are dead.

### Conclusion

Do not adopt `arbor_hough` unscreened. With a screen it improves DBH slightly over production with its own screen, but
finds slightly fewer stems, counts them less well, and has the same basal area error. Screening production's own stems is
the cheaper step and needs no new dependency, so test that first, on more sites.

### What the extra stems are

60 of the 245 `arbor_hough` extras from the first run were sampled by density class and by fitted DBH at or above 10 cm,
and mixed with 16 matched stems as blind controls. Each was labelled from side views and a DBH slice, with no field match
shown, and the labels were fixed before unblinding. They are one reviewer's reading of images, not field checks. Images
are in `benchmarks/results/arbor_field/extra_stem_sheets/`, labels in `extra_stem_labels.csv`. All 76 carried over to the
rerun by position, with a median move of 6 mm. The table below is from the first run, whose extras they were drawn from.

| Label | Sampled | Share of all extras, weighted | Share of extra basal area | Added basal area, mean plot (m²/ha) |
|---|---:|---:|---:|---:|
| Shrub or brush with no clear stem | 29 | 53% | 80% | 17.75 |
| Sapling or thin pole, true DBH under about 10 cm | 29 | 43% | 16% | 3.59 |
| Tree of about 10 cm or more | 2 | 4% | 4% | 0.81 |
| Fragment of another stem | 0 | | | |

- **Controls:** 15 of 16 were labelled trees. The other was a 2.3 m piece of an 80.6 cm stem on plot 8726, so arbor
  split that tree and the piece matched the field stem. The controls did not test the sapling label.
- **Almost none are false returns.** The extras are mostly real vegetation that the field protocol excludes, so
  separating stems by size matters more than rejecting noise.
- **The basal area error is a fit problem.** No shrub had an acceptable circle fit, with a median of 26 cm on brush
  that has no single stem. 10 of 29 saplings were also oversized or poorly fitted.
- **Possible field misses are rare.** Stem #34 (31 cm, 9.4 m from the scanner, 5.4 m from any field stem) could be
  outside the true plot boundary. Stem #45 (17 cm) stands 0.4 m from another candidate, by a field stem.

### Classing instances before the DBH fit

Proposal: sort each arbor instance into tree, sapling or shrub, fit DBH on trees only, and pass the classes to later
steps as production does with stem points (class 20) and shrubs (class 21). `benchmarks/arbor_stem_shape.R` measures
instances without a fit, and `benchmarks/arbor_stem_classes.py` chooses rules on one site and scores the other.

A first prototype based on points within 10 cm of the densest spot found 76% of stems and only 44% in low density,
because large trunks read as scattered brush. The current version finds a circle in three layers only to judge
shape and reports no DBH from it. It uses the share of points on that circle, the width across them, and the height
reached by following wood points upward with gaps of up to 1 m.

A stem is a shrub with under 50% of points on a circle. Otherwise it is a tree at 8 cm width and 5 m height or more, and
a sapling if not. Trees within 1 m merge. Limits fitted per site were unstable (8 and 12 cm width), and the 12 cm limit
rejected real 10-14 cm stems, so these were set from the protocol: 2 of 181 field stems are under 5 m, and one
scan sees somewhat less than a 10 cm stem's full diameter. They were set after seeing these plots and are not held out.

| | No classes | Fixed class rule | Height and fit filter, not held out | Held-out screen, arbor | Held-out screen, production |
|---|---:|---:|---:|---:|---:|
| Field stems found | 96% | 87% | 89% | 82% | 84% |
| Trees reported (181 in field) | 419 | 188 | 197 | 176 | 178 |
| DBH mean absolute error (cm) | 3.26 | 2.29 | 2.54 | 2.47 | 2.88 |
| Plot basal area error (m²/ha) | 23.90 | 2.91 | 4.03 | 4.36 | 4.27 |
| Plot basal area bias (m²/ha) | +23.55 | +0.89 | +3.16 | +0.52 | +1.74 |
| Plot count error | 13.22 | 1.06 | 1.33 | 1.50 | 0.83 |

- **By density, fixed rule:** stems found are 89% low, 84% medium and 88% high. By site, GAFSQ reports 112 of 114 and
  SCSRF 76 of 67.
- **Against unscreened production, by density:** basal area error is 4.71 against 13.95 m²/ha in high, 2.14 against 2.60 in
  medium, and 1.87 against 0.89 in low. So the gain is in dense plots, and low density gets slightly worse.
- **Stable limits:** width from 6 to 9 cm and height from 4 to 6 m leave stems found at 87-88% and basal area error at
  2.80-3.06 m²/ha.
- **Blind labels:** all 15 matched trees were classed as trees, 24 of 29 shrubs as shrubs, and 19 of 29 saplings as
  saplings, with 7 of those called trees. The labels were not used to set the rule.
- **Height:** the climb cuts matched stems with a height under 5 m from 9 to 2. On kept stems, mean absolute error falls
  from 2.39 to 2.11 m. Production's fit gives 2.37 m on the same stems.
- **Held out, the rule is not yet shown to win.** Rules fitted on one site and scored on the other find 73% of stems with
  a basal area error of 3.38 m²/ha. The fixed rule's better figures come from limits set after seeing these plots.

### Allowing for occlusion

A single scan cannot see every stem, and production divides by unoccluded area, so comparing stems reported with the
full inventory is the wrong test. `benchmarks/unoccluded_area.R` and `benchmarks/occlusion_score.py` re-score the
methods. A field stem counts as visible with at least 30 occupied 1 cm cells of DBH-height points within 30 cm of its edge.

- **Hidden stems:** 15 of 181 stems (8.3%) are not visible, and 11 of those have the line of sight mostly blocked. The
  other 4 may be map or position errors, including two on plot 2462 and one on 2455 with no nearby points and no blocker.
- **The area scaling looks right in 10 m.** Ground is seen in 91% of 1 m cells and 91.7% of stems are visible. By
  density, stems and ground are 91% and 92% in high, 90% and 89% in medium, and 100% and 92% in low.
- **Matches to hidden stems:** each method matches 8-9 of the 15 hidden stems, so these are probably wrong-stem
  matches, and stems found out of all 181 is overstated.

Density within 10 m divided by the visible ground area, against a field mean of 320 stems/ha and 18.77 m²/ha:

| Method | Visible stems found | Stems error (stems/ha) | Stems bias | Basal area error (m²/ha) | Basal area bias |
|---|---:|---:|---:|---:|---:|
| Production, no filter | 91% | 77.6 | +70.7 | 7.2 | +7.1 |
| Production, height 8 m and arc 90° | 89% | 51.9 | +37.8 | 5.3 | +4.6 |
| Arbor, no filter | 99% | 487.3 | +487.3 | 27.4 | +27.4 |
| Arbor, height 5 m and fit 10 cm | 92% | 61.4 | +61.4 | 5.4 | +5.3 |
| Arbor, class rule | 90% | 54.3 | +44.1 | 3.5 | +2.9 |
| Arbor, class rule with 60% on circle and 9 cm width | 88% | 42.7 | +24.6 | 3.2 | +2.6 |

Every method now overestimates, because false stems had been offsetting hidden ones in the unscaled comparison. The
filters were chosen and the class limits judged on that comparison, so they lean toward keeping too many stems. The
stricter limits were picked from these results and are not held out.

Field plots stop at 10 m, so production's 15 m calculation cannot be tested properly here, including whether detection
falls from 10 to 15 m, where ground is seen in only 82% of cells.

### Passing the classes through the fuel steps

`benchmarks/arbor_fuels.R` runs production's fuel steps on the locked packages for all 18 scans, on the same cloud and
with the 60% and 9 cm rule:

- **Trees only:** arbor tree stems are removed, and production's own shrub search and fuel steps follow unchanged.
- **Full classes:** the same stems, but arbor's shrub instances replace the shrub search, and saplings leave the shrub and
  fine fuel layers while staying in the fuel volumes.

There are no field fuel measurements for these scans, so this measures change, not accuracy. A metric counts as moved
with a rank correlation with production under 0.8 across the scans, or a median change over 25%. Run-to-run noise in the
fuel metrics was not measured, so small changes may be noise. Per-metric results are in
`benchmarks/results/arbor_field/fuels_compare.csv`, and per-model in `fuels_model_exposure.csv`.

| Metrics moved | Trees only | Full classes |
|---|---:|---:|
| Fuel volumes, CBH, canopy cover (10) | 0 | 0 |
| All fuel 0-3 m (8) | 0 | 0 |
| Fine fuel (8) | 0 | 3 |
| 1-10 hr (8) | 0 | 3 |
| 100-1000 hr (8) | 3 | 5 |
| Shrub points (8) | 1 | 7 |
| Shrub objects (11) | 0 | 9 |
| Tree metrics (7) | 1 | 1 |
| Models with at least one moved predictor, of 123 | 24 | 70 |

| Median across 18 scans | Production | Trees only | Full classes |
|---|---:|---:|---:|
| `TreesN` | 17 | 15.5 | 15.5 |
| `Basalarea` (ft²/ac) | 111.1 | 99.3 | 99.3 |
| `ShrubsN` | 20 | 20 | 71 |
| `MeanSA` (m²) | 3.65 | 3.67 | 0.46 |
| `shrubs_l1_cnt` | 85,064 | 87,972 | 53,188 |
| `fine_l1_cnt` | 475,234 | 475,916 | 504,094 |

- **Trees only barely moves the fuels.** Of the 5 metrics counted as moved, only `SDHT` has a median change above 5%, and
  4 models use it. The other 4 change by under 5%, and were counted because their scan rankings shifted. 25 models use some
  tree metric, and `Basalarea` has a median change of 14% per scan without counting as moved.
- **Full classes redefine a shrub.** `ShrubsN` has a rank correlation of 0.12 with production, and the mean shrub
  area falls by 86%. Models trained on production's shrub objects could not take these without retraining. Whether
  the new definition is better cannot be told from these scans.
- **Exposure is not prediction change.** These counts do not say how far any prediction moves. That needs full
  production metrics on these scans, with the models run on them.

### Setting class limits from fDim and fInt

`benchmarks/fractal_metrics.R` computes production's `fDim` and `fInt` for each scan, with a box-count slope limited to
0.1-1.6 m and lacunarity by height layer. `benchmarks/fractal_class_test.py` tests whether two tiers of limits, split
on a metric, beat one set. Results are in `benchmarks/results/arbor_field/fractal_class_test.csv`. Only limits applied after
arbor were tested, not arbor's own parameters.

- **`fDim` follows stem density here.** Rank correlation with field stems is 0.87, and it orders the density classes without
  overlap at both sites. These plots were selected by density class, with gaps in stem count, which helps that separation.
- **Point count does just as well.** It correlates 0.91 with field stems and 0.90 with `fDim`. With point count held
  constant, `fDim` keeps a partial correlation of 0.30 with stems and `fInt` 0.08. This is 18 scans, so neither is settled.
- **Tiers did not help.** Lower is better in the table, which adds basal area error (m²/ha) and plot count error.

| Limits | Held out by site | Held out by plot |
|---|---:|---:|
| One set | 6.75 | 4.19 |
| Two tiers on `fDim` | 6.05 | 4.24 |
| Two tiers on `fInt` | 5.97 | 4.66 |
| Two tiers on shuffled values, median | 6.0 | 4.7 |

  Held out by site, `fDim` tiers score the same as shuffled values, so that gain comes from having two sets of limits. Held
  out by plot, they do no better than one set, and 20% of shuffles score as well. No patchiness alternative clearly beat
  shuffled values: the best had 36% of shuffles as good by site and 23% by plot.
- **Stems lost to the classes are level across density:** 2 of 18 in low, 5 of 50 in medium and 12 of 113 in high. Stems that
  arbor misses outright are not: 0, 4 and 4, against 0, 5 and 10 hidden. So what rises with `fDim` is mostly occlusion, which
  class limits cannot fix.
- **One possible signal:** blind labels agree with the 60% and 9 cm rule on 90% of stems in plots with lower `fDim`, and 73%
  in plots with higher `fDim`. This rests on 76 labels clustered in plots, and tiers chosen on stems and basal area did not
  turn it into a gain.

Per-scan settings also carry the monitoring cost described under [fDim as a tuning input](#fdim-as-a-tuning-input).

### Setting arbor's parameters from density or fDim

`benchmarks/arbor_sweep_run.sh` reran arbor on all 18 scans at the default and 18 single changes to eight parameters, including
both directions from the default for each one that takes a number. Class limits stayed at 60%, 9 cm and 5 m.
`benchmarks/arbor_sweep_score.py` scores them, and results are in `benchmarks/results/arbor_field/arbor_sweep_plots.csv` and
`arbor_sweep_held_out.csv`. The test set beforehand was that a setting would be kept only if the best one differed by density
and also held when picked on one site and tested on the other. It did not hold, so the default stays.

| Setting (default) | Value | Score | Change, 95% interval | Low | Medium | High | Labels right of 76 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Default | | 3.32 | | 1.56 | 3.40 | 4.98 | 62 |
| `max_gap` (1 m) | 0.5 | 3.71 | 0.12 to 0.71 | 1.74 | 3.62 | 5.78 | 60 |
| | 2 | 3.57 | -0.03 to 0.64 | 1.43 | 3.59 | 5.70 | 60 |
| | 4 | 3.52 | -0.05 to 0.53 | 1.46 | 3.70 | 5.40 | 60 |
| Seed `min_passage` (15) | 8 | 3.78 | -0.05 to 1.06 | 1.57 | 4.19 | 5.59 | 59 |
| | 30 | 3.79 | 0.01 to 1.04 | 1.37 | 3.88 | 6.12 | 59 |
| | 60 | 3.63 | 0.01 to 0.66 | 1.59 | 3.65 | 5.66 | 60 |
| Seed `slice_at` (0.7-0.9 m) | 0.5-0.7 | 3.87 | 0.00 to 1.21 | 1.66 | 4.45 | 5.51 | 61 |
| | 1.1-1.3 | 4.65 | 0.37 to 2.62 | 3.20 | 4.80 | 5.96 | 60 |
| Wood likelihood `k` (80) | 40 | 4.99 | 0.34 to 3.37 | 3.12 | 4.41 | 7.44 | 59 |
| | 120 | 3.59 | -0.20 to 0.78 | 1.66 | 4.24 | 4.85 | 59 |
| | 160 | 4.02 | -0.12 to 1.96 | 3.28 | 3.72 | 5.04 | 60 |
| `high_pwood_threshold` (0.9) | 0.8 | 4.41 | -0.12 to 2.66 | 3.05 | 3.38 | 6.81 | 62 |
| | 0.95 | 4.08 | -0.09 to 2.00 | 3.26 | 3.50 | 5.47 | 60 |
| `medium_pwood_threshold` (0.75) | 0.6 | 3.57 | 0.05 to 0.50 | 1.52 | 3.74 | 5.45 | 62 |
| | 0.85 | 4.52 | 0.24 to 2.50 | 3.11 | 4.11 | 6.35 | 60 |
| `connected_components_min` (2000) | 500 | 3.69 | -0.03 to 0.85 | 1.38 | 3.59 | 6.09 | 59 |
| | 5000 | 4.27 | 0.14 to 2.20 | 3.20 | 3.96 | 5.67 | 61 |
| Oversegmentation solver (on) | Off | 3.58 | -0.05 to 0.75 | 1.61 | 3.41 | 5.72 | 62 |

Score is plot basal area error (m²/ha) plus plot count error, lower is better. The interval is a bootstrap over plots of the
change from the default, not corrected for 18 comparisons.

- **The default's lead is partly luck.** The earlier field run used the same default settings and scores 3.61, not 3.32, so
  that gap of 0.29 comes only from unseeded RANSAC draws. Five settings score under 3.61, by 0.09 at most, so those five and the
  default are effectively tied. The repeat gap is largest in high density, at 0.56 in GAFSQ and 0.90 in SCSRF, against
  0.03-0.18 elsewhere. `benchmarks/arbor_sweep_repeat.py` runs this check.
- **Moving a parameter the other way did not help.** Every parameter scores best at or near its default in both directions.
  The scores do not change steadily along most parameters: seed `min_passage` runs 3.78, 3.32, 3.79, 3.63 from 8 to 60.
- **One stem accounts for much of the worst scores.** Seven settings, all scoring 4.02 or worse, drop a stem of about 60 cm on
  plot 2452, which raises basal area error from -3.9 to about -12.9 m²/ha and adds 0.55 to the mean score. Both `k` 40 and
  `k` 160 lose it, and so do `high_pwood_threshold` 0.8 and 0.95. This is why low density jumps from about 1.5 to about 3.2 for
  those settings. Whether arbor or the class rule loses the stem was not checked.
- **Density did not separate the settings reliably.** In low density, `max_gap` 2 and seed `min_passage` 30 are ahead at both
  sites, by 0.05-0.25 on 6 plots, which is too small to matter. In high density, `k` 120 is the only setting ahead of the
  default, by 0.15 in GAFSQ and 0.11 in SCSRF, which is well inside the repeat gap, and it is 0.84 worse in medium density.
  Seed `min_passage` 8 gains 0.54 in GAFSQ high density and loses 1.76 in SCSRF, so the choice reverses by site. Plot 2457 has
  the largest error under every setting but `k` 160, from 12.6 to 18.5, and is a quarter of the default's score.
- **`fDim` tiers did not hold.** With more settings to choose from they got worse, as a choice that fits noise would.

| Choice | Held out by site | Held out by plot |
|---|---:|---:|
| Default | 3.32 | 3.32 |
| One setting chosen on the training plots | 3.91 | 3.32 |
| Two tiers on `fDim` | 4.23 | 3.47 |
| Two tiers on shuffled `fDim`, median | 3.95 | 3.88 |
| Share of shuffles as good as `fDim` | 76% | 11% |
| Best setting per plot, known afterward | 2.62 | 2.62 |

- **Classes did not improve.** No setting got more than 62 of 76 blind labels right. In high density the range is 68-75% of 44
  labels, a spread of about three, so the 90% and 73% split by `fDim` above is not fixed by these parameters.

This tested one change at a time on 18 scans, so a combination could behave differently. `fDim` and density are also close to
the same thing in these plots.

## Next test

Keep production's shrub search and test arbor tree stems alone, unchanged, on sites not used here. Compare it with
production's own stems under a height and arc screen, since that is the cheaper option. Full classes need field shrub
or fuel measurements before they can be judged.
