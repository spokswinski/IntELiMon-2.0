# One stem inventory from arbor and TreeLS, with a mature flag (2026-11-17)

`benchmarks/stem_inventory.R` runs both stem finders in one R session and combines them with rules. The rule `r1` is also in the 2.0 pipeline (`scripts/IntELiMon_2_0_0.R`, option `stemInventory`, see "In the pipeline" below); the benchmark keeps the alternate rules and the scoring outputs. Mature stems (DBH 10 cm or more) are the ones that count for basal area. Smaller stems are kept in the stem map for classification and later removal, and are left out of every basal area sum.

## Environment

The project now targets lidR 4.3.3 (`DESCRIPTION`: `lidR (>= 4.3.3)`), not the locked 4.1.1. arbor's steps are now part of the package, so the `arbor` package is not a dependency. The comparison below is between the two lidR versions and was run before that change: the 2.0 pipeline script was run on SCSRF_2455 under both. The stem inventory is identical (13 trees, every diameter and position), and so are the stem metrics (`TBA`, `Basalarea`, `MDBH`, `TreesN`, `TBA_span` and the other span columns). 181 of the 367 numeric metric columns differ, by a median of 0.002% (largest 1.1%, a median height of 0.185 against 0.187 m). The count of ground points in the 0-0.25 m layer changes by about 0.03%, which points to lidR's ground and normalization steps.

## Steps

1. **arbor:** homogenisation, ground, wood likelihood, semantic classes, seeds, instances, QSM and DBH.
2. **TreeLS:** ground, noise filter and normalization as in the 2.0 pipeline, then tree map (`min_density` 0.1), stem points and inventory with the span rule and guards.
3. **arbor labels:** arbor's tree labels go on the normalized points, and the same stem points and inventory (span rule and guards) run on arbor's trees (`hybrid_labels`).
4. **Rules:**
   - Every TreeLS stem is kept, with its own diameter.
   - An arbor tree with no TreeLS stem within 0.5 m is added as an arbor stem.
   - Arbor's diameter is kept only below 10 cm. For an arbor stem at 10 cm or more the diameter is the circle fit of step 3 (the TreeLS value), and with no fit the stem has no DBH (5 stems; `Flag` says why). This is rule `r1`; the other rules are scored at the end.
   - A diameter above 5 cm per metre of height is not plausible (99% of TreeLS stems are under 4.6) and is dropped, with the same result of no DBH. Under rule `r0`, three arbor stems of 130-153 cm on trees of 3-5 m raised the mean plot basal area from 19.9 to 22.2 m2/ha. Under `r1` the fit replaces those diameters and the check never fires on the 18 plots.
   - `Mature` is `Y` at 10 cm or more. Basal area sums the `Y` stems only.

## Outputs

Everything is in `field-tls data\las\combined\`. The earlier QA files in `las\` are untouched.

| File | Contents |
|---|---|
| `<scan>.las` | The normalized cloud (Z is height above ground). Extra fields: `treels_id`, `arbor_id`, `hybrid_id` (the stem points of each finder, with its own tree ids), `stem_id`, `stem_source` (1 TreeLS, 2 arbor), `stem_mature` (1 if DBH is 10 cm or more). Classification is 20 for mature stem points, 21 for sapling stem points and 2 for ground |
| `<scan>_stem_map.csv` | Written by `benchmarks/stem_inventory.R` only. Every stem: `StemID` (the TreeLS id, or 100000 plus the arbor id), `Source`, `TreeLS_ID`, `Arbor_ID`, `X`, `Y`, `DBH_cm`, `H_m`, `Mature` (Y/N), `Flag`, `n_slice`, `arc`. The pipeline now writes the same stems to `Inventory/<scan>_inv.csv` (below) |
| `stem_map_summary.csv` | Per scan: stems, mature, saplings, stems from each source, mature basal area (m2 and m2/ha for a 10 m radius) and the count of stems with no DBH |

The 18 plots hold 943 stems: 352 mature, 591 below 10 cm or with no DBH (5 of them), and 543 of the 943 come from arbor. The stem maps and summary of the earlier rule (`r0`) are in `las\combined_r0\`; its LAS files were replaced.

## Scores on the 18 field plots

Field trees are 10.1 cm or more, so only the mature rows can be scored for diameter and basal area. 5 repeats, fixed filter.

| Stems scored | Field trees found of 181 | Reported with no field tree | of which 10 cm or more | DBH mean abs. error | Mean plot basal area (field 18.77 m2/ha) | Basal area abs. error, trees of 10 cm or more | Mean tree count error per plot |
|---|---:|---:|---:|---:|---:|---:|---:|
| TreeLS only (span rule and guards) | 159 | 202 reported, 45 | 26 | 2.31 cm | 19.50 | 1.73 | 0.83 |
| arbor labels with the TreeLS fit | 173 | 417 reported, 246 | 163 | 2.71 cm | 35.27 | 16.34 | 8.11 |
| Combined (`r1`), mature stems only | 156 | 184 reported, 30 | 30 | 2.22 cm | 19.55 | 1.75 | 0.83 |
| Combined (`r1`), every stem | 175 | 460 reported, 287 | 28 | 3.20 cm | 19.85 | 1.65 | 0.89 |

- **Detection:** the combined map finds 175 of 181 field trees as stems, as arbor does, against 159 for TreeLS only. Its mature stems find 156, and 19 of the 175 are found as stems whose measured diameter is under 10 cm.
- **Basal area:** it stays at the TreeLS-only value (19.55 against 19.50 m2/ha, field 18.77), because saplings do not count. The plot basal area error is 1.75 against 1.73.
- **Extra mature stems:** 30 mature stems match no field tree, against 26 for TreeLS only. The field inventory has no stem under 10.1 cm, and whether the extra stems are real unrecorded trees was not checked against the point cloud.
- **Saplings:** the 572 non-mature stems cannot be scored. They are stems the field crew did not measure.

## Time and memory

One scan at a time in one process (arbor 1.1.5, lidR 4.3.3), mean over the 18 scans with the range in brackets. The memory is the process peak working set after each stage.

| Stage | Seconds | Process peak after the stage |
|---|---:|---:|
| arbor wood classes (read, homogenise, ground, wood likelihood, semantic) | 8.2 (5.9-11.4) | 1,081 MB (845-1,348) |
| arbor seeds and instances | 2.1 (1.2-4.0) | 1,114 MB (852-1,348) |
| arbor QSM and DBH | 3.7 (2.4-6.2) | 1,351 MB (1,057-1,692) |
| TreeLS read, ground, noise filter, normalize | 7.8 (6.4-11.3) | 2,029 MB (1,785-3,103) |
| arbor labels onto the TreeLS cloud | 1.5 (1.0-2.4) | |
| TreeLS stem steps (seeds, tree map, stem points, inventory) | 3.0 (1.6-5.0) | 2,032 MB (1,785-3,103) |
| Stem steps on arbor's trees (stem points, inventory) | 1.2 (0.5-2.2) | 2,620 MB (2,019-3,625) |
| Rules, LAS labels and write | 1.2 (0.7-2.3) | 3,021 MB (2,121-4,972) |
| **Total** | **28.7 (21.1-42.6)** | **3,021 MB peak (2,121-4,972)** |

The seeds and instances cost about 2 s on top of the wood classes (its pathfinder graph was 167 MB on a small scan), and the QSM and DBH about 4 s. The 4,972 MB peak is GAFSQ_8714, in the LAS write. The pipeline's own 3.4 GB peak is not added to these numbers, since the pipeline was not run in this process.

## Difference from the wood-only route

Arbor stopped at its wood classes (see `tree_lists.md`) found 158 field trees. Adding seeds, instances and the QSM raises that to 173 (arbor labels with the TreeLS fit) or 175 (combined), for about 6 s and 270 MB more in the arbor stages.

## Where the mature diameter comes from

The files use rule `r1`. Two other rules were scored on the same 18 plots (`benchmarks/stem_inventory.R`, `rule` argument of `combine`). Only stems of 10 cm or more are counted, since the field inventory stops at 10.1 cm. The TreeLS-only row keeps the TreeLS stems with a fit of 10 cm or more.

| Rule for arbor-only stems | Field trees found of 181 | Mature stems reported | with no field tree | DBH mean abs. error | Mean plot basal area (field 18.77 m2/ha) | Basal area abs. error | Mean tree count error per plot |
|---|---:|---:|---:|---:|---:|---:|---:|
| TreeLS stems only | 153 | 180 | 29 | 2.12 cm | 19.40 | 1.81 | 0.72 |
| `r1`: arbor's diameter below 10 cm, the TreeLS circle fit of arbor's points at 10 cm or more | 156 | 184 | 30 | 2.22 cm | 19.55 | 1.75 | 0.83 |
| `r0`: arbor's own diameter, or its fit where arbor used allometry (the table above) | 163 | 199 | 38 | 2.18 cm | 19.86 | 2.07 | 1.33 |
| `r2`: the circle fit whenever it is 10 cm or more | 166 | 229 | 65 | 2.30 cm | 20.83 | 2.78 | 2.78 |

- **`r1`** keeps arbor's values only for stems below 10 cm. For an arbor stem that arbor puts at 10 cm or more, the diameter is the circle fit of arbor's labelled points, and the stem is mature only if that fit is 10 cm or more. It stays close to the TreeLS-only result (basal area error 1.75 against 1.81, 184 mature stems against 180), adds 3 field trees and 1 extra stem, and has the lowest basal area error of the three combined rules.
- **`r0`** finds 7 more field trees than `r1` (163 against 156), because arbor's own diameter is accepted where TreeLS has no fit, but it adds 8 more mature stems with no field tree, and its basal area error is 2.07.
- **`r2`** adds the most false stems (65), because circles fitted to the foliage around small arbor stems pass as mature.
- **Saplings:** under `r1` an arbor stem measured below 10 cm stays a sapling even when the TreeLS fit says 10 cm or more, so a real mature tree that arbor measures small is not mature. Every combined rule finds 173-175 field trees as stems, whatever their class.

## In the pipeline

`scripts/IntELiMon_2_0_0.R` runs the combined inventory when `stemInventory <- TRUE` (the default; `FALSE` skips it). arbor's steps, QSM included, are part of the package. The package functions are in `R/stem_inventory.R`: `tls_arbor_trees`, `tls_arbor_qsm` (in `R/arbor_stages.R`), `tls_arbor_labels`, `tls_arbor_stem_points`, `tls_combine_stems` and `tls_stem_inventory`. Only rule `r1` is in the package.

- **Order:** arbor runs on the scan's LAS first, while little else is held, and only its points and trees are kept. Its labels go on the cloud after the noise filter (tree id in `PointSourceID`, wood flag in `UserData`, which nothing else in the pipeline reads), and the combine runs after the TreeLS inventory.
- **One inventory file:** `Inventory/<scan>_inv.csv` replaces the 1.2.1 inventory and the separate stem map. One row per stem (`tls_inventory_table()`). The 1.2.1 fields keep their names, order and units: `TreeID`, `X`, `Y`, `Radius`, `Error`, `H`, `h_radius`, `DBH` (inches) and `BasalA` (square feet). `Class`, `Source`, `Counts_in` and `Flag` follow. `DBH` is now the guarded diameter (span rule, merged stems), where 1.2.1 wrote the plain fit. A stem of 10 cm or more is a `tree` (`Counts_in` is `BA;TPA`). Every other stem is a `sapling` (`Counts_in` is `density`): it has `X`, `Y` and `H` only, and `Radius`, `Error`, `h_radius`, `DBH` and `BasalA` are `NA`. `TreeID` is the TreeLS id, or 1000 plus the arbor id for a stem arbor added (the next multiple of 1000 above the largest TreeLS id if a scan has 1000 TreeLS stems). `Flag` says why a stem has no diameter.
- **Metrics:** `TBA`, `Basalarea`, `MeanTH`, `MDBH`, `TreesN`, `MaxTH`, `SDHT` and `StemsPacre` are from the trees only, so they now include arbor's trees and the guarded diameters and leave out saplings. `stems_sapling` counts the saplings. On GAFSQ_8701 `TBA` went from 25.00 to 16.56 and `TreesN` from 11 to 12 (a TreeLS stem of 42 in became 5.7 in). With `stemInventory` off the table holds the TreeLS stems only. The span columns are produced as before. The random generator is put back after the fits of arbor's trees.
- **Other new outputs:** metrics columns `stems_n`, `stems_mature`, `stems_sapling`, `TBA_stems`, `Basalarea_stems` and `MDBH_stems` (mature stems only, in the units and over the area of `TBA`), and with `writeClassifiedLas` the LAS `las/<scan>_stems.las` with the fields and classes above.
- **Tests:** `tests/testthat/test-treels-port.R` covers the rules and the point labels on a synthetic cloud. arbor itself is not run in the tests.
