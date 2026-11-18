# Tree lists for the 18 field plots: TreeLS only, arbor, and a hybrid (2026-11-13)

Every tree each method found in the 18 field-matched plots (181 inventoried stems of 10.1 cm or more, 10 m plots at GAFSQ and SCSRF), matched tree to tree with the field inventory and with the other methods. Fixed 5 cm noise filter. Field maps are rotated onto each scan as in [arbor_evaluation.md](arbor_evaluation.md), and a tree matches when a method's stem is within 1 m of a field stem, closest pairs first.

## Methods

| Name | What it is |
|---|---|
| `treels` | IntELiMon 2.0 with the TreeLS port only: `tls_tree_map`, `tls_tree_points`, `tls_stem_points`, `tls_inventory` (production's circle fit). Median of 5 seeds |
| `treels_rule` | The same with the span rule: where the fit's slice points cover less than 120 degrees of the circle and the diameter moves more than 10 cm across 5 fits, the diameter becomes 1.2 times the visible stem width |
| `arbor` | arbor 1.1.5 (r-universe, built from source) with lidR 4.3.2, stock settings: arbor's own stems and diameters, with allometry where it has no measurement |
| `arbor_rule` | arbor's own stems with the span rule on their diameters (`benchmarks/arbor_span_rule.R`): the rule is judged on a circle fitted to arbor's wood points at 1.05-1.55 m, and where it fires the diameter becomes 1.2 times the visible width. Trees with under 10 slice points keep arbor's diameter |
| `arbor_fit` | arbor's stems and positions, with the `hybrid_labels` circle-fit diameter in place of arbor's allometry diameters (`benchmarks/arbor_fit_dbh.py`). A fit more than 3 times arbor's allometry diameter is not used. Directly measured diameters are kept |
| `hybrid` | arbor's stem positions replace the tree map. Then `tls_tree_points`, `tls_stem_points` and `tls_inventory` with the span rule |
| `hybrid_no_rule` | The same hybrid with production's circle fit |
| `hybrid_labels` | arbor's point labels replace the tree map and `tls_tree_points`, then `tls_stem_points` and `tls_inventory` with the span rule |

Run with `benchmarks/tree_lists_run.sh` (one scan at a time), then `arbor_trees_csv.R`, `arbor_field_score.py` and `tree_lists.py`. The hybrid is `benchmarks/hybrid_stems.R`. Results are in `benchmarks/results/tree_lists/`, and `tree_lists.xlsx` holds every table.

| File | Contents |
|---|---|
| `tree_list_<method>.csv` | Every tree the method reported inside the plot, its field match and diameter difference |
| `matched_trees.csv` | One row per field tree or extra tree, with each method's diameter, height and arc |
| `missed_trees.csv` | Field trees each method missed, by diameter |
| `missed_by_class.csv`, `extras_by_class.csv`, `extras_shared_by_class.csv` | The size class tables below |

## Totals

| Method | Found of 181 | Missed | Reported with no field tree | of which 4 in or more | DBH bias (cm) | DBH mean abs. error (cm) |
|---|---:|---:|---:|---:|---:|---:|
| `treels` | 159 | 22 | 45 | 27 | +1.50 | 3.58 |
| `treels_rule` | 159 | 22 | 45 | 27 | +0.52 | 2.60 |
| `arbor` | 175 | 6 | 297 | 8 | -7.17 | 7.21 |
| `arbor_rule` | 175 | 6 | 297 | 46 | -6.69 | 7.10 |
| `arbor_fit` | 175 | 6 | 297 | 27 | -4.80 | 5.47 |
| `hybrid` | 170 | 11 | 215 | 168 | +0.87 | 3.70 |
| `hybrid_no_rule` | 170 | 11 | 215 | 168 | +5.54 | 8.15 |
| `hybrid_labels` | 173 | 8 | 248 | 178 | +0.44 | 2.96 |

Five field trees (2454-F03, 2455-F04, 2455-F05, 2456-F06, 8714-F13) are missed by every method.

## Field trees missed, by field diameter (2-inch classes)

| Class | Field trees | `treels` missed | `treels_rule` missed | `arbor` missed | `hybrid` missed |
|---|---:|---:|---:|---:|---:|
| 2-4 in | 1 | 1 | 1 | 0 | 1 |
| 4-6 in | 64 | 11 | 11 | 1 | 4 |
| 6-8 in | 25 | 3 | 3 | 1 | 2 |
| 8-10 in | 23 | 2 | 2 | 1 | 1 |
| 10-12 in | 18 | 0 | 0 | 0 | 0 |
| 12-14 in | 19 | 3 | 3 | 3 | 3 |
| 14-16 in | 10 | 0 | 0 | 0 | 0 |
| 16-18 in | 7 | 1 | 1 | 0 | 0 |
| 18-20 in | 3 | 0 | 0 | 0 | 0 |
| 20-22 in | 5 | 0 | 0 | 0 | 0 |
| 22-24 in | 5 | 1 | 1 | 0 | 0 |
| 30-32 in | 1 | 0 | 0 | 0 | 0 |
| **All** | **181** | **22** | **22** | **6** | **11** |

## Trees reported with no field tree, by the method's own diameter

Inside the 10 m plot only. The field inventory stops at 10.1 cm (about 4 in), so classes below 4 in are expected to be extra.

| Class | `treels` | `treels_rule` | `arbor` | `hybrid` | `hybrid_no_rule` | `hybrid_labels` |
|---|---:|---:|---:|---:|---:|---:|
| 0-2 in | 2 | 2 | 258 | 16 | 16 | 28 |
| 2-4 in | 16 | 16 | 31 | 31 | 31 | 42 |
| 4-6 in | 14 | 15 | 2 | 26 | 21 | 38 |
| 6-8 in | 1 | 2 | 0 | 18 | 19 | 29 |
| 8-10 in | 0 | 0 | 1 | 27 | 27 | 28 |
| 10-12 in | 1 | 1 | 3 | 27 | 26 | 28 |
| 12-14 in | 5 | 4 | 0 | 19 | 17 | 25 |
| 14-16 in | 2 | 2 | 1 | 17 | 16 | 13 |
| 16-18 in | 2 | 2 | 1 | 11 | 13 | 11 |
| 18-22 in | 0 | 0 | 0 | 16 | 16 | 4 |
| 22-26 in | 2 | 1 | 0 | 3 | 6 | 2 |
| 36 in and over | 0 | 0 | 0 | 4 | 7 | 0 |
| **All** | **45** | **45** | **297** | **215** | **215** | **248** |
| **4 in and over** | **27** | **27** | **8** | **168** | **168** | **178** |

`hybrid` still reports four fits of 36 in or more (the largest 178 in), and `hybrid_no_rule` seven.

## Unique extra trees across methods

Extra trees grouped across methods (318 in all), by which kinds of method found them. The three hybrids count as one kind.

| Class (median diameter) | Unique extras | TreeLS only | arbor only | hybrid only | arbor and hybrid | TreeLS and arbor | all three |
|---|---:|---:|---:|---:|---:|---:|---:|
| 0-2 in | 64 | 0 | 39 | 3 | 20 | 0 | 2 |
| 2-4 in | 59 | 0 | 2 | 3 | 37 | 0 | 17 |
| 4-6 in | 39 | 0 | 0 | 0 | 27 | 1 | 11 |
| 6-8 in | 37 | 0 | 0 | 0 | 34 | 1 | 2 |
| 8-10 in | 35 | 0 | 0 | 1 | 34 | 0 | 0 |
| 10 in and over | 84 | 0 | 0 | 14 | 59 | 0 | 11 |

## What the lists show

- **Missed trees:** `treels` misses 22 of 181, 17 of them under 10 in, and 11 of the 64 in the 4-6 in class. Arbor misses 6 and the hybrid 11. TreeLS misses two stems of 22 in and 17 in that arbor and the hybrids find.
- **Extra trees, `treels`:** 45 trees, 27 at 4 in or more. Every one of them is also found by arbor or the hybrid, so none is unique to TreeLS. Whether the 4 in and larger ones are real trees the field crew did not record, or stems displaced by more than 1 m, is not settled by this data.
- **Extra trees, `arbor`:** 297, of which 258 are under 2 in. Only 8 are 4 in or larger. Its diameters have a bias of -7.2 cm, because trees without a direct measurement get a diameter from allometry.
- **Extra trees, hybrid:** 168 are 4 in or larger, against 8 for arbor. 153 of those coincide with an arbor stem that arbor itself measures at a median of 1.4 cm (145 of them from allometry), while the TreeLS fit gives them a median of 27 cm at a median arc of 205 degrees. So the circle fit is probably finding circles in the foliage and branches around arbor's small stems (not checked against the point cloud), and the span rule does not catch them because the arcs are wide. Mean plot basal area is 75 m²/ha for `hybrid` against 18.8 in the field.
- **Span rule on arbor's own stems:** it fires on 89 of 965 arbor stems, 85 of them stems arbor measures at 10 cm or less (median 1.9 cm), which it turns into a median 33 cm. Only 4 field-matched trees change, and RMSE moves from 9.52 to 9.10 cm. Reported trees of 4 in or more with no field tree go from 8 to 46. The bias stays at -6.7 cm because most of arbor's error is on stems the rule leaves alone.
- **Circle fit for arbor's allometry diameters:** replaces 298 of the 846 allometry diameters (all plots, field-matched or not). Bias goes from -7.17 to -4.80 cm, mean absolute error from 7.21 to 5.47 cm and RMSE from 9.52 to 8.63 cm, and the trees of 4 in or more with no field tree from 8 to 27. Without the 3 times check, RMSE is 7.62 cm and bias -2.46 cm, but 179 trees of 4 in or more have no field tree. A minimum arbor height of 3, 5 or 7 m instead of the ratio check gives RMSE 9.08, 9.10 and 9.25 cm with 51, 38 and 28 such trees. The checks also reject real stems that arbor gives a very small allometry diameter, for example 0.2 cm for a 43.7 cm field tree.
- **Held-out test of the 3 times check** (`benchmarks/arbor_fit_holdout.py`, 500 random 50/50 splits of the plots, each half scored on its own): on held-out halves the fixed check beats stock arbor on RMSE in every split (median 8.63 against 9.51 cm) and has about 3 times its trees of 4 in or more with no field tree (median 14 against 4 per half; no check gives 90). Choosing the ratio on one half (from 1.5 to 6 times, or no check) picks 1.5, 2, 3 or 4 about equally often and does no better on the other half (8.89 cm, 94% of splits better than stock). With the sites swapped, training on GAFSQ and testing on SCSRF gives 11.44 cm for 3 times against 11.81 stock, and training on SCSRF and testing on GAFSQ gives 6.53 against 7.94. The 3 times figure was first picked on all 18 plots, so these splits test the gain, not the choice of 3.
- **Span rule:** it cuts the hybrid's diameter error from 8.15 to 3.70 cm, and `treels` from 3.58 to 2.60 cm, but it does not remove false stems.
- **Detection:** arbor finds the most field trees (175 of 181) and `treels` the fewest (159). The hybrid finds 170, which is between them, but it also carries 168 false stems of 4 in or more.

The hybrid needs a false-stem screen before it is usable. The earlier tests found height and arc screens that bring `arbor_hough` level with TreeLS, and they reject real stems below the height limit.

## Arbor first, then the TreeLS steps on arbor's wood points (2026-11-17)

`benchmarks/arbor_then_treels.R` runs arbor as far as its wood classes (homogenisation, ground, wood likelihood, semantic classes; no seeds, instances or QSM), then runs `tls_tree_map`, `tls_tree_points`, `tls_stem_points` and `tls_inventory` (span rule and guards) on arbor's wood points at arbor's height above ground. There is no voxel thinning or point metrics step. It is compared on the 18 plots with the 2.0 stem stage (2 cm voxels, point metrics, seeds, tree map, stem points, inventory) in the same R session (arbor 1.1.5, lidR 4.3.2). Peak memory is the process's peak working set.

| | TreeLS stem stage | Arbor, then TreeLS on its wood points |
|---|---:|---:|
| Stem stage time, mean (range) | 2.9 s (1.6-5.0) | 5.1 s (3.5-7.5) |
| Steps the pipeline needs anyway: read, ground, noise filter, normalize | 10.4 s | read only, 1.0 s (arbor finds its own ground and heights) |
| Process peak, mean (range) | 1,619 MB (1,375-2,012) | 722 MB (537-953) |
| Field trees found of 181 | 159 | 158 |
| Reported with no field tree (10 cm or more) | 45 (26) | 33 (20) |
| DBH mean abs. error | 2.47 cm | 2.29 cm |
| Mean plot basal area (field 18.77 m2/ha), abs. error of trees of 10 cm or more | 19.50, 1.73 | 20.06, 1.58 |
| Mean tree count error per plot | 0.83 | 1.33 |

- **Time and memory:** the TreeLS stem stage is already about 3 s and adds nothing to the process peak, which is reached in the ground, noise filter and normalize steps. The arbor route is about 2 s slower for the stem stage, and its saving in time and memory comes only from skipping those shared steps, which the rest of the pipeline needs. It is lighter than the full arbor run (8-14 s to instances, 12-29 s with QSM, 1.0-1.6 GB) because it stops after the wood classes.
- **Detection:** it finds no more field trees than TreeLS (158 against 159), so it does not bring arbor's detection (175). That came from arbor's seeds and instances, which this route leaves out.
