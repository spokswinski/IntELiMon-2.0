# Stem detection methods compared: TreeLS, arbor and treeX (2026-12-09)

Four ways of finding stems and their diameters, scored against field stems on two sets of plots: the 18 Ft. Stewart and Savannah River plots (GAFSQ, SCSRF; 181 stems of 10.1 cm or more, 10 m plots) and the 18 MTSKT plots (141 stems, June 2025, one crew). Every score uses the same rule: the field map is turned onto the scan from the points at stem height, a field stem and a method's stem match when they are within 1 m (closest pairs first, one to one), and a method's stems inside the plot that match no field stem are extras.

## The methods

| | TreeLS (as ported into 2.0) | arbor (as ported into 2.0) | treeX | Combined (the 2.0 pipeline) |
|---|---|---|---|---|
| Source | TreeLS 2.0.5 (de Conto), the fork production installs, GPL >= 3 | arbor 1.1.5 (Roussel), GPL-3 | treeX 1.0.26.48 (Tockner, BOKU), GPL-3 | TreeLS stems, plus arbor trees TreeLS missed |
| Idea | Hough transform on a 2-4 m height layer finds tree positions; Hough on 0.2 m steps finds each stem's points; a RANSAC circle fit gives the diameter | Wood/foliage likelihood per point, tree seeds on wood, region growing into tree instances, a QSM of each tree for its diameter and height | Ground removal, a 1-3 m slice thinned to 1.5 cm voxels, OPTICS density clusters in plan view, circle, ellipse and GAM fits on 15 cm slices between 1.1 and 2.5 m, a regression to 1.3 m |
| What it detects | Stems of a given size by their round cross-section | Whole trees by connected wood | Vertical clusters at least 300 points and 1.3 m tall in the slice |
| Diameter | Circle fit on stem points at 1.05-1.55 m | QSM cylinder at 1.3 m, or an allometry (Griese 2025) where it has too few points for a measurement | Median of ellipse/circle/GAM fits, regressed to 1.3 m |
| Tree height | From the normalized cloud | From the QSM | Not produced by the stem steps (`computeTreeParams` does it; not run here) |
| Fixed internals | Hough resolutions, `min_density` 0.1 and the span rule thresholds are arguments of the port | About 40 parameters, undocumented; arc and inlier limits are fixed in the C++ | OPTICS radius (2.5 cm) and point count (90) are fixed in the R code; the slice height, cluster size and height are arguments |
| Size of the code | About 2,100 lines in `src/treels_port.cpp` and `R/treels_port.R` | About 15,000 lines of C++ in `src/arbor`, without the bundled libraries | About 16,500 lines of R, plus about 30 R packages as dependencies |
| In the 2.0 pipeline | Yes | Yes (the QSM and instance steps) | No |

TreeLS variants scored below:

- **TreeLS, production fit:** the circle fit of 1.2.1.
- **TreeLS with the span rule** (the 2.0 default): where a fit's points cover under 120 degrees of the circle and the diameter moves more than 10 cm across 5 fits, the diameter becomes 1.2 times the visible stem width.
- **Tree map `min_density`:** 0.1 (default), 0.05 and 0.02 (see [treels_port.md](treels_port.md)).
- **Noise filter:** fixed 5 cm (default) or range-adaptive.

arbor variants: stock (its own diameters), with the span rule, with the TreeLS circle-fit diameters (`arbor_fit`), and as labels for the TreeLS stem steps (`hybrid_labels`). See [tree_lists.md](tree_lists.md).

## The 18 Ft. Stewart and Savannah River plots

Fixed noise filter, 5 repeats for the TreeLS circle fit where noted. Results: `benchmarks/results/tree_lists/summary.csv`, treeX in `benchmarks/results/stem_methods/field_treex/summary.csv`.

| Method | Field stems found of 181 | Reported with no field stem | of which 10 cm or more | DBH mean error (cm) | DBH mean absolute error (cm) |
|---|---:|---:|---:|---:|---:|
| TreeLS, production fit | 159 | 45 | 27 | +1.50 | 3.58 |
| TreeLS, span rule | 159 | 45 | 27 | +0.52 | 2.60 |
| TreeLS, span rule, adaptive noise filter | 160 | 43 | 25 | n/a | 3.22 |
| TreeLS, span rule, `min_density` 0.05 / 0.02 | 160 / 157 | 49 / 60 | 28 / 39 | n/a | 2.56 / 2.52 |
| arbor, stock | 175 | 297 | 8 | -7.17 | 7.21 |
| arbor with the span rule | 175 | 297 | 46 | -6.69 | 7.10 |
| arbor with the TreeLS circle fit | 175 | 297 | 27 | -4.80 | 5.47 |
| arbor labels with the TreeLS stem steps | 173 | 248 | 178 | +0.44 | 2.96 |
| arbor stems as the tree map, TreeLS stem steps (`hybrid`) | 170 | 215 | 168 | +0.87 | 3.70 |
| Combined (`r1`), every stem | 175 | 287 | 28 | n/a | 3.20 |
| Combined (`r1`), mature stems only | 156 | 30 | 30 | n/a | 2.22 |
| **treeX** | **104** | **6** | **5** | **-1.31** | **1.82** |

The "reported with no field stem" column counts every stem inside the plot, including saplings the field crew did not measure (the field inventory stops at 10.1 cm), so the 10 cm column is the one to compare. Combined and treeX rows come from different scoring scripts; both use the same turn, match distance and plot radius. The TreeLS adaptive and `min_density` rows come from [treels_port.md](treels_port.md) and `benchmarks/results/field_adaptive_summary.csv`, which score the stem sets slightly differently, so read them as near the default row.

### By field diameter

Field stems found, by diameter class (counts are field stems found of the class size):

| Field DBH | Stems | TreeLS | arbor | arbor+TreeLS (`hybrid_labels`) | treeX |
|---|---:|---:|---:|---:|---:|
| 10-15 cm | 65 | 53 (82%) | 64 (98%) | 63 (97%) | 21 (32%) |
| 15-25 cm | 45 | 41 (91%) | 43 (96%) | 42 (93%) | 23 (51%) |
| 25-40 cm | 49 | 45 (92%) | 46 (94%) | 46 (94%) | 40 (82%) |
| 40 cm and over | 22 | 20 (91%) | 22 (100%) | 22 (100%) | 20 (91%) |

treeX finds large stems almost as well as TreeLS, and misses most stems under 25 cm. In its log for MTSKT plot 9012, 65 density clusters shrank to 17 after its size and height filters and then to 1 stem after the diameter fits, so the loss is in the clustering and the fits, not the filters it exposes. Where it does find a stem its diameter is the best of the methods (median absolute error 1.2 cm, against 1.5 for TreeLS with the span rule and 6.2 for arbor).

Missed by every method: five field stems (2454-F03, 2455-F04, 2455-F05, 2456-F06, 8714-F13).

## The 18 MTSKT plots

The 2.0 pipeline (`7c744ee`, defaults) was run, and TreeLS-only was run by the same script with `stemInventory <- FALSE`. arbor-only is arbor's own trees with its QSM diameters (`benchmarks/arbor_only_inventory.R`). treeX is the same treeX run as above. Plot radius 11.4 m (assumed, see [mtskt_field_score.md](mtskt_field_score.md)); a stem is a tree at 10 cm. Results in `benchmarks/results/stem_methods/mtskt_*`.

| Method | Field stems | Matched | Recall | Trees reported | Unmatched | Precision | DBH mean error (cm) | DBH mean absolute error (cm) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| TreeLS only (span rule) | 141 | 100 | 71% | 165 | 65 | 61% | -0.9 | 5.4 |
| arbor only | 141 | 83 | 59% | 136 | 53 | 61% | -10.7 | 10.9 |
| Combined (2.0) | 141 | 102 | 72% | 186 | 84 | 55% | -0.9 | 5.7 |
| treeX (17 plots) | 139 | 56 | 40% | 75 | 19 | 75% | -1.4 | 3.1 |

- **treeX failed to produce a tree list for plot 9009** (2 field stems), so it is scored over 17 plots. Counting 9009 as misses, its recall is 56 of 141, 40%.
- **Where the rotation is clear** (10 plots): TreeLS only 71 of 85 (84%), combined 72 of 85 (85%), treeX 42 of 85 (49%), arbor only 55 of 85 (65%).
- **The open stands** (9101-9103): treeX finds 7 of 7, 6 of 8 and 6 of 8 with at most one extra, close to TreeLS.
- **On MTSKT, arbor adds almost nothing to TreeLS:** two more matched stems and 19 more unmatched trees (186 against 165). On the Georgia and South Carolina plots it added 16 field stems (175 against 159). The MTSKT plots are dense, and in the classified previews of plots 9007-9009 arbor's sapling class is mostly clumps of low vegetation (see [mtskt_field_score.md](mtskt_field_score.md)).
- **Why arbor's diameters are low:** where it has no measurement it uses an allometry from the tree's height. The same bias of -7 cm is in the Georgia and South Carolina scores.

## Speed and memory

| | Time per scan | Memory |
|---|---|---|
| TreeLS stages (read, ground, noise filter, normalize, stem steps), 18 field scans | 10.8 s (7.8 + 3.0) | 2.0 GB, peak 3.1 GB |
| arbor stages (wood, instances, QSM), 18 field scans | 14.0 s | 1.1-1.4 GB, peak 1.7 GB |
| Both, combined, whole stem inventory | 28.7 s | 3.0 GB, peak 5.0 GB |
| treeX (ground removal, stem detection), MTSKT, 4 cores | 90 s (57-130) | not measured |
| treeX, field plots, 4 cores | about 85 s (59-136) | not measured |
| treeX 1.0, MTSKT 9012 and 9015, 4 cores, measured again | 80 and 84 s (14.5 ground, 66 and 70 stems) | peak 6.9 and 6.7 GB |
| treeX fork, TreeLS-map seeds and per-seed fit, MTSKT 9012 and 9015 | 19 and 18 s (14.5 ground, 4 stems) | peak 2.1 GB |
| treeX fork, stem step alone, 18 MTSKT scans | 6.2 s with the ground model already made (read 2.4 s, terrain height 0.4 s, map and stems 1 s, fit 0.2 s) | not measured |

The two rows measured again ran one scan at a time through a script that polls the summed working set of every R process, the 4 workers of treeX 1.0 included, every 0.3 s. That peak includes the R session itself and is not the same measure as the TreeLS and arbor figures above, which were taken in the 2.0 pipeline.

treeX's time includes its own ground removal and ground model, which the 2.0 pipeline does separately for other products. It was not run with more cores. Two treeX runs at once beside the TreeLS and arbor runs ran the 16 GB computer out of memory, and those runs had to be repeated one at a time.

## What the comparison says

- **Detection:** arbor finds the most field stems (175 of 181 at the Georgia and South Carolina plots) but reports 297 trees that match no field stem (8 of them 10 cm or more), mostly saplings. TreeLS finds 159 with 45 extra. treeX finds 104 with 6 extra: it reports almost nothing that is not a real stem, and misses over half of the stems under 25 cm.
- **Diameter:** treeX is the most accurate (1.8 cm mean absolute error on 104 stems), TreeLS with the span rule next (2.6 cm on 159), then arbor with the TreeLS fit (5.5) and stock arbor (7.2). On MTSKT TreeLS with the span rule is 5.4 cm, treeX 3.1 cm and arbor 10.9 cm.
- **Dense stands:** treeX loses most. In the three densest MTSKT plots it finds 1 to 4 stems per scan (plot 9012: 1 of 10). The clustering radius and point count that cause this are fixed in its code. Four settings of its arguments (smaller or shorter clusters, a different slice height, no intensity filter) were tried on seven plots: one gave the same result as the defaults (24 of 72 field stems) and three gave fewer (10 to 20, one of them missing a plot), so recall cannot be raised from outside the package.
- **Cost of using treeX:** about 16,500 lines of R and about 30 packages (several heavy, such as `rgl`, `alphahull`, `spatstat`), 90 s per scan on 4 cores, and its own ground removal. Its licence (GPL-3) fits the package. Porting its diameter fit is the realistic way to use it. The diameter fit is the part that does better than TreeLS's.
- **What is not tested:** treeX's crown segmentation and tree parameters (`crownFeel`, `computeTreeParams`), which would give heights, crown area and a segmentation of the cloud; a treeX run on the scans with the pipeline's own ground model; and any treeX result on the five Alaska, California, New Jersey and Texas scans, which have no field data.

## Files

- `benchmarks/treex_run.R`, `benchmarks/treex_to_inventory.py`, `benchmarks/treex_field_score.py`: treeX on a scan, its trees as an inventory, its scoring on the Georgia and South Carolina plots.
- `benchmarks/arbor_only_inventory.R`: arbor's own trees as an inventory.
- `benchmarks/pipeline_field_score.py`: the MTSKT scoring (all four methods).
- Results: `benchmarks/results/stem_methods/` (treeX on the field plots, and the MTSKT summaries for TreeLS only, arbor only and treeX).
