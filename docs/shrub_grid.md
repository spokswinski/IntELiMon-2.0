# Grid shrub prototype (2026-11-30)

A prototype that measures shrub cover and height on a grid, in place of the lidR (Silva2016) shrub search. **It is not in
the pipeline and is not ready to be.** It was run on the 18 field-matched scans (GAFSQ and SCSRF). Those scans have no field
shrub data, so nothing here shows which method is closer to the truth.

## Method

`benchmarks/shrub_grid.R`, with these defaults:

1. The 15 m plot is cut into 25 cm cells. A cell is **seen** if it has any return from 0 to 3 m, ground included.
2. Stem points of every inventory stem, and points within 5 cm of a tree's trunk circle, are left out.
3. In each cell, a 10 cm height layer is **filled** if it holds 3 or more distinct 2 cm voxels.
4. Filled layers are followed up from the ground, crossing gaps of 30 cm or less.
5. A seen cell is a **shrub cell** if that connected vegetation includes a filled layer that **starts** at 30 cm or higher.
   Cover is shrub cells over seen cells.
6. Touching shrub cells form patches.

A cell's height is the top of its highest connected layer, so a shrub cell's height is at least 40 cm.

**Correction (2026-11-30):** the first version compared the top of the layer with the minimum height. A layer from 20 to
30 cm counted as 30 cm, so every minimum height was 10 cm lower than named. The labelled-plot test showed this. The rule is
now fixed, and the comparisons on our scans were rerun with it. The earlier tables are in
`results/shrub_grid/before_height_fix/`. As a check, the fixed rule at 20 cm gives the old "30 cm" median cover, 34.9%.

Heights are above the pipeline's terrain model. The CSF ground class is ignored: on GAFSQ_8701, about 18,000 points within
10 m that are 50 to 75 cm up are classed as ground.

## What held up

- **Repeatable:** two runs on the same captured points gave identical metrics on all 18 scans.
- **Fast:** 0.3 to 1.1 s per scan.
- **Scan order is steady:** across every setting tried, and with half the points, the rank correlation of cover across scans
  with the default stays between 0.92 and 1.00. The fix itself kept it at 0.96. The cover level does not stay steady (below).

## What the comparison says about the current step

| Median of 18 scans | Current | Grid |
|---|---:|---:|
| Shrub count | 20 shrubs | 72 patches |
| Cover of seen cells, any height (%) | 11.6 | 25.1 |
| Cover of seen cells, current points at 30 cm or more (%) | 6.6 | 25.1 |
| Mean shrub cell height (m) | | 0.66 |

- **Low vegetation:** 95% of grid shrub cells are under 1.3 m, the height the current step needs to start a shrub. The
  current step holds only 15% of grid shrub cells.
- **Open space underneath:** the grid rejects 50% of the current step's shrub cells (4,449 cells). In 93.5% of those, there
  is a gap over 30 cm under the vegetation. The lowest current shrub point at 30 cm or more has a median height of 1.45 m.
  Stem and trunk exclusion explains 6%, and too few points 0.6%.
- **Side views:** on GAFSQ_8714 and SCSRF_2457, current shrubs include foliage 1 to 3 m up with nothing under it, and the
  ground below it. Many of the large patches surround trees.
- **Stem count:** current `ShrubsN` has a rank correlation of 0.90 with the number of inventory stems across scans, and
  current cover 0.88. With trees alone it is 0.44 and 0.47. This fits current shrubs often being low crowns of small stems,
  but a correlation over 18 scans at two sites does not show it.
- **The two disagree on ranking:** grid cover and current cover have a rank correlation of -0.61.

Open space under foliage does not prove it is not a shrub. Stem points are removed before both methods run, so a tall shrub
or sapling can be left with a crown above a gap, and hidden lower parts do the same. The share of gap cells from each cause
was not measured.

## What did not hold up

### Cover falls with distance from the scanner

Scanner position should not change true cover much on average, so a steady fall across 18 scans points to the method.
Medians:

| Cell counts as seen with | 0-5 m seen / cover (%) | 5-10 m | 10-15 m |
|---|---:|---:|---:|
| 1 voxel (default) | 95 / 48 | 83 / 24 | 45 / 15 |
| 3 voxels | 94 / 48 | 77 / 26 | 37 / 18 |
| 10 voxels | 91 / 49 | 62 / 30 | 22 / 29 |

A stricter test removes the fall from 5-10 to 10-15 m, but only by calling most of the outer ring unseen, and the inner ring
stays about 20 points higher. A count of returns is a poor measure of whether a cell was seen. Beam tracing was added to
address this (next section).

## Beam tracing

`benchmarks/shrub_trace.R` and `shrub_trace.cpp` trace every return in the PTX file from the scanner, including those
beyond the plot, and record for each cell and height layer how many beams entered it and the beam length inside it. Pulses
with no return have no direction among the file's points and are not traced. Tracing took 10 to 20 s per scan.

- **Checks:** 12 tests on beams with known answers pass. Of 25.4 million captured points, 0.026% are beyond the number of
  beams that entered their cell and layer, so the beams and points line up.
- **Visibility:** on GAFSQ_8701 at a hit rate of 1 per metre, the unseen cells are mostly clear shadows behind trunks.

The test was set before the results were seen. Without distance bias, cover within 5 m should be higher than at 10-15 m in
about half the scans, with a median difference near zero. `benchmarks/shrub_trace_compare.R` tries two rules:

- **Seen by beams:** seen if 20 or more beams entered the cell from 20 to 50 cm up. Filled layers are as before.
- **Hit rate:** seen the same way, and a layer is filled if it has at least 3 vegetation returns and enough returns per
  metre of beam inside it. Unlike a fixed count, this rate should not rise just because more beams reach a near cell.

Medians over 18 scans. "Near > far" is the number of scans with more cover at 0-5 m than at 10-15 m.

| Rule | Outer ring seen (%) | Cover 0-5 / 5-10 / 10-15 m (%) | Near > far, all | GAFSQ | SCSRF | Plot cover (%) |
|---|---:|---:|---:|---:|---:|---:|
| No tracing | 45 | 48 / 24 / 15 | 18 of 18 | 9 of 9 | 9 of 9 | 25 |
| Seen by beams | 81 | 46 / 20 / 8 | 18 of 18 | 9 of 9 | 9 of 9 | 18 |
| Hit rate 0.2 per m | 81 | 19 / 15 / 8 | 16 of 18 | 9 of 9 | 7 of 9 | 13 |
| Hit rate 0.5 per m | 81 | 10 / 8 / 6 | 12 of 18 | 8 of 9 | 4 of 9 | 8 |
| Hit rate 1 per m | 81 | 4 / 4 / 4 | 8 of 18 | 8 of 9 | 0 of 9 | 4 |
| Hit rate 2 per m | 81 | 1 / 2 / 2 | 3 of 18 | 3 of 9 | 0 of 9 | 2 |

- **Visibility alone made the fall steeper.** Many far cells marked unseen before were observed and held few returns. So
  more cells count as seen, mostly without shrub. Requiring 5 or 100 beams does not change this.
- **The fixed count was a large part of the fall.** The hit rate rule narrows it a great deal.
- **No threshold passes at both sites.** SCSRF is level at 0.5 (median near minus far -0.1 points, 4 of 9 scans), where
  GAFSQ is still 7.1 points higher near the scanner. At 1 per metre the count over all scans, 8 of 18, looks like a pass,
  but it is 8 of 9 at GAFSQ and 0 of 9 at SCSRF (+1.9 and -0.5 points). At 2 both sites have a median below zero, with
  cover near 1 to 2%. Why the sites differ was not studied.
- **The threshold sets the cover level:** from 13% to 2% across 0.2 to 2 per metre. Scan order changes less: rank
  correlation with 0.5 is 0.98 for 0.2 and 1, and 0.96 for 2. The distance test cannot choose the threshold.
- **A high threshold keeps only dense clumps.** The GAFSQ_8701 side views at 1 per metre leave out much visible vegetation,
  and mean shrub cell height is lower. They also still mark parts of some trunks.
- The minimum beam count and the 3-return floor made little difference at 0.5 per metre.

The other tables on our scans are from the grid without tracing. Cell size, minimum height and the other
settings were not retested with the hit rate rule, and neither was the half-points run, which would need beams to match.

### The cover level depends on the settings

| Change from the default | Median cover ratio |
|---|---:|
| Minimum height 20 cm / 50 cm | 1.36 / 0.53 |
| Cell size 20 cm / 50 cm | 0.85 / 1.72 |
| Seen needs 10 voxels | 1.41 |
| Filled layer needs 1 / 6 voxels | 1.30 / 0.69 |
| 10 m plot | 1.24 |
| Half the points | 0.81 |
| Gap 20 cm / 50 cm | 0.87 / 1.17 |
| Trunk buffer 20 cm | 0.99 |

- The minimum height and the cell size matter most. The height has to come from the field definition of a shrub, because
  most of this vegetation is low.
- **Patch counts are not usable:** at 50 cm cells their rank correlation with the default is -0.21.

### It does not say what the vegetation is

Grass, young trees without an inventory stem, thin upright stems, parts of trunks the inventory missed and fallen branches
can all be shrub cells. The side views show some of these.

Dense low vegetation may also pull the terrain model upward, which would lower every height above it. This was not measured.

## Test against labelled plots

`benchmarks/shrub_labelled.R` scores both methods against SegmentedForests (Zenodo record 17396681, MIT licence), plots 12
and 13 (Oregon ponderosa pine) and 14 (Georgia longleaf pine). Class 0 is shrub and class 1 is ground and ground vegetation
(confirmed by the user). The paper's own code table was not read.

- **Areas:** four 15 m circles per plot, 12 in all, thinned to one point per 1 cm voxel, and again at 2 cm.
- **Preparation:** the pipeline's CSF ground, terrain model, noise filter, height normalisation and TreeLS stem removal. The
  labels are used only for scoring. arbor was not run.
- **Score:** a 25 cm cell is a labelled shrub cell if it has 3 or more distinct 2 cm voxels of class 0 at 30 cm or higher.
  "Found" is the share of those a method marks, "right" the share of a method's cells that are among them, and F1 combines
  the two (1 is perfect).
- **Baseline:** every cell with that much non-stem vegetation of any kind.
- **The fix:** the corrected rule was first scored beside the first version, after a trial on plot 14 showed the
  layer-top error. Plots 12 and 13 had not been run then. After `shrub_grid.R` was fixed, a rerun at 1 cm gave the same
  results for it. The "Grid, first version" row comes from the earlier run.

At 30 cm, 1 cm thinning, all plots pooled:

| Method | Found (%) | Right (%) | F1 | Cover (%), labels 16.9 | F1 on plot 12 / 13 / 14 |
|---|---:|---:|---:|---:|---:|
| Current step | 18 | 41 | 0.25 | 7.5 | 0.24 / 0.15 / 0.38 |
| Any non-stem vegetation | 100 | 73 | 0.84 | 23.2 | 0.79 / 0.85 / 0.91 |
| Grid, first version | 90 | 61 | 0.73 | 24.8 | 0.72 / 0.79 / 0.67 |
| Grid, corrected | 88 | 93 | 0.90 | 16.0 | 0.91 / 0.93 / 0.85 |

- **Other heights and density:** F1 at 20 and 50 cm is 0.93 and 0.79 for the corrected grid, 0.90 and 0.66 for the baseline,
  and 0.25 and 0.25 for the current step. Thinning at 2 cm changes F1 by 0.01 or less.
- **Point by point, 30 cm to 3 m** (found / right, %, 1 cm):

  | Plot | Current step | Any non-stem vegetation | Grid, corrected |
  |---|---:|---:|---:|
  | 12 | 7 / 9 | 100 / 30 | 97 / 56 |
  | 13 | 3 / 8 | 100 / 47 | 98 / 73 |
  | 14 | 20 / 48 | 99 / 57 | 70 / 74 |

- **What the extra cells hold:** for each cell a method marks that the labels do not, the commonest class at 30 cm or more.
  Classes 2 and 12 are 95% of the current step's extra cells and 66% of the corrected grid's. From views of the plots, 2
  looks like raised crown foliage and 12 like small tree crowns. Those two meanings are not confirmed. This agrees with the
  open space under current shrubs on our scans.
- **Maps** (`results/shrub_grid/labelled/error_maps.png`): the current step marks round blobs and misses most scattered
  shrubs. The corrected grid misses one large patch in `plot14_1` that the current step partly finds. The cause was not
  checked.
- **A simple baseline is strong here.** Most non-stem vegetation at this height in these plots is labelled shrub. The
  corrected grid improves on it mainly by marking fewer other cells, and it loses 12% of labelled cells doing so.

Limits:

- These plots were reportedly scanned from several positions and are far denser than a single scan in places. **This does not
  test the distance bias on our scans,** and beam tracing was not used.
- The cell score uses the grid's own cell size and 3-voxel rule, which may favour the grid and the baseline over the current
  step. The point score does not use cells to define the labels, and the current step is low there too.
- There are 12 circles from 3 plots at 2 places, so they are not independent. None of this is field cover.
- Class 1 includes ground vegetation. In these plots 99% of it is under about 16 cm above an approximate ground, so taller
  grass may be labelled shrub. This was not checked.

```powershell
Rscript benchmarks/shrub_labelled.R <folder with plot_12.laz to plot_14.laz> benchmarks/results/shrub_grid/labelled 0.01
```

## Cost

`benchmarks/shrub_cost.R` on the 18 scans, one method and scan per R process, one run each, on an i7-1360P laptop (12 cores,
16 threads, 16 GB). The full pipeline took a median 41 s a scan (32 to 56 s) with a 3.2 to 3.8 GB peak, in the capture run,
which writes no LAS files.

| Method | Median s (range) | Added memory, median / max (MB) |
|---|---:|---:|
| Current step: point features and filters | 1.7 (1.4-1.9) | |
| Current step: shrub search, table and raster | 1.2 (1.2-1.4) | |
| Current step, both parts | 2.9 (2.6-3.2) | 438 / 496 |
| Grid | 1.3 (0.9-1.8) | 256 / 308 |
| Grid with tracing | 14.0 (11.5-21.9) | 643 / 707 |
| of which: read PTX / trace / grid | 1.2 / 12.5 / 0.5 | |

- **Correction (2026-12-02):** these runs started a fresh process for each method, so every time includes loading what the
  method uses for the first time. In the pipeline, where that is already loaded, the shrub search (surface, tree tops,
  Silva2016, table and raster) takes about 0.3 s, not 1.2 s ([performance.md](performance.md#time-by-step-in-the-20-pipeline-2026-12-02)),
  and the grid takes about 0.6 s (0.3-1.1 s, from `shrub_grid_compare.R`, which runs many scans in one process). So the grid
  would add roughly 0.3 s, not swap one cost for another. The extra memory figures above are likewise not corrected.
- **The point features would stay.** The fine fuel, 1-10 hr and 100-1000 hr layers use them. Those fuel layers also leave
  out the current step's shrub points, so they would need a new rule, whose cost is not included.
- **Tracing** would add about a third to the run time. The tracer uses one thread and reads the PTX a second time. Sharing the
  pipeline's existing PTX read or using more threads was not tried.
- **Memory** is the method's peak above what the process held once its inputs were loaded. Whether tracing would raise the
  pipeline's peak depends on where it ran, which was not tested.
- Metric summaries, file writing and the tracer's one-time compile are left out.

## Reusing what the pipeline already computes

`benchmarks/shrub_reuse.R` on the 18 scans.

**Ray counts.** `ptx_counts()` and `sphere_voxels()` already count, for each 10 x 10 block of pulses and 1 m step in range,
the pulses entering and the returns. Each voxel was cut into four 0.25 m pieces along its middle ray and added to the grid,
in place of the tracer's counts. Unlike the tracer, these include upward pulses with no return. Vegetation returns and rules
were unchanged.

| Hit rate per m | Plot cover, tracer / pipeline counts (%) | Tracer's shrub cells also found (%) | Reused cells the tracer also marks (%) | Near > far, GAFSQ and SCSRF: tracer | pipeline counts |
|---|---:|---:|---:|---:|---:|
| 0.2 | 13.0 / 11.2 | 82 | 95 | 9 and 7 of 9 | 9 and 9 of 9 |
| 0.5 | 8.0 / 6.1 | 69 | 91 | 8 and 4 of 9 | 9 and 7 of 9 |
| 1 | 4.3 / 2.7 | 52 | 84 | 8 and 0 of 9 | 9 and 6 of 9 |

- **Cheaper:** `ptx_counts` (0.7 s) and `sphere_voxels` (1.1 s) already run in the pipeline. Turning their output into grid
  counts took 1.9 s in R, against about 13.7 s to read the PTX again and trace. These times are from one process and added
  memory was not measured.
- **Not a drop-in replacement:** scan order agrees (rank correlation of cover 0.96 to 0.99), but it marks fewer cells, so a
  threshold would not carry over. Why was not studied. The 1 m range step is much longer than a 25 cm cell.
- **Distance:** no tested threshold is level at both sites. GAFSQ has more cover near the scanner in 9 of 9 scans at all
  three. Rates above 1 were not tried with these counts.

**Adjusted area.** `nonocarea` is one number for the plot, so it rescales shrub area but cannot change which cells are
shrub. Using its rule (1 m cells with a ground point) by distance ring as the divisor, on the grid without tracing, gave
45 / 19 / 7% cover at 0-5, 5-10 and 10-15 m, with all 18 scans higher near the scanner. The rule counts 100, 99.7 and 90% of
the three rings as seen. This test used the captured ground points, not the pipeline's own `nonocarea` value.

## Before it could replace the current step

1. Field shrub cover and height on scanned plots, with the field rule for what counts as a shrub, to set the minimum height
   and the hit rate threshold, and to compare both methods.
2. The distance test again with that threshold, on sites not used here.
3. A decision on grass, saplings and fallen wood. Separating them would likely need a trained classifier and labelled
   examples.
4. Models that use shrub or fine fuel metrics would need refitting.

## Rerun

From the repository folder, with the package installed:

```powershell
Rscript benchmarks/shrub_capture.R <ptx folder> <run folder>
```

```powershell
Rscript benchmarks/shrub_grid_compare.R <run folder> benchmarks/results/shrub_grid
```

```powershell
Rscript benchmarks/shrub_grid_figures.R <run folder> <scan name> <output png>
```

For beam tracing, after the capture (the figure script takes a hit rate as an optional fourth argument):

```powershell
Rscript benchmarks/shrub_trace.R <ptx folder> <run folder>
```

```powershell
Rscript benchmarks/shrub_trace_compare.R <run folder> benchmarks/results/shrub_grid
```

`shrub_capture.R` runs a temporary copy of the pipeline with save lines added. Results are in
`benchmarks/results/shrub_grid/`, which Git ignores.
