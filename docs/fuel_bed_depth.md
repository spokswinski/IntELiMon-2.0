# Fuel bed depth (2026-11-12)

`fuel_bed_depth()` in `R/fuel_bed.R` measures fuel bed depth from the point cloud. It is new in 2.0. Production 1.2.1 has no such metric: it predicts fuel bed depth with ten site models (`MFBDmod_*`) fitted to other metrics. The 2.0 pipeline script runs it and adds the four `fbd_*` columns to the metrics file, with the cap set by `fuelBedCap` (default 2 m) and the stems of the plain TreeLS inventory left out.

## Method

1. Take points under 6 m above ground and at least 1 m from the scanner.
2. Leave out stem points and everything within 50 cm of a stem's surface.
3. Divide the ground within 10 m of the scanner into 10 cm columns.
4. In each column, follow the first connected run of occupied 10 cm voxels up from the lowest one, bridging one empty voxel, and stop at 2 m. The column's depth is the height of the centre of the run's top voxel.
5. Columns the scanner saw but that hold no fuel count as zero.
6. Report the 90th percentile of the column depths, in cm.

| Output | Meaning |
|---|---|
| `fbd_cm` | Fuel bed depth: 90th percentile of column depths (cm) |
| `fbd_mean_cm` | Mean column depth (cm) |
| `fbd_cover_per` | Percent of observed columns holding any fuel |
| `fbd_columns` | Observed columns, a measure of how much ground the scanner saw |

- **Ground points are kept**, so a column of bare ground reads half a voxel (5 cm), and depths come in 10 cm steps.
- **All four outputs are finite.** With no observed column they are 0.
- **The 2 m cap** was chosen by the project lead (2026-11-12).
- **Speed:** a median of 0.9 s per scan.

## Field comparison

`benchmarks/fuel_bed_run.R` measures the 27 MFBD plots after production's chain (fixed 5 cm noise filter, stems from the TreeLS port with seed 1). `benchmarks/fuel_bed_score.py` compares with field mean fuel bed depth in cm, with no fitted line. Results are in `results/fuel_bed_27.csv` and `results/fuel_bed_score.csv`.

| Site | Plots | Mean absolute error (cm) | RMSE (cm) | Bias (cm) | r |
|---|---:|---:|---:|---:|---:|
| All | 27 | 19.6 | 25.4 | 7.1 | 0.77 |
| AZCNF | 5 | 23.0 | 31.1 | 10.0 | 0.80 |
| FLSMR | 8 | 15.1 | 18.2 | -2.8 | 0.79 |
| SCFMF | 10 | 22.7 | 28.3 | 9.8 | 0.73 |
| SCSRF | 4 | 16.6 | 21.9 | 16.6 | 0.91 |

- **Against no lidar:** predicting each plot from the mean of the others gives a mean absolute error of 33.1 cm.
- **Within sites:** the correlation is 0.78 after subtracting each site's mean from both sides. Field crews, years and sampling points differ between sites, so this is the fairer figure.
- **Against the production model at FLSMR:** on the same 8 plots the production model has a mean absolute error of 11.8 cm (r 0.88) and this metric 15.1 cm (r 0.79). The model was fitted at that site, on 87 plots that may include these.

## Choices

Same 27 plots, changing one setting at a time:

| Variant | Mean absolute error (cm) | Bias (cm) | r |
|---|---:|---:|---:|
| Default | 19.6 | 7.1 | 0.77 |
| Stem points only left out, no 50 cm buffer | 21.5 | 9.0 | 0.73 |
| All points | 22.6 | 10.1 | 0.71 |
| 1 m cap | 18.0 | -5.5 | 0.76 |
| 3 m cap | 29.0 | 19.7 | 0.62 |
| 75th percentile | 24.0 | -21.4 | 0.80 |
| 95th percentile | 42.4 | 37.5 | 0.51 |
| Mean column depth | 30.6 | -27.1 | 0.78 |

- **Cap:** 1 m scores slightly better overall but cannot reach the deep plots: at AZCNF its correlation falls to 0.47, against 0.80 with 2 m, because one plot's field depth is 137 cm.
- **Percentile:** the 75th percentile and the mean track the field values at least as well in rank (r 0.78-0.80) but read 21-27 cm low. The 90th percentile is the one whose values need no correction.
- **Stems:** removing 50 cm around each stem is worth about 2 cm.
- **Tree removal with arbor,** tested earlier on labelled points with the adaptive noise filter, gave 16.6 cm. That is about 3 cm better than this version. It needed arbor, which the package did not include at the time. arbor's steps have since been ported into the package, and this comparison has not been rerun.

## Limits

- 27 plots, with noisy field values, so the 90th percentile and the cap could shift with more data.
- The largest misses are plots where the field value is low and the scan reads 65-75 cm (AZCNF_0474, SCFMF_1028, SCFMF_3009, SCSRF_5101). Shrubs or low branches joined to the ground are the likely cause, which has not been checked.
- Points exactly on a voxel boundary go to the upper voxel. The benchmark script that first tested the method assigned them by floating-point rounding, so its values differ slightly: on the one scan compared, the depth was the same and the mean differed by 0.02%.
- No test yet of how the value changes with distance from the scanner or with occlusion (`fbd_columns` ranges from 9,054 to 28,551 on these plots).
