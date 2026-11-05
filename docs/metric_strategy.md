# Fewer metrics, better prediction (2026-11-02)

Goal from the project lead: version 2 should predict better without adding many metrics, and all models may need
recalculating. This is a proposal. No field-matched test has been run.

## Current models on held-out plots

`benchmarks/model_skill.R` and `benchmarks/model_simplify.R`, on the fits saved in the 123 production models
(`benchmarks/results/model_skill.csv`, `model_simplify.csv`). Plots are held out one at a time and predictions are
floored at 0, as `RunModel.R` does. Predictors were chosen with every plot included, so even these figures are
optimistic, and skill at a new site would be no higher.

| | Reported R² | Held-out R² |
|---|---:|---:|
| 25th percentile | 0.61 | 0.41 |
| Median | 0.77 | 0.61 |
| 75th percentile | 0.91 | 0.80 |

- 5 models are below 0 when held out, 43 below 0.5, and 44 at or above 0.7.
- Median held-out R² by response: `hunhr` 0.22, `thohr` 0.30, `onehr` 0.43, `tenhr` 0.45, `Grass` 0.57, `Woody` 0.72,
  `MFBD` 0.80 (without the floor).
- Single plots can decide a fit. The median model's highest leverage is 0.71, and in `hunhrmod_GAPDR` it is 1.00.
- Each model takes a median of 6 predictors, chosen from about 245 candidates with a median of 34 plots.

## What the metrics contain

`benchmarks/metric_redundancy.py`, on one scan per plot from 150 plots at 30 randomly chosen API sites
(`benchmarks/results/metric_redundancy.csv`).

| Rank correlation treated as the same | Groups, from 255 API columns | Groups holding the models' predictors |
|---:|---:|---:|
| 0.95 | 169 | 151 |
| 0.9 | 136 | 123 |
| 0.8 | 92 | 82 |
| 0.7 | 67 | 61 |

- The models use 213 metrics, a median of 2 models each, so few are consistently chosen.
- At 0.8, the 36 `s_*` metrics fall into 6 groups and the 121 `h_*` metrics into 49.
- These correlations mostly reflect differences between sites, while the models are fitted within a site, so a metric
  redundant here may still help within one.

## What did not help

Using the same predictors with backward elimination or ridge shrinkage did not improve held-out skill: the median
change was -0.02 and -0.002. Those predictors were already picked for this data, which favours the current fits, but
there is no evidence that simplifying them alone raises skill.

## Proposal

1. **Recalculate all models.** The geometry, filter and `prop_*` fixes all change inputs anyway. It also removes the
   need for a second pipeline pass, so the adaptive noise filter can be used throughout.
2. **Publish a core of about 60-90 metrics,** chosen on predictive evidence, with the rest optional or dropped. The
   67-92 groups above give the range, not the list.
3. **New `sv_*` and `pl_*` metrics compete for places.** They currently number 114 and are not all meant to stay.
4. **Report held-out skill.** Use held-out sites as well as plots, publish it for each model, and state where a response
   cannot be predicted well.
5. **Test pooling across sites.** Eleven separate fits use 14-87 plots each, 424 in total. Models pooled by forest type
   with site effects could be the largest gain, but this is untested.

## What retraining needs

- PTX files and field values for the training plots (about 424), at about 3 minutes per scan on a laptop today.
- A plan for monitoring continuity. The API holds 7,710 plots on version 1 values. EROS has said it cannot rerun
  everything, so version 2 values would either start a new series or need a selective rerun of repeat plots. New and old
  values with the same stratum label are not the same variable.
- Panel review, since this changes the published metric set.

## Whole-scan topology (2026-11-05)

This tests persistent homology on the 18 field plots as a possible small addition to `fDim`. The result is one weak candidate
for basal area and nothing for stems. None should be added on this evidence.

**Cost.** Alpha complex with `TDA` 1.9.4 on the densest scan, one core, timed with `benchmarks/tda_time.R`:

| Input | Points | Time | Peak memory |
|---|---:|---:|---:|
| 50 cm voxels | 20 k | 1.6 s | 0.5 GB |
| 20 cm voxels | 93 k | 9 s | 0.75 GB |
| 10 cm voxels | 274 k | 37 s | 1.45 GB |
| 5 cm voxels | 756 k | 3.5 min | 3.2 GB |
| Every point | About 2 to 3 M | Not finished at 15 min | Not reliably measured |

A filled 10 cm grid did not finish in 15 minutes and used at least 12 GB. Vietoris-Rips took 26 s and 2.5 GB for 10,000 points,
under 1% of a scan. `TDA` is GPL-3 and adds `igraph`, `FNN` and `BH`.

**Test.** `benchmarks/tda_diagrams.R` computes diagrams at 10 cm for all points and for points over 0.5 m above ground.
`benchmarks/tda_test.py` summarizes each of H0, H1 and H2 as total lifetime, count of bars over 0.25 m, normalized entropy and
99th percentile lifetime, which gives 24 metrics with bars that never die dropped. Each was added to `fDim` for four field
targets. The rule, fixed beforehand, was to beat the best gain from any metric on shuffled plots in 95% of shuffles held out by
plot, and also to beat `fDim` alone across sites in both directions. Results are in `benchmarks/results/arbor_field/tda_test.csv`.

| Target | `fDim` alone, RMSE | Best added metric | RMSE | Shuffles as good | Passes |
|---|---:|---|---:|---:|---|
| Log stems | 0.520 | Voids over 0.25 m, above ground | 0.492 | 27% | No |
| Log basal area | 0.334 | Voids over 0.25 m, above ground | 0.272 | 4.4% | Yes |
| Quadratic mean diameter (cm) | 11.0 | Total void lifetime, all points | 11.0 | 72% | No |
| Mean height (m) | 4.68 | Total void lifetime, all points | 4.43 | 32% | No |

**Why the basal area result is weak.** `benchmarks/tda_check.py` stress tests it, with output in `tda_check.txt`.

- The 4.4% is not corrected for four targets, which would make it about 18%.
- It depends on the lifetime cut. RMSE is 0.306 at 0.15 m, 0.334 at 0.2 m, 0.272 at 0.25 m and 0.290 at 0.3 m. It does repeat at
  20 cm voxels, at 0.269.
- It counts only 1 to 14 voids per scan, and it does not work alone. RMSE is 0.354 alone, against 0.342 for the mean and 0.334
  for `fDim` alone, neither of which predicts basal area usefully. Only the pair helps, on 18 plots, with both tracking density
  (rank correlation 0.80).
- `fInt`, already in production, gets part of the way with no new dependency: RMSE 0.297, and better at both sites. It was the
  best of 12 plain metrics tried, so it needs the same caution.

In its favor, no single plot drives it (the gain stays at 0.034-0.077 with any plot left out), and the void count does not
follow unoccluded area (rank correlation -0.02). Total void lifetime over all points does (-0.73), so occlusion is a real
concern for some of these metrics. For stems, the best count reaches rank correlation 0.90 with field stems against 0.87 for
`fDim`, so it mostly repeats density.

This compares with `fDim` alone, not the full production metric set, and scans cover 15 m while field plots cover 10 m. A real
test would use the training plots, at about 15-40 s per scan on top of the current 3 minutes, against the proposed core set.
