# Range-adaptive noise filter (2026-11-02)

`range_noise_filter()` in `R/noise_filter.R` replaces the fixed threshold in production's `nnFilter2`
(defect 12). It is not yet connected to a 2.0 pipeline, and `nnFilter3`, the coarse woody debris filter, is
unchanged. No field or independent check of which removed points were really noise has been done.

## Method

A point is kept if its 2 nearest neighbours are within a threshold that follows the laser footprint, keeping
the production value at 5 m:

```
d(r) = 0.05 m x (0.00225 + 0.0004 r) / (0.00225 + 0.0004 x 5)
```

| Range (m) | 0.5 | 1 | 2 | 5 | 10 | 15 | 20 | 30 | 40 | 58 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Threshold (cm) | 2.9 | 3.1 | 3.6 | 5.0 | 7.4 | 9.7 | 12.1 | 16.8 | 21.5 | 29.9 |

Beam values come from the Leica user manuals: divergence 0.4 mrad (FWHM, full angle) on both generations, and
2.25 mm at the front window. The window value was read from the BLK360 Gen2 manual and is assumed for Gen1. The
API names scanner 1 as BLK360 Gen1 and scanner 2 as BLK360 Gen2. With no divergence, the filter gives the same
result as production.

## Results on 11 scans

Clouds were rebuilt from each PTX as production clips them. Results are in `benchmarks/results/noise_filter.csv`.

| Range (m) | Points | Removed, fixed 5 cm | Removed, adaptive | Rescued points with 5 neighbours in range |
|---|---:|---:|---:|---:|
| 0-5 | 35.9 M | 0.15% | 0.24% | n/a |
| 5-10 | 15.9 M | 2.7% | 1.4% | 28% |
| 10-15 | 7.6 M | 7.4% | 2.0% | 55% |
| 15-20 | 1.5 M | 8.9% | 1.3% | 75% |
| 20-30 | 0.14 M | 13.2% | 1.2% | 84% |

Across scans, the fixed filter removes 1.0-2.7% of points and the adaptive filter 0.4-1.3%. The fixed removal
rate climbs with range, and the adaptive rate does not. The 15 m clip leaves very few points beyond 30 m (46 on
one scan), so the far end of the threshold is rarely used. Neighbour search takes the same time as before.

The 5 neighbour check suggests rescued points at long range mostly sit on real structure. At 5-10 m, most rescued
points have thin support, so some may be noise that the threshold now keeps.

## Effect on metrics

`benchmarks/run_production_filter.R` ran production on `CORMP_0026` with only this threshold changed. Details are
in `benchmarks/results/noise_filter_metric_effect_CORMP_0026.csv`.

- 197 of 245 metrics changed, 196 by more than the difference between two repeat runs. The median change among
  those that changed is 1.5%.
- The 36 `s_*` metrics, `per_gap` and `fDim` did not change, because they do not use the filtered cloud.
- **All 123 production models have at least one predictor that changed.**
- Larger examples: `OSvol` 0.276 to 0.317, `MSvol` 0.269 to 0.292, `vox_l1_cnt` 2,179,054 to 2,259,195, `LAI` 2.35
  to 2.38. Some of the largest percent changes are kurtosis values close to 0.
- `TreesN` went from 51 to 48. 46 stems matched within 0.5 m, with a mean absolute DBH difference of 0.76 in,
  against about 0.6 in between repeat runs. One unmatched pair looks like the same stem: 20.9 in before and 8.0 in
  after, about 0.3 m apart in range and with the same 26.9 m height. It was already an unstable fit.

This is one scan, so these changes do not show which version is more accurate.

## Open decision

Existing models were trained on the fixed filter. Applying this filter to the legacy `h_*`, volume, tree and fuel
metrics would change the inputs to all 123 models, as a similar change to `s_*` would have. Keeping both would
mean running the steps after the filter twice.
