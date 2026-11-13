# Planned 2.0 release: time, memory and model exposure (2026-11-12)

The plan: keep every 1.2.1 metric and add the new ones in the next release, so the old models keep running until new ones are
written. The new parts were the range-adaptive noise filter, the `sv_*` and `pl_*` metrics, fuel bed depth (`fbd_*`, 2 m cap) and
the stem span rule (`TBA_span`, `Basalarea_span`, `MDBH_span`). The numbers below come from running that pipeline on the 27 MFBD
scans and the 4 NJPIP scans, one at a time, on the project laptop (16 logical cores, warm file cache).
The field check of the adaptive filter found no benefit, so the planned release keeps the fixed filter and the adaptive filter is an option (decided 2026-11-13). Scripts:
`benchmarks/make_fast_production.py` (`full` and `dual` outputs), `v2_effects.py`, `stem_variants_run.R` and `stem_model_shift.py`.

## Planned release: time and memory per scan

The release runs one pass with production's fixed 5 cm noise filter, so every legacy column is as in 1.2.1, and adds the new columns beside them: 122 in all (`sv_*` 84, `pl_*` 30, `fbd_*` 4 and the span-rule stem
columns 4), none of them NaN or infinite. The range-adaptive filter stays in the package as an option, set with `noise_filter <- "adaptive"` at the top of the pipeline script. All 31 scans finished
(`results/v2_final_timing.csv`).

| | Production 1.2.1 | Planned release |
|---|---:|---:|
| Median time | 161 s | 35 s |
| Range | 119-212 s | 27-48 s |
| Median peak memory | 11.6 GB | 3.4 GB |
| Largest peak memory | 12.1 GB | 3.9 GB |
| 1,000 scans, one at a time | 45 h | 10 h |

- **Legacy columns:** on 29 of the 31 scans, all 240 numeric legacy columns are identical to the fast script that matches production in every output. The other two (SCFMF_3009 and SCFMF_4057) differ only in the
  shrub, fine and coarse-debris columns, which is production's own shrub-step variation (`treels_port.md`). SCFMF_3009 matches production's second run exactly, and a rerun of SCFMF_4057 matched the fast script.
- **New steps:** corrected spherical voxels 2.2 s, ray lengths under 0.1 s, fuel bed depth 0.9 s, span-rule inventory 0.3 s.
  Writing the voxel grid as a product is not included: 1.7 s and 37 MB per scan.
- **Fewer cores:** limited to 4 logical cores, two scans took 1.2 times as long (measured with the adaptive filter, which differs by about 2 s).
- **Not tested:** Linux, or EROS hardware. Memory is the process peak on Windows.

Options measured before this decision, for reference:

| | Median time | Median peak memory |
|---|---:|---:|
| Adaptive filter everywhere, single pass (31 scans) | 37 s | 3.3 GB |
| Legacy on the fixed filter, new columns on a second adaptive pass (7 scans) | about 42 s | about the same |

## Does the adaptive filter have a tiny effect?

Not on every metric. Compared with the fixed filter, over 240 legacy columns on 31 scans (`results/v2_legacy_changes.csv`):

- For half the columns, 90% of scans change by less than 0.04 standard deviations (of the spread across scans); for 90% of the columns, by less than 0.2. 21% of all values do not change.
- The spherical `s_*` metrics, `per_gap` and `fDim`/`fInt` do not change at all, because they do not use the filtered cloud.
- Some move a lot (relative change, over metrics and scans):

| Family | Median change | 90th percentile of change |
|---|---:|---:|
| Point counts by height band | 1.3% | 4.9% |
| Height statistics | 0.2% | 2.4% |
| LAI family | 1.4% | 5.1% |
| 2 cm voxel metrics (`vox_*`) | 2.5% | 9.9% |
| Voxel volumes (`GCvol` to `OSvol`, `m*vol`) | 6.0% | 15.5% |
| Shrub, fine and coarse-debris layers | 1.0-2.4% | 9-26% |
| Stem and stand (`TreesN`, `TBA`, `MDBH`, ...) | 2.8% | 30% |

- **The tree count changes** on 19 of 30 scans, by up to 6 trees (FLSMR_0249 goes from 28 to 22 in one run). The filter keeps about 1% more points, mostly beyond 5 m,
  and the stem finder's borderline decisions flip. Everything downstream of the stem map follows: the stem metrics, the fuel layers and the volumes.
- **Field check:** on the 18 field-matched plots the adaptive filter finds the same stems as the fixed one (160 against 159 of 181), so the change in tree count is not a gain or a loss that these plots can show (next section).

## Field check of the adaptive filter

The stem chain was run on the 18 field-matched plots (GAFSQ and SCSRF, 181 field trees within 10 m) with each filter, 5 random seeds, and the span rule off and on.
Stems match the field tree list one to one within 1 m, with one shared field-map rotation. Results are in `results/field_adaptive_summary.csv` and `results/field_arc_sweep.csv`
(`benchmarks/field_port_run.sh`, then `arbor_field_score.py`).

| | Field trees found (of 181) | Extra stems of 10 cm or more | DBH bias (cm) | DBH mean absolute error (cm) | Basal area mean absolute error (m2/ha) |
|---|---:|---:|---:|---:|---:|
| Fixed filter, no rule | 159 | 27 | +1.50 | 3.58 | 5.73 |
| Adaptive filter, no rule | 160 | 25 | +1.70 | 3.67 | 5.52 |
| Fixed filter, rule at 120 degrees | 159 | 27 | +0.52 | 2.60 | 2.33 |
| Adaptive filter, rule at 120 degrees | 160 | 25 | +1.26 | 3.22 | 3.87 |
| Adaptive filter, rule at 130-150 degrees | 160 | 25 | +0.77 | 2.74 | 2.46-2.51 |

- **Finding stems:** the filters differ on three field trees. The adaptive filter finds two more in plot 8714 and misses one in plot 8715. Match offsets are the same (0.20 m). That is no measurable difference in detection.
- **Diameters without the rule:** about the same, with the adaptive filter slightly worse in the bias (+0.2 cm), as expected from keeping more noise points beyond 5 m.
- **With the rule, one tree decides the gap.** In plot 8715 a 14 cm field tree 5.8 m from the scanner is fitted as 126 cm (fixed) or 110 cm (adaptive). The rule replaces the first because its arc is 101 degrees, and mostly leaves the
  second because its arc is 122 degrees, just over the 120 degree limit. The plot's basal area is 15.4 m2/ha with the fixed filter and the rule and 39.7 with the adaptive filter and the rule, against 11.2 in the field,
  which is about 24 of the 28 m2/ha difference between the two rule results summed over plots. Without plot 8715 the two rule results are 2.22 and 2.42 m2/ha.
- **The arc limit is flat for the fixed filter but not for the adaptive one.** Basal area error by arc limit:

| Arc limit | 90 | 100 | 110 | 120 | 130 | 140 | 150 | 180 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Fixed filter | 4.30 | 3.67 | 2.33 | 2.33 | 2.33 | 2.33 | 2.34 | 2.44 |
| Adaptive filter | 4.55 | 4.12 | 4.12 | 3.86 | 2.51 | 2.46 | 2.46 | 2.17 |

  The default of 120 degrees sits in the middle of a flat stretch (110-150) with the fixed filter, and at the edge of a step with the adaptive one. With the adaptive filter a limit of 130 or more gives the same accuracy as the fixed filter.
  I have not changed the default: moving it now would tune it on the same 18 plots, and one tree causes the step. It needs more field plots with stems close to the scanner.
- **What it means:** the adaptive filter gives no detection benefit on these plots, and the rule's published gain (5.7 to 2.3 m2/ha) holds with it only if the arc limit is raised to 130 or more. Treat the 2.3 as a result for the fixed filter.

## Models that use TBA, Basalarea or MDBH

With the planned release none of these models changes, because the legacy columns do not. The table is the exposure if a legacy column were replaced by its new version ("rule alone"), or if the adaptive
filter were switched on ("filter alone" and "both").

15 of the 123 production models use one of the three, with 15 terms (7 `Basalarea`, 6 `TBA`, 2 `MDBH`). 10 more use `TreesN`, `MaxTH` or `SDHT`, which the span rule leaves alone but the filter changes (list below the table).

**Method.** `stem_variants_run.R` ran the stem chain on 30 scans (SCFMF_1005 has no trees) with 8 random seeds, with each filter, with the rule off and on. A scan's relative change in TBA (the same as
in Basalarea) or MDBH is turned into a change in each model's prediction, coefficient x change x the predictor's training median, and divided by the model's residual standard deviation. The table gives
the 90th percentile over scans. Under 0.25 is small, 0.25 to 0.5 notable, over 0.5 large. The last column is the share of scans where "both" reaches 0.5.

| Tier | Model | Response | Training plots | Term | Rule alone | Filter alone | Both | Scans at 0.5 or more |
|---|---|---|---:|---|---:|---:|---:|---:|
| large | NeedllLittmod_WAWLR | NeedleLitter | 14 | Basalarea | 1.16 | 1.29 | 1.29 | 23% |
| large | EastRXMeanScPct_CORMP | MeanScPct | 13 | TBA | 1.11 | 1.23 | 1.24 | 23% |
| large | PPBAmod_GAPDR | PPBA | 61 | Basalarea | 0.72 | 0.80 | 0.80 | 17% |
| large | PPBAmod_MSNXR | PPBA | 69 | TBA | 0.58 | 0.65 | 0.65 | 17% |
| large | MFBDmod_GAPDR | MFBD | 61 | Basalarea | 0.47 | 0.53 | 0.53 | 13% |
| large | onehrmod_GAPDR | Onehr | 61 | Basalarea | 0.47 | 0.52 | 0.52 | 13% |
| notable | MFBDmod_WACNR | MFBD | 45 | MDBH | 0.41 | 0.49 | 0.44 | 10% |
| notable | LNLitmod_MSNXR | Lnlitt | 69 | Basalarea | 0.36 | 0.40 | 0.40 | 0% |
| notable | Grassmod_TXCLR | Graminoid | 28 | Basalarea | 0.27 | 0.30 | 0.30 | 0% |
| small | PHWBAmod_MSNXR | PHWBA | 69 | TBA | 0.22 | 0.25 | 0.25 | 0% |
| small | hunhrmod_MSGBR | Hunhr | 21 | TBA | 0.22 | 0.24 | 0.24 | 0% |
| small | PHWBAmod_ALMLR | PHWBA | 35 | MDBH | 0.16 | 0.19 | 0.17 | 0% |
| small | onehrmod_MSMSR | Onehr | 34 | TBA | 0.04 | 0.04 | 0.04 | 0% |
| small | MLDmod_MSMSR | MLD | 34 | TBA | 0.04 | 0.04 | 0.04 | 0% |
| small | Lnlittmod_MSMSR | Lnlitt | 34 | Basalarea | 0.02 | 0.02 | 0.02 | 0% |

"Rule alone" is the span rule with the filter unchanged. "Filter alone" is the adaptive filter with the rule off. "Both" is a 2.0 run against a 1.2.1 run.

What drives it:

- **The span rule only lowers TBA.** It changed TBA by more than 5% on 43% of scans and by more than 25% on 17%, never upward
  (median -2.2%, 10th percentile -55%, largest drop -77%). MDBH is steadier: more than 5% on 23% of scans,
  more than 25% on 7%. The scans that drop are those where the rule replaces a stem's very large circle fit. On 7 of 30 scans the largest seed's TBA is already more than 1.25 times the smallest in 1.2.1 itself (one scan more than 2 times), so 1.2.1's value for those scans is partly chance.
- **The filter changes TBA in both directions** (10th percentile -50%, 90th +20%, largest rise +268%), mostly through which trees are found.
- **Production's own randomness is smaller.** With a fixed filter and no rule, the RANSAC fit alone moves a scan's TBA by a coefficient of variation of 3.9% (median) and
  15.8% (90th percentile). The `seed_noise_p90` column of `results/stem_shift_models.csv` converts that into the same residual-SD units, and it is below every rule and filter figure.
- **Models are sensitive when the stem term is large.** The six large-tier models have a stem term worth 0.85-2.1 residual SDs at the training median, and training sets of 13-69 plots.

Other models with a stem metric (affected by the filter, not the rule): Grassmod_ALMLR (MaxTH), Grassmod_WAWLR (SDHT), LNLitmod_MSGBR (TreesN), MDDmod_ALMLR (TreesN), MLDmod_TXCLR (SDHT),
OtherLittmod_WAWLR (MaxTH), SNLitmod_GAPDR (TreesN), Shrubmod_TXCLR (SDHT), Woodymod_FLSMR (TreesN) and tenhrmod_MSGBR (TreesN).

## What this means for the plan

- The planned release leaves every old model's inputs as they are (apart from production's own run-to-run randomness), and adds the new columns beside them. No model needs to change until new models are fitted.
- The new stem columns (`TBA_span`, `Basalarea_span`, `MDBH_span`) are the ones to try in the 15 models above, starting with the six in the large tier, whose stem term is large enough that the rule moves their prediction by 0.5 residual SDs or more on one scan in ten.
- Switching on the adaptive filter would change the legacy columns: the 15 models above, the 10 with other stem metrics, and any using the volume, voxel-count or fuel-layer families. A single run of each pipeline put 55 of 123 models at 0.25 residual SDs
  or more at the 90th percentile; part of that is the ordinary randomness of the stem fit. The field check found no detection benefit from it, and the span rule needs an arc limit of 130 or more to keep its accuracy with it.
  It is worth revisiting with more field plots, particularly with stems close to the scanner.

## Limits

- The 30 scans come from four sites plus NJPIP. Most model sites (ALMLR, GAPDR, MSGBR, MSMSR, MSNXR, TXARR, TXCLR, WACNR, WAWLR, CORMP) have no scans here, so their exposure applies the same relative changes to their own training medians.
- Production's shrub step varies from run to run (`treels_port.md`). It did not in the repeat runs used here, but it can.
- The change in prediction assumes the old model's inputs are all that changes, so it is a measure of exposure, not an error estimate.
