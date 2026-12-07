# MTSKT stem scoring against field data (2026-12-07)

The 2.0 pipeline (commit `7c744ee`, default options) was run on 18 MTSKT scans (plots 9001-9015 and 9101-9103, scanned 24-26
June 2025). Its `Inventory/<scan>_inv.csv` files were scored against `manual_inventory.csv`, 141 field stems from one crew.
`benchmarks/pipeline_dbh_slice.R` and `benchmarks/pipeline_field_score.py` do the scoring; tables are in
`results/mtskt_field/`.

## Method

- **Rotation.** The scans are not north-aligned, so each field map is turned onto its scan from the points at stem height
  (1.05-1.55 m), not from the pipeline's stems. This is the method used for the Ft. Stewart and Savannah River plots.
- **Matching.** Field stems and pipeline trees (Class tree, DBH 10 cm or more) pair one to one, closest first, within 1 m.
- **Plot radius.** The field plot radius was not given. Field stems reach 11.2 m, so the main score uses 11.4 m, and 10 m is
  scored too.
- **Chance.** Turning the field map 40 to 320 degrees away from its fitted turn matches 8% of field stems on average (11%
  at most), against 72% with the fitted turn.

## Results

| Radius 11.4 m | Field stems | Matched | Recall | Pipeline trees | Unmatched | Precision |
|---|---:|---:|---:|---:|---:|---:|
| All 18 plots | 141 | 102 | 72% | 186 | 84 | 55% |
| 10 plots with a clear rotation | 85 | 72 | 85% | 112 | 40 | 64% |
| All 18, turned by the pipeline's own stems | 141 | 114 | 81% | 186 | 72 | 61% |
| All 18 at 10 m | 136 | 100 | 74% | 164 | 65 | 61% |

- **The rotation is weak in 8 plots** (best score under 1.3 times the best score 20 degrees or more away: 9002, 9005, 9007,
  9008, 9009, 9010, 9011, 9014). Dense understory fills the stem-height slice. In 5 of the 8 the rotation from the points and the
  rotation from the pipeline's stems agree to within 4 degrees; in 9007, 9008 and 9009 they differ by 10, 23 and 79 degrees. So
  72% is probably low for those three plots (11 field stems), and 81%, which lets the pipeline choose its own turn, is
  optimistic. The true figure is likely between them.
- **Dependence on the 1 m limit.** At 0.5 m, 54% of field stems match. A turn off by 3-6 degrees moves a stem at 8-10 m by 0.5-1 m.
- **Open stands are nearly perfect.** Plots 9101-9103 (clear rotations, ratios 3.3-7.5) match 8 of 8, 7 of 8 and 8 of 8, with 0, 1
  and 2 unmatched pipeline trees.
- **Where stems are missed (radius 11.4 m):**

  | Field stems | Matched |
  |---|---:|
  | 11-20 cm DBH | 16 of 27 (59%) |
  | 20-40 cm | 54 of 68 (79%) |
  | 40-60 cm | 27 of 37 (73%) |
  | 60 cm and up | 5 of 9 (56%) |
  | Within 4 m of the scanner | 12 of 15 (80%) |
  | 4-8 m | 55 of 74 (74%) |
  | Beyond 8 m | 35 of 52 (67%) |
  | Dead stems | 3 of 4 |

- **Found, but as saplings:** 21 more field stems sit within 1 m of a pipeline sapling, so their fitted diameter fell under
  10 cm. Saplings are numerous in the dense plots, so some of those may be chance. They are not counted as matches.
- **Source:** 99 of the 102 matches are TreeLS stems and 3 are stems only arbor found. Of the 84 unmatched pipeline trees, 18 are
  arbor-only, 17 are under 20 cm and 67 are 20 cm or more. Whether the 20 cm and larger ones are real trees the crew did not
  measure (for example outside its plot or a different size cutoff) or false stems is not known.

### Diameter, height and basal area (matched stems, radius 11.4 m)

| | Value |
|---|---:|
| DBH, pipeline minus field: mean | -0.9 cm |
| DBH mean absolute error / median absolute error | 5.7 / 3.6 cm |
| Within 2.5 cm | 33% |
| More than 10 cm off | 16 stems |
| Height mean absolute error / bias | 2.9 m / -0.2 m |
| Basal area, field / pipeline (mean over plots) | 21.5 / 24.4 m²/ha |
| Basal area error, mean absolute / bias | 6.8 / +2.9 m²/ha |

- **Diameter error depends on size:** the mean DBH error is +5.7 cm for 11-20 cm stems (16 stems), -0.0 cm for 20-40 cm, -5.8
  cm for 40-60 cm and -4.8 cm for 60 cm and up. Small stems read large and big stems read small.
- **Compared with the earlier plots:** the DBH mean absolute error on the Ft. Stewart and Savannah River plots was about 2.3-3.3
  cm. These MTSKT stems are larger (field median 32.5 cm), so a larger error is expected, but that was not tested.
- **Basal area** is 14% high on average because of the unmatched trees. It is close in the clear plots (9101: 36.7 against 37.8;
  9102: 27.9 against 32.7) and far off in dense ones (9011: 30.9 against 14.9; 9012: 44.9 against 32.6).

## Limits

- The plot radius and the field crew's minimum diameter (smallest stem 11.2 cm) are assumed from the field file.
- Rotation is the main uncertainty; some of the unmatched pipeline trees and missed field stems are offsets of a metre or
  less, not misses.
- 141 stems in 18 plots, from one crew and one date. Plot 9009 has 2 field stems, and 9008 has 4.
- Stems are only matched by position. Field status, species and crown height were not used.

```powershell
Rscript benchmarks/pipeline_dbh_slice.R <pipeline run folder> <slice folder>
```

```powershell
python benchmarks/pipeline_field_score.py <field csv> <pipeline run folder> <slice folder> <out folder> 11.4 10
```
