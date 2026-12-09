# Stem diameter refit (2026-12-09)

`tls_stem_refit()` and `tls_refit_dbh()` (`R/stem_refit.R`) give every stem of the combined inventory a second diameter, fitted the way the treeX fork fits a seed (https://github.com/spokswinski/treeX, branch `dev`): a trimmed circle in every 0.2 m slice from 1.0 to 2.6 m, and the diameter at 1.3 m from the robust line of slice diameter against height. It is the third method in the combined stem step: TreeLS finds the stems and gives the first diameter, arbor adds the stems and saplings TreeLS missed, and the refit gives the diameter.

In the pipeline it is the option `refitDbh` (default `FALSE`, needs `stemInventory`; the scores below and the timing are with it `TRUE`). It uses only the points between 1 and 2.6 m, thinned to 1.5 cm, so it holds about a fifth of the cloud and takes about 0.3 s per scan.

## Steps

1. **Fit:** for each stem, the points within `1.4 * r + 3 cm` of its position (`r` is the stem's radius, at least 5 cm) are cut into 0.2 m slices every 0.1 m. A slice needs 15 points, a trimmed circle fit (points more than 2.5 MAD from the circle are dropped and the fit repeated), a radius between 2 and 60 cm, and points around at least 4 of 12 sectors of the circle. Where no slice fits, bands of 15 and 30 cm radius are tried, and a fit larger than its band is repeated with a band of its own size, so a stem recorded too small is not cut by its own band.
2. **Diameter:** the Theil-Sen line of slice diameter against height, read at 1.3 m (the median when there are fewer than 5 slices or they span under 0.6 m). `Fit_sd_cm` is the scatter of the slice diameters from the line.
3. **Rules** (`tls_refit_dbh()`):
   - A mature stem with at least 3 slices and a scatter of 5 cm or less takes the fit as its diameter.
   - A mature stem whose scatter is above 4 cm is set to not mature (`Flag` says why): the points around it do not form a clean stem.
   - A stem that is not mature becomes mature when its fit is 10 cm or more, the stem is at least 5 m tall, the fit has 12 slices and the scatter is 3 cm or less. Without these limits most small arbor stems with a clean fit of 10 cm or more are shrubs and foliage: on the 18 MTSKT scans 15 of 385 matched a field tree.
   - A diameter above 5 cm per metre of height is still dropped.
4. **Output:** the 1.2.1 fields of `Inventory/<scan>_inv.csv` keep their names and units. `Fit_DBH_cm`, `Fit_sd_cm` and `Fit_slices` follow `Flag`, for every stem, saplings too.

## Scores

The same stems before and after the rules, on the stem maps of the earlier runs (18 field plots, 10 m radius; 18 MTSKT scans, 11.4 m). Mature stems only.

| | Field trees found | Extra mature stems | Precision | DBH mean abs. error | DBH median abs. error |
|---|---:|---:|---:|---:|---:|
| Field plots, before (r1) | 154 of 181 | 26 | 0.856 | 2.31 cm | 1.39 cm |
| Field plots, refit, all rules | 160 of 181 | 26 | 0.860 | 1.54 cm | 1.08 cm |
| Field plots, refit, no promotion | 152 of 181 | 22 | 0.874 | 1.55 cm | 1.13 cm |
| MTSKT, before (r1) | 102 of 141 | 84 | 0.548 | 5.65 cm | 3.56 cm |
| MTSKT, refit, all rules | 100 of 141 | 62 | 0.617 | 4.79 cm | 2.50 cm |
| MTSKT, refit, no promotion | 97 of 141 | 53 | 0.647 | 5.08 cm | 2.58 cm |

For comparison, treeX 1.0 found 104 of 181 on the field plots (MAE 1.82 cm) and 40% of the MTSKT stems; TreeLS alone found 153 of 181 (MAE 2.12 cm).

- **Diameter:** the error falls by a third on the field plots and by 15% on MTSKT, and the mean bias goes from +0.5 to 0 cm on the field plots.
- **Where the fit helps:** where a stem was measured too small (a trunk with a branch, a merged stem) the fit follows the whole slice. It does not help the large trees that no slice fits (a 70 cm tree in MTSKT 9012 keeps its TreeLS diameter).
- **Extra stems on MTSKT:** 62 mature stems match no field stem. Most are TreeLS stems, not arbor's. Whether they are real stems the field crew did not record was not checked against the point cloud (`mtskt_field_score.md` has the earlier unmatched-tree check).
- **Chosen with the scores it is judged on:** the limits (5 cm, 4 cm, 5 m, 12 slices, 3 cm) were chosen on these 36 scans. They have not been tested on other sites. The columns of the fit are in the inventory so the rules can be changed without rerunning a scan.

## Time and memory

Three MTSKT scans run through the 2.0 script with `refitDbh` on: 63.8, 60.1 and 48.5 s with a peak of 3,958, 3,740 and 3,331 MB, against 62.7, 60.0 and 54 s and 3,846, 3,846 and 3,271 MB before. The refit adds about 0.3 s and no more than 0.1 GB.

## Tests

`tests/testthat/test-stem-refit.R`: a synthetic stem is refit to its true diameter when the earlier value is 2 times too large and 3 times too small, foliage around it moves the fit by under 15%, and the rules accept, demote and promote as above.
