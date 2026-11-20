# IntELiMon 2

Development of the next major version of IntELiMon, the automated framework for standardized
terrestrial lidar processing in ecosystem monitoring. This version may differ substantially
from 1.x. Focus areas: processing speed, stem segmentation accuracy, spherical voxel
processing, and paths to predictive modeling.

**Status:** pre-release. Do not use for operational monitoring; use the released
[1.x scripts](https://github.com/spokswinski/IntELiMon-R-scripts) or the container on
<https://www.wildfirecommons.org>.

## Run

Install the package from this folder, then run the pipeline script on one PTX file or a folder of them:

```
R CMD INSTALL .
Rscript scripts/IntELiMon_2_0_0.R <input_file or input_dir> <output_dir>
```

The combined stem inventory (TreeLS stems plus arbor's trees, with a mature flag; [docs/stem_inventory.md](docs/stem_inventory.md)) needs
lidR 4.3.3 or later. arbor's steps are part of the package (`src/arbor`), so the `arbor` package is not needed. Set `stemInventory <- FALSE` in the script to skip it.

The script is laid out like the 1.x scripts: user inputs, preliminary steps, functions, and the loop over scans. It writes the
same products as 1.2.1 (`metrics`, `Inventory`, `Shrubs`, `Fuels`, `dtm`, `chm`, `las`) and keeps every 1.2.1 metric,
with the new metrics added after them. A scan that fails is logged in `run_log.csv` and the next one is processed. See
[docs/pipeline.md](docs/pipeline.md) for the options and what changed from 1.2.1.

## Layout

| Path | Contents |
|---|---|
| `scripts/` | `IntELiMon_2_0_0.R`, the automated pipeline |
| `R/`, `src/` | The `IntELiMon` package: the TreeLS stem finding steps, spherical voxels, noise filter, fuel bed depth |
| `tests/` | Package tests |
| `legacy/` | Unmodified `IntELiMon_1_2_0_home_version.R`, the starting point and comparison baseline |
| `docs/` | [Roadmap](docs/ROADMAP.md), 1.x metric descriptions and notes on each piece of work |
| `benchmarks/` | Scripts that check, time and score the package and the pipeline on real scans |
| `COPYING` | The GNU General Public License, version 3 |

Scan data (`.ptx`, `.las`, `.tif`) is not stored in this repository.

## License

IntELiMon is licensed under the GNU General Public License, version 3 (`COPYING`). It contains code ported from
[TreeLS](https://github.com/tiagodc/TreeLS) (Tiago de Conto, GPL >= 3) and from [arbor](https://github.com/r-lidar/arbor)
(Copyright (C) 2026 Jean-Romain Roussel, GPL >= 3; version 1.1.5, commit a2b487f), whose wood, instance and QSM steps are in
`src/arbor` and `R/arbor_stages.R`. The arbor files keep their headers, and `src/arbor/NOTICE` lists what was kept, what was left
out and the one change made (the console progress bars are switched off). IntELiMon also bundles libnabo (BSD 3-clause,
`src/LIBNABO_LICENSE`) and the third-party code that arbor itself bundles (nanoflann, hporro, libqsm, ptd, dbscan and the
Shewchuk predicates), each under its own licence file in `src/arbor`.
