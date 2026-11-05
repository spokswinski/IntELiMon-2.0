# IntELiMon 2

Development of the next major version of IntELiMon, the automated framework for standardized
terrestrial lidar processing in ecosystem monitoring. This version may differ substantially
from 1.x. Focus areas: processing speed, stem segmentation accuracy, spherical voxel
processing, and paths to predictive modeling.

**Status:** pre-release. Do not use for operational monitoring; use the released
[1.x scripts](https://github.com/spokswinski/IntELiMon-R-scripts) or the container on
<https://www.wildfirecommons.org>.

## Layout

| Path | Contents |
|---|---|
| `legacy/` | Unmodified `IntELiMon_1_2_0_home_version.R`, the starting point and comparison baseline |
| `docs/` | [Roadmap](docs/ROADMAP.md) and 1.x metric descriptions |
| `benchmarks/` | Per-step timing of the legacy pipeline on real scans |

Scan data (`.ptx`, `.las`, `.tif`) is not stored in this repository.
