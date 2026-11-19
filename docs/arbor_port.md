# arbor's wood, instance and QSM steps in IntELiMon (2026-11-18, QSM 2026-11-19)

IntELiMon carries the part of arbor 1.1.5 (Jean-Romain Roussel, <https://github.com/r-lidar/arbor>, GPL >= 3, commit a2b487f) that the stem inventory needs: hybrid thinning to 2 cm, ground and height above ground, wood likelihood, wood and foliage classes, tree seeds and tree instances, and the QSM that gives each tree's diameter and height. The C++ is in `src/arbor` and the R side in `R/arbor_stages.R` (`tls_arbor_segment`, `tls_arbor_params`, `tls_arbor_qsm`). `src/arbor/NOTICE` lists what was kept and the licences of the bundled code (nanoflann, hporro, ptd, dbscan, the Shewchuk predicates).

## What was left out

About 5,000 of arbor's 30,000 lines of C++: the QSM and QSF file readers and writers (QSM, OBJ, PLY, STL), the meshes, `libqsf`, the implementation of `libqsm` (only its header is kept, for the types), the inventory merging and the experimental code, and the R and Rcpp wrappers that use them.

## QSM

`tls_arbor_qsm()` builds arbor's QSM of each tree of 2 m or more (`qsf_cpp`) and reads the diameter at 1.3 m (`qsm_dbh_cpp`) and the height, as `arbor::qsf()`, `arbor::qsm_dbh()` and `arbor::qsm_stats()` do. `tls_arbor_trees()` uses it by default, so the arbor package is no longer needed (it is not in `Suggests`). On all 23 scans of the field folder, the diameters, positions and heights of the same trees match the installed arbor 1.1.5 exactly (largest difference 0), with the same tree ids, and the model step takes about the same time (2-5 s per scan). `qsm = FALSE` skips it: the trees then have no arbor diameter and `tls_combine_stems()` takes the circle fit of their points (the `r2` rule of [stem_inventory.md](stem_inventory.md): more mature stems with no field tree, 65 against 30 on the 18 plots).

## Build

The arbor files are compiled with arbor's own flags and include folders, set for those files only (`arbor/%.o` in `src/Makevars`). Applied to the whole package they crashed `tls_tree_map`. The package builds in about 3 minutes, and the installed package grows from 1.7 MB to 2.6 MB (the DLL from 1.6 to 2.5 MB), and to 3 MB with the QSM code (the DLL 2.7 MB).

## Check against the installed arbor

- **Same source, same result:** the package's `tls_arbor_segment` gives the same X, Y, Z, `hag`, `pwood`, `foliage` and `treeID` as a separate build of the same arbor source.
- **Not bit-identical to the installed arbor 1.1.5 in the hybrid thinning:** the installed binary and the source (checked against the r-universe tarball, same commit) keep different points in the hybrid thinning. Without the hybrid step (`hybrid = FALSE`) the two keep the same 1,516,204 points, and a standalone copy of the thinning with the source's fixed random seed reproduces the source build exactly. The installed binary differs only in which 10% of the removed points it adds back (137,425 points on GAFSQ_8706). The cause is not known.
- **18 field plots, benchmark with the port doing the wood and instance steps and arbor only the diameters:**

| | Installed arbor | Port |
|---|---:|---:|
| Mature stems: field trees found of 181 | 156 | 156 |
| Mature stems reported with no field tree | 30 | 30 |
| Mature DBH mean abs. error | 2.22 cm | 2.23 cm |
| Mature basal area (field 18.77 m2/ha) | 19.55 | 19.56 |
| Basal area abs. error | 1.75 | 1.74 |
| All stems: field trees found | 175 | 175 |
| All stems: basal area abs. error | 1.65 | 1.65 |

## Pipeline run on the 18 scans

`scripts/IntELiMon_2_0_0.R` with the whole port, QSM included and no arbor package, processed all 18 scans with none failed, in 41.4 s per scan on average (32-57 s) and a log peak of 3,810 MB. The stem maps hold 942 stems and 352 mature stems, the same 352 as the run before the QSM was ported, with the same count in every scan.

That earlier run (940 stems, QSM from the arbor package) used arbor **1.0.0**, the version in the default R library of the machine, not 1.1.5. Against it, 145 of the 940 stems differ and none of them is mature: the median change in diameter is 0.03 cm and the largest 3.69 cm (a sapling), and 2 stems are added (saplings of 2 m or more). Run with arbor 1.1.5 on the same input, the port gives the same trees, positions, diameters and heights (the 23-scan check above). So the older 1.0.0 QSM, not the port, accounts for the differences in small stems.
