# arbor's wood and instance steps in IntELiMon (2026-11-18)

IntELiMon carries the part of arbor 1.1.5 (Jean-Romain Roussel, <https://github.com/r-lidar/arbor>, GPL >= 3, commit a2b487f) that the stem inventory needs: hybrid thinning to 2 cm, ground and height above ground, wood likelihood, wood and foliage classes, tree seeds and tree instances. The C++ is in `src/arbor` and the R side in `R/arbor_stages.R` (`tls_arbor_segment`, `tls_arbor_params`). `src/arbor/NOTICE` lists what was kept and the licences of the bundled code (nanoflann, hporro, ptd, dbscan, the Shewchuk predicates).

## What was left out

The QSM, QSF, inventory merging and experimental code (about 8,000 of arbor's 30,000 lines of C++, and the R and Rcpp wrappers that read QSM objects). The diameters of arbor's trees come from its QSM, so `tls_arbor_trees()` still uses the arbor package for them when it is installed. Without arbor, the trees have no arbor diameter and `tls_combine_stems()` takes the circle fit of their points. That is the `r2` rule of [stem_inventory.md](stem_inventory.md): more mature stems with no field tree (65 against 30 on the 18 plots).

## Build

The arbor files are compiled with arbor's own flags and include folders, set for those files only (`arbor/%.o` in `src/Makevars`). Applied to the whole package they crashed `tls_tree_map`. The package builds in about 3 minutes, and the installed package grows from 1.7 MB to 2.6 MB (the DLL from 1.6 to 2.5 MB).

## Check against the installed arbor

- **Same source, same result:** the package's `tls_arbor_segment` gives the same X, Y, Z, `hag`, `pwood`, `foliage` and `treeID` as a separate build of the same arbor source.
- **Not bit-identical to the installed arbor 1.1.5:** the installed binary and the source (checked against the r-universe tarball, same commit) keep different points in the hybrid thinning. Without the hybrid step (`hybrid = FALSE`) the two keep the same 1,516,204 points, and a standalone copy of the thinning with the source's fixed random seed reproduces the source build exactly. The installed binary differs only in which 10% of the removed points it adds back (137,425 points on GAFSQ_8706). The cause is not known.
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

`scripts/IntELiMon_2_0_0.R` with the port (arbor installed only for the QSM diameters) processed all 18 scans with none failed, in 41.6 s per scan on average (33-58 s, against 43.9 s with the installed arbor) and a log peak of 3,852 MB (3,271 MB for SCSRF). The stem maps hold 940 stems against 943 and the same 352 mature stems, with the same count of mature stems in every scan. The 3 stems that differ are saplings (the hybrid thinning above changes which low points arbor sees).
