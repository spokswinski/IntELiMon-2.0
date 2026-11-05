# Site models affected by 2.0 metric changes

78 of 123 production models use at least one affected metric. Source: `additional_models` in `fws-lidar-development (3).zip`.

## Models by family

- **prop** (44 models): BLLitmod_MSNXR, Fernmod_WAWLR, Forbsmod_ALMLR, Forbsmod_GAPDR, Forbsmod_TXARR, Forbsmod_WACNR, Grassmod_ALMLR, Grassmod_MSNXR, Grassmod_TXARR, Grassmod_WACNR, hunhrmod_FLSMR, hunhrmod_MSGBR, hunhrmod_MSMSR, hunhrmod_TXCLR, MFBDmod_FLSMR, MFBDmod_MSGBR, MFBDmod_MSMSR, MFBDmod_MSNXR, MFBDmod_TXARR, MFBDmod_TXCLR, MFBDmod_WACNR, MLDmod_TXCLR, OLitmod_GAPDR, onehrmod_TXARR, onehrmod_TXCLR, Pinelittmod_WACNR, PPBAmod_ALMLR, PPBAmod_FLSMR, PPBAmod_MSGBR, PPBAmod_MSMSR, Shrubmod_TXCLR, Snowberrymod_WACNR, tenhrmod_GAPDR, tenhrmod_MSGBR, tenhrmod_TXCLR, tenhrmod_WACNR, Volatilemod_GAPDR, Woodymod_FLSMR, Woodymod_GAPDR, Woodymod_MSGBR, Woodymod_MSNXR, Woodymod_TXARR, Woodymod_TXCLR, Woodymod_WAWLR
- **volume** (14 models): Forbsmod_ALMLR, Grassmod_MSMSR, Grassmod_MSNXR, Grassmod_WACNR, hunhrmod_MSNXR, hunhrmod_WACNR, LNLitmod_MSGBR, MFBDmod_FLSMR, MFBDmod_GAPDR, MFBDmod_MSNXR, MFBDmod_WACNR, MossLichenlm_WAWLR, onehrmod_FLSMR, onehrmod_MSNXR
- **lai** (22 models): BLLitmod_MSNXR, Forbsmod_ALMLR, Forbsmod_MSGBR, Forbsmod_MSMSR, Forbsmod_MSNXR, Forbsmod_WACNR, Grassmod_MSGBR, Grassmod_TXCLR, hunhrmod_GAPDR, Lnlittmod_MSMSR, Mastmatmod_WAWLR, MFBDmod_ALMLR, MFBDmod_MSGBR, MFBDmod_WACNR, PHWBAmod_ALMLR, PHWBAmod_GAPDR, PPBAmod_FLSMR, PPBAmod_WACNR, tenhrmod_ALMLR, tenhrmod_TXCLR, Woodymod_MSGBR, Woodymod_MSNXR
- **tree** (25 models): EastRXMeanScPct_CORMP, Grassmod_ALMLR, Grassmod_TXCLR, Grassmod_WAWLR, hunhrmod_MSGBR, LNLitmod_MSGBR, LNLitmod_MSNXR, Lnlittmod_MSMSR, MDDmod_ALMLR, MFBDmod_GAPDR, MFBDmod_WACNR, MLDmod_MSMSR, MLDmod_TXCLR, NeedllLittmod_WAWLR, onehrmod_GAPDR, onehrmod_MSMSR, OtherLittmod_WAWLR, PHWBAmod_ALMLR, PHWBAmod_MSNXR, PPBAmod_GAPDR, PPBAmod_MSNXR, Shrubmod_TXCLR, SNLitmod_GAPDR, tenhrmod_MSGBR, Woodymod_FLSMR

## Affected models

| Model | Site | Training n | R² | Affected families | Predictors (affected in bold) |
|---|---|---:|---:|---|---|
| BLLitmod_MSNXR | MSNXR | 69 | 0.72 | lai, prop | h_ground_cnt, h_l1_cnt, h_l2_kurt, **s_l2_prop_sk**, **OLAI**, ShrubsN, hr100_1000_l1_cnt |
| EastRXMeanScPct_CORMP | CORMP | 13 | 0.93 | tree | h_l3_tgi, LF_SLPD, s_lng_zero_per, **TBA** |
| Fernmod_WAWLR | WAWLR | 14 | 0.94 | prop | h_l4_tgi, h_GC_skew, **s_l5_prop_ku**, fuel0_3l1_median, shrubs_l1_median |
| Forbsmod_ALMLR | ALMLR | 35 | 0.84 | lai, prop, volume | h_l3_std, h_l4_tgi, s_l1_zero_per, **s_l1_prop_ku**, **GiSimp**, **MSvol** |
| Forbsmod_GAPDR | GAPDR | 61 | 0.62 | prop | h_l3_tgi, s_l1_na_per, **s_l4_prop_sk**, s_l5_zero_per, shrubs_l1_tgi, MaxSD |
| Forbsmod_MSGBR | MSGBR | 21 | 0.88 | lai | h_OS_tgi, vox_l1_tgi, **MLAI**, shrubs_l1_vari, hr0_10_l1_median |
| Forbsmod_MSMSR | MSMSR | 34 | 0.82 | lai | h_OS_per, s_l3_zero_per, CBH, **OLAI**, **GiSimp**, hr0_10_l1_tgi |
| Forbsmod_MSNXR | MSNXR | 69 | 0.71 | lai | h_l2_std, h_OS_tgi, **FHD**, fuel0_3l1_vari, shrubs_l1_tgi, MeanSA |
| Forbsmod_TXARR | TXARR | 16 | 0.94 | prop | h_GC_tgi, **s_l2_prop_mn**, fine_l1_cnt, fine_l1_vari, hr0_10_l1_tgi, hr100_1000_l1_std |
| Forbsmod_WACNR | WACNR | 45 | 0.68 | lai, prop | h_US_vari, h_zq15, **s_lng_prop_sk**, **s_l3_prop_sk**, **ULAI**, hr0_10_l1_cnt |
| Grassmod_ALMLR | ALMLR | 35 | 0.72 | prop, tree | h_l1_cnt, h_MS_skew, **s_l1_prop_ku**, **MaxTH** |
| Grassmod_MSGBR | MSGBR | 21 | 0.97 | lai | h_l1_std, h_GC_kurt, h_US_per, **OLAI**, fine_l1_median, hr100_1000_l1_tgi |
| Grassmod_MSMSR | MSMSR | 34 | 0.71 | volume | h_ground_cnt, h_US_kurt, h_zpcum3, **USvol**, hr0_10_l1_cnt |
| Grassmod_MSNXR | MSNXR | 69 | 0.70 | prop, volume | h_zq20, **s_l1_prop_sd**, **MSvol**, shrubs_l1_tgi, shrubs_l1_kurt, MaxSH, fine_l1_skew |
| Grassmod_TXARR | TXARR | 16 | 0.99 | prop | h_ground_cnt, h_l5_vari, fInt, s_l2_zero_per, **s_l4_prop_sk**, hr100_1000_l1_median |
| Grassmod_TXCLR | TXCLR | 28 | 0.74 | lai, tree | h_l1_mean, h_l2_std, **Basalarea**, **SDHT**, **LAI** |
| Grassmod_WACNR | WACNR | 45 | 0.84 | prop, volume | h_zmax, **s_l2_prop_sd**, **GCvol**, MeanSA, hr0_10_l1_cnt, hr100_1000_l1_kurt |
| Grassmod_WAWLR | WAWLR | 14 | 0.75 | tree | h_OS_kurt, s_l4_zero_per, **SDHT**, hr0_10_l1_cnt, hr100_1000_l1_median |
| hunhrmod_FLSMR | FLSMR | 87 | 0.34 | prop | h_zkurt, **s_lng_prop_sd**, vox_l1_median, vox_l1_skew, hr0_10_l1_skew, hr100_1000_l1_kurt |
| hunhrmod_GAPDR | GAPDR | 61 | 0.50 | lai | h_l2_tgi, h_zq25, **GiSimp**, hr0_10_l1_kurt, hr100_1000_l1_std |
| hunhrmod_MSGBR | MSGBR | 21 | 0.80 | prop, tree | h_US_kurt, h_zmean, **s_l5_prop_sk**, **TBA**, fine_l1_median, hr100_1000_l1_median |
| hunhrmod_MSMSR | MSMSR | 34 | 0.50 | prop | h_l3_std, h_US_kurt, s_lng_zero_per, s_l1_zero_per, **s_l3_prop_mn**, s_l4_zero_per |
| hunhrmod_MSNXR | MSNXR | 69 | 0.47 | volume | h_zmax, vox_l1_skew, **OSvol**, fuel0_3l1_median, hr0_10_l1_median, hr100_1000_l1_vari |
| hunhrmod_TXCLR | TXCLR | 28 | 0.52 | prop | h_l3_cnt, h_MS_vari, h_OS_mean, **s_lng_prop_mn**, fuel0_3l1_tgi |
| hunhrmod_WACNR | WACNR | 45 | 0.68 | volume | h_not_ground_cnt, h_l3_vari, h_GC_vari, **MSvol**, shrubs_l1_skew, LF_EVEL |
| LNLitmod_MSGBR | MSGBR | 21 | 0.92 | tree, volume | vox_l1_cnt, **TreesN**, **GCvol**, shrubs_l1_vari, shrubs_l1_kurt, MeanSD |
| LNLitmod_MSNXR | MSNXR | 69 | 0.67 | tree | h_l1_mean, h_MS_kurt, h_zmax, vox_l1_tgi, **Basalarea**, fuel0_3l1_tgi, hr0_10_l1_tgi |
| Lnlittmod_MSMSR | MSMSR | 34 | 0.79 | lai, tree | h_l3_cnt, h_zq20, h_zq30, **Basalarea**, **FHD** |
| Mastmatmod_WAWLR | WAWLR | 14 | 0.97 | lai | h_GC_per, h_pzabovezmean, **FHD** |
| MDDmod_ALMLR | ALMLR | 35 | 0.56 | tree | h_GC_tgi, h_zq10, **TreesN**, hr100_1000_l1_std |
| MFBDmod_ALMLR | ALMLR | 35 | 0.95 | lai | h_GC_per, h_OS_kurt, s_l4_zero_per, **MLAI**, hr0_10_l1_cnt, hr0_10_l1_tgi |
| MFBDmod_FLSMR | FLSMR | 87 | 0.66 | prop, volume | h_OS_median, h_pzabove2, **s_l1_prop_ku**, **OSvol**, hr0_10_l1_skew |
| MFBDmod_GAPDR | GAPDR | 61 | 0.74 | tree, volume | h_l2_cnt, **Basalarea**, **GCvol**, **USvol**, MaxSD |
| MFBDmod_MSGBR | MSGBR | 21 | 0.97 | lai, prop | h_l1_vari, h_l1_skew, h_l4_kurt, h_MS_tgi, **s_l1_prop_sk**, **FHD** |
| MFBDmod_MSMSR | MSMSR | 34 | 0.88 | prop | h_l5_vari, h_OS_skew, h_OS_kurt, **s_l1_prop_ku**, fuel0_3l1_cnt, hr0_10_l1_cnt |
| MFBDmod_MSNXR | MSNXR | 69 | 0.71 | prop, volume | h_l1_vari, h_l4_std, h_zq20, **s_l3_prop_ku**, **s_l5_prop_ku**, **GCvol**, shrubs_l1_tgi |
| MFBDmod_TXARR | TXARR | 16 | 0.78 | prop | h_ground_cnt, h_l3_std, h_l5_vari, **s_l3_prop_mn**, shrubs_l1_tgi |
| MFBDmod_TXCLR | TXCLR | 28 | 0.95 | prop | h_l2_cnt, h_OS_vari, h_OS_kurt, **s_l1_prop_ku**, canopyCover, hr100_1000_l1_tgi |
| MFBDmod_WACNR | WACNR | 45 | 0.85 | lai, prop, tree, volume | **s_l1_prop_sd**, **s_l3_prop_ku**, **MDBH**, **ULAI**, **GCvol**, hr100_1000_l1_tgi |
| MLDmod_MSMSR | MSMSR | 34 | 0.90 | tree | h_l1_cnt, h_l4_kurt, vox_l1_median, **TBA**, shrubs_l1_kurt, fine_l1_skew |
| MLDmod_TXCLR | TXCLR | 28 | 0.86 | prop, tree | h_US_kurt, h_zq5, **s_l2_prop_sk**, vox_l1_tgi, **SDHT**, fuel0_3l1_tgi |
| MossLichenlm_WAWLR | WAWLR | 14 | 0.82 | volume | h_l1_std, h_l4_kurt, h_US_per, **MSvol** |
| NeedllLittmod_WAWLR | WAWLR | 14 | 1.00 | tree | h_ground_cnt, h_l2_std, h_zq85, **Basalarea**, shrubArea, hr0_10_l1_kurt |
| OLitmod_GAPDR | GAPDR | 61 | 0.66 | prop | h_l2_skew, h_l3_tgi, h_GC_kurt, h_OS_tgi, **s_l4_prop_sd**, hr100_1000_l1_vari |
| onehrmod_FLSMR | FLSMR | 87 | 0.53 | volume | h_l3_mean, h_GC_std, h_zpcum9, **USvol**, scaledShrubArea, hr0_10_l1_cnt, hr0_10_l1_std |
| onehrmod_GAPDR | GAPDR | 61 | 0.61 | tree | h_zpcum9, s_l4_na_per, **Basalarea**, fuel0_3l1_median, MaxSH, hr0_10_l1_tgi |
| onehrmod_MSMSR | MSMSR | 34 | 0.94 | tree | h_ground_cnt, h_l3_skew, h_MS_kurt, **TBA**, hr100_1000_l1_tgi, hr100_1000_l1_kurt |
| onehrmod_MSNXR | MSNXR | 69 | 0.55 | volume | h_ng_vari, h_l1_std, h_MS_std, h_OS_std, vox_l1_tgi, **USvol**, fuel0_3l1_median |
| onehrmod_TXARR | TXARR | 16 | 0.97 | prop | h_l2_skew, **s_lng_prop_mn**, **s_l4_prop_ku**, fine_l1_median, LF_EVEL |
| onehrmod_TXCLR | TXCLR | 28 | 0.46 | prop | h_l3_cnt, h_MS_vari, h_OS_median, **s_l4_prop_ku**, shrubs_l1_median |
| OtherLittmod_WAWLR | WAWLR | 14 | 1.00 | tree | h_ground_cnt, h_ng_vari, h_l3_std, h_l4_std, **MaxTH**, fine_l1_vari |
| PHWBAmod_ALMLR | ALMLR | 35 | 0.82 | lai, tree | h_OS_tgi, **MDBH**, **LAI**, fuel0_3l1_vari, shrubs_l1_tgi, LF_EVEL |
| PHWBAmod_GAPDR | GAPDR | 61 | 0.85 | lai | h_OS_tgi, h_zq5, h_zq25, **ULAI**, shrubArea, fine_l1_kurt, hr0_10_l1_std |
| PHWBAmod_MSNXR | MSNXR | 69 | 0.50 | tree | h_l3_per, h_l5_cnt, h_US_cnt, h_MS_kurt, h_zq30, **TBA**, **TreesN** |
| Pinelittmod_WACNR | WACNR | 45 | 0.75 | prop | h_per_ground, h_l4_vari, h_zkurt, h_zq80, h_zpcum8, **s_l4_prop_mn** |
| PPBAmod_ALMLR | ALMLR | 35 | 0.49 | prop | h_l1_vari, **s_l1_prop_sd**, s_l4_na_per, SDSHT, fine_l1_cnt |
| PPBAmod_FLSMR | FLSMR | 87 | 0.57 | lai, prop | h_MS_skew, **s_l5_prop_mn**, **OLAI**, hr100_1000_l1_median |
| PPBAmod_GAPDR | GAPDR | 61 | 0.58 | tree | h_ng_tgi, h_l1_tgi, h_zq5, h_zq60, **Basalarea** |
| PPBAmod_MSGBR | MSGBR | 21 | 0.90 | prop | h_MS_vari, per_gap, **s_l1_prop_sd**, fine_l1_skew, hr100_1000_l1_vari, hr100_1000_l1_kurt |
| PPBAmod_MSMSR | MSMSR | 34 | 0.87 | prop | h_ng_vari, h_l2_vari, h_l3_vari, **s_l4_prop_ku**, vox_l1_mean |
| PPBAmod_MSNXR | MSNXR | 69 | 0.63 | tree | h_l2_std, h_MS_tgi, h_OS_tgi, vox_l1_mean, **TBA**, hr100_1000_l1_skew |
| PPBAmod_WACNR | WACNR | 45 | 0.81 | lai | h_zpcum7, per_gap, **GiSimp**, MeanSH, hr100_1000_l1_median, hr100_1000_l1_std |
| Shrubmod_TXCLR | TXCLR | 28 | 0.74 | prop, tree | h_l1_std, **s_lng_prop_ku**, **SDHT**, MaxSD, fine_l1_skew, hr100_1000_l1_vari |
| SNLitmod_GAPDR | GAPDR | 61 | 0.61 | tree | h_ng_tgi, h_l1_per, h_l1_vari, h_zmax, h_zq45, **TreesN**, ShrubsN |
| Snowberrymod_WACNR | WACNR | 45 | 0.54 | prop | h_l3_kurt, h_GC_median, h_MS_per, h_zq65, **s_l3_prop_sk**, fine_l1_tgi |
| tenhrmod_ALMLR | ALMLR | 35 | 0.56 | lai | h_l2_vari, h_l4_median, h_US_kurt, h_OS_kurt, **GiSimp**, hr100_1000_l1_tgi |
| tenhrmod_GAPDR | GAPDR | 61 | 0.39 | prop | h_per_ground, **s_l2_prop_sk**, **s_l3_prop_sd**, MaxSH |
| tenhrmod_MSGBR | MSGBR | 21 | 0.95 | prop, tree | **s_l5_prop_mn**, **TreesN**, shrubs_l1_skew, scaledShrubArea, hr0_10_l1_std, hr0_10_l1_tgi |
| tenhrmod_TXCLR | TXCLR | 28 | 0.78 | lai, prop | h_l3_cnt, h_MS_vari, s_l2_zero_per, **s_l2_prop_ku**, **MLAI**, LAHV |
| tenhrmod_WACNR | WACNR | 45 | 0.60 | prop | h_MS_kurt, **s_lng_prop_mn**, s_l4_na_per, CBH, hr100_1000_l1_std, LF_EVEL |
| Volatilemod_GAPDR | GAPDR | 61 | 0.46 | prop | h_l4_std, h_US_mean, h_OS_vari, **s_l1_prop_ku**, **s_l3_prop_sk**, **s_l5_prop_mn**, hr100_1000_l1_kurt |
| Woodymod_FLSMR | FLSMR | 87 | 0.45 | prop, tree | h_GC_tgi, **s_l2_prop_sd**, s_l3_na_per, vox_l1_median, **TreesN**, shrubs_l1_std, hr100_1000_l1_kurt |
| Woodymod_GAPDR | GAPDR | 61 | 0.85 | prop | h_l1_tgi, h_l2_kurt, h_l4_skew, h_l5_cnt, **s_l5_prop_mn**, vox_l1_skew, hr0_10_l1_cnt |
| Woodymod_MSGBR | MSGBR | 21 | 0.97 | lai, prop | h_ground_cnt, h_l1_skew, h_l4_vari, h_zq50, **s_l4_prop_ku**, **GiSimp** |
| Woodymod_MSNXR | MSNXR | 69 | 0.65 | lai, prop | h_l1_vari, h_l5_tgi, h_zq15, **s_lng_prop_sk**, vox_l1_tgi, **ULAI**, **OLAI** |
| Woodymod_TXARR | TXARR | 16 | 0.99 | prop | h_ground_cnt, **s_l1_prop_sd**, s_l3_zero_per, shrubs_l1_tgi, hr100_1000_l1_skew, LF_EVEL |
| Woodymod_TXCLR | TXCLR | 28 | 0.89 | prop | h_l2_skew, h_US_std, **s_l2_prop_sd**, vox_l1_median, shrubs_l1_mean |
| Woodymod_WAWLR | WAWLR | 14 | 1.00 | prop | h_l3_vari, h_l3_kurt, **s_l4_prop_ku**, LAHV, fuel0_3l1_cnt, hr0_10_l1_vari |

## Models with no affected metrics

| Model | Site | Training n | R² | Affected families | Predictors (affected in bold) |
|---|---|---:|---:|---|---|
| BLLitmod_ALMLR | ALMLR | 35 | 0.95 | none | h_ng_tgi, h_US_vari, h_OS_skew, h_zpcum6, SDSD, hr100_1000_l1_kurt |
| BLLitmod_MSGBR | MSGBR | 21 | 0.91 | none | h_l2_vari, h_l5_std, h_l5_skew, h_OS_cnt, hr100_1000_l1_tgi |
| EastFuelsPostTotalAll_CORMP | CORMP | 14 | 0.70 | none | h_l1_kurt, LF_SLPD, h_zpcum4 |
| EastFuelsPreTotalAll_CORMP | CORMP | 48 | 0.61 | none | hr100_1000_l1_median, hr100_1000_l1_tgi |
| EastFuelsYr01TotalAll_CORMP | CORMP | 10 | 0.93 | none | h_ground_cnt, shrubs_l1_median |
| EastLiveTreeCount_CORMP | CORMP | 26 | 0.96 | none | h_l2_per, h_l5_cnt, fine_l1_vari |
| EastMeanCBH_CORMP | CORMP | 47 | 0.66 | none | LAHV, MeanSA, hr0_10_l1_std |
| EastRXMeanScHt_CORMP | CORMP | 14 | 0.80 | none | h_l1_tgi, h_GC_median, fuel0_3l1_median |
| EastRXSubSev_CORMP | CORMP | 10 | 0.89 | none | hr0_10_l1_median, s_l2_zero_per, h_MS_kurt |
| EastTotalTreeCount_CORMP | CORMP | 26 | 0.93 | none | h_MS_cnt, h_MS_per, fuel0_3l1_kurt |
| Forbsmod_WAWLR | WAWLR | 14 | 0.68 | none | h_ground_cnt, h_l2_vari, h_GC_std, h_zpcum3, vox_l1_tgi |
| Grassmod_FLSMR | FLSMR | 87 | 0.29 | none | h_zq70, s_l3_zero_per, s_l5_na_per, ShrubsN, fine_l1_cnt |
| Grassmod_GAPDR | GAPDR | 61 | 0.56 | none | h_zmax, h_zq35, vox_l1_median, SDSD, fine_l1_tgi |
| hunhrmod_ALMLR | ALMLR | 35 | 0.55 | none | h_l3_cnt, h_l3_vari, h_US_per, s_l5_na_per, shrubs_l1_kurt, MeanSH |
| hunhrmod_WAWLR | WAWLR | 14 | 1.00 | none | h_ground_cnt, h_l2_cnt, h_GC_median, h_zpcum8, scaledShrubArea, SDSHT |
| HWBAmod_FLSMR | FLSMR | 87 | 0.66 | none | h_l5_cnt, h_l5_tgi, h_OS_median, fuel0_3l1_vari |
| Littermod_TXARR | TXARR | 16 | 1.00 | none | h_l1_cnt, h_l4_median, h_zpcum8, s_l4_zero_per, fine_l1_cnt, hr0_10_l1_cnt |
| LNLitmod_ALMLR | ALMLR | 35 | 0.62 | none | shrubs_l1_std, shrubs_l1_vari, hr0_10_l1_cnt, hr100_1000_l1_median, hr100_1000_l1_tgi, LF_EVEL |
| MDDmod_FLSMR | FLSMR | 87 | 0.49 | none | h_MS_cnt, h_zmax, MeanSH, fine_l1_mean, hr0_10_l1_mean |
| MFBDmod_WAWLR | WAWLR | 14 | 1.00 | none | h_ground_cnt, h_l2_cnt, h_l3_vari, h_pzabovezmean, vox_l1_tgi, canopyCover |
| MLDmod_ALMLR | ALMLR | 35 | 0.66 | none | h_l1_mean, h_MS_tgi, shrubs_l1_mean, SDSD, hr0_10_l1_cnt |
| MLDmod_MSGBR | MSGBR | 21 | 0.98 | none | h_ground_cnt, h_l2_per, h_l4_tgi, h_MS_vari, s_l1_zero_per, hr100_1000_l1_mean |
| MLDmod_TXARR | TXARR | 16 | 0.82 | none | h_l2_per, h_zq10, fDim, s_l3_zero_per |
| MMMDmod_WAWLR | WAWLR | 14 | 0.86 | none | h_GC_tgi, h_zq35, fDim, SDSD, fine_l1_skew |
| onehrmod_ALMLR | ALMLR | 35 | 0.57 | none | h_l1_std, h_l5_cnt, fuel0_3l1_std, MeanSA, hr100_1000_l1_cnt, hr100_1000_l1_vari |
| onehrmod_MSGBR | MSGBR | 21 | 0.98 | none | h_l1_std, h_GC_cnt, h_zpcum9, fuel0_3l1_cnt, fuel0_3l1_vari, hr0_10_l1_median |
| onehrmod_WACNR | WACNR | 45 | 0.52 | none | h_l3_std, h_l4_std, h_l4_kurt, fine_l1_cnt, LF_EVEL |
| onehrmod_WAWLR | WAWLR | 14 | 0.99 | none | h_l3_median, h_l5_tgi, LAHV, hr0_10_l1_median, LF_EVEL |
| Otherlittmod_WACNR | WACNR | 45 | 0.69 | none | h_US_cnt, h_OS_std, h_zmax, h_zpcum8, fine_l1_skew, hr100_1000_l1_std |
| PHWBAmod_MSGBR | MSGBR | 21 | 0.97 | none | h_l4_kurt, hr0_10_l1_cnt, hr0_10_l1_median, hr0_10_l1_tgi, hr100_1000_l1_std |
| PPBAmod_WAWLR | WAWLR | 14 | 0.97 | none | h_zpcum3, h_zpcum7, s_lng_na_per, hr100_1000_l1_mean, hr100_1000_l1_vari |
| tenhrmod_FLSMR | FLSMR | 87 | 0.42 | none | h_l1_median, h_US_tgi, h_OS_std, hr0_10_l1_mean, hr100_1000_l1_mean |
| tenhrmod_MSMSR | MSMSR | 34 | 0.78 | none | h_ground_cnt, h_not_ground_cnt, h_US_kurt, h_MS_tgi, hr100_1000_l1_std |
| tenhrmod_MSNXR | MSNXR | 69 | 0.62 | none | h_l4_cnt, h_l4_vari, h_MS_kurt, vox_l1_skew, fuel0_3l1_mean, fuel0_3l1_median, hr0_10_l1_median |
| tenhrmod_WAWLR | WAWLR | 14 | 0.91 | none | h_l4_tgi, h_l4_skew, h_US_skew, s_l2_zero_per, hr100_1000_l1_mean |
| thohrmod_FLSMR | FLSMR | 87 | 0.28 | none | h_ng_tgi, h_l5_std, h_MS_kurt, h_OS_skew, s_l2_zero_per, fuel0_3l1_kurt, hr100_1000_l1_vari |
| thohrmod_GAPDR | GAPDR | 61 | 0.50 | none | h_ng_vari, h_OS_tgi, s_l4_zero_per, vox_l1_skew, vox_l1_kurt, SDSD, hr0_10_l1_median |
| thohrmod_MSGBR | MSGBR | 21 | 0.91 | none | h_US_skew, h_OS_skew, h_zpcum8, vox_l1_median, hr0_10_l1_mean |
| thohrmod_MSNXR | MSNXR | 69 | 0.47 | none | h_US_kurt, h_OS_std, h_zq15, h_zq20, shrubs_l1_tgi, hr100_1000_l1_vari |
| thouhrmod_WAWLR | WAWLR | 14 | 0.71 | none | h_ground_cnt, h_zq20, h_zpcum6 |
| WestFuelsTotalAll_CORMP | CORMP | 16 | 0.86 | none | h_MS_tgi, h_OS_per, LF_FDist |
| WestFuelsTotalWood_CORMP | CORMP | 16 | 0.86 | none | h_l1_vari, hr100_1000_l1_std, LF_FDist |
| Woodymod_ALMLR | ALMLR | 35 | 0.77 | none | h_l5_tgi, h_zq5, h_zpcum5, s_l4_na_per, shrubs_l1_median, shrubs_l1_tgi |
| Woodymod_MSMSR | MSMSR | 34 | 0.77 | none | h_l2_cnt, h_zq30, h_zpcum8, fuel0_3l1_skew, fine_l1_median |
| Woodymod_WACNR | WACNR | 45 | 0.69 | none | h_l1_cnt, h_l1_std, h_l3_cnt, h_US_vari, h_zpcum1, hr100_1000_l1_skew |

## Training values of affected predictors

| Predictor | Family | Models | Median of training medians |
|---|---|---:|---:|
| Basalarea | tree | 7 | 117.1 |
| FHD | lai | 4 | 0.07938 |
| GCvol | volume | 5 | 0.1079 |
| GiSimp | lai | 6 | 1 |
| LAI | lai | 2 | 1.978 |
| MaxTH | tree | 2 | 16.73 |
| MDBH | tree | 2 | 12.31 |
| MLAI | lai | 3 | 0.8097 |
| MSvol | volume | 4 | 0.1452 |
| OLAI | lai | 5 | 0.5594 |
| OSvol | volume | 2 | 0.1715 |
| s_l1_prop_ku | prop | 6 | 33.77 |
| s_l1_prop_sd | prop | 5 | 16.59 |
| s_l1_prop_sk | prop | 1 | 4.444 |
| s_l2_prop_ku | prop | 1 | 65.99 |
| s_l2_prop_mn | prop | 1 | 0.3983 |
| s_l2_prop_sd | prop | 3 | 14.17 |
| s_l2_prop_sk | prop | 3 | 4.823 |
| s_l3_prop_ku | prop | 2 | 38.84 |
| s_l3_prop_mn | prop | 2 | 1.355 |
| s_l3_prop_sd | prop | 1 | 19.24 |
| s_l3_prop_sk | prop | 3 | 8.394 |
| s_l4_prop_ku | prop | 5 | 36.27 |
| s_l4_prop_mn | prop | 1 | 1.64 |
| s_l4_prop_sd | prop | 1 | 19.81 |
| s_l4_prop_sk | prop | 2 | 4.494 |
| s_l5_prop_ku | prop | 2 | 191.4 |
| s_l5_prop_mn | prop | 4 | 3.074 |
| s_l5_prop_sk | prop | 1 | 6.331 |
| s_lng_prop_ku | prop | 1 | 110.6 |
| s_lng_prop_mn | prop | 3 | 0.7903 |
| s_lng_prop_sd | prop | 1 | 16.8 |
| s_lng_prop_sk | prop | 2 | 8.728 |
| SDHT | tree | 4 | 3.629 |
| TBA | tree | 6 | 8.424 |
| TreesN | tree | 6 | 19.5 |
| ULAI | lai | 4 | 0.374 |
| USvol | volume | 4 | 0.02727 |
