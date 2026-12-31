# Gaia DR4 Frozen Dataset Audit (`VariMicrolensing` & `BhTwoBodyOrbit`)

Generated deterministically by `audit_gaia_dr4.py` (CPU-only, max 4 threads).

## Executive Summary
- **`gaiadr4_VariMicrolensing.csv`:** 1360 events; 84 unfitted `paczynski3` (`chi2_dof == 0`, `theta_E == 0`); 634 with `paczynski3_flag_negative == True`; 486 positive unflagged `theta_E` (191 at `SNR >= 3`); 26 events fail all point-lens photometric models at `chi2/dof > 2.0` (15 at `> 5.0`).
- **`gaiadr4_BhTwoBodyOrbit.csv`:** 126 systems (26 conf=1, 29 conf=2, 71 conf=3); 77 total flagged anomalous/notable systems (12 in conf=1).

## 1. Audit of `gaiadr4_VariMicrolensing.csv`

- **Total rows x columns:** 1360 x 70
- **Unique `source_id`:** 1360

### 1.1 Reduced $\chi^2$ (`chi2/dof`) Distributions for `paczynski0/1/2/3`

| Model | N | Min | P10 | P25 | Median | Mean | P75 | P90 | P95 | P99 | Max | N(>1.0) | N(>2.0) | N(>5.0) | N(==0) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `paczynski0` | 1360 | 0.0133 | 0.0338 | 0.0588 | 0.1141 | 0.7554 | 0.2435 | 0.4651 | 0.8918 | 9.0499 | 214.5922 | 61 | 33 | 21 | 0 |
| `paczynski1` | 1360 | 0.0136 | 0.0337 | 0.0574 | 0.1092 | 0.7474 | 0.2358 | 0.4641 | 0.8888 | 8.2692 | 219.7016 | 58 | 33 | 20 | 0 |
| `paczynski2` | 1360 | 0.0130 | 0.0308 | 0.0549 | 0.1060 | 0.6470 | 0.2223 | 0.4356 | 0.7875 | 6.7996 | 215.4967 | 49 | 27 | 16 | 0 |
| `paczynski3` | 1360 | 0.0000 | 0.9133 | 1.2037 | 1.6660 | 20.3329 | 4.9114 | 25.0484 | 52.9262 | 166.9885 | 1.246e+04 | 1180 | 574 | 339 | 84 |

> **Calibration Note:** Median `chi2/dof` for `paczynski0/1/2` is ~0.106–0.114, indicating Gaia DR4 photometric epoch uncertainties are conservative by a factor of ~3 in amplitude (~9 in variance). Consequently, `chi2/dof > 1.0` already represents a >9x inflation over the catalog median.

### 1.2 Astrometric Fit (`paczynski3`) Einstein Radius & `paczynski3_flag_negative`

- **Total rows with non-null `paczynski3_einstein_radius`:** 1360 / 1360
- **Unfitted / sentinel `paczynski3` rows (`paczynski3_chi2_dof == 0` and `einstein_radius == 0`):** 84
- **Fitted `paczynski3` rows (`paczynski3_chi2_dof > 0`):** 1276
- **`paczynski3_flag_negative == True`:** 634 (of which 492 have `einstein_radius > 0` and 142 have `einstein_radius < 0`)
- **`paczynski3_flag_negative == False`:** 726 (of which 486 have `einstein_radius > 0`, 156 have `einstein_radius < 0`, and 84 have `einstein_radius == 0`)
- **Overall `paczynski3_einstein_radius` sign counts:** positive=978, negative=298, zero=84
- **Valid positive & unflagged (`flag_negative == False` & `theta_E > 0` & `chi2_dof > 0`):** 486
  - With `SNR >= 2` (`theta_E / err >= 2`): 246
  - With `SNR >= 3` (`theta_E / err >= 3`): 191 (all `theta_E > 0` with `SNR >= 3` regardless of `flag_negative`: 380)

> **Schema Caveat:** `paczynski3_flag_negative` does **not** simply equal `paczynski3_einstein_radius < 0`; 240 rows with `flag_negative == False` still have `theta_E < 0`, and 492 rows with `flag_negative == True` have `theta_E > 0` (reflecting the negative-$u_0$ / mirror parallax branch flag in Gaia DR4 astrometric fits).

### 1.3 Events Failing ALL Point-Lens Photometric Models (`paczynski1` and `paczynski2`)

- **`min(p1_chi2_dof, p2_chi2_dof) > 1.0`:** 47 events (also `p3_chi2_dof > 1.0`: 37)
  - Small impact parameter (`|p1_u0| < 0.3`): 29
  - Long timescale (`p1_te > 100 d`): 18
  - Chromatic blending (`max(fs) - min(fs) > 0.1` across G/BP/RP): 18
- **`min(p1_chi2_dof, p2_chi2_dof) > 2.0`:** 26 events (also `p3_chi2_dof > 2.0`: 11)
  - Small impact parameter (`|p1_u0| < 0.3`): 19
  - Long timescale (`p1_te > 100 d`): 12
  - Chromatic blending (`max(fs) - min(fs) > 0.1` across G/BP/RP): 11
- **`min(p1_chi2_dof, p2_chi2_dof) > 5.0`:** 15 events (also `p3_chi2_dof > 5.0`: 3)
  - Small impact parameter (`|p1_u0| < 0.3`): 10
  - Long timescale (`p1_te > 100 d`): 5
  - Chromatic blending (`max(fs) - min(fs) > 0.1` across G/BP/RP): 5

### 1.4 Top 15 High-Residual Anomalous Microlensing Candidates (Clean Pool: `min(p1,p2) chi2/dof > 2`, `te >= 5 d`, `g0 < 20.5`)

Total events in clean anomalous pool (`min(p1,p2) > 2`, `te >= 5 d`, `g0 < 20.5`): **25** (of which **17** have fitted `paczynski3` astrometry).

#### A. Top 15 Overall by `min(p1_chi2_dof, p2_chi2_dof)`

| Rank | `source_id` | `g0` | `p1_u0` | `p1_te` (d) | `fs_G` | `fs_BP` | `fs_RP` | `p0_chi2/dof` | `p1_chi2/dof` | `p2_chi2/dof` | `p3_chi2/dof` | `theta_E` (mas) | `flag_neg` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | `4043980372387198976` | 19.57 | 7.449e-07 | 79.4 | 1.000 | NaN | 1.000 | 214.59 | 219.70 | 215.50 | 0.00 | 0.000 | False |
| 2 | `2032454944878107008` | 15.61 | 0.1249 | 449.0 | 0.468 | 0.852 | 0.525 | 141.42 | 141.47 | 83.24 | 65.13 | 1.769 | False |
| 3 | `4065785955602043264` | 17.50 | 0.0763 | 177.3 | 1.000 | 1.000 | 1.000 | 85.98 | 87.53 | 74.54 | 3.10 | -0.636 | False |
| 4 | `4056588845790058368` | 17.01 | 0.0554 | 94.4 | 1.000 | 1.000 | 1.000 | 67.65 | 68.76 | 64.42 | 3.33 | -0.621 | False |
| 5 | `4056348091383710464` | 18.42 | 0.5630 | 18.6 | 1.000 | 1.000 | 1.000 | 43.35 | 44.29 | 43.97 | 0.00 | 0.000 | False |
| 6 | `2046379503690071296` | 18.01 | 0.1702 | 41.2 | 1.000 | 1.000 | 0.732 | 24.57 | 24.80 | 24.60 | 0.00 | 0.000 | False |
| 7 | `4155622446517317632` | 20.02 | 0.0909 | 84.3 | 1.000 | NaN | 1.000 | 18.26 | 18.84 | 18.84 | 0.00 | 0.000 | False |
| 8 | `4055455219226699904` | 19.67 | 1.328e-04 | 29.6 | 1.000 | NaN | 1.000 | 11.47 | 11.77 | 11.77 | 0.00 | 0.000 | False |
| 9 | `4041524608770222592` | 17.08 | 0.0190 | 49.6 | 0.166 | 1.000 | 0.035 | 13.95 | 11.65 | 14.05 | 134.58 | 10.257 | False |
| 10 | `4053348894253768960` | 19.23 | 0.3713 | 75.7 | 1.000 | 1.000 | 1.000 | 9.78 | 10.06 | 9.82 | 1.19 | 1.584 | True |
| 11 | `4055674881038332928` | 19.00 | 0.3070 | 3775.5 | 0.884 | 1.000 | 0.920 | 21.32 | 21.66 | 9.54 | 0.00 | 0.000 | False |
| 12 | `4261637426400197888` | 19.80 | 0.6695 | 3587.3 | 1.000 | 1.000 | 1.000 | 13.21 | 13.43 | 9.42 | 0.00 | 0.000 | False |
| 13 | `4060991191629686912` | 18.66 | 2.261e-06 | 23.7 | 1.000 | 1.000 | 1.000 | 8.19 | 8.35 | 8.30 | 3.31 | 1.138 | False |
| 14 | `4042928139682133120` | 17.04 | 3.666e-05 | 281.1 | 0.299 | 0.999 | 0.271 | 10.02 | 8.21 | 10.16 | 61.58 | -2.497 | True |
| 15 | `4061396739636481408` | 18.75 | 0.5033 | 54.9 | 1.000 | 1.000 | 1.000 | 5.33 | 5.45 | 5.37 | 0.00 | 0.000 | False |

#### B. Top 15 With Fitted `paczynski3` Astrometry (`p3_chi2_dof > 0`)

| Rank | `source_id` | `g0` | `p1_u0` | `p1_te` (d) | `fs_G` | `fs_BP` | `fs_RP` | `p1_chi2/dof` | `p2_chi2/dof` | `p3_chi2/dof` | `theta_E` +/- `err` (mas) | `flag_neg` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | `2032454944878107008` | 15.61 | 0.1249 | 449.0 | 0.468 | 0.852 | 0.525 | 141.47 | 83.24 | 65.13 | 1.769 +/- 0.069 | False |
| 2 | `4065785955602043264` | 17.50 | 0.0763 | 177.3 | 1.000 | 1.000 | 1.000 | 87.53 | 74.54 | 3.10 | -0.636 +/- 0.238 | False |
| 3 | `4056588845790058368` | 17.01 | 0.0554 | 94.4 | 1.000 | 1.000 | 1.000 | 68.76 | 64.42 | 3.33 | -0.621 +/- 0.343 | False |
| 4 | `4041524608770222592` | 17.08 | 0.0190 | 49.6 | 0.166 | 1.000 | 0.035 | 11.65 | 14.05 | 134.58 | 10.257 +/- 0.333 | False |
| 5 | `4053348894253768960` | 19.23 | 0.3713 | 75.7 | 1.000 | 1.000 | 1.000 | 10.06 | 9.82 | 1.19 | 1.584 +/- 1.108 | True |
| 6 | `4060991191629686912` | 18.66 | 2.261e-06 | 23.7 | 1.000 | 1.000 | 1.000 | 8.35 | 8.30 | 3.31 | 1.138 +/- 1.010 | False |
| 7 | `4042928139682133120` | 17.04 | 3.666e-05 | 281.1 | 0.299 | 0.999 | 0.271 | 8.21 | 10.16 | 61.58 | -2.497 +/- 0.321 | True |
| 8 | `4053432770693996416` | 18.38 | 0.1252 | 52.3 | 0.695 | 0.115 | 0.364 | 4.49 | 5.76 | 1.40 | 0.550 +/- 0.347 | False |
| 9 | `4293519239207122048` | 19.00 | 0.2875 | 118.0 | 1.000 | 1.000 | 1.000 | 4.16 | 3.79 | 1.25 | 0.232 +/- 0.555 | True |
| 10 | `5882147244494649856` | 19.82 | 2.649e-05 | 565.4 | 0.116 | 0.817 | 0.124 | 3.54 | 3.27 | 34.53 | -24.859 +/- 1.067 | False |
| 11 | `4041606110282426624` | 17.21 | 1.357e-04 | 18.9 | 1.000 | 1.000 | 1.000 | 3.10 | 3.08 | 1.60 | -1.115 +/- 0.320 | True |
| 12 | `4043708582491325184` | 15.61 | 0.1132 | 535.6 | 0.181 | 0.132 | 0.183 | 8.72 | 2.81 | 1.47 | 0.540 +/- 0.082 | False |
| 13 | `4116567308158603392` | 18.63 | -0.0031 | 86.2 | 1.000 | 0.698 | 0.102 | 2.63 | 3.08 | 3.00 | -1.323 +/- 0.517 | True |
| 14 | `4063503163420014976` | 18.38 | 0.0308 | 563.8 | 0.074 | 0.686 | 0.061 | 3.51 | 2.46 | 2.17 | 0.062 +/- 0.411 | False |
| 15 | `4064003819077926016` | 20.00 | 0.3229 | 114.5 | 1.000 | 1.000 | 1.000 | 2.29 | 2.27 | 3.10 | -2.861 +/- 1.870 | True |

## 2. Audit of `gaiadr4_BhTwoBodyOrbit.csv`

- **Total rows x columns:** 126 x 75
- **Unique `source_id`:** 126

### 2.1 Breakdown by `confidence_level` and `refute_reason`

| `confidence_level` | NONE | bad bootstrap | eclipsing | implausibly large eccentricity | inconsistent with RV | luminous companion | no astrometric signal | refuted in literature | too large scan angle signal | All |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 26 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 26 |
| 2 | 29 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 29 |
| 3 | 0 | 41 | 5 | 1 | 16 | 1 | 3 | 1 | 3 | 71 |
| All | 55 | 41 | 5 | 1 | 16 | 1 | 3 | 1 | 3 | 126 |

### 2.2 Distributions of Key Parameters (Overall and by `confidence_level`)

| Parameter | Subset | N | Min | P10 | Median | Mean | P90 | Max |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `period` | All | 126 | 1.878 | 31.991 | 149.316 | 649.026 | 1965.945 | 4399.627 |
| `period` | conf=1 | 26 | 1.878 | 134.164 | 1305.057 | 1374.118 | 2382.250 | 4399.627 |
| `period` | conf=2 | 29 | 27.035 | 94.941 | 550.043 | 875.971 | 2139.256 | 2546.570 |
| `period` | conf=3 | 71 | 17.192 | 30.621 | 90.080 | 290.803 | 1299.679 | 2366.981 |
| `eccentricity` | All | 126 | 0.002 | 0.059 | 0.335 | 0.382 | 0.757 | 0.990 |
| `eccentricity` | conf=1 | 26 | 0.002 | 0.034 | 0.432 | 0.419 | 0.775 | 0.905 |
| `eccentricity` | conf=2 | 29 | 0.003 | 0.007 | 0.287 | 0.304 | 0.720 | 0.990 |
| `eccentricity` | conf=3 | 71 | 0.029 | 0.122 | 0.349 | 0.401 | 0.743 | 0.990 |
| `m1` | All | 118 | 0.169 | 0.712 | 1.044 | 2.621 | 6.479 | 33.033 |
| `m1` | conf=1 | 26 | 0.370 | 0.579 | 0.919 | 0.982 | 1.364 | 2.176 |
| `m1` | conf=2 | 24 | 0.169 | 1.742 | 6.241 | 7.388 | 12.414 | 33.033 |
| `m1` | conf=3 | 68 | 0.237 | 0.726 | 1.015 | 1.566 | 4.127 | 7.317 |
| `m2` | All | 86 | 2.560 | 3.650 | 7.480 | 8.058 | 12.256 | 37.395 |
| `m2` | conf=1 | 26 | 6.030 | 7.433 | 9.026 | 11.404 | 15.768 | 37.395 |
| `m2` | conf=2 | 15 | 2.673 | 3.974 | 8.090 | 8.608 | 12.346 | 18.206 |
| `m2` | conf=3 | 45 | 2.560 | 3.519 | 4.841 | 5.941 | 9.960 | 14.600 |
| `astrometric_jitter` | All | 119 | 0.000 | 0.000 | 0.030 | 0.050 | 0.105 | 0.569 |
| `astrometric_jitter` | conf=1 | 26 | 0.000 | 0.000 | 0.000 | 0.031 | 0.079 | 0.307 |
| `astrometric_jitter` | conf=2 | 27 | 0.000 | 0.012 | 0.040 | 0.042 | 0.064 | 0.165 |
| `astrometric_jitter` | conf=3 | 66 | 0.000 | 0.000 | 0.038 | 0.061 | 0.125 | 0.569 |
| `tuwe` | All | 103 | 0.821 | 0.895 | 0.957 | 0.972 | 1.049 | 1.268 |
| `tuwe` | conf=1 | 21 | 0.881 | 0.891 | 0.956 | 0.961 | 1.033 | 1.055 |
| `tuwe` | conf=2 | 17 | 0.821 | 0.911 | 1.016 | 1.014 | 1.115 | 1.268 |
| `tuwe` | conf=3 | 65 | 0.845 | 0.910 | 0.956 | 0.965 | 1.041 | 1.156 |
| `gof` | All | 126 | -2.040 | -0.709 | 1.718 | 3.473 | 9.865 | 24.951 |
| `gof` | conf=1 | 26 | -1.258 | -0.959 | 0.198 | 0.793 | 2.515 | 7.895 |
| `gof` | conf=2 | 29 | -1.186 | -0.718 | 2.947 | 4.086 | 10.295 | 18.865 |
| `gof` | conf=3 | 71 | -2.040 | -0.385 | 1.792 | 4.205 | 10.349 | 24.951 |
| `fluxratio` | All | 18 | -0.231 | -0.084 | 0.054 | 0.073 | 0.252 | 0.788 |
| `fluxratio` | conf=1 | 9 | -0.101 | -0.082 | -0.019 | 0.006 | 0.090 | 0.228 |
| `fluxratio` | conf=2 | 8 | -0.231 | -0.033 | 0.065 | 0.061 | 0.155 | 0.308 |
| `fluxratio` | conf=3 | 1 | 0.788 | 0.788 | 0.788 | 0.788 | 0.788 | 0.788 |

### 2.3 Flagged Unusual / High-Jitter / Mass-Gap / Non-BH-Like Systems

Criteria applied: `astrometric_jitter >= 0.08 mas`, `m2 < 5.0 M_sun` (mass gap), `m2 >= 20.0 M_sun`, `tuwe >= 1.05`, `gof >= 5.0`, `|fluxratio| >= 0.05`, `period < 15 d`, or `special_solution_flag == True`.
Total flagged systems: **77 / 126**.

| `gaia_black_hole_name` | `source_id` | Conf | `refute_reason` | `P` (d) | `e` | `m1` | `m2` | `jitter` | `tuwe` | `gof` | `fluxratio` | Flags | `notes` |
|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| Gaia-BH15 | `4144158418573343744` | 1 | - | 2620.75 | 0.490 | 0.80 | 37.40 | 0.000 | NaN | -0.07 | 0.056 | massive_m2(37.40); nonzero_fluxratio(0.056); special_sol_flag | Classified as long period variable by the Gaia variability pipeline. |
| Gaia-BH4 | `6081751760764752640` | 1 | - | 1.88 | 0.031 | 1.12 | 8.29 | 0.000 | NaN | 7.89 | NaN | high_gof(7.89); short_period(1.88d); special_sol_flag | - |
| Gaia-BH3 | `4318465066420528000` | 1 | - | 4399.63 | 0.739 | 0.81 | 31.11 | 0.000 | NaN | 0.10 | 0.010 | massive_m2(31.11); special_sol_flag | Published in Gaia Collaboration et al. 2023 A&A, 686, L2. |
| Gaia-BH1 | `4373465352415301632` | 1 | - | 185.42 | 0.432 | 0.93 | 8.69 | 0.000 | 1.007 | -1.25 | -0.101 | nonzero_fluxratio(-0.101); special_sol_flag | Published in El-Badry et al. 2023 MNRAS 518, 1057, and Chakrabarti et al. 2023 AJ 166, 6. |
| Gaia-BH21 | `4967649197068254080` | 1 | - | 172.78 | 0.030 | 0.37 | 10.24 | 0.307 | 0.973 | 3.44 | NaN | high_jitter(0.307) | Visible star is a White Dwarf. |
| Gaia-BH9 | `1967933059893033472` | 1 | - | 1333.26 | 0.644 | 0.92 | 10.23 | 0.102 | 0.991 | 1.92 | NaN | high_jitter(0.102) | - |
| Gaia-BH19 | `4649839827835173120` | 1 | - | 621.99 | 0.036 | 0.86 | 7.05 | 0.080 | 1.040 | 1.73 | NaN | high_jitter(0.080) | - |
| Gaia-BH8 | `1857856724589659776` | 1 | - | 1828.48 | 0.480 | 1.31 | 11.01 | 0.000 | 0.910 | -0.11 | 0.228 | nonzero_fluxratio(0.228) | - |
| Gaia-BH17 | `4306674419080509312` | 1 | - | 21.65 | 0.002 | 2.18 | 7.82 | 0.000 | 0.956 | 2.06 | NaN | special_sol_flag | - |
| Gaia-BH18 | `4631221011454900864` | 1 | - | 1901.82 | 0.064 | 1.01 | 17.23 | 0.000 | 0.926 | -0.70 | -0.077 | nonzero_fluxratio(-0.077) | - |
| Gaia-BH25 | `5842914917272391424` | 1 | - | 1396.83 | 0.324 | 0.92 | 7.37 | 0.000 | 1.055 | -0.20 | NaN | high_tuwe(1.055) | - |
| Gaia-BH2 | `5870569352746779008` | 1 | - | 1276.85 | 0.517 | 0.97 | 8.89 | 0.000 | 0.915 | 0.83 | 0.022 | special_sol_flag | Published in El-Badry et al. 2023 MNRAS 521, 4323, and Tanikawa et al. 2023 ApJ 946, 79. |
| Gaia-BHOI-111 | `5876932703214903296` | 2 | - | 1044.05 | 0.806 | 12.27 | NaN | 0.072 | 1.137 | 18.86 | NaN | high_tuwe(1.137); high_gof(18.86) | - |
| Gaia-BHOI-085 | `5241913370370766848` | 2 | - | 1031.03 | 0.328 | 4.44 | 8.32 | 0.060 | 1.268 | 10.24 | NaN | high_tuwe(1.268); high_gof(10.24) | - |
| Gaia-BHOI-045 | `2068093312135791744` | 2 | - | 232.05 | 0.173 | 6.45 | 7.41 | 0.048 | 1.100 | 9.94 | NaN | high_tuwe(1.100); high_gof(9.94) | Classified as long period variable by the Gaia variability pipeline. |
| Gaia-BHOI-027 | `1375023957225438976` | 2 | - | 417.67 | 0.990 | 0.95 | 3.65 | 0.012 | NaN | 3.39 | -0.231 | mass_gap_m2(3.65); nonzero_fluxratio(-0.231) | - |
| Gaia-BHOI-046 | `2069473267946643200` | 2 | - | 2400.39 | 0.142 | NaN | NaN | 0.165 | NaN | 0.03 | NaN | high_jitter(0.165) | - |
| Gaia-BHOI-072 | `4060423843624457728` | 2 | - | 1466.40 | 0.106 | 5.77 | NaN | 0.071 | 1.034 | 8.39 | NaN | high_gof(8.39) | - |
| Gaia-BHOI-075 | `4156798541685865984` | 2 | - | 873.53 | 0.006 | 9.86 | 18.21 | 0.059 | NaN | 0.06 | 0.308 | nonzero_fluxratio(0.308) | Classified as long period variable by the Gaia variability pipeline. |
| Gaia-BHOI-044 | `2027584142692981504` | 2 | - | 550.04 | 0.044 | 7.90 | 11.41 | 0.054 | NaN | 0.96 | 0.089 | nonzero_fluxratio(0.089) | - |
| Gaia-BHOI-037 | `1825519537883374080` | 2 | - | 2546.57 | 0.287 | 12.47 | 12.57 | 0.053 | NaN | 1.77 | 0.061 | nonzero_fluxratio(0.061) | Classified as long period variable by the Gaia variability pipeline. |
| Gaia-BHOI-042 | `2013448099637948672` | 2 | - | 2092.96 | 0.054 | NaN | NaN | 0.051 | 1.079 | 4.47 | NaN | high_tuwe(1.079) | Classified as long period variable by the Gaia variability pipeline. |
| Gaia-BHOI-110 | `5865969992511202048` | 2 | - | 517.63 | 0.312 | 8.75 | NaN | 0.048 | 1.026 | 12.54 | NaN | high_gof(12.54) | - |
| Gaia-BHOI-043 | `2018257256114218752` | 2 | - | 1149.64 | 0.320 | 6.44 | NaN | 0.048 | 1.015 | 10.52 | NaN | high_gof(10.52) | - |
| Gaia-BHOI-041 | `2008602689332951808` | 2 | - | 745.09 | 0.092 | 7.68 | 10.10 | 0.045 | NaN | -1.11 | 0.082 | nonzero_fluxratio(0.082) | - |
| Gaia-BHOI-123 | `6907829587034411520` | 2 | - | 125.11 | 0.712 | 1.45 | 4.46 | 0.042 | NaN | 1.74 | NaN | mass_gap_m2(4.46) | - |
| Gaia-BHOI-094 | `5308892530675338752` | 2 | - | 186.23 | 0.003 | 5.59 | 9.84 | 0.032 | NaN | -0.70 | 0.055 | nonzero_fluxratio(0.055) | - |
| Gaia-BHOI-057 | `2164495910384216064` | 2 | - | 1352.67 | 0.418 | 7.56 | 12.00 | 0.029 | NaN | -0.77 | 0.068 | nonzero_fluxratio(0.068) | Classified as long period variable by the Gaia variability pipeline. |
| Gaia-BHOI-126 | `4050270953275933440` | 2 | - | 183.71 | 0.390 | 3.07 | 6.64 | 0.028 | NaN | 1.22 | 0.053 | nonzero_fluxratio(0.053) | - |
| Gaia-BHOI-099 | `5476577876477650944` | 2 | - | 101.18 | 0.282 | 0.17 | 2.67 | 0.000 | 1.016 | -1.19 | NaN | mass_gap_m2(2.67) | - |
| Gaia-BHOI-065 | `2922533968571295488` | 2 | - | 42.53 | 0.007 | 2.42 | NaN | NaN | NaN | 6.78 | NaN | high_gof(6.78) | - |
| Gaia-BHOI-108 | `5864966688135985920` | 2 | - | 27.03 | 0.075 | 2.91 | NaN | NaN | NaN | 6.05 | NaN | high_gof(6.05) | - |
| Gaia-BHOI-125 | `933405592965185152` | 3 | bad bootstrap | 124.90 | 0.447 | 0.24 | 4.46 | 0.569 | 1.072 | 18.78 | NaN | high_jitter(0.569); mass_gap_m2(4.46); high_tuwe(1.072); high_gof(18.78) | - |
| Gaia-BHOI-087 | `525651323558136576` | 3 | bad bootstrap | 1745.88 | 0.704 | 1.20 | 3.98 | 0.240 | 0.970 | 5.80 | NaN | high_jitter(0.240); mass_gap_m2(3.98); high_gof(5.80) | - |
| Gaia-BHOI-062 | `2293405887733040640` | 3 | bad bootstrap | 89.42 | 0.135 | 1.01 | 4.33 | 0.140 | 0.948 | 20.50 | NaN | high_jitter(0.140); mass_gap_m2(4.33); high_gof(20.50) | - |
| Gaia-BHOI-035 | `166309345680003328` | 3 | inconsistent with RV | 36.80 | 0.506 | 1.22 | 3.65 | 0.129 | 0.942 | 22.81 | NaN | high_jitter(0.129); mass_gap_m2(3.65); high_gof(22.81) | - |
| Gaia-BHOI-091 | `5274797053031830784` | 3 | bad bootstrap | 39.69 | 0.582 | 0.82 | 3.28 | 0.116 | 0.962 | 9.72 | NaN | high_jitter(0.116); mass_gap_m2(3.28); high_gof(9.72) | - |
| Gaia-BHOI-029 | `1625869323125093888` | 3 | too large scan angle signal | 90.70 | 0.206 | 0.83 | 3.44 | 0.096 | 0.941 | 5.56 | NaN | high_jitter(0.096); mass_gap_m2(3.44); high_gof(5.56) | - |
| Gaia-BHOI-049 | `2137005615725935360` | 3 | bad bootstrap | 91.03 | 0.209 | 1.12 | 3.81 | 0.089 | 0.992 | 7.31 | NaN | high_jitter(0.089); mass_gap_m2(3.81); high_gof(7.31) | - |
| Gaia-BHOI-119 | `6729921974248772480` | 3 | inconsistent with RV | 26.42 | 0.779 | 1.25 | 4.33 | 0.068 | 1.116 | 9.03 | NaN | mass_gap_m2(4.33); high_tuwe(1.116); high_gof(9.03) | - |
| Gaia-BHOI-032 | `1643533595900161152` | 3 | bad bootstrap | 30.21 | 0.273 | 0.28 | NaN | 0.373 | 0.915 | 13.50 | NaN | high_jitter(0.373); high_gof(13.50) | - |
| Gaia-BHOI-103 | `5509829448859265536` | 3 | bad bootstrap | 93.35 | 0.294 | 1.00 | 10.24 | 0.176 | 0.937 | 24.95 | NaN | high_jitter(0.176); high_gof(24.95) | - |
| Gaia-BHOI-084 | `4767114601334275328` | 3 | inconsistent with RV | 31.96 | 0.300 | 0.86 | 5.19 | 0.124 | 0.934 | 14.17 | NaN | high_jitter(0.124); high_gof(14.17) | - |
| Gaia-BHOI-047 | `2120544449185891968` | 3 | bad bootstrap | 92.57 | 0.479 | 0.65 | 2.99 | 0.118 | 1.050 | 2.14 | NaN | high_jitter(0.118); mass_gap_m2(2.99) | - |
| Gaia-BHOI-036 | `1696612313573183744` | 3 | too large scan angle signal | 91.78 | 0.459 | 0.81 | 3.77 | 0.093 | 0.966 | 2.52 | NaN | high_jitter(0.093); mass_gap_m2(3.77) | - |
| Gaia-BHOI-050 | `2143673707068703744` | 3 | bad bootstrap | 107.20 | 0.265 | 0.99 | 3.78 | 0.072 | 0.994 | 5.95 | NaN | mass_gap_m2(3.78); high_gof(5.95) | - |
| Gaia-BHOI-080 | `4379829841110312704` | 3 | inconsistent with RV | 157.06 | 0.438 | 1.01 | NaN | 0.069 | 1.156 | 7.12 | NaN | high_tuwe(1.156); high_gof(7.12) | Classified as long period variable by the Gaia variability pipeline. |
| Gaia-BHOI-071 | `4038268512507689600` | 3 | inconsistent with RV | 19.34 | 0.371 | 1.78 | 4.67 | 0.019 | 1.143 | 1.17 | NaN | mass_gap_m2(4.67); high_tuwe(1.143) | - |
| Gaia-BHOI-078 | `4205040580748199936` | 3 | implausibly large eccentricity | 2366.98 | 0.987 | 1.11 | 6.52 | 0.126 | NaN | 0.41 | NaN | high_jitter(0.126) | - |
| Gaia-BHOI-034 | `1651408469977709824` | 3 | bad bootstrap | 30.62 | 0.539 | 0.55 | 6.29 | 0.099 | 0.955 | 1.79 | NaN | high_jitter(0.099) | - |
| Gaia-BHOI-115 | `6068475256643832064` | 3 | bad bootstrap | 188.51 | 0.990 | 0.59 | 14.60 | 0.089 | 1.035 | 1.57 | NaN | high_jitter(0.089) | - |
| Gaia-BHOI-031 | `1638362558356168832` | 3 | inconsistent with RV | 90.08 | 0.264 | 1.31 | 5.69 | 0.070 | 0.973 | 7.54 | NaN | high_gof(7.54) | - |
| Gaia-BHOI-033 | `1648924329612859264` | 3 | inconsistent with RV | 25.44 | 0.561 | 1.17 | NaN | 0.069 | 0.912 | 10.35 | NaN | high_gof(10.35) | - |
| Gaia-BHOI-077 | `4203089325630247168` | 3 | bad bootstrap | 1633.80 | 0.741 | NaN | NaN | 0.068 | 0.907 | 10.89 | NaN | high_gof(10.89) | - |
| Gaia-BHOI-038 | `1833624209877245056` | 3 | bad bootstrap | 63.10 | 0.919 | 1.03 | 9.55 | 0.065 | 0.951 | 6.50 | NaN | high_gof(6.50) | - |
| Gaia-BHOI-064 | `2641405849113242496` | 3 | bad bootstrap | 123.99 | 0.122 | 1.45 | NaN | 0.058 | 0.992 | 8.31 | NaN | high_gof(8.31) | - |
| Gaia-BHOI-089 | `5265852285425304064` | 3 | bad bootstrap | 83.26 | 0.240 | 0.86 | 3.63 | 0.058 | 0.939 | 1.74 | NaN | mass_gap_m2(3.63) | - |
| Gaia-BHOI-122 | `6851959003182381312` | 3 | bad bootstrap | 124.20 | 0.160 | 0.80 | 6.05 | 0.057 | 1.112 | 3.79 | NaN | high_tuwe(1.112) | - |
| Gaia-BHOI-086 | `5255045082580350080` | 3 | bad bootstrap | 1809.35 | 0.330 | NaN | NaN | 0.056 | 0.956 | 5.14 | NaN | high_gof(5.14) | Classified as long period variable by the Gaia variability pipeline. |
| Gaia-BHOI-067 | `3345108374816959872` | 3 | bad bootstrap | 1299.68 | 0.295 | 5.84 | NaN | 0.049 | 0.995 | 5.73 | NaN | high_gof(5.73) | - |
| Gaia-BHOI-118 | `6245684615135841152` | 3 | bad bootstrap | 53.37 | 0.792 | 1.06 | NaN | 0.046 | 0.937 | 5.25 | NaN | high_gof(5.25) | - |
| Gaia-BHOI-120 | `674249224830802432` | 3 | inconsistent with RV | 41.93 | 0.766 | 1.02 | 6.75 | 0.045 | 0.975 | 6.14 | NaN | high_gof(6.14) | - |
| Gaia-BHOI-090 | `5268529939831969408` | 3 | bad bootstrap | 47.65 | 0.406 | 0.99 | 3.75 | 0.030 | 0.977 | 0.57 | NaN | mass_gap_m2(3.75) | - |
| Gaia-BHOI-105 | `5593826360487373696` | 3 | eclipsing | 299.11 | 0.304 | 7.32 | 12.37 | 0.029 | 1.021 | 5.63 | NaN | high_gof(5.63) | Classified as long period variable by the Gaia variability pipeline. |
| Gaia-BHOI-060 | `2247415034332353024` | 3 | bad bootstrap | 41.95 | 0.311 | 1.16 | 4.40 | 0.028 | 0.957 | 1.04 | NaN | mass_gap_m2(4.40) | - |
| Gaia-BHOI-093 | `5284444820889884416` | 3 | bad bootstrap | 113.33 | 0.396 | 0.76 | 4.83 | 0.028 | 0.977 | 0.22 | NaN | mass_gap_m2(4.83) | - |
| Gaia-BHOI-101 | `5482419311171495808` | 3 | bad bootstrap | 86.44 | 0.190 | 1.18 | 4.42 | 0.018 | 0.912 | 0.48 | NaN | mass_gap_m2(4.42) | - |
| Gaia-BHOI-061 | `2258859541625648896` | 3 | bad bootstrap | 99.07 | 0.437 | 0.88 | 3.63 | 0.000 | 0.856 | -0.38 | NaN | mass_gap_m2(3.63) | - |
| Gaia-BHOI-063 | `2598065441503476992` | 3 | inconsistent with RV | 18.79 | 0.739 | 0.95 | 4.84 | 0.000 | 0.845 | -0.22 | NaN | mass_gap_m2(4.84) | - |
| Gaia-BHOI-070 | `3800457444577804800` | 3 | bad bootstrap | 74.48 | 0.221 | 0.30 | 2.56 | 0.000 | 0.982 | -0.87 | NaN | mass_gap_m2(2.56) | - |
| Gaia-BHOI-076 | `4196042005770177280` | 3 | inconsistent with RV | 25.20 | 0.582 | 1.54 | 4.17 | 0.000 | 0.927 | -0.12 | NaN | mass_gap_m2(4.17) | - |
| Gaia-BHOI-083 | `4660986814147227008` | 3 | bad bootstrap | 36.84 | 0.653 | 0.65 | 3.23 | 0.000 | 0.945 | -0.48 | NaN | mass_gap_m2(3.23) | - |
| Gaia-BHOI-124 | `872974922074488320` | 3 | bad bootstrap | 74.63 | 0.187 | 1.03 | 4.23 | 0.000 | 0.984 | -0.19 | NaN | mass_gap_m2(4.23) | - |
| Gaia-BHOI-058 | `2170359438392059776` | 3 | luminous companion | 49.22 | 0.029 | 1.01 | 6.98 | NaN | NaN | 2.64 | 0.788 | nonzero_fluxratio(0.788) | Classified as long period variable by the Gaia variability pipeline. |
| Gaia-BHOI-095 | `5329670139338426752` | 3 | no astrometric signal | 1947.45 | 0.221 | 4.14 | NaN | NaN | NaN | 7.80 | NaN | high_gof(7.80) | Classified as Be or γ Cas-type variable by the Gaia variability pipeline. |
| Gaia-BHOI-106 | `5606657871648966016` | 3 | eclipsing | 71.60 | 0.131 | 1.41 | NaN | NaN | NaN | 9.79 | NaN | high_gof(9.79) | - |
| Gaia-BHOI-112 | `5885805285333049856` | 3 | no astrometric signal | 2225.99 | 0.120 | 4.12 | NaN | NaN | NaN | 5.07 | NaN | high_gof(5.07) | Classified as Be or γ Cas-type variable by the Gaia variability pipeline. |
