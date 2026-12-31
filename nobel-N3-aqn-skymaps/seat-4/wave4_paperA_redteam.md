# Seat N3-4 (Red Team Adversary) — Wave-4 Paper A Adversarial Audit Report

**Target:** Paper A (JCAP) — *Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget Constraints from Ultraviolet Observations of Nearby Dwarf Galaxies* (`seat-2/wave4_paperA_radiation.*` & `seat-3/wave4_paperA_sparc.*`).
**Provenance:** 100% standalone CPU-only execution (`OMP=MKL=OPENBLAS=NUMEXPR=2`), zero cross-seat/prior-wave imports, zero hardcoded drive paths, `17/17` raw datasets (`20,584,163 B`) & `6/6` pinned peer files cryptographically authenticated, `seat-6/` strictly unread.

## 0. Cryptographic Provenance & Pinned Wave-4 Targets `[REAL]`
- Raw data manifest (`data/manifest.json`): `17/17` datasets verified (`20584163` B; SHA-256 `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3`).
| Peer Deliverable | Relpath | Size (B) | Pinned SHA-256 | Match |
|---|---|---:|---|---|
| `seat2_py` | `seat-2/wave4_paperA_radiation.py` | 108289 | `0975c94f1bdc17fc3efdc633233fc1c3fa77c260ba2efa735edd4b91cdb9d174` | PASS |
| `seat2_json` | `seat-2/wave4_paperA_radiation.json` | 64836 | `a027e9a2ced431c89340500d113f39be003119e2cbf48f8f32b10040fa0761ba` | PASS |
| `seat2_md` | `seat-2/wave4_paperA_radiation.md` | 14563 | `4fb928293d76ed75881ab5d8f4c09a369a06514d6c2c20ade4bee991a571340c` | PASS |
| `seat3_py` | `seat-3/wave4_paperA_sparc.py` | 125943 | `a33c028d8c67ae39158f0bd054f1f2a3976401ff7e0c4a61b95b8e8dfe9cd6b3` | PASS |
| `seat3_json` | `seat-3/wave4_paperA_sparc.json` | 216405 | `4d882aa1066f3d5589031db04bfbde2a7418d967d3ac1f4c87b4ac466285051b` | PASS |
| `seat3_md` | `seat-3/wave4_paperA_sparc.md` | 19043 | `a01f7bb6b07b2e8540cb4ad8349bdc43f3ae4e7df84a405402ac4488b2877d5a` | PASS |

## 1. Attack 1 — Out-of-Basis Foreground & Heavy-Tail Stress on `N3-3`'s `B_10` Estimator (`N_MC = 10,000`) `[REAL + SYNTHETIC]`
- **Clean-Room Replication vs `N3-3` (`34` dwarfs, `1,056` bins):** `B_10 FZ08 200 g` `U_fix = 2.244623e-03` (rel diff `2.07188e-08`), `B_10 FS22 200 g` `U_fix = 0.742034` / `U_ref = 1.031513` (rel diff `7.053e-05`).
- **Structural Fragility of `B_10`:** Min bins per dwarf = `12`, leaving `B_10` `min dof_full = 2` (`1` dwarfs at `dof_full <= 2`, `7` at `dof_full <= 5`; median `dof_full = 11.5`). Projecting `B_5 -> B_10` imposes median Fisher VIF = `74.049x` (`FZ08 200 g`, max `36362x`) and `50.536x` (`FS22 200 g`), inflating `U_fix` by `3.6141x` and `3.0036x` (and pushing `FS22 200 g U_ref` above unity to `1.031513`).

### 1.1 Unseen Out-of-Basis Foreground Families on `B_10` (`N_MC = 10,000` at BOTH `true f_DM = 0` and `true f_DM = 1`)
| Unseen Stress Case | Model (`B_10`) | Med |cos| | Null `f_DM=0` FPR Fix | Null `f_DM=0` FPR Ref | True `f_DM=1` Err-Excl Fix | True `f_DM=1` Err-Excl Ref |
|---|---|---:|---:|---:|---:|---:|
| `SteepDust_0p35Rd_IFUV_60pct` | `FZ08_200g` | 0.64078 | 7.490% | 3.520% | 7.190% | 3.350% |
| `SteepDust_0p35Rd_IFUV_30pct` | `FZ08_200g` | 0.64078 | 5.520% | 2.580% | 6.480% | 2.980% |
| `SteepDust_0p50Rd_IFUV_60pct` | `FZ08_200g` | 0.47222 | 6.140% | 2.870% | 6.060% | 2.990% |
| `SteepDust_0p35Rd_SigHI_60pct` | `FZ08_200g` | 0.59975 | 4.360% | 1.510% | 4.530% | 1.570% |
| `BrokenPL_IFUV_0p7RHI_60pct` | `FZ08_200g` | 0.34935 | 2.670% | 0.970% | 2.630% | 0.900% |
| `BrokenPL_KS14_0p6RHI_60pct` | `FZ08_200g` | 0.43314 | 4.370% | 1.590% | 4.320% | 1.820% |
| `IncCoupled_SecI_Dust0p5Rd_60pct` | `FZ08_200g` | 0.52806 | 4.760% | 1.920% | 4.650% | 1.870% |
| `IncCoupled_SecI_IFUV_Dust1Rd_60pct` | `FZ08_200g` | 0.52235 | 4.170% | 1.370% | 3.840% | 1.350% |
| `Irreducible_DM_Coupled_SF_60pct` | `FZ08_200g` | 0.56968 | 4.710% | 2.020% | 4.370% | 1.680% |
| `Irreducible_DM_Linear_HI_60pct` | `FZ08_200g` | 0.56095 | 5.160% | 2.140% | 4.920% | 1.850% |
| `SteepDust_0p35Rd_IFUV_60pct` | `FS22_200g` | 0.64704 | 7.560% | 5.410% | 7.420% | 5.310% |
| `SteepDust_0p35Rd_IFUV_30pct` | `FS22_200g` | 0.64704 | 6.280% | 4.030% | 6.130% | 4.100% |
| `SteepDust_0p50Rd_IFUV_60pct` | `FS22_200g` | 0.56441 | 6.340% | 4.550% | 6.300% | 4.550% |
| `SteepDust_0p35Rd_SigHI_60pct` | `FS22_200g` | 0.64679 | 6.800% | 4.230% | 6.600% | 3.720% |
| `BrokenPL_IFUV_0p7RHI_60pct` | `FS22_200g` | 0.30947 | 10.830% | 2.950% | 10.520% | 2.340% |
| `BrokenPL_KS14_0p6RHI_60pct` | `FS22_200g` | 0.60653 | 4.540% | 2.630% | 4.430% | 2.550% |
| `IncCoupled_SecI_Dust0p5Rd_60pct` | `FS22_200g` | 0.67395 | 5.090% | 3.190% | 5.480% | 3.610% |
| `IncCoupled_SecI_IFUV_Dust1Rd_60pct` | `FS22_200g` | 0.46185 | 4.860% | 3.010% | 4.670% | 3.030% |
| `Irreducible_DM_Coupled_SF_60pct` | `FS22_200g` | 0.60207 | 4.490% | 2.550% | 4.380% | 2.640% |
| `Irreducible_DM_Linear_HI_60pct` | `FS22_200g` | 0.59139 | 4.910% | 2.960% | 5.010% | 3.000% |

### 1.2 Heavy-Tailed Student-t (`df = 4`) Stress on `B_10` vs `B_5` (`N_MC = 10,000`)
| Tier | Model | Heavy-Tail Regime | Null `f_DM=0` FPR Fix | Null `f_DM=0` FPR Ref | Bdry Cov Fix | Bdry Cov Ref | True `f_DM=1` Err-Excl Fix |
|---|---|---|---:|---:|---:|---:|---:|
| `B10` | `FZ08_200g` | `StudentT_df4_bin_level` | 4.120% | 1.520% | 96.070% | 98.560% | 4.200% |
| `B10` | `FZ08_200g` | `StudentT_df4_galaxy_level` | 3.860% | 1.400% | 96.040% | 98.510% | 4.010% |
| `B10` | `FZ08_200g` | `StudentT_df4_galaxy_plus_SteepDust0p35Rd_30pct` | 5.790% | 2.450% | 94.520% | 97.860% | 6.080% |
| `B10` | `FS22_200g` | `StudentT_df4_bin_level` | 4.860% | 2.700% | 95.790% | 97.250% | 4.540% |
| `B10` | `FS22_200g` | `StudentT_df4_galaxy_level` | 3.930% | 2.180% | 96.120% | 97.600% | 3.920% |
| `B10` | `FS22_200g` | `StudentT_df4_galaxy_plus_SteepDust0p35Rd_30pct` | 5.760% | 3.620% | 94.250% | 96.090% | 6.240% |
| `B5` | `FZ08_200g` | `StudentT_df4_bin_level` | 3.640% | 1.130% | 95.930% | 98.620% | 4.050% |
| `B5` | `FZ08_200g` | `StudentT_df4_galaxy_level` | 4.120% | 1.210% | 96.540% | 99.030% | 4.160% |
| `B5` | `FZ08_200g` | `StudentT_df4_galaxy_plus_SteepDust0p35Rd_30pct` | 18.290% | 5.110% | 80.830% | 94.710% | 19.080% |
| `B5` | `FS22_200g` | `StudentT_df4_bin_level` | 4.700% | 2.340% | 95.400% | 97.730% | 4.560% |
| `B5` | `FS22_200g` | `StudentT_df4_galaxy_level` | 4.050% | 2.090% | 95.230% | 97.620% | 4.570% |
| `B5` | `FS22_200g` | `StudentT_df4_galaxy_plus_SteepDust0p35Rd_30pct` | 14.470% | 8.110% | 85.680% | 92.030% | 14.470% |

**Attack 1 Verdict:** `B_10` does NOT provide universal out-of-basis immunity. Under unseen `0.35 R_d` steep dust screens (`60%`), `B_10 FS22 200 g` true-unity erroneous exclusion reaches `7.420%` (and `FZ08 200 g` null FPR reaches `7.490%`); broken-power-law attenuation yields `10.520%`; inclination-coupled `sec(i)` scatter yields `5.480%`; and the irreducible `Sig_HI * rho_DM` degeneracy floor hits `5.010%`. Galaxy-level Student-t(`df=4`) heavy tails yield `3.860%` null FPR (`FZ08`) and `3.920%` err-excl (`FS22`). Paper A MUST state this exact domain of validity and irreducible degeneracy ceiling for `B_10`.

## 2. Attack 2 — Cross-Seat Mie & Normalization Consistency (`N3-2` vs `N3-3`) `[MODEL + REAL]`
- **GALEX FUV (`1344-1786 A`, `16.7-500 g`) `x_M` Audit:** Maximum `x_M` across ALL masses up to `500 g` is `32.66267` (`<< 400.0`; `any_crosses_400 = False`). Consequently, `N3-3`'s `x_M = 400` Fresnel switchover causes **`0` direct FUV emissivity shift** and max SPARC `U_pub` shift = `1.97457e-05` (completely harmless inside Paper A's GALEX FUV dwarf analysis!).
| Mass | `R` (cm) | `x_M` Range in GALEX FUV | `omega(x_M=400)` (eV) | Step at `x_M=400` (%) | `B_10 U_fix` Rel Diff (Cont vs `sw400`) |
|---|---:|---|---:|---:|---:|
| `16.7g` | 2.25002e-05 | [7.9156, 10.5188] | 350.8 | 0.40030% | 0.000e+00 |
| `16.73g` | 2.25120e-05 | [7.9198, 10.5243] | 350.62 | 0.40028% | 2.219e-12 |
| `100g` | 4.08584e-05 | [14.3741, 19.1012] | 193.18 | 0.37834% | 2.157e-10 |
| `200g` | 5.14783e-05 | [18.1102, 24.0661] | 153.33 | 0.37087% | 4.233e-08 |
| `500g` | 6.98668e-05 | [24.5793, 32.6627] | 112.97 | 0.36170% | 1.97457e-05 |

### 2.1 High-Frequency Bands (`EUV 13.6-100 eV` & `eROSITA 0.2-2.3 keV`) Where `x_M > 400` IS Crossed
| Mass | `T` (eV) | `F_bol` Shift (`sw400 - cont`, %) | `F_EUV` Shift (%) | `F_eROSITA` Shift (%) |
|---|---:|---:|---:|---:|
| `16.73g` | 5 | 0.00000% | 0.00000% | 0.00000% |
| `16.73g` | 20 | -1.59602e-05% | 0.00000% | -1.09401e-03% |
| `16.73g` | 50 | -0.03438% | 0.00000% | -7.32459e-02% |
| `200g` | 5 | -2.15755e-10% | 0.00000% | -0.30512% |
| `200g` | 20 | -2.34345e-02% | 0.00000% | -0.28920% |
| `200g` | 50 | -0.18758% | 0.00000% | -0.25939% |
| `500g` | 5 | -2.50476e-07% | 0.00000% | -0.24621% |
| `500g` | 20 | -0.07049% | 0.00000% | -0.23518% |
| `500g` | 50 | -0.20582% | 0.00000% | -0.21510% |

### 2.2 Cross-Seat Implementation & Normalization Divergences Exposed
| Environment | `Cl.II T` (`N3-2` exact, eV) | `Cl.II T` (`N3-3` code, eV) | `Cl.II` Shift (%) | `Cl.III T` (`N3-2` Rich., eV) | `Cl.III T` (`N3-3` `10T`, eV) | `Cl.III` Shift (%) |
|---|---:|---:|---:|---:|---:|---:|
| `SPARC_typical_n0p1_v30_fion0p05` | 1.15933 | 1.15933 | 0.0000% | 0.48086 | 0.46421 | -3.4613% |
| `Dense_dwarf_core_n10_v15_fion0p5` | 10.21083 | 10.21083 | 8.88178e-14% | 2.18616 | 1.50124 | -31.3300% |
| `High_density_HII_n1e4_v10_fion1p0` | 111.70996 | 61.01710 | -45.3790% | 18.18617 | 11.99574 | -34.0392% |
| `LeoT_WNM_n0p07_v15_fion0p03` | 1.05338 | 1.05338 | -6.66134e-14% | 0.40646 | 0.38664 | -4.8772% |
- **Closure II Debye-Cap Bug in `N3-3` (`line 764-765`):** `N3-3` caps `ePhi/E_p` by `lam_D/R` (`area ~ 1 + lam_D/R`) instead of `(lam_D/R)^2`. Harmless in diffuse SPARC dwarfs (`B_10 Cl.II U_fix` rel diff `4.811e-12`), but miscomputes dense ionized environments (`n_H = 10^4 cm^-3`).
- **`N3-2` Upward-Recurrence Guard Audit (`line 270`):** Safe to `1.10990e-11` for Drude metal at `x_M = 1000`, but on an adversarial dielectric (`x=400, m=1.05+0.10j`, `Im(z)=40>35`), `N3-2`'s unguarded upward recurrence yields relative error `4.3020e+00` vs `7.1710e-14` for the proved guard (`lmax^2 Im(y) < 2 |y|^2`).
- **Conventions:** `16.7 g` (`N3-2`) vs `1e25 m_p = 16.7262 g` (`N3-3`) = `+0.1570%`; `kappa = 0.9` (`N3-2` Leo T Baseline) vs `0.5` (`N3-3` SPARC); `morrissey07` analytic approx shifts `B_10 U_fix` by `3.74125e-01%` (`FZ08 200 g`) and `0.7346%` (`FS22 200 g`).

## 3. Attack 3 — Leo T Joint `±30%` Sensitivity, Self-Consistent Photoionization, Fixed-`eta` Coverage & Benchmark Tautologies `[REAL + MODEL]`
- **Ly-alpha Cooling Cliff Under `+30% T_gas` (`6000 -> 7800 K`):** Raising `T_gas` from `6000 K` to `7800 K` multiplies `q_Lya` by `92.263x` and total Dalgarno-McCray cooling `q_cool` by `2.5174x` (`7.26922e-29` -> `1.82998e-28` erg s^-1 H^-1)!
| Perturbation Scenario around `Baseline_AO18` (`200 g, F_anti=0.6`) | `FS22` Excl (`/6`) | `FZ08` Excl (`/6`) | `FS22 f_ion=0.003` | `FS22 f_ion=0.01` | `FS22 f_ion=0.03` |
|---|---:|---:|---:|---:|---:|
| `Nominal_Baseline_AO18` | 2/6 | 4/6 | 3.63965e+03 | 7.48807e-02 | 3.06393e-04 |
| `Single_eta_minus30pct` | 2/6 | 4/6 | 5.19950e+03 | 1.06972e-01 | 4.37705e-04 |
| `Single_Tgas_plus30pct_7800K` | 2/6 | 4/6 | 5.65122e+04 | 6.39115e-01 | 2.18755e-03 |
| `Single_nH_minus30pct` | 2/6 | 4/6 | 2.18217e+05 | 5.39297e-01 | 8.42618e-04 |
| `Single_fion_minus30pct` | 2/6 | 4/6 | 4.16528e+05 | 9.42801e-01 | 1.34165e-03 |
| `Single_rhoDM_minus30pct` | 2/6 | 4/6 | 5.19950e+03 | 1.06972e-01 | 4.37705e-04 |
| `Joint_minus30pct_eta_nH_Tgas` | 1/6 | 4/6 | 7.51677e+06 | 8.13854e+00 | 9.59426e-03 |
| `Joint_minus30pct_ALL_5axes` | 1/6 | 3/6 | 5.16799e+09 | 2.76993e+02 | 8.21801e-02 |
| `Joint_plus30pct_optimistic` | 2/6 | 4/6 | 2.04003e+00 | 1.05488e-03 | 1.96558e-05 |
- **Joint `±30%` 5-Axis Hypercube MC (`N_MC = 1000`):** At `f_ion = 0.01`, `Baseline Cl.I FS22` survives (`f_DM_max < 1`) in `87.700%` of draws (95th percentile `f_DM_max = 2.76932e+00`, max `5.91865e+01` — **BREAKS unity under joint `-30%`!**). At `f_ion = 0.03`, survival is `100.000%` (95th pct `3.65372e-03`, max `4.45942e-02`).

### 3.1 Coupled Case-B Photoionization–Recombination Equilibrium & Closure I vs II vs III
| `f_ion` | Case-B Recomb (`s^-1 H^-1`) | `Cl.I FS22 f_DM_max` | `Cl.I FS22` Ion/Recomb (`f_DM=1`) | `Cl.I FS22` Ion/Recomb (`f_DM_max`) | `Cl.II Ballistic f_DM_max` | `Cl.III OML-Rich f_DM_max` |
|---:|---:|---:|---:|---:|---:|---:|
| 0.001 | 2.5923e-20 | 2.5520e+11 | 1.0091e-08 | 1.0091e-08 | 4.7254e+12 | 5.2026e+15 |
| 0.003 | 2.3331e-19 | 3.6396e+03 | 4.7880e-02 | 4.7880e-02 | 1.1497e+10 | 5.0307e+15 |
| 0.01 | 2.5923e-18 | 7.4881e-02 | 1.5115e+02 | 1.1318e+01 | 1.5433e+07 | 4.0630e+15 |
| 0.03 | 2.3331e-17 | 3.0639e-04 | 3.9997e+03 | 1.2255e+00 | 1.2681e+05 | 1.6879e+15 |

### 3.2 `N3-2` Module 3 Internal Parameter Mismatch & Fixed-`eta_true` Frequentist Undercoverage
- **Internal Mismatch (`N3-2` lines 1160 vs 1222/1238):** Table 3 `Baseline_AO18` uses `rho_DM = 1.75 GeV/cm^3, v = 15 km/s`, whereas Module 3's MC calibration uses `rho_DM = 1.1 GeV/cm^3, v = 17.5 km/s` (a `1.5909x` DM-density mismatch and `+16.6667%` velocity mismatch!).
- **Prior-Averaged `eta_heat` SBC Reuse (`N3-2` lines 1250-1252):** Averaging `eta_true ~ lognormal(0, 0.30)` yields `95.50%` SBC coverage — masking severe **fixed-`eta_true` frequentist undercoverage** below 95% whenever true `eta_heat <= 0.70`:
| Fixed True `eta_heat` | Frequentist Coverage (`N_MC = 1,000`) | 95% Clopper-Pearson CI | Covers 95%? |
|---:|---:|---|---|
| 0.500 | 88.80% | [86.68%, 90.69%] | NO (UNDERCOVERS) |
| 0.600 | 88.40% | [86.25%, 90.32%] | NO (UNDERCOVERS) |
| 0.700 | 93.20% | [91.46%, 94.68%] | NO (UNDERCOVERS) |
| 0.850 | 92.60% | [90.80%, 94.145%] | NO (UNDERCOVERS) |
| 1.000 | 95.10% | [93.57%, 96.35%] | YES |
| 1.300 | 96.70% | [95.40%, 97.72%] | YES (CONSERVATIVE >95%) |

### 3.3 Hidden Shared-Normalization Tautology Audit of `N3-2` Module 2 Literature Benchmarks
- **Benchmark 1 (`FS22`):** `NON_TAUTOLOGICAL_EQUATION_LEVEL` — Compares full BH Mie against FS22 Eq.(30b) impedance, 6*Re(1/m) dipole limit, flat Fresnel O(x_M^-2/3) scaling, and skin-depth slope (4.54 vs 4.50). Equation-level reproduction (no digitized figure comparison), zero hidden normalization tautology.
- **Benchmark 2A (`WW23 / WF21`):** `PARTIAL_NORMALIZATION_SUBTLETY` — Volume-averaging Burkert DM to `1.75 GeV/cm^3` over `r <= 350 pc` (`burk_avg = 0.799804`) inflates central `rho_DM(0)` to `2.18804 GeV/cm^3` (`+25.0306%`); Dalgarno-McCray cooling exceeds WF21 Cloudy by `3.35656x`.
- **Benchmark 2B (`Majidi+ 2024`):** `CONTAINS_SHARED_NORMALIZATION_TAUTOLOGIES` — `T_pub_60` and `T_gould`/`T_pw` share `N3-2`'s exact `F_TOT_FZ_1EV_CGS`, making `+0.014406%` and `-0.831897%` density-independent algebraic identities (spread across 5 densities = `1.5543e-13%`), while ionized `Cl.I` unbounded slope matches `4/7` identically (`|diff| = 5.4989e-13`; `Cl.II` differs from `1/3` by `2.9840e-02` due to finite `1 + ePhi/Ep`).

## 4. Semantic Raw-Array Negative Controls (`4/4`) & Post-Render Strict `rel_tol <= 1e-4` Audit
- Overall Negative Controls: `4/4` PASS (all mutate raw JSON arrays or rendered text in memory WITHOUT touching cached summary flags).
| Control ID | Target Raw Mutation | Expected Flip / Catch | Observed | Status |
|---|---|---|---|---|
| `NC1_B10_steep_dust0p35_err_excl_corrupt` | Set raw k=0 in B_10 FS22 SteepDust_0p35Rd_IFUV_60pct err_excl (summary untouched) | Predicate flips True->False AND rendered MD changes | True->False, md_changed=True | PASS |
| `NC2_Mie_FUV_max_xM_cross_400_corrupt` | Set raw x_M_max_FUV=412.5 at 500g (summary untouched) | FUV<400 predicate flips True->False AND rendered MD changes | True->False, md_changed=True | PASS |
| `NC3_LeoT_joint30pct_FS22_count_corrupt` | Set raw Joint_minus30pct_ALL_5axes FS22 f_ion=0.01 fDM_max=0.25 (summary untouched) | Fragility predicate flips True->False AND rendered MD changes | True->False, md_changed=True | PASS |
| `NC4_markdown_token_2p5e-4_drift_injection` | Perturb rendered token 32.66267->32.67084 (+2.5e-4 rel drift) | Clean audit PASS (<=1e-4) AND drifted audit FAIL (>1e-4) | clean_pass=True (max=4.95e-05), drift_pass=False (max=2.50e-04) | PASS |

