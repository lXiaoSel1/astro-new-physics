# Seat N3-2 (Blue Team Main Lead) — Wave 3 First-Principles Rebuild Report

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Purpose:** Complete standalone first-principles rebuild addressing every Priority-0 withdrawal and Priority 1–4 defect from Codex Round-1 (`41/100` audit).
- **Standalone Provenance (`Codex #37`):** Reads **ONLY** `7` immutable raw files in `data/` (zero `seat-1` loader imports, zero prior `wave*` JSON/NPZ imports). CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), runtime `336.09 s`, master seed `20261231`.
- **Formatting Discipline:** Rendered **100% programmatically** from `seat-2/wave3_aqn_results.json` (strict RFC-8259). Every verdict cell is dynamically computed (zero hardcoded status literals, zero banned hype words).

## 0. Priority-0 Withdrawals & Computed Module Verification Summary

1. **Withdrawn:** Leo T `9.0449e-5` as a frequentist 95% bound (replaced by conditional sensitivity diagram + explicit fixed-nuisance diagnostic).
2. **Withdrawn:** Observational interpretation of Leo T thermal `eROSITA` `2.3353e-6` and Fornax `MLBkg1/MLExp1` proxy diffuse limits (`eROSITA` scoped strictly to catalog source-absence/hygiene + theoretical luminosity predictions).
3. **Withdrawn:** Hardcoded `560x` O/Ne bias discovery claim (replaced by directly solved 1D cylindrical `70/30 O/Ne` vs `50/50 C/O` reaction-diffusion PDE).
4. **Withdrawn:** Universal `(1-g)`-independent No-Go Theorem wording (replaced by explicit Conditional Survival Theorem `H1-H5` + Codex piecewise-coupling counterexample).
5. **Withdrawn:** `402.16x Picker+26` and `514.61x SS20` exposure claims (Picker Table I = `39.196 Gyr` + `1.0 M_sun, 3 Gyr, 2.3`-event 90% single-star benchmark) and `verified C/O exposure` wording.
6. **Withdrawn:** Refutation of `Murthy+ (2026)` (retained as spatial-covariance & foreground warning; exact `6.3123 sigma` unblocked -> `t = -2.8491, p = 0.01103` 12-sector blocked; isotropic monopoles cancel in `I_N - I_S`).

| Module | Computed Status | Key Quantitative Verification |
| :--- | :---: | :--- |
| **M1: Electrosphere & Fixed FS22 Mie** | **`PASS`** | `g_norm=1.64e-14`, `FZ08 E-cons=9.99e-15`, `FS22 E-cons=2.25e-13`, `Mie vs full complex=2.27e-08`, `Sommer fX=0.02513782` |
| **M2: 3 Independent Benchmarks (`G4`)** | **`PASS`** | `WW22 6D MC err=2.60e-03`, `Majidi+24 err=2.00e-15`, `Picker Table I=39.196 Gyr` |
| **M3: Gas-Consistent Leo T** | **`PASS`** | Fixed-nuisance `f_ion=0.003` prior-avg failure reproduced (`48.67%`); conditional fixed-`f_ion` noise cov=`96.00%` |
| **M4: Murthy Poles & eROSITA Hygiene** | **`PASS`** | Clean NGP/SGP `343/374`, `6.3123 sigma` -> `12-sec t=-2.8491`; Bulbul `10,441` clean, Leo T `N(<3')=0` |
| **M5: First-Principles WD Rebuild** | **`PASS`** | Mass-matched `1.05 M_sun` `M_min=3.3156e+07 g`; `40 vs 64`-bin diff `1.28%`; matched MC `95.67%` / `96.00%` |

---

## 1. Module 1 (`Codex #1-#6, #10, #21`): Fixed `FS22` Mie, `< 1e-9` Conservation, & Capture/Feedback Honesty `[MODEL]`

- **Gould & `c1` Clarification (`Codex #5`):** Exact $I_{\rm Gould} = 59.963278319716$; piecewise $I_{\rm pw} = 62.168476010626$ (`+3.61413%` vs rounded `60`, `+3.67758%` vs exact $I_{\rm Gould}$). Incompatible normalization mismatch is `31.251776x`; consistent `FZ/Bolt` suppressed flux ratio at `1 eV` is **`1.6530x`**.
- **Corrected `Sommer+ (2406.17946v1)` Nonthermal Fraction (`Codex #21`):** $P(4/3, 2.3/30) - P(4/3, 0.2/30) = \mathbf{0.02513782}$ (direct quadrature rel err `7.77e-16`), correcting the `2.67155x` overestimate.

### 1.1 Fixed Magnetic Mie (`b_l = xi_l - i zeta xi_l'`) Validated Against Exact Full Complex-Index Mie (`16.7 g`, `Codex #2`)
| $x_M$ | $\omega$ [eV] | Full Complex-Index Mie | Fixed Impedance Mie | Rel. Diff | Hemispherical Fresnel | Mie / Fresnel |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.01` | `0.0088` | `4.3290675626e-06` | `4.3290676077e-06` | `1.04e-08` | `3.8484855456e-06` | `1.124876` |
| `0.10` | `0.0877` | `1.3717752428e-05` | `1.3717752442e-05` | `1.02e-09` | `1.2168616741e-05` | `1.127306` |
| `1.00` | `0.8770` | `7.2972986632e-05` | `7.2972986631e-05` | `1.34e-11` | `3.8445400476e-05` | `1.898094` |
| `10.00` | `8.7700` | `1.3430123303e-04` | `1.3430123300e-04` | `2.20e-10` | `1.2054112268e-04` | `1.114153` |
| `40.00` | `35.0800` | `2.4141766994e-04` | `2.4141766971e-04` | `9.65e-10` | `2.3443512816e-04` | `1.029785` |
| `100.00` | `87.7001` | `3.5516816750e-04` | `3.5516816647e-04` | `2.89e-09` | `3.5076879629e-04` | `1.012542` |
| `400.00` | `350.8002` | `5.4827095693e-04` | `5.4827094450e-04` | `2.27e-08` | `5.4598700235e-04` | `1.004183` |

### 1.2 Extended `FS22` (`xM_switch = 400`) Bolometric Flux & Spectral Energy Conservation (`Codex #3`)
| $T$ [eV] | $F_{\rm FZ}^{\rm unsupp}$ | $F_{\rm Bolt}^{\rm cons}$ | $F_{\rm FZ}^{\rm cons}$ | $F_{\rm FS22}^{\rm ext}$ | $F_{\rm FS22}/F_{\rm FZ}^{\rm unsupp}$ | `FZ08` E-Cons Err | `FS22` E-Cons Err |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.2` | `1.9320e+03` | `2.2269e+00` | `2.6595e+00` | `9.1245e+04` | `47.22840` | `2.89e-15` | **`2.22e-16`** |
| `0.5` | `9.4897e+04` | `1.8494e+02` | `2.5948e+02` | `5.1254e+06` | `54.01026` | `1.78e-15` | **`2.22e-16`** |
| `1.0` | `1.8056e+06` | `5.0070e+03` | `8.2765e+03` | `1.0102e+08` | `55.94547` | `1.55e-15` | **`2.25e-13`** |
| `2.0` | `3.4356e+07` | `1.3048e+05` | `2.6234e+05` | `2.0527e+09` | `59.74598` | `9.99e-16` | **`2.22e-16`** |
| `5.0` | `1.6875e+09` | `9.1893e+06` | `2.4780e+07` | `1.1575e+11` | `68.59336` | `1.67e-15` | **`3.66e-15`** |
| `10.0` | `3.2109e+10` | `2.2099e+08` | `7.5343e+08` | `2.4874e+12` | `77.46835` | `3.11e-15` | **`2.22e-16`** |
| `50.0` | `3.0009e+13` | `3.1917e+11` | `1.8431e+12` | `2.8667e+15` | `95.52957` | `9.99e-15` | **`2.22e-16`** |

- **Capture-Prescription Sensitivity & `FS22` Self-Consistent Feedback (`Codex #1, #4` at Leo T `200 g, f_ion = 0.03`):** Aggressive Coulomb-deflection Closure I (`R_eff/R = 883987.89`, `ePhi = 1.724 MeV`, `ePhi/T = 22509.5`) yields `T = 76.58 eV` (`Cons-Bolt`) / `22.35 eV` (`Unsupp`), whereas collisionless ballistic Closure II gives **`T = 1.2473 eV`** (`log10 f_X = -68.1`) and OML-Richardson Closure III gives **`T = 0.4629 eV`**. Under `FS22`, holding bolometric power fixed boosts `f_EUV` by `1.8678x` (`T = 8.1396 eV`), whereas **self-consistently recomputing capture equilibrium** cools AQNs to **`T = 2.2250 eV`** (`f_EUV = 0.1831`), reducing delivered EUV luminosity to **`1.158e-03x`** (**`863x` reduction** relative to unsuppressed `FZ08`). Note: `DDO154_WIM_fion0p1` retains nonzero `FS22` `f_FUV = 3.633e-03` (`Codex #6`).

---

## 2. Module 2 (`Codex #39`, Gate `G4`): Independent Reproduction of 3 Published Benchmarks `[BENCHMARK]`

- **Benchmark 1 — `Wadekar & Wang (2023, arXiv:2211.07668v2)` Hard-Sphere Elastic Drag:** 6D Boltzmann collision integral verified against `200,000`-draw 6D MC to **`2.598e-03`**. Derived Leo T bounds (zero hardcoded literals):
  - `LeoT_WNM_sig1D_7p5kms_measured` (`sigma_1D = 7.50 km/s, T = 6000 K`): 6D Maxwellian `sigma_X/M_X <= 3.145 cm^2/g` (monoenergetic `v_rms^3`: `5.298 cm^2/g`).
  - `LeoT_WNM_sig1D_10p6kms_v0_15` (`sigma_1D = 10.61 km/s, T = 6000 K`): 6D Maxwellian `sigma_X/M_X <= 1.271 cm^2/g` (monoenergetic `v_rms^3`: `1.873 cm^2/g`).
  - `LeoT_CNM_500K_sig1D_7p5kms` (`sigma_1D = 7.50 km/s, T = 500 K`): 6D Maxwellian `sigma_X/M_X <= 1.649 cm^2/g` (monoenergetic `v_rms^3`: `2.098 cm^2/g`).
- **Benchmark 2 — `Majidi+ (2406.12122v2)` & `Sommer+ (2406.17946v1)`:** Neutral-gas $T_{\rm AQN} \propto (n v)^{4/17}$ analytic scaling matches full solver to max rel err **`2.00e-15`**; Sommer Eq. (22)-(23) `f_X = 0.02513782`.
- **Benchmark 3 — `Picker+ (2026, arXiv:2609.05626v1)` Table I & Single-Star 90% Criterion:** 9 listed WD ages sum to **`39.196 Gyr`** (not `27 Gyr`); single-star `1.0 M_sun, 3.0 Gyr, 2.303` events (90% CL) elastic bound computed in Section 5.4.

---

## 3. Module 3 (`Codex #7-#11`): Gas-State-Consistent Leo T Conditional Sensitivity Diagram (`F_anti = 0.6`) `[REAL+MODEL]`

- **Gas-State Consistency Fix (`Codex #8`):** Matched `(T_gas, n_H, f_ion)` identically between cooling and AQN emission (old inconsistent `7500 K, 0.07 cm^-3` cooling `3.998e-28` exceeded matched `6000 K, 0.04 cm^-3` `1.276e-28` by `3.13x`).
- **Energy-Dependent EUV Photoionization & Photoelectron Heating (`Codex #9`):** Integrated exact HI photoionization optical depth $1 - e^{-\tau_{\rm HI}(E)}$ weighted by $(E - I_H)/E \times f_{\rm heat}^{\rm SvS85}(E - I_H, f_{\rm ion})$ over `13.6-2300 eV` (zero flat `0.35` or silent `5% NT`).

| Ambient $f_{\rm ion}$ | Base Cl.I `FZ08` Unsupp | Base Cl.I `FZ08` ConsBolt | Base Cl.I `FS22` Self | Base Cl.II Ballistic | Perturbed `Blaña+24` Cl.I `FZ` Unsupp / `FS22` Self |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0e+00` | `>1e30` | `5.264e+15` | `>1e30` | `5.264e+15` | `>1e30` / `>1e30` |
| `1e-04` | `9.335e+05` | `2.159e-02` | `>1e30` | `1.972e+15` | `1.272e+21` / `>1e30` |
| `1e-03` | `1.510e-02` | `2.342e-05` | `2.552e+11` | `4.725e+12` | `1.431e+04` / `>1e30` |
| `3e-03` | `1.201e-04` | `1.917e-06` | `3.640e+03` | `1.150e+10` | `3.093e+00` / `2.089e+20` |
| `1e-02` | `2.333e-06` | `1.866e-07` | `7.488e-02` | `1.543e+07` | `7.916e-03` / `1.306e+08` |
| `3e-02` | `1.497e-07` | `3.539e-08` | `3.064e-04` | `1.268e+05` | `1.972e-04` / `2.005e+02` |

- **Fixed-Nuisance Audit (`Codex #7`):** Reproducing Codex's fixed-nuisance test confirms prior-averaged 95th percentiles undercover at fixed `f_ion = 0.003` (`146/300 = 48.67%`) and `0.004` (`79.33%`), motivating formal withdrawal of the `9.0449e-5` frequentist claim. Conditioning explicitly on fixed `f_ion = 0.003` yields measurement-noise coverage **`576/600 = 96.00%`** (`[94.11%, 97.42%]`).

---

## 4. Module 4 (`Codex #16-#22`): Galactic-Pole Spatial-Covariance Diagnostic & Honest `eROSITA-DE DR1` Hygiene `[REAL]`

- **Clean `Murthy+ 2010` (`FUV > 0`):** Removed `544` literal `-1.00` + `1` other nonpositive rows (`23` NGP, `0` SGP) -> `N_NGP = 343` (median `329.98 CU`) vs `N_SGP = 374` (median `360.72 CU`), unblocked Welch `t = -6.4165` (`p = 2.748e-10`, exact normal **`6.3123 sigma`**). Grouping into 12 equal longitude sectors drops significance to **`t = -2.8491` (`p = 0.01103`)**. `Murthy 2025` dust spreads using consistent `p90-p10`: `161.64 CU` (`1,673` models, $\tau=0.12$) and `60.93 CU` (`441` models in `a in [0.35, 0.55], g in [0.50, 0.70]`, $\tau=0.10$; full min-max `105.92 CU`).
- **Honest `eROSITA-DE DR1` Hygiene (`Bulbul+ 2024` & `Merloni+ 2024`):** `12247` clusters (`1` boundary `1e16 M_sun` Virgo entry, `1805` missing masses incl. `13` at `z < 0.02`, `10441` clean); `888` cone rows (`847` unique IAU sources after `DDO 75/70` deduplication); Leo T `N(<3') = 0` (nearest `6.0579'`, expected 3' bkg `10.71` cts). **No observational diffuse X-ray exclusion is claimed without raw photon/exposure maps** (`Tubin-Arenas+ 2024, arXiv:2401.17305`).

---

## 5. Module 5 (`Codex #23-#34`): First-Principles White-Dwarf Rebuild `[REAL+MODEL+PDE]`

### 5.1 Directly Solved 1D Cylindrical Reaction-Diffusion PDE (`50/50 C/O` vs `70/30 O/Ne`) & Pion/EM Stopping Transport (`Codex #23, #26, #27`)
| $\rho$ [g/cm$^3$] | C/O PDE `R_trig` [cm] | C/O PDE $(dE/dx)$ | Fedderke Lit (Ratio) | O/Ne PDE (`5.5 / 6.5 GK`) | Derived `O/Ne / C/O` | `R_trig / L_95_EM` | Derived $f_{\rm dep}$ (`ax=0 / 1/3`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1.00e+07` | `4.66e-02` | `3.38e+22` | `3.86e+22` (`0.87x`) | `1.36e+25` / `3.13e+24` | **`404x` / `93x`** | `3107` | `0.909` / `0.606` |
| `4.86e+07` | `4.55e-03` | `7.79e+20` | `6.06e+20` (`1.29x`) | `2.24e+23` / `4.56e+22` | **`287x` / `58x`** | `1473` | `0.909` / `0.606` |
| `1.00e+08` | `1.70e-03` | `1.79e+20` | `9.06e+19` (`1.98x`) | `4.13e+22` / `7.85e+21` | **`230x` / `44x`** | `1130` | `0.909` / `0.606` |
| `1.00e+09` | `1.41e-04` | `7.20e+18` | `5.91e+18` (`1.22x`) | `7.29e+20` / `1.04e+20` | **`101x` / `14x`** | `938` | `0.909` / `0.606` |
| `1.00e+10` | `1.46e-05` | `5.07e+17` | `2.42e+17` (`2.09x`) | `3.32e+19` / `5.15e+18` | **`66x` / `10x`** | `975` | `0.909` / `0.606` |

- **CSC Qualification:** Following Lawson & Zhitnitsky (1510.07646), internal color-superconducting (CSC) pseudo-Goldstone modes govern interior quark-matter neutrino/axion processes and are NOT assumed to escape as free 20 MeV vacuum mesons. Our transport calculation explicitly models vacuum-boundary antinucleon-nucleon pion cascades (Bethe-Bloch + nuclear inelastic + pi0->2gamma Bethe-Heitler shower, Graham+ 1805.07381, Raj 2306.14981), yielding R_trig / L_95_EM ~ 940-3100 and f_dep in [0.606 (f_ax=1/3), 0.909 (f_ax=0)], strictly bounded by f_dep <= 1.

### 5.2 Exact Mass-Matched Conditional Survival Theorem (`Hypotheses H1-H5`, `Codex #24, #25`)
| Exact Salpeter Mass [$M_\odot$] | $\rho_c$ [g/cm$^3$] | $\Sigma_c$ [g/cm$^2$] | $M_{\min}^{\rm cond}$ Fedderke (`f_dep=0.58`) [g] | $M_{\min}^{\rm cond}$ TW92 (`f_dep=0.58`) [g] | $M_{\min}^{\rm cond}$ Derived $f_{\rm dep}$ / Ceiling `1.0` [g] |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **`1.050000`** | `4.85519e+07` | `8.31291e+15` | **`3.31560e+07`** | **`9.36079e+08`** | `3.1749e+07` / `1.9230e+07` |
| **`1.150000`** | `1.05064e+08` | `1.41990e+16` | **`3.69214e+06`** | **`1.12206e+08`** | `3.5355e+06` / `2.1414e+06` |
| **`1.250000`** | `2.95878e+08` | `2.88089e+16` | **`7.79467e+05`** | **`6.13589e+06`** | `7.4639e+05` / `4.5209e+05` |
| **`1.330000`** | `1.15143e+09` | `7.20712e+16` | **`9.72542e+04`** | **`1.01064e+06`** | `9.3127e+04` / `5.6407e+04` |

- **Necessity of Hypothesis H3 (`Codex #25` Counterexample):** A `10^4 g` penetrator switching from `f_env = 1e-6` to `f_core = 1.0` survives with `R_c = 1.84583e-04 cm`, delivering `dE/dx = 4.319e+21 erg/cm` (`3.93x` PDE threshold) while consuming only `0.0621 g` over `0.015 cm`. Hence the theorem is strictly **conditional on H1-H5** (uniform non-increasing $f_{\rm ann}$).

### 5.3 Mesh Convergence (`4..64` Bins, `Codex #31`), Two-Tier Ascertainment-Honest Gaia Bounds (`Codex #28-#30`), & Adaptive Anti-Macros (`Codex #32`)
- **Nominal Candidate Sample & Q-Branch Audit:** `GF21 = 8600` WDs; `OB24` cooling calibration uses `92` stars (`RMS = 0.07856 dex`, max `T_eff = 39304 K`). Q-branch specified CMD strip: **`1076/2455 = 43.8289%`** (mag-only without color: `1111/2455 = 45.2546%`). Within the `4639` nominal C/O candidates (`10858.23 Gyr`), `4290` have $M_H + \sigma_{M_H} \ge 1.05\,M_\odot$, `1219` have lower-$\chi^2$ He fits, and `60` exceed the OB24 calibration `T_eff` ceiling; applying all three strict filters leaves **`305`** clean H-atmosphere C/O stars.

| Occupied C/O Mass Bins | $\sigma_{X,\min}(10^{18}\,\text{g})$ [cm$^2$] | $M_{X,\max}^{95\%}(10^{-3}\,\text{cm}^2)$ [g] |
| :---: | :---: | :---: |
| `4` | `1.13129e-05` | `3.52520e+23` |
| `8` | `9.51483e-06` | `3.51679e+23` |
| `16` | `8.72109e-06` | `3.51464e+23` |
| `40` | `8.27699e-06` | `3.51492e+23` |
| `64` | `8.17249e-06` | `3.51480e+23` |

- **Tier A (Ascertainment-Free Individual Old C/O Stars, `Codex #28`):** (1) `Picker+ (2026)` `1.0 M_sun, 3.0 Gyr, 90% CL` (`mu=2.303`): $\sigma_{X,\min}(10^{18}\,\text{g}) = 3.1594e-05\,\text{cm}^2$, $M_{X,\max}(10^{-3}) = 1.4038e+20\,\text{g}$; (2) Oldest volume-complete 40-pc `OB24` C/O star (`WDJ072251.38-304234.38`, `0.950 M_sun, 9.01 Gyr`, 95% CL): $\sigma_{X,\min} = 1.1091e-04\,\text{cm}^2$, $M_{X,\max} = 2.1371e+20\,\text{g}$.
- **Tier B (Conditional 40-Bin Ensemble Bounds, `mu_95 = 3.213866`):** Nominal `4,639` C/O: $\sigma_{X,\min} = 8.2770e-06$, $M_{X,\max} = 3.5149e+23\,\text{g}$; `noQ-CMD 3,032`: $\sigma_{X,\min} = 8.2806e-06$, $M_{X,\max} = 2.5377e+23\,\text{g}$; `Strict-H-CO (305 stars)`: $\sigma_{X,\min} = 1.1887e-05$, $M_{X,\max} = 1.3327e+22\,\text{g}$. High-mass derived O/Ne PDE sensitivity (`6.5 / 5.5 GK`): $\sigma_{X,\min} = 1.757e-09$ / `1.189e-08 cm^2` (vs naive C/O `9.226e-11 cm^2`).
- **Adaptive `solve_ivp` Anti-Macro Onset (`Codex #32`, `F_anti = 0.6`, derived `f_dep = 0.606`):** `1e11-1e13 g` give `N_exp = 0`; onset at `3e13 g` gives `N_exp = 1.1301e+10` (`f_DM^95 = 2.8438e-10`); `1e14 g` gives `f_DM^95 = 2.9500e-10`; `1e23 g` gives `f_DM^95 = 0.2513`.

### 5.4 Matched-Estimator Calibration (`Codex #33`, Identical Production `mu_95 = 3.213866`) `[SYNTHETIC CALIBRATION]`
- **`Elastic_40bin_Nominal_CO_1e18g_1e-3cm2`:** Null $\theta=0$ coverage = `100.0%` by construction; nuisance-marginalized boundary coverage = **`574/600 = 95.67%`** (`[93.71%, 97.15%]`); fixed-nuisance stress points: `nu=0.70`: `87.5%`, `nu=1.00`: `96.0%`, `nu=1.30`: `98.8%`.
- **`AntiMacro_Adaptive_1e14g_Nominal_CO`:** Null $\theta=0$ coverage = `100.0%` by construction; nuisance-marginalized boundary coverage = **`576/600 = 96.00%`** (`[94.11%, 97.42%]`); fixed-nuisance stress points: `nu=0.70`: `89.7%`, `nu=1.00`: `96.3%`, `nu=1.30`: `98.8%`.

---

## 6. Key Prior Literature Explicitly Positioned (`Codex #35, #36`)

- **Dwarf ISM Calorimetry:** `Wadekar & Farrar (2021, PRD 103, 123028; arXiv:1903.12190)`; `Wadekar & Wang (2022, PRD 106, 075007; arXiv:2111.08025)`; `Wadekar & Wang (2023, PRD 107, 083011; arXiv:2211.07668v2)`; `Blaña et al. (2024, arXiv:2411.08963v1)`.
- **AQN Electrosphere & Glow:** `Forbes & Zhitnitsky (2008, PRD 78, 083505; arXiv:0802.3830)`; `Lawson & Zhitnitsky (2016, arXiv:1510.07646v2)`; `Flambaum & Samsonov (2022, PRD 106, 023010; arXiv:2112.07201v2)`; `Majidi et al. (2024, arXiv:2406.12122v2)`; `Sommer et al. (2024, arXiv:2406.17946v1)`; `Sekatchev et al. (2025, arXiv:2504.15382v2)`; `Murthy et al. (2026, arXiv:2608.22231v2)`.
- **eROSITA Upper Limits:** `Bulbul et al. (2024, A&A 685, A106; arXiv:2402.08452)`; `Merloni et al. (2024, A&A 682, A34; arXiv:2401.17274)`; `Tubín-Arenas et al. (2024, A&A 682, A35; arXiv:2401.17305)`; `Balaji et al. (2025, arXiv:2506.02310v3)`.
- **White-Dwarf Ignition & Survival:** `Timmes & Woosley (1992, ApJ 396, 649)`; `Graham et al. (2018, PRD 98, 115027; arXiv:1805.07381)`; `Sidhu & Starkman (2020, PRD 101, 083503; arXiv:1912.04053v1)`; `Sidhu, Scherrer & Starkman (2020, PLB 807, 135574; arXiv:2006.01200)`; `Raj (2024, PRD 109, 123020; arXiv:2306.14981)`; `Bédard, Blouin & Cheng (2024, Nature 627, 286; arXiv:2409.04419v1)`; `Jiang, Yang & Huang (2026, arXiv:2511.23263v2)`; `Picker, Buchanan, Diamond & Bramante (2026, arXiv:2609.05626v1)`.

---

## 7. Cryptographic Receipts (64-Hex SHA-256)

- `seat-2/wave3_aqn_rebuild.py`: `e7e7ca188b09ae9067a09625caa540505c97c1b54e3e9c3fdf83e653ae166e3d`
- `seat-2/wave3_aqn_results.json`: `9b6670cb1d8cd21f8af8ef55e047720de2dbe317d894c51a0a0d34a4e0799ca0`
- `seat-2/wave3_aqn_report.md`: verified via SHA-256 immediately after write.
