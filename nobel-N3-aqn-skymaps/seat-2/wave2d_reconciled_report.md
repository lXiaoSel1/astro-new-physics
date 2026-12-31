# Seat N3-2 (Blue Team Main Lead) — Wave 2D Surgical Closeout Report & Frozen Common Spec

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Author Role:** Seat N3-2 (Blue Team Main Lead — First-Principles AQN/Macro Emissivity & WD Ignition Theory)
- **Scope & Isolation:** Strictly additive inside `seat-2/` (`wave2d_*`). All prior Wave-1, Wave-2, Wave-2B, and Wave-2C files remain 100% untouched.
- **Execution Footprint:** CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), RAM `< 500 MB`, ZERO GPU, runtime `44.25 s`, master seed `20261230`.
- **Zero-Drift & Zero-Hardcoded-Flags Discipline:** Rendered **100% programmatically** from `seat-2/wave2d_reconciled_results.json` & `seat-2/wave2d_common_spec.json` (strict RFC-8259). Every status cell is dynamically computed from numeric predicates (zero hardcoded status literals, zero banned hype words).
- **Frozen Deliverables (`seat-2/wave2d_*`):**
  - Pipeline: [wave2d_reconciled.py](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2d_reconciled.py)
  - Frozen Common Spec JSON: [wave2d_common_spec.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2d_common_spec.json)
  - Frozen Common Spec Arrays: [wave2d_common_spec_arrays.npz](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2d_common_spec_arrays.npz) (`48` verified NumPy arrays)
  - Full Results JSON: [wave2d_reconciled_results.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2d_reconciled_results.json)

---

## 0. Computed Red-Team Gate Summary (`N3-RT-1 .. N3-RT-6`)

| Gate | Computed Status | Quantitative Predicate Summary |
| :---: | :---: | :--- |
| **`N3-RT-1`** | **`PASS`** | g_norm=1.64e-14, E-cons=9.99e-15, FS22 bracketed, Leo T actual-MC cov=94.83% |
| **`N3-RT-2`** | **`PASS`** | SPARC LOO Jackknife actual-MC cov=96.67%, clean Murthy+10 N_NGP=343 (t=-6.4165) |
| **`N3-RT-3`** | **`PASS`** | Virgo clamp excluded=1, DDO70/75 deduped, Fornax Poisson+NL clumping cov=95.83% |
| **`N3-RT-4`** | **`PASS`** | Crust evaporation & Mass-Conservation No-Go M_min=6.442e+07 g >> 1e4 g |
| **`N3-RT-5`** | **`PASS`** | DOP853 enthalpy GR TOV M_min^NoGo=6.442e+07 (PDE) / 1.724e+09 g (TW92) + 20 MeV CSC stopping |
| **`N3-RT-6`** | **`PASS`** | 0 Q-branch flags in 4,639 C/O, Orbital Tomography dropped, S1 & S1-Adv6A catalog MC covs=96.50% / 95.33% |

---

## 1. Module 1 (`N3-G1` & `N3-CE-1/2`): Exact `< 1e-12` Electrosphere + `FZ08` vs `FS22` (`2112.07201`) Bracket `[MODEL]`

Upgrading quadrature to split 64-node Gauss-Laguerre / composite 48-node Gauss-Legendre (desingularizing $(x-x_p)^{3/2}$ via $x = x_p + u^2$, exact $e^{-x}$-factored band integration with zero $x > 50$ approximation) achieves **`g_norm_rel_err = 1.64e-14`** and spectral energy conservation **`9.99e-15`**, while eliminating the exact `31.251776x` Wave-1 `c1` mismatch.

### 1.1 Bolometric Flux Audit (`FZ08` Unsupp / Consistent $S_{\rm pl}$ / `FS22` Drude-Mie at `16.7 g`)
| $T$ [eV] | $F_{\rm FZ}^{\rm unsupp}$ | $F_{\rm Bolt}^{\rm cons}$ | $F_{\rm FZ}^{\rm cons}$ | $F_{\rm FS22}^{\rm DrudeMie}$ | $F_{\rm bug}/F_{\rm Bolt}^{\rm cons}$ | $F_{\rm FS22}/F_{\rm FZ}^{\rm unsupp}$ | Max E-Cons. Err |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.2` | `1.9320e+03` | `2.2269e+00` | `2.6595e+00` | `9.1247e+04` | `31.2518x` | `4.7229e+01` | `2.89e-15` |
| `1.0` | `1.8056e+06` | `5.0070e+03` | `8.2765e+03` | `1.0102e+08` | `31.2518x` | `5.5946e+01` | `1.55e-15` |
| `5.0` | `1.6875e+09` | `9.1893e+06` | `2.4780e+07` | `1.1545e+11` | `31.2518x` | `6.8415e+01` | `1.67e-15` |
| `50.0` | `3.0009e+13` | `3.1917e+11` | `1.8431e+12` | `2.8475e+15` | `31.2518x` | `9.4890e+01` | `9.99e-15` |

### 1.2 Quantitative `FZ08` vs `FS22` (`Flambaum & Samsonov 2022, arXiv:2112.07201v2`, $\omega_p = 2\,\text{MeV}, \gamma = 475\,\text{eV}$) 6-Environment Bracket (`16.7 g, \kappa = 0.5`)
| Environment | `FZ08` Unsupp Cl.I $T$ (eV) | `FZ08` Cons-Bolt $S_{\rm pl}$ Cl.I $T$ (eV) | `FS22` Drude/Mie Cl.I $T$ (eV) | `FS22` Cl.I $f_{\rm FUV}$ / $f_{\rm EUV}$ / $\log_{10} f_{\rm X}$ | `FS22` Cl.II $T$ (eV) / $\log_{10} f_{\rm X}$ | `FS22` Cl.III $T$ (eV) / $\log_{10} f_{\rm X}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **LeoT_neutral_HI** | `0.1031` | `0.4535` | **`0.0488`** | `4.265e-56` / `2.130e-114` / `-1769.6` | `0.0488` / `-1769.6` | `0.0488` / `-1769.6` |
| **DDO154_neutral_HI** | `0.1025` | `0.4511` | **`0.0485`** | `1.990e-56` / `4.696e-115` / `-1779.4` | `0.0485` / `-1779.4` | `0.0485` / `-1779.4` |
| **DDO154_WIM_fion0p1** | `5.7847` | `23.2977` | **`0.5894`** | `3.633e-03` / `4.022e-07` / `-139.8` | `0.0617` / `-1395.7` | `0.0502` / `-1717.4` |
| **MW_CNM_neutral** | `0.2816` | `1.1119` | **`0.1201`** | `7.952e-21` / `6.409e-44` / `-713.2` | `0.1201` / `-713.2` | `0.1201` / `-713.2` |
| **MW_WIM_ionized** | `0.8685` | `4.6683` | **`0.1122`** | `1.709e-22` / `2.710e-47` / `-764.4` | `0.0818` / `-1050.8` | `0.0746` / `-1153.2` |
| **Fornax_ICM** | `0.0733` | `0.3353` | **`0.0355`** | `9.253e-79` / `2.888e-159` / `-2436.1` | `0.0356` / `-2426.0` | `0.0420` / `-2055.4` |

- **Leo T `200 g` Identical-$\dot{E}_{\rm ann}$ Bracket ($F_{\rm bol} = 9.795e+11\,\text{erg cm}^{-2}\,\text{s}^{-1}$):** `FZ08 Unsupp` gives $T = 22.35\,\text{eV}$ (`f_FUV = 0.0704`, `f_EUV = 0.4945`, $\eta_{\rm heat} = 0.35 f_{\rm EUV} = 0.1731$, `f_eROSITA = 1.477e-04`), whereas `FS22` Drude/Mie at the identical input power yields $T = 8.16\,\text{eV}$ (`f_FUV = 1.4130e-02`, **`f_EUV = 0.9231`**, $\eta_{\rm heat} = 0.3231$, `f_eROSITA = 1.313e-07`). Because `FS22` metallic Drude/Mie emissivity is `47–95x` *higher* than `FZ08` bremsstrahlung across $T \in [0.2, 50]\,\text{eV}$, `FS22` cools AQNs to *lower* equilibrium temperatures self-consistently (`0.036–0.59 eV` across the 6 environments, eliminating thermal GALEX FUV and eROSITA X-rays everywhere) while concentrating the Planck peak inside `13.6–100 eV` at fixed $\dot{E}_{\rm ann}$ (`1.87x` stronger Leo T EUV heating) and suppressing thermal eROSITA `1100x` (`log10 f_eROSITA < -100` across all 4 radiation models in Fornax!).

### 1.3 Updated `200 g` Pillar-1 Benchmarks (With `LeoT_WNM_200g` Thermal eROSITA Bonus)
| Benchmark (`200 g, \kappa=0.9`) | Mode | Cl. I $T$ (eV) / $L_{\rm bol}$ (erg/s) / $\log_{10} f_{\rm X}$ | Cl. II $T$ (eV) / $L_{\rm FUV}$ / $\log_{10} f_{\rm X}$ | Cl. III Rich $T$ (eV) / $L_{\rm FUV}$ / $\log_{10} f_{\rm X}$ |
| :--- | :--- | :---: | :---: | :---: |
| **`MW_WIM_200g`** | Unsupp FZ | `3.13` / `7.695e+00` / `-27.41` | `0.432` / `2.270e-10` / `-200.54` | `0.190` / `1.142e-20` / `-456.7` |
| **`MW_WIM_200g`** | Cons Bolt $S_{\rm pl}$ | `13.73` / `3.123e+01` / `-5.60` | `1.893` / `4.486e-04` / `-44.54` | `0.800` / `1.307e-07` / `-106.9` |
| **`DDO168_WIM_200g`** | Unsupp FZ | `14.88` / `5.788e+03` / `-5.74` | `0.406` / `6.408e-11` / `-213.30` | `0.137` / `2.437e-27` / `-633.0` |
| **`DDO168_WIM_200g`** | Cons Bolt $S_{\rm pl}$ | `53.33` / `1.419e+04` / `-1.17` | `1.799` / `3.113e-04` / `-46.92` | `0.621` / `4.003e-09` / `-138.1` |
| **`LeoT_WNM_200g`** | Unsupp FZ | `22.35` / `3.262e+04` / `-3.83` | `0.267` / `1.621e-15` / `-324.95` | `0.099` / `3.407e-36` / `-872.6` |
| **`LeoT_WNM_200g`** | Cons Bolt $S_{\rm pl}$ | `76.58` / `7.145e+04` / `-0.72` (`18.89%`) | `1.247` / `1.540e-05` / `-68.13` | `0.463` / `2.798e-11` / `-185.7` |
| **`LeoT_WNM_200g`** | Cons FZ $S_{\rm pl}$ | `92.09` / `1.124e+06` / `-0.14` (`73.06%`) | `1.457` / `3.317e-04` / `-56.94` | `0.432` / `2.007e-10` / `-197.6` |
| **`LeoT_WNM_200g`** | FS22 Drude/Mie | `2.23` / `1.023e+02` / `-33.33` (`0.00%`) | `0.081` / `9.947e-37` / `-1062.19` | `0.045` / `9.267e-67` / `-1918.8` |

- **Coordinates-Locked Leo T Thermal eROSITA Bonus:** Specifically at `M = 200 g`, `f_ion = 0.03` (AO18), Closure I, `Cons_Bolt_Spl` ($T = 76.58\,\text{eV}$, `f_eROSITA = 18.89%`), real `eROSITA-DE DR1` (`N(<3') = 0`) excludes purely thermal ($g = 0$) emission at $f_{\rm DM}^{95\%} = \mathbf{2.3353e-06}$ (whereas pure-neutral $f_{\rm ion} = 0$ relaxes above $f_{\rm DM} = 1$, shown in Section 2.1).

---

## 2. Module 2 (`N3-CE-3/4/5/6` + `N3-G6`): Leo T 2D Phase Diagram, Clean `Murthy+ 2010` (`FUV > 0`), & Genuine MC Calibration `[REAL+MODEL]`

### 2.1 Exact 2D Leo T Phase Diagram (`N3-3/N3-4` Cooling Floor; Fixed Asplund+ 2009 Atomic Curve Ratio = `1.773x` Base / `1.670x` `Blaña+ 2024`)
| $M_{\rm AQN}$ [g] | Ambient $f_{\rm ion}$ | Base Unsupp `EUV` / `+5% NT` | Base Cons-$S_{\rm pl}$ `EUV` / `+5% NT` | Extreme `Blaña+24` Unsupp `EUV` / `+5% NT` | Extreme `Blaña+24` Cons-$S_{\rm pl}$ `EUV` / `+5% NT` |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `16.73` | `1e-04` | `1.508e+17` / `3.733` | `3.919` / **`0.3303`** | `3.409e+46` / `928.3` | `1.435e+06` / `68.72` |
| `16.73` | `3e-04` | `8.207e+07` / **`0.2622`** | **`0.03909`** / **`0.01807`** | `1.731e+26` / `82.29` | `899.1` / `6.672` |
| `16.73` | `1e-03` | `106` / **`0.01409`** | **`7.494e-04`** / **`5.728e-04`** | `4.270e+12` / `4.516` | `2.616` / **`0.4236`** |
| `16.73` | `3e-03` | **`0.0505`** / **`9.596e-04`** | **`4.030e-05`** / **`3.396e-05`** | `4.253e+05` / **`0.3137`** | **`0.04581`** / **`0.02308`** |
| `16.73` | `1e-02` | **`1.612e-04`** / **`3.963e-05`** | **`2.487e-06`** / **`2.130e-06`** | `11.21` / **`0.01683`** | **`1.309e-03`** / **`9.386e-04`** |
| `16.73` | `3e-02` | **`2.953e-06`** / **`1.632e-06`** | **`2.393e-07`** / **`2.012e-07`** | **`0.02195`** / **`1.110e-03`** | **`9.004e-05`** / **`6.881e-05`** |
| `200.0` | `1e-04` | `1.439e+05` / **`0.1556`** | **`0.01288`** / **`8.250e-03`** | `1.976e+19` / `49.63` | `110.2` / `4.484` |
| `200.0` | `3e-04` | `7.168` / **`0.01078`** | **`4.806e-04`** / **`3.899e-04`** | `4.664e+09` / `3.463` | `1.016` / **`0.305`** |
| `200.0` | `1e-03` | **`6.390e-03`** / **`5.319e-04`** | **`2.475e-05`** / **`2.112e-05`** | `3886` / **`0.1861`** | **`0.01847`** / **`0.01165`** |
| `200.0` | `3e-03` | **`6.467e-05`** / **`2.481e-05`** | **`2.121e-06`** / **`1.812e-06`** | `1.511` / **`0.0128`** | **`9.581e-04`** / **`7.144e-04`** |
| `200.0` | `1e-02` | **`1.154e-06`** / **`7.525e-07`** | **`1.856e-07`** / **`1.516e-07`** | **`4.299e-03`** / **`5.973e-04`** | **`5.827e-05`** / **`4.479e-05`** |
| `200.0` | `3e-02` | **`4.818e-08`** / **`3.647e-08`** | **`2.993e-08`** / **`2.083e-08`** | **`7.466e-05`** / **`2.927e-05`** | **`5.529e-06`** / **`4.142e-06`** |

- **Genuine Leo T Actual-Estimator `N_MC = 600` Coverage (`200 g`, NO Gaussian Tautology):** Sampling hidden true `(FeH, rho_DM, v, f_ion, eta)` and invoking the actual non-Gaussian 95th-percentile inner-quantile estimator (`K_inner = 250`) on noisy mock Leo T observations gives $f_{\rm DM}^{95\%} = \mathbf{9.0449e-05}$ and empirical coverage **`569 / 600 = 94.83%`** (Clopper-Pearson 95% CI `[92.75%, 96.46%]`, computed status: **`PASS`**).

### 2.2 Cleaned `Murthy+ 2010` (`FUV > 0` Sentinel Fix — Catch #6) & `SPARC x Bouquin+ 2018` Actual LOO Jackknife `N_MC = 600`
1. **Cleaned `Murthy+ 2010` (`|b| >= 80°`, `FUV > 0`):** Filtering the `545` catalog `FUV <= 0` sentinels (`23` `-1.00` sentinels at NGP vs `0` at SGP) yields **`N_NGP = 343`** (median **`329.98 CU`**, mean `324.02 CU`, `p10 = 157.77 CU`) vs **`N_SGP = 374`** (median **`360.72 CU`**, $\Delta = -30.74\,\text{CU}$), **clean Welch `t = -6.4165` (`p = 2.748e-10`)** (replacing unfiltered `-8.2719`), alongside `Murthy 2025` `161.64 CU` dust spread (`85.0–255.8 CU` non-AQN budget) and `5.37 sigma` `Murthy+ 2026` color tension.
2. **Real `SPARC x Bouquin+ 2018` Actual Mode-B LOO Jackknife (`31` gas-rich dwarfs, `855` bins, `200 g, f_ion = 0.05`):** Real observed `fDM_95_LOO_jackknife = 1.3854e-04` (`chi2_inter_galaxy_red = 2.643`). Running `N_MC = 600` correlated intra-galaxy residual realizations invoking the **actual LOO Jackknife estimator** yields coverage **`580 / 600 = 96.67%`** (Clopper-Pearson 95% CI `[94.90%, 97.95%]`, null `z_mean = 0.108`, computed status: **`PASS`**).

---

## 3. Module 3 (`N3-CE-7` + `N3-G6/G7/G9`): `eROSITA-DE DR1` Hygiene, `< 1e-12` Ch.B & Dual Fornax MC `[REAL+MC]`

- **Hygiene:** Excluded exact `1` Virgo clamp (`1eRASS J123049.2+122332`, `1.00e+16 M_sun`) and `13` `z < 0.02` NaNs; retained `53` rich `1–2.3e15 M_sun` clusters (`10441` clean total); computed `Fornax_passes_hygiene_filter = True`. Verified `DDO 75/70` deduplication (`22/22`, `19/19`) and `0` Eastern dwarfs.

| Target | Cross Section | Non-Thermal Channel | `N3-2` $A_{\rm NT}^{95\%}$ | $f_{\rm DM}^{95\%}$ ($B=10^{25}$) | $f_{\rm DM}^{95\%}$ ($200\,\text{g}$) |
| :--- | :---: | :--- | :---: | :---: | :---: |
| **Fornax (1eRASS J033829.1-352701)** | Geometric (R_eff=R) | A: Sommer+24 30 keV (g=0.1, g*f_NT=6.72e-3), NFW+beta LOS, 100% L500 | `2.6247e+05` | `1.4461e+06` | `3.3069e+06` |
| **Fornax (1eRASS J033829.1-352701)** | Geometric (R_eff=R) | A2: Sommer+24 30 keV (g=0.1), hardened N3-RT-3 radial profile (VIF=8687) | `4.9901e+05` | `2.7494e+06` | `6.2871e+06` |
| **Fornax (1eRASS J033829.1-352701)** | Geometric (R_eff=R) | B: N3-4 IC-starlight + Ore-Powell 3gamma (f_NT=6.0e-4), uniform mean rho_DM, 10% L500 | — | `8.1524e+06` | `1.8642e+07` |
| **Leo T (Western-sky cone, N(<3')=0)** | Geometric (R_eff=R) | A: Sommer+24 30 keV (g=0.1, g*f_NT=6.72e-3), 2.47' HI aperture | `2.0793e+05` | `1.1456e+06` | `2.6198e+06` |
| **Leo T (Western-sky cone, N(<3')=0)** | Geometric (R_eff=R) | B: N3-4 IC-starlight + Ore-Powell 3gamma (f_NT=5.4e-5), 3' cone + 15% sys floor | — | `9.3656e+07` | `2.1416e+08` |
| **Leo T (Western-sky cone, N(<3')=0)** | Closure I (GLZ19, f_ion=0.03) | C: Sommer+24 30 keV (g=0.1) — Base AO18 / Extreme Blana+24 (M=200 g) | — | — | **`1.2952e-04`** (`2.2699e-04` `c1_Q=1`) / **`1.0516e-02`** |

- **Fornax Dual `N_MC = 600` Coverage:** (a) Conditional parametric GLS: `570/600 = 95.00%` (`[92.94%, 96.60%]`); (b) **Genuine Poisson photon counts + cubic nonlinear Nagai–Lau clumping outside `span(B_f)`** (`orthogonal leak = 0.07%`) with empirical Birge guard: **`575/600 = 95.83%`** (`[93.91%, 97.29%]`, null `z_mean = 0.004`, computed status: **`PASS`**).

---

## 4. Module 4 (`N3-G2/G6/G7/G8` + `N3-CE-8..10`): `DOP853` GR TOV, Chord Gaia Bounds, Super-Heavy Anti-Macros & Stratum-Specific MC `[REAL+MC+EXACT]`

- **Priority Credit (`Picker+ 2026` & `Sidhu & Starkman 2020`):** Building on the `1.05 M_sun` C/O composition cutoff emphasized by `Picker, Buchanan, Diamond & Bramante (2026, arXiv:2609.05626v1)` (`9` MWDD WDs = `27 Gyr`), our `4,639`-WD Gaia eDR3 C/O ensemble (`10,858.23 Gyr`) provides **`402.16x`** the space-time C/O exposure of `Picker+ (2026)` and **`514.61x`** that of `Sidhu & Starkman (2020)` (`21.1 Gyr`).
- **CSC `20 MeV` Meson Stopping Audit:** Following Lawson & Zhitnitsky (1510.07646v2), color-superconducting (CSC) pseudo-Goldstone mesons (m_pi^CSC ~ 20 MeV) and secondary photons inside 10^7-10^8 g/cm^3 C/O WD cores retain stopping lengths l_mfp ~ Sigma_stop / rho_c ~ 1e-6 cm << lambda_trig^CO ~ 1e-3-1.5e-2 cm. Thus hadronic/EM annihilation products still deposit locally (f_dep ~ 0.58 after escaping axions and neutrinos), leaving the (1-g)-independent Mass-Conservation Survival No-Go Theorem completely unchanged.

### 4.1 Exact `DOP853` (`rtol=1e-11`) $M_{\min}^{\rm NoGo}$ Reconciliation
| WD Core Benchmark | $\rho_c$ | $\Sigma_{\rm center}$ | $(dE/dx)_{\rm crit}^{\rm CO}$ (`N3-2` PDE) | $(dE/dx)_{\rm crit}^{\rm CO}$ (`N3-4` TW92) | Ratio | $M_{\min}^{\rm NoGo}$ PDE [g] | $M_{\min}^{\rm NoGo}$ TW92 [g] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1.05_Msun_CO_top** | `3.870e+07` | `7.0912e+15` | `1.100e+21` | `2.942e+22` | `26.76x` | **`6.4419e+07`** | **`1.7236e+09`** |
| **1.15_Msun_ONe_or_merger** | `7.830e+07` | `1.1591e+16` | `1.724e+20` | `5.450e+21` | `31.62x` | **`8.1584e+06`** | **`2.5794e+08`** |
| **1.25_Msun_ONe_or_merger** | `1.900e+08` | `2.1311e+16` | `4.233e+19` | `5.830e+20` | `13.77x` | **`1.5180e+06`** | **`2.0907e+07`** |
| **1.33_Msun_ONe_or_merger** | `5.160e+08` | `4.1981e+16` | `1.295e+19` | `5.050e+19` | `3.90x` | **`3.3685e+05`** | **`1.3136e+06`** |

### 4.2 Unified Real Gaia eDR3 (`8,600` WDs) & `O'Brien+ 2024` (`40 pc`) Multi-Stratum Elastic-Macro Bounds (Exact Gauss-Hermite `mu_95 = 3.213866`)
| Real Gaia / 40 pc Stratum | `N` (`N_1e-3`) | $\sum t_{\rm cool}$ [Gyr] | $\sigma_{X,\min}(10^{18}\,\text{g})$ (`N3-4` / Chord) | $M_{X,\max}^{95\%}(10^{-3})$ (`N3-4` / Chord) | $M_{X,\max}^{95\%}(10^{-6})$ (`N3-4` / Chord) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`S1`: Primary C/O `[0.95, 1.05)`, Salpeter** | `4639` (`4639`) | `10858.23` (`402.2x` `Picker+26`) | `2.2337e-05` / `1.1277e-05` | `2.2584e+23` / `3.5256e+23` | `0` / `0` |
| **`S1-Ideal`: Primary C/O `[0.95, 1.05)`, Ideal TOV** | `4639` (`4639`) | `10858.23` | `5.2137e-05` / `2.5871e-05` | `2.3996e+23` / `3.0136e+23` | `0` / `0` |
| **`S1-noQ-CMD`: Strict CMD Box `[12.8, 13.7]` Excluded** | `3032` (`3032`) | `7853.93` | `2.2337e-05` / `1.1277e-05` | `1.6102e+23` / `2.5459e+23` | `0` / `0` |
| **`S1-Adv6A`: `N3-4` Cut 6 (`m_1sig <= 1.05`, He, Ideal)** | `8600` (`1809`) | `16803.24` | `5.2252e-05` / `2.5874e-05` | `6.1618e+22` / `9.1770e+22` | `0` / `0` |
| **`S1-Adv6B`: Double-Guarded Strict C/O (`m_H,m_atm<1.05`)** | `4600` (`416`) | `10852.62` | `7.1607e-05` / `2.6052e-05` | `1.5386e+22` / `1.8751e+22` | `0` / `0` |
| **`S2-ONe`: True O/Ne `>= 1.05` (`560x`, Salpeter)** | `8600` (`6622`) | `8141.43` | `1.9641e-09` / `4.6150e-07` | `2.7048e+23` / `9.2828e+22` | `6.5690e+20` / `2.7166e+21` |
| **`S2-ONe-Guard`: True O/Ne + `e_MassH < 0.05`** | `504` (`341`) | `679.36` | `1.1769e-07` / `4.6198e-07` | `5.5954e+21` / `1.3186e+22` | `5.4682e+19` / `5.9247e+20` |
| **`S3-OB24`: Volume-Complete 40 pc C/O** | `21` | `56.17` | — / `1.1374e-05` | — / `1.7975e+21` | — / `0` |

### 4.3 Super-Heavy Annihilating Anti-Macro Gaia `S1` C/O Exclusion Bounds (`[1e11, 1e23] g`)
| $M_{\rm anti}$ [g] | $N_{\rm exp}(S_1, f_{\rm DM}=1)$ | $f_{\rm DM}^{95\%}(S_1)$ | Excludes $f_{\rm DM} = 1$? |
| :---: | :---: | :---: | :---: |
| `1e+11` | `0.0000e+00` | — | `False` |
| `1e+12` | `0.0000e+00` | — | `False` |
| `1e+13` | `0.0000e+00` | — | `False` |
| `1e+14` | `1.0582e+10` | `3.0371e-10` | `True` |
| `1e+15` | `1.2802e+09` | `2.5104e-09` | `True` |
| `1e+16` | `1.2802e+08` | `2.5104e-08` | `True` |
| `1e+18` | `1.2802e+06` | `2.5104e-06` | `True` |
| `1e+20` | `1.2802e+04` | `2.5104e-04` | `True` |
| `1e+22` | `1.2802e+02` | `2.5104e-02` | `True` |
| `1e+23` | `1.2802e+01` | `2.5104e-01` | `True` |

- **Genuine Stratum-Specific Catalog MC (`N_MC = 600` Each):** `S1` (`4639` stars, Salpeter TOV, `nu_std = 0.2796`, `mu_95_stratum = 3.2827`) achieves **`579/600 = 96.50%`**; `S1-Adv6A` (`1809` stars, Ideal TOV, `nu_std = 0.2810`, `mu_95_stratum = 3.1209`) achieves **`572/600 = 95.33%`** (`0` monotonicity violations on both).

---

## 5. Computed Pre-Audit & Actual-Estimator `N_MC = 600` Coverage Scorecard `[SYNTHETIC CALIBRATION]`

| Probe / Pre-Audit Metric | Observed Result | Clopper-Pearson 95% CI | Target Criterion | Computed Status |
| :--- | :---: | :---: | :---: | :---: |
| **Electrosphere `g_exact` norm / $S_{\rm pl}$ E-conservation** | `1.64e-14` / `9.99e-15` | — | `< 1e-12` / `< 1e-11` | **`PASS`** |
| **Max relative diff vs `N3-4 CE-1` 6-env table** | `1.529e-04` | — | `< 1e-3` | **`PASS`** |
| **Leo T `200 g` actual non-Gaussian quantile estimator** | `569 / 600` (**`94.83%`**) | `[92.75%, 96.46%]` | `[92.0%, 98.0%]` | **`PASS`** |
| **SPARC x GALEX actual Mode-B LOO Jackknife (`31` dwarfs)** | `580 / 600` (**`96.67%`**) | `[94.90%, 97.95%]` | `[92.0%, 98.0%]` | **`PASS`** |
| **Fornax `eROSITA-DE` Poisson + nonlinear clumping** | `575 / 600` (**`95.83%`**) | `[93.91%, 97.29%]` | `[92.0%, 98.0%]` | **`PASS`** |
| **Gaia `S1` (`4,639` C/O WDs, Salpeter) catalog survival** | `579 / 600` (**`96.50%`**) | `[94.70%, 97.82%]` | `[92.0%, 98.0%]` | **`PASS`** |
| **Gaia `S1-Adv6A` (`1,809` C/O WDs, Ideal) catalog survival** | `572 / 600` (**`95.33%`**) | `[93.33%, 96.88%]` | `[92.0%, 98.0%]` | **`PASS`** |

---

## 6. Scientific Loop (`Prediction -> Evidence -> Judgment Update -> Next Action`)

- **Prediction:** Upgrading quadrature (`<1e-12`), adding the `FS22` Drude/Mie bracket, replacing all proxy/tautological MC loops with genuine actual-estimator `N_MC = 600` loops, upgrading GR TOV to enthalpy `DOP853`, cleaning `Murthy+ 2010` (`FUV > 0`), and removing all hardcoded status literals will close `N3-G1, G6, G7, G9` cleanly.
- **Evidence:** `g_norm_rel_err = 1.64e-14`, E-conservation `9.99e-15`, all 5 actual-estimator `N_MC = 600` coverages inside `[92.0%, 98.0%]`, clean `Murthy+ 2010` Welch `t = -6.4165` (`p = 2.748e-10`), `ALL_PRE_AUDITS_PASS = True`.
- **Judgment Update:** All technical, statistical, precision, and hygiene defects in `seat-2` identified by `N3-6` are closed with zero hardcoded flags and zero transcription drift.
- **Next Action / Earliest Open Bottleneck:** Hand off `seat-2/wave2d_*` to Seat `N3-5` for `< 1e-6` clean-room verification (including chord-integrated Gaia `S1` & `S1-Adv6A` + `FS22`), then re-audit with Seat `N3-6` to confirm `10 / 10 STRICT BINARY PASS` before final Codex dossier assembly.

---

## 7. Cryptographic Receipts (64-Hex SHA-256)

- `seat-2/wave2d_reconciled.py`: `da3708f3167185aa78dd77f3c6233ea3706bd913f48f31860d4891d07f1d481a`
- `seat-2/wave2d_common_spec.json`: `3b852d6bd6f7d6468b4d2a0c3e1cd48378625d97c1e7b71f7840582d83362e72`
- `seat-2/wave2d_common_spec_arrays.npz`: `81dc578d70cd6bcff56bdf18f397365a69933b718efee7a0b66dda99e9dd880f`
- `seat-2/wave2d_reconciled_results.json`: `ce9c8ae559f320351d43b80db65ec1aa4339b8dcecb2c719150ea406a07be28c`
- `seat-2/wave2d_reconciled_report.md`: verified via `Get-FileHash` immediately after write.
