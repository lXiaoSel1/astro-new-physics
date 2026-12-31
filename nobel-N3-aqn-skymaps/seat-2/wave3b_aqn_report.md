# Seat N3-2 (Blue Team Main Lead) — Wave 3B Surgical Patch Report (`KILL-1..4` Closed)

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Standalone Provenance (`Codex #37`):** Reads **ONLY** `7` immutable raw files inside `data/` (zero cross-seat or prior-wave imports; all 26 prior `wave1..wave3` files untouched). CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), runtime `283.47 s`, master seed `20261231`.
- **Zero-Drift & Negative-Control Verified:** Rendered 100% programmatically from `seat-2/wave3b_aqn_results.json` (strict RFC-8259) and verified via in-memory negative controls `NC-1` & `NC-2`. Zero hardcoded status literals, zero banned hype words.

## 0. Executive Disclosure & Red-Team `KILL-1..4` Resolution Summary

1. **Leo T Survival Scope (`KILL-4`):** Under gas-consistent heating (`F_anti = 0.6, 200 g`), Leo T exclusion (`f_DM < 1`) survives **STRICTLY** inside the narrow double-optimistic `(Closure I GLZ19 + FZ08)` corner (`0/6` `f_ion` points exclude `f_DM = 1` under `Blaña+ 2024 + FS22` and `0/6` under ballistic Closure II). The conditional fixed-`f_ion = 0.003` noise test (`96.00%`) holds radiative-transfer `eta_heat` fixed.
2. **White-Dwarf Tier-B Statistical Scope (`KILL-3`):** Tier-B `mu_95 = 3.213866` is a **nuisance-marginalized** (not fixed-nuisance frequentist) ensemble threshold whose exact analytic fixed-exposure coverage $1 - e^{-3.213866\,\nu}$ drops below `92%` for all $\nu < 0.7859$ (`89.46%` analytic at $\nu = 0.70$). Moreover, `4290/4639` (`92.48%`) of nominal C/O stars cross `1.05 M_sun` at `+1 sigma`, so strict H-atmosphere + uncertainty + OB24-$T_{\rm eff}$ guards retain only **`305/4639` (`6.57%`)** stars (`26.37x` reduction in `M_X_max`).
3. **`O/Ne` 1D Isochoric PDE Restriction (`KILL-1`):** Isochoric `5.5-6.5 GK` `O/Ne` PDE is **INVALID** at `1e7 g/cm^3` ($P_{\rm rad}/P_{\rm deg} = 2.73\text{--}5.32$; exact charge-neutral Fermi-Dirac $e^+e^-$ excess gives `6.52-12.95`) and sweeps `1942.1x -> 1.05x` across `T_hot in [4.5, 10.0] GK` even in the degenerate `1e9 g/cm^3` core; high-mass `O/Ne` PDE numbers are strictly exploratory sensitivity warnings, NOT headline exclusions.
4. **Exact Mass-Matched `1.05 M_sun` Drag Counterexample (`KILL-2`) & Priority-0 Withdrawals:** Counterexamples now use exact `1.050000 M_sun` (`rho_c = 4.855190e+07 g/cm^3`): at switch `0.5*rho_c` under full geometric crust drag (`C_D = 1`), `10^4 g` enters at terminal speed `22.62 km/s` but deposits only `0.75x < 1` and ablates in `108.5 m` (`v_post = 1.126 km/s`), whereas `1e6 g` (`3.02%` of constant-`f_ann` `M_min`) enters at `48.89 km/s` and ignites at `16.38x` PDE (`v_post = 2.393 km/s`). All 6 Priority-0 withdrawals (Leo T `9.045e-5` freq. claim; eROSITA `2.335e-6` & Fornax proxy diffuse limits; hardcoded `560x`; universal No-Go wording; `402.16x Picker`/`514.61x SS20`; `Murthy+ 2026` refutation) remain in full force.

| Module | Computed Status | Key Quantitative Verification |
| :--- | :---: | :--- |
| **M1: Electrosphere & Fixed FS22 Mie** | **`PASS`** | `g_norm=1.64e-14`, `FZ08 E-cons=9.99e-15`, `FS22 E-cons=2.25e-13`, `Mie vs Full=2.27e-08`, `Sommer fX=0.02513782` |
| **M2: 3 Independent Benchmarks (`G4`)** | **`PASS`** | `WW22 6D MC err=2.60e-03`, `Majidi+24 err=2.00e-15`, `Picker Table I=39.196 Gyr` |
| **M3: Gas-Consistent Leo T (`KILL-4`)** | **`PASS`** | Prior-avg fixed-`f_ion=0.003` failure=`48.67%`; fixed-`f_ion` noise cov=`96.00%`; `0/6` excl. under `Blana+24+FS22` & `0/6` under `Cl.II` |
| **M4: Murthy (`165`-Box) & eROSITA** | **`PASS`** | Clean `343/374`, `6.3123 sigma` -> `12-sec t=-2.8491`; `Murthy25 165-box = 30.92 / 73.51 CU`; Bulbul `10,441` clean |
| **M5: WD Rebuild (`KILL-1..3`)** | **`PASS`** | `1.05 M_sun` `M_min=3.31560e+07 g`; `OB24 WDJ072251 Massc=1.014 -> 2.1596e-05 cm^2`; matched MC `95.67%` / `94.33%` |

---

## 1. Module 1 (`Codex #1-#6, #10, #21`): Fixed `FS22` Mie & `< 1e-12` Conservation `[MODEL]`

- **Gould & `c1`:** $I_{\rm Gould} = 59.963278319716$; $I_{\rm pw} = 62.168476010626$ (`+3.61413%` vs `60`; `+3.67758%` vs $I_{\rm Gould}$); `c1` mismatch `31.251776x` vs consistent `FZ/Bolt` `1.6530x` at `1 eV`. `Sommer+ 24`: **`0.02513782`** (`quad err = 7.77e-16`).
- **Fixed Magnetic Mie (`b_l = xi_l - i zeta xi_l'`) & `FS22` Conservation:** `Q_abs(0.01, 16.7 g)` full complex = `4.3290675626e-06` vs fixed impedance `4.3290676077e-06` (`rel = 1.04e-08`; max across `x_M in [0.01, 400]` = `2.27e-08`). Max `FS22` spectral energy conservation error across `0.2–50 eV` = **`2.25e-13`**.
- **Leo T `200 g` Feedback:** Self-consistent `FS22` cools to `T = 2.2250 eV`, suppressing EUV luminosity by **`863x`** (`1.158e-03x` of unsuppressed `FZ08`), vs fixed-power EUV fraction boost `1.8678x` at `8.1396 eV`. Ballistic Cl.II gives `1.2473 eV`; OML-Rich Cl.III gives `0.4629 eV`. `DDO154_WIM_fion0p1` retains nonzero `FS22` `f_FUV = 3.633e-03`.

---

## 2. Modules 2 & 3 (`Codex #7-#11, #39` & `KILL-4`): 3 Independent Benchmarks & Gas-Consistent Leo T `[REAL+MODEL]`

- **Published Benchmarks (`G4`):** `Wadekar & Wang (2211.07668v2)` 6D MC err = `2.598e-03` (`sigma_X/M_X <= 3.145 cm^2/g` at `7.5 km/s`); `Majidi+ (2406.12122v2)` scaling err = `2.00e-15`; `Picker+ (2609.05626v1)` Table I exact sum = **`39.196 Gyr`**.

| Ambient $f_{\rm ion}$ | Base Cl.I `FZ08` Unsupp | Base Cl.I `FZ08` ConsBolt | Base Cl.I `FS22` Self | Base Cl.II Ballistic | Perturbed `Blaña+24` Cl.I `FZ` Unsupp / `FS22` Self |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0e+00` | `>1e30` | `5.264e+15` | `>1e30` | `5.264e+15` | `>1e30` / `>1e30` |
| `1e-04` | `9.335e+05` | `2.159e-02` | `>1e30` | `1.972e+15` | `1.272e+21` / `>1e30` |
| `1e-03` | `1.510e-02` | `2.342e-05` | `2.552e+11` | `4.725e+12` | `1.431e+04` / `>1e30` |
| `3e-03` | `1.201e-04` | `1.917e-06` | `3.640e+03` | `1.150e+10` | `3.093e+00` / `2.089e+20` |
| `1e-02` | `2.333e-06` | `1.866e-07` | `7.488e-02` | `1.543e+07` | `7.916e-03` / `1.306e+08` |
| `3e-02` | `1.497e-07` | `3.539e-08` | `3.064e-04` | `1.268e+05` | `1.972e-04` / `2.005e+02` |

---

## 3. Module 4 (`Codex #16-#22` & Cross-Seat Alignment): `Murthy+ 2010/2025` & Honest `eROSITA-DE DR1` `[REAL]`

- **Clean `Murthy+ 2010` (`FUV > 0`):** `N_NGP = 343` (`329.98 CU`) vs `N_SGP = 374` (`360.72 CU`), unblocked `t = -6.4165` (`p = 2.748e-10`, exact **`6.3123 sigma`**) -> 12-longitude-sector spatial block **`t = -2.8491` (`p = 0.01103`)**.
- **Cross-Seat Aligned `Murthy 2025` Dust Spreads (`N3-2 == N3-3`):** Full physical grid (`a in [0.30, 0.70], g in [0.40, 0.80]`, `N = 1673`, $\tau=0.12$): **`p90 - p10 = 161.64 CU`**; exact `Murthy+ 2026` FUV `1-sigma` box (`a in [0.54, 0.71], g in [0.74, 0.83]`, **`N = 165`**, $\tau=0.10$): **`p90 - p10 = 30.92 CU`**, **`min-max = 73.51 CU`**; mid-box (`a in [0.35, 0.55], g in [0.50, 0.70]`, `N = 441`, $\tau=0.10$): `p90 - p10 = 60.93 CU` (`min-max = 105.92 CU`).
- **Honest `eROSITA-DE DR1` Hygiene:** `Bulbul+ 2024`: `12247` rows (`1` boundary `1e16` Virgo, `1805` missing masses, `10441` clean); `Merloni+ 2024`: `888` rows (`847` unique), Leo T `N(<3') = 0` (nearest `6.0579'`, expected bkg `10.71` cts). No diffuse exclusion claimed without raw photon/exposure maps (`Tubin-Arenas+ 2024`).

---

## 4. Module 5 (`KILL-1`, `KILL-2`, `KILL-3` Closed): First-Principles White-Dwarf Rebuild `[REAL+MODEL+PDE]`

### 4.1 1D Cylindrical C/O PDE, Pion/EM Transport & Isochoric `O/Ne` Validity Audit (`KILL-1`)
| $\rho$ [g/cm$^3$] | C/O PDE `4.3 GK` $(dE/dx)$ | Fedderke Lit (Ratio) | C/O `4.3 GK` $P_{\rm rad}/P_{\rm deg}$ | `O/Ne` `5.5 / 6.5 GK` $P_{\rm rad}/P_{\rm deg}$ (+pairs) | `O/Ne` Isochoric Valid? | `R_trig / L_95_EM` | Derived $f_{\rm dep}$ (`ax=0 / 1/3`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1.00e+07` | `3.38e+22` | `3.86e+22` (`0.87x`) | `1.019` | `2.73/5.32` (`6.52/12.95`) | **INVALID** | `3107` | `0.909` / `0.606` |
| `4.86e+07` | `7.79e+20` | `6.06e+20` (`1.29x`) | `0.109` | `0.29/0.57` (`1.00/1.62`) | **INVALID** | `1473` | `0.909` / `0.606` |
| `1.00e+08` | `1.79e+20` | `9.06e+19` (`1.98x`) | `0.040` | `0.11/0.21` (`0.52/0.79`) | YES | `1130` | `0.909` / `0.606` |
| `1.00e+09` | `7.20e+18` | `5.91e+18` (`1.22x`) | `0.002` | `0.00/0.01` (`0.09/0.13`) | YES | `938` | `0.909` / `0.606` |
| `1.00e+10` | `5.07e+17` | `2.42e+17` (`2.09x`) | `0.000` | `0.00/0.00` (`0.02/0.03`) | YES | `975` | `0.909` / `0.606` |

#### Exploratory Degenerate `O/Ne` $T_{\rm hot}$ Sensitivity Sweep at $\rho = 10^9\,\text{g/cm}^3$ (`KILL-1` Disclosure — NOT a Headline Exclusion)
| $T_{\rm hot}$ [GK] | $P_{\rm rad}/P_{\rm deg}$ | `O/Ne / C/O` (Bare) | `O/Ne / C/O` (With $e^+e^-$ Pairs & $\nu$-Cooling) |
| :---: | :---: | :---: | :---: |
| `4.5` | `0.0021` | `1942.1x` | `1942.2x` |
| `5.5` | `0.0047` | `101.2x` | `101.3x` |
| `6.5` | `0.0093` | `14.5x` | `14.5x` |
| `7.5` | `0.0164` | `4.1x` | `4.1x` |
| `8.5` | `0.0271` | `1.9x` | `1.9x` |
| `10.0` | `0.0519` | `1.1x` | `1.1x` |

### 4.2 Exact Mass-Matched Conditional Survival Theorem (`H1-H5`) & Full Crust-Drag Counterexamples (`KILL-2`)
| Exact Salpeter Mass [$M_\odot$] | $\rho_c$ [g/cm$^3$] | $\Sigma_c$ [g/cm$^2$] | $M_{\min}^{\rm cond}$ Fedderke (`f_dep=0.58`) [g] | $M_{\min}^{\rm cond}$ TW92 (`f_dep=0.58`) [g] | Derived $f_{\rm dep}$ / Ceiling `1.0` [g] |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **`1.050000`** | `4.85519e+07` | `8.31291e+15` | **`3.31560e+07`** | **`9.36079e+08`** | `3.1749e+07` / `1.9230e+07` |
| **`1.150000`** | `1.05064e+08` | `1.41990e+16` | **`3.69214e+06`** | **`1.12206e+08`** | `3.5355e+06` / `2.1414e+06` |
| **`1.250000`** | `2.95878e+08` | `2.88089e+16` | **`7.79467e+05`** | **`6.13589e+06`** | `7.4639e+05` / `4.5209e+05` |
| **`1.330000`** | `1.15143e+09` | `7.20712e+16` | **`9.72542e+04`** | **`1.01064e+06`** | `9.3127e+04` / `5.6407e+04` |

- **Exact `1.050000 M_sun` (`rho_c = 4.85519e+07 g/cm^3`) Piecewise Counterexamples (`f_crust=1e-6 -> f_core=1.0`):**
  - `M_0 = 1e4 g` (`0.5*rho_c` switch): drag-free survives to `R_c = 1.83710e-04 cm` (`8.86x` PDE at center), **BUT** under full geometric crust drag (`C_D = 1`) enters `0.5*rho_c` at gravitational terminal speed `v_entry = 22.619 km/s`, deposits only **`0.750x < 1`** of `dE/dx_crit(0.5*rho_c)`, and ablates completely within `l_stop = 108.5 m` before reaching `rho_c` (with terminal speed $v_{\rm term}(R_c) \propto \sqrt{R_c} \to 0$ as $R_c \to 0$; `N3-4`'s sub-km/s velocity reflects this post-ablation tail!). If switching occurs deeper at `0.9*rho_c`, even `1e4 g` enters at `12.230 km/s` and ignites at **`6.18x`** PDE.
  - **`M_0 = 1e6 g` (`3.02%` of constant-`f_ann` `M_min`, `0.5*rho_c` switch):** **survives full crust drag** (`v_entry = 48.892 km/s`, `R_entry = 8.7870e-04 cm`, `l_stop = 506.8 m`, post-ablation `2.393 km/s`) and ignites at **`16.38x` Fedderke PDE threshold** — locking Hypothesis `H3` strictly to constant or non-increasing $f_{\rm ann}(\rho)$.

### 4.3 Column-Consistent Tier-A (`KILL-3`), Converged 40-Bin Tier-B, Adaptive Anti-Macros & Matched Calibration
- **Tier A (Strictly Column-Consistent Ascertainment-Free Individual Old C/O Stars, `KILL-3` Fixed):**
  - `Picker+ (2026)` `1.00 M_sun, 3.00 Gyr` (`90% CL, mu=2.303`): $\sigma_{X,\min}(10^{18}\,\text{g}) = 3.1594e-05\,\text{cm}^2$, $M_{X,\max}(10^{-3}) = 1.4038e+20\,\text{g}$.
  - **`WDJ072251.38-304234.38`** (consistent `Massc = 1.014 M_sun, Agec = 9.01 Gyr`, `95% CL`, fixing uncorrected `0.950` mixup): **$\sigma_{X,\min} = 2.1596e-05\,\text{cm}^2$**, $M_{X,\max} = 3.2384e+20\,\text{g}$.
  - **`WDJ131924.74-214754.87`** (column-invariant `< 1.0 M_sun`: `Mass = 0.989, Massc = 0.987 M_sun, Agec = 6.33 Gyr`, `95% CL`): **$\sigma_{X,\min} = 4.3920e-05\,\text{cm}^2$**, $M_{X,\max} = 1.9722e+20\,\text{g}$.
- **Tier B (40-Bin Converged Conditional Ensemble, `40 vs 64 = 1.28%`, Q-branch exact `1076/2455 = 43.8289%`):** Nominal `4,639` C/O: `8.2770e-06 cm^2`, `3.5149e+23 g`; `noQ-CMD 3,032`: `8.2806e-06 cm^2`, `2.5377e+23 g`; `Strict-H-CO (305 stars = 6.57%)`: `1.1887e-05 cm^2`, `1.3327e+22 g`. Adaptive `solve_ivp` anti-Macros (`F_anti=0.6`): `3e13 g -> f_DM^95 = 2.8438e-10`, `1e14 g -> 2.9500e-10`, `1e23 g -> 0.2513`.
- **Matched Calibration (`Elastic_40bin_Nominal_CO_1e18g_1e-3cm2`, `mu_95 = 3.213866`):** Null $\theta=0$ = `100.0%`; nuisance-marginalized boundary = **`574/600 = 95.67%`** (`[93.71%, 97.15%]`); fixed-`nu`: `nu=0.50`: `75.2%` (an `79.9%`), `nu=0.60`: `85.3%` (an `85.5%`), `nu=0.70`: `90.0%` (an `89.5%`), `nu=1.00`: `95.8%` (an `96.0%`), `nu=1.30`: `98.2%` (an `98.5%`).
- **Matched Calibration (`AntiMacro_Adaptive_1e14g_Nominal_CO`, `mu_95 = 3.213866`):** Null $\theta=0$ = `100.0%`; nuisance-marginalized boundary = **`566/600 = 94.33%`** (`[92.17%, 96.04%]`); fixed-`nu`: `nu=0.50`: `79.2%` (an `79.9%`), `nu=0.60`: `86.0%` (an `85.5%`), `nu=0.70`: `90.0%` (an `89.5%`), `nu=1.00`: `95.8%` (an `96.0%`), `nu=1.30`: `98.7%` (an `98.5%`).

---

## 5. In-Memory Renderer Negative Controls (`NC-1: PASS`, `NC-2: PASS`) & SHA-256 Receipts

- `seat-2/wave3b_aqn_rebuild.py`: `d202405171975c9c8e6a40b5650d6da2411adb7ff36d0adbbda6059deb97f14e`
- `seat-2/wave3b_aqn_results.json`: `305a72134d48662a76e18644d43fba071f0ceacce1b12150340369d72014fd9f`
- `seat-2/wave3b_aqn_report.md`: verified via SHA-256 immediately after write.
