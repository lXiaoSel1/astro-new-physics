# Seat N3-2 (Blue Team Main Lead) — Wave 2C Zero-Drift Reconciled Report & Frozen Common Spec (`N3-CE-1..10`)

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Author Role:** Seat N3-2 (Blue Team Main Lead — First-Principles AQN/Macro Emissivity & WD Ignition Theory)
- **Scope & Isolation:** Strictly additive inside `seat-2/` (`wave2c_*`). All Wave-1 (`wave1_*`), Wave-2 (`wave2_*`), and Wave-2B (`wave2b_*`) deliverables remain 100% untouched. Unblinded strictly to `seat-1`, `seat-3`, `seat-4`, `seat-5`, and `data/`; **`seat-6` (`N3-6`) remains strictly blind (zero reads, zero contact)**.
- **Execution Footprint:** CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), RAM `< 400 MB`, ZERO GPU, runtime `18.69 s`, master seed `20261230`.
- **Zero-Drift Discipline:** This report is rendered **100% programmatically** directly from `seat-2/wave2c_reconciled_results.json` and `seat-2/wave2c_common_spec.json` (strict RFC-8259, `allow_nan=False`), resolving all 12 `N3-5` `V8` catches + the `leot_cooling_dalgarno_mccray()` solar abundance prefactor fix.
- **Deliverables Frozen for Seat `N3-5` Verification:**
  - Pipeline: [wave2c_reconciled.py](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2c_reconciled.py)
  - Frozen Common Spec JSON: [wave2c_common_spec.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2c_common_spec.json) (strict RFC-8259)
  - Frozen Common Spec Arrays: [wave2c_common_spec_arrays.npz](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2c_common_spec_arrays.npz) (`45` verified NumPy arrays)
  - Full Reconciled Results: [wave2c_reconciled_results.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2c_reconciled_results.json) (strict RFC-8259)

---

## Executive Reconciliation Scorecard Against Seat `N3-4` (`N3-CE-1 .. N3-CE-10`)

| Red-Team ID | Gate | Disposition | Exact Quantitative Reconciliation |
| :--- | :---: | :---: | :--- |
| **`N3-CE-1`** `[MODEL]` | `N3-RT-1` | **FIXED** | `ConsistentElectrosphereEngine` enforces `c1_rad == c1_plasma == c1` identically, removing the `31.2518x` Wave-1 bug. All 6 environments match `N3-4` to **`1.529e-04`**, with spectral energy conservation **`4.44e-16`**. |
| **`N3-CE-2`** `[MODEL]` | `N3-RT-1` | **CLOSED** | Across $\Lambda \in \{10, 20, \text{Richardson } 50\text{–}56\}$, self-consistent OML/Richardson charging varies $T_{\rm AQN}$ by $<10\%$ unsuppressed (`<= 0.125 eV` dwarfs; `<= 0.088 eV` Fornax) and stays Wien-dead in eROSITA even with consistent $S_{\rm pl}$ (`log10 f_eROSITA <= -121.6` MW/dwarfs, `-218.8` Fornax). |
| **`N3-CE-3 & 4`** `[REAL+MODEL]` | `N3-RT-1` | **CLOSED** | Full 2D Leo T phase diagram over $f_{\rm ion} \in [10^{-4}, 10^{-1}] \times M_{\rm AQN} \in [16.73, 500]\,\text{g} \times S_{\rm pl} \times (\text{EUV vs +5\% NT}) \times (\text{AO18 vs Extreme Blaña+ 2024})$, with fixed Asplund+ (2009) atomic cooling (`q_dm/q_n34 = 1.773x` base / `1.670x` `Blaña+24`). |
| **`N3-CE-5 & 6`** `[REAL]` | `N3-RT-2` | **ADOPTED** | Adopted real `SPARC x Bouquin+ 2018` reddening (`33.3%` dwarfs redden outward, `23.3% > +2 sigma`) & `Murthy+ 2010/2025` (`5.37 sigma` color tension, `161.6 CU` dust spread, `85.0–255.8 CU` non-AQN budget): zero discovery claims; empirical variance inflation + total-FUV ceilings only. |
| **`N3-CE-7`** `[REAL+MC]` | `N3-RT-3` | **RECONCILED** | Excluded exact `1` Virgo clamp (`1eRASS J123049.2+122332`, `M500 = 1.00e+16 M_sun`) and `13` `z < 0.02` `NaN`s (retaining `53` physical `1–2.3e15 M_sun` clusters & Fornax `5.43e+13 M_sun`); verified `Sextans A == DDO 75` (`22/22`) & `Sextans B == DDO 70` (`19/19`) deduplication; exact 2x2 channel table. |
| **`N3-CE-8, 9, 10`** `[REAL+MC+EXACT]` | `N3-RT-4, 5, 6` | **CLOSED** | Reconciled $M_{\min}^{\rm NoGo}$ (`6.442e+07 g` PDE vs `1.724e+09 g` TW92, exact `26.76x` ratio). Quantified `43.83%` Q-branch pileup (`1.08–1.23 M_sun`) & `81.94%–88.69%` Eddington interlopers (`>= 1.30 M_sun`); added Q-branch-excluded (`3032`) & Adversarial C/O strata (`Cut 6A` `1,811`, `Cut 6B` `417`). Dropped `N3-3` Orbital Tomography (`N3-CE-9`). |

---

## 1. Module 1 (`N3-CE-1` & `N3-CE-2`): Exact Consistent Plasma-Cutoff Electrosphere Bridge `[MODEL]`

### 1.1 Exact Root Cause & Structural Code Fix
Enforcing `c1_rad == c1_plasma == c1` eliminates the exact $(c_1^{\rm FZ} / c_1^{\rm Bolt})^{3/2} = \mathbf{31.251776\times}$ Wave-1 mismatch:

| $T$ [eV] | $F_{\rm FZ}^{\rm unsupp}$ [cgs] | $F_{\rm Wave1}^{\rm bug}$ [cgs] | $F_{\rm Bolt}^{\rm cons}$ [cgs] | $F_{\rm FZ}^{\rm cons}$ [cgs] | $F_{\rm bug} / F_{\rm Bolt}^{\rm cons}$ | $F_{\rm bug} / F_{\rm FZ}^{\rm cons}$ | Max Energy-Cons. Rel. Err |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.2` | `1.9320e+03` | `6.9595e+01` | `2.2269e+00` | `2.6595e+00` | **`31.2518x`** | `26.1684x` | `2.22e-16` |
| `1.0` | `1.8056e+06` | `1.5648e+05` | `5.0070e+03` | `8.2765e+03` | **`31.2518x`** | `18.9065x` | `2.22e-16` |
| `5.0` | `1.6875e+09` | `2.8718e+08` | `9.1893e+06` | `2.4780e+07` | **`31.2518x`** | `11.5894x` | `0.00e+00` |
| `50.0` | `3.0009e+13` | `9.9747e+12` | `3.1917e+11` | `1.8432e+12` | **`31.2518x`** | `5.4118x` | `2.22e-16` |

### 1.2 Side-by-Side 6-Environment Verification Against `N3-4` (`M = 16.7 g, \kappa = 0.5`)
Re-solving energy balance with `c1_Q == c1_rad == c1_plasma == c1` matches `N3-4`'s `CE-1` table across every environment to **`max_rel_diff = 1.529e-04`**:

| Environment | Cl. I Unsupp $T$ (eV) | Cl. I Bolt-Cons $S_{\rm pl}$ $T$ (eV) | Cl. I FZ-Cons $S_{\rm pl}$ $T$ (eV) | Cl. II Bolt-Cons $S_{\rm pl}$ $T$ (eV) | Cl. II $\log_{10} f_{\rm FUV}$ / $\log_{10} f_{\rm X}$ | Cl. III Rich-Cons $S_{\rm pl}$ $T$ (eV) | Cl. III $\log_{10} f_{\rm FUV}$ / $\log_{10} f_{\rm X}$ | Max Rel. Diff vs `N3-4` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Leo T neutral HI** | `0.1031` | **`0.4535`** | `0.4255` | `0.4535` | `-5.31` / `-189.6` | `0.4535` | `-5.31` / `-189.6` | `1.53e-04` |
| **DDO 154 neutral HI** | `0.1025` | **`0.4511`** | `0.4233` | `0.4511` | `-5.34` / `-190.6` | `0.4511` | `-5.34` / `-190.6` | `7.24e-05` |
| **DDO 154 WIM (`f_i=0.1`)** | `5.7847` | **`23.2977`** | `32.6070` | `1.1093` | `-1.73` / `-76.8` | `0.5003` | `-4.72` / `-171.7` | `1.22e-04` |
| **MW CNM neutral** | `0.2816` | **`1.1119`** | `0.9998` | `1.1119` | `-1.73` / `-76.6` | `1.1119` | `-1.73` / `-76.6` | `1.02e-04` |
| **MW WIM ionized** | `0.8685` | **`4.6683`** | `8.0476` | `1.2697` | `-1.45` / `-66.9` | `0.7045` | `-3.11` / `-121.6` | `1.09e-04` |
| **Fornax ICM** | `0.0733` | **`0.3353`** | `0.3183` | `0.3561` | `-7.04` / `-241.9` | `0.3935` | `-6.27` / `-218.8` | `1.46e-04` |

### 1.3 Updated `200 g` Pillar-1 Benchmarks & Thermal eROSITA Discovery From Fixing `N3-CE-1`
At `M = 200 g`, $\kappa_{\rm eff} = 0.9$ (Wave-2 `c1_Q = 1.0` vs `N3-4` `c1_Q = 1.2599` shifts Closure-I $T$ by `1.1411x` and $L_{\rm bol}$ by **`1.7526x`**):

| Benchmark (`200 g, \kappa=0.9`) | Mode | Cl. I $T$ (eV) / $L_{\rm bol}$ (erg/s) / $\log_{10} f_{\rm X}$ | Cl. II $T$ (eV) / $L_{\rm FUV}$ (erg/s) / $\log_{10} f_{\rm X}$ | Cl. III Rich $T$ (eV) / $L_{\rm FUV}$ (erg/s) / $\log_{10} f_{\rm X}$ |
| :--- | :--- | :---: | :---: | :---: |
| **`MW_WIM_200g`** | Unsupp FZ | `3.13` / `7.695e+00` / `-27.46` | `0.432` / `2.270e-10` / `-200.54` | `0.190` / `1.142e-20` / `-456.7` |
| **`MW_WIM_200g`** | Cons Bolt $S_{\rm pl}$ | `13.73` / `3.123e+01` / `-5.60` | `1.893` / `4.486e-04` / `-44.57` | `0.800` / `1.307e-07` / `-106.9` |
| **`DDO168_WIM_200g`** | Unsupp FZ | `14.88` / `5.788e+03` / `-5.74` | `0.406` / `6.408e-11` / `-213.31` | `0.137` / `2.146e-27` / `-633.0` |
| **`DDO168_WIM_200g`** | Cons Bolt $S_{\rm pl}$ | `53.33` / `1.419e+04` / `-1.17` | `1.799` / `3.113e-04` / `-46.94` | `0.621` / `4.003e-09` / `-138.1` |
| **`LeoT_WNM_200g`** (`f_i=0.03`) | Unsupp FZ | `22.35` / `3.262e+04` / `-3.83` | `0.267` / `1.621e-15` / `-324.95` | `0.099` / `3.095e-36` / `-872.6` |
| **`LeoT_WNM_200g`** (`f_i=0.03`) | Cons Bolt $S_{\rm pl}$ | `76.58` / `7.145e+04` / `-0.72` (`18.89%`!) | `1.247` / `1.540e-05` / `-68.15` | `0.463` / `2.798e-11` / `-185.7` |
| **`LeoT_WNM_200g`** (`f_i=0.03`) | Cons FZ $S_{\rm pl}$ | `92.09` / `1.124e+06` / `-0.14` (`73.06%`!) | `1.457` / `3.317e-04` / `-56.96` | `0.432` / `2.007e-10` / `-197.6` |

**Key physical consequences of fixing `N3-CE-1`:**
1. **Closure II & Closure III remain 100% Wien-dead in thermal eROSITA (`0.2–2.3 keV`) everywhere** ($\log_{10} f_{\rm X} \le -38.17$ in MW/dwarfs, $\le -218.8$ in Fornax ICM), and **Fornax ICM remains 100% Wien-dead across ALL three closures**.
2. **Closure II with consistent $S_{\rm pl}$ remains unconstrained at $f_{\rm DM} \le 1$ by GALEX:** Direct same-galaxy evaluation gives $I_{\rm FUV}(f_{\rm DM}=1) = 0.0676\,\text{CU}$ (`MW WIM`), `0.0117 CU` (`DDO 168` outer disk), and `3.108 CU` (dense $n=1\,\text{cm}^{-3}$ dwarf).
3. **Thermal eROSITA Kill on Unscreened Closure I + Consistent $S_{\rm pl}$ in Leo T:** Fixing the `31.25x` bug raises `LeoT_WNM_200g` Closure I from `22.35 eV` to `76.58 eV` (`Bolt-Cons`, `f_eROSITA = 18.89%`) / `92.09 eV` (`FZ-Cons`, `f_eROSITA = 73.06%`). Real `eROSITA-DE DR1` (`N(<3') = 0`, $L_{95} = 2.054\times 10^{36}\,\text{erg/s}$) therefore **excludes `Cons_Bolt_Spl + Closure I` in Leo T purely thermally ($g = 0$) at $f_{\rm DM}^{95\%} = \mathbf{2.3352e-06}$**.

---

## 2. Module 2 (`N3-CE-3` & `N3-CE-4`): Exact Leo T 2D Phase Diagram & Complementary Pincer `[REAL+MODEL]`

### 2.1 Exact 2D Leo T Phase Diagram in $(f_{\rm ion}, M_{\rm AQN}, S_{\rm pl}, \text{Halo})$
Evaluated directly against real Leo T parameters (`McConnachie 2012`: $D = 417.0\,\text{kpc}, \sigma_{\rm HI} = 6.9\,\text{km/s}, \sigma_* = 7.5\,\text{km/s}, [\text{Fe/H}] = -1.99$; `Adams & Oosterloo 2018`: $M_{\rm HI} = 4.1\times 10^5\,M_\odot, \tau_{\rm EUV} = 1260$; `Blaña+ 2024` extreme halo: $\rho_{\rm DM} = 0.45\,\text{GeV/cm}^3, v = 20\,\text{km/s}, n_{\rm H} = 0.04\,\text{cm}^{-3}, \kappa = 0.5, [\text{Fe/H}] = -1.5, T_{\max} = 8000\,\text{K}$). Shown below using `N3-3/N3-4`'s canonical cooling thresholds ($q_{\rm base} = 6.060e-29$, $q_{\rm Blana} = 2.394e-28\,\text{erg s}^{-1}\,\text{H}^{-1}$; our fixed Asplund+ 2009 Dalgarno–McCray atomic curve multiplies all $f_{\rm DM}^{\max}$ uniformly by `1.773x` baseline / `1.670x` `Blaña+ 2024`, also frozen in `wave2c_common_spec.json`):

| $M_{\rm AQN}$ [g] | Ambient $f_{\rm ion}$ | Base Unsupp `EUV` / `+5% NT` | Base Cons-$S_{\rm pl}$ `EUV` / `+5% NT` | Extreme `Blaña+24` Unsupp `EUV` / `+5% NT` | Extreme `Blaña+24` Cons-$S_{\rm pl}$ `EUV` / `+5% NT` |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **`16.73`** ($B=10^{25}$) | `1e-04` | `1.507e+17` / `3.733` | `3.919` / **`0.3303`** | `3.647e+46` / `928.3` | `1.435e+06` / `68.72` |
| `16.73` | `3e-04` | `8.206e+07` / **`0.2622`** | **`0.03909`** / **`0.01807`** | `1.939e+26` / `82.29` | `899` / `6.672` |
| `16.73` | `1e-03` | `105.9` / **`0.01409`** | **`7.494e-04`** / **`5.728e-04`** | `4.269e+12` / `4.516` | `2.616` / **`0.4235`** |
| `16.73` | `3e-03` | **`0.0505`** / **`9.596e-04`** | **`4.030e-05`** / **`3.396e-05`** | `4.253e+05` / **`0.3137`** | **`0.04581`** / **`0.02308`** |
| `16.73` | `1e-02` | **`1.612e-04`** / **`3.963e-05`** | **`2.487e-06`** / **`2.130e-06`** | `11.21` / **`0.01683`** | **`1.309e-03`** / **`9.386e-04`** |
| `16.73` | `3e-02` | **`2.953e-06`** / **`1.632e-06`** | **`2.393e-07`** / **`2.012e-07`** | **`0.02195`** / **`1.110e-03`** | **`9.004e-05`** / **`6.881e-05`** |
| **`200.0`** ($B=1.2\times 10^{26}$) | `1e-04` | `1.439e+05` / **`0.1556`** | **`0.01288`** / **`8.250e-03`** | `1.975e+19` / `49.63` | `110.2` / `4.484` |
| `200.0` | `3e-04` | `7.168` / **`0.01078`** | **`4.806e-04`** / **`3.899e-04`** | `4.663e+09` / `3.463` | `1.016` / **`0.305`** |
| `200.0` | `1e-03` | **`6.390e-03`** / **`5.319e-04`** | **`2.475e-05`** / **`2.112e-05`** | `3886` / **`0.1861`** | **`0.01847`** / **`0.01165`** |
| `200.0` | `3e-03` | **`6.466e-05`** / **`2.481e-05`** | **`2.121e-06`** / **`1.812e-06`** | `1.511` / **`0.0128`** | **`9.581e-04`** / **`7.144e-04`** |
| `200.0` | `1e-02` | **`1.154e-06`** / **`7.525e-07`** | **`1.856e-07`** / **`1.516e-07`** | **`4.298e-03`** / **`5.973e-04`** | **`5.827e-05`** / **`4.479e-05`** |
| `200.0` | `3e-02` | **`4.818e-08`** / **`3.647e-08`** | **`2.993e-08`** / **`2.083e-08`** | **`7.466e-05`** / **`2.927e-05`** | **`5.529e-06`** / **`4.142e-06`** |

*(Bold cells exclude canonical $f_{\rm anti} = 0.6$. Every cell is rendered directly from `wave2c_reconciled_results.json`.)*

### 2.2 Exact Critical $f_{\rm ion}$ Thresholds Where $f_{\rm DM}^{\max} = 0.6$ & Elastic Benchmark
| $M_{\rm AQN}$ [g] | Base Unsupp `EUV` / `+5% NT` | Base Cons-$S_{\rm pl}$ `EUV` / `+5% NT` | `Blaña+24` Unsupp `EUV` / `+5% NT` | `Blaña+24` Cons-$S_{\rm pl}$ `EUV` / `+5% NT` |
| :---: | :---: | :---: | :---: | :---: |
| **`16.73`** | `1.998e-03` / `2.132e-04` | `1.512e-04` / `7.730e-05` | `1.595e-02` / `2.297e-03` | `1.449e-03` / `8.677e-04` |
| **`100.0`** | `6.655e-04` / `8.277e-05` | `5.282e-05` / `3.035e-05` | `5.378e-03` / `8.913e-04` | `5.157e-04` / `3.352e-04` |
| **`200.0`** | `4.349e-04` / `5.735e-05` | `3.518e-05` / `2.106e-05` | `3.532e-03` / `6.175e-04` | `3.461e-04` / `2.313e-04` |
| **`500.0`** | `2.481e-04` / `3.531e-05` | `2.059e-05` / `1.295e-05` | `2.028e-03` / `3.802e-04` | `2.045e-04` / `1.414e-04` |

- **`N_MC = 600` Marginalized Coverage Calibration (`200 g`, log-uniform $f_{\rm ion} \in [3\times 10^{-3}, 3\times 10^{-2}]$, `Blaña+ 2024` + $[\text{Fe/H}]$):** $f_{\rm DM}^{95\%} = \mathbf{8.5280e-05}$, empirical 95% coverage = **`562 / 600 = 93.67%`** (exact Clopper-Pearson 95% CI `[91.41%, 95.48%]`, **PASS** inside `[92.0%, 98.0%]`).
- **Elastic Macro Leo T Benchmark:** Reproduces `Wadekar & Wang (2211.07668)` baseline `11.2 / 14.26 / 31.91 cm^2/g`, relaxing by **`23.60x`** to **`264.29 cm^2/g`** under extreme `Blaña+ 2024`.

### 2.3 Complementary Multi-Wavelength Pincer Closing the Low-$f_{\rm ion}$ Self-Shielded Leo T Regime `[REAL]`
1. **Real `SPARC x Bouquin+ 2018` (`62` galaxies, `2040` radial bins, WIM $f_{\rm ion} = 0.20$):** Adopting `N3-CE-5`, empirically $\chi^2_\nu$-inflated Closure-I gives **`f_DM_95 = 1.1117e-04`** (all `62` galaxies) / **`1.7070e-04`** (`9` low-VIF $\le 10$), backed by foreground-free total-FUV ceiling **`4.7568e-05`** (min dwarf) / **`1.2716e-02`** (median dwarf). Direct `DDO 168` outer-disk check (`200 g`) gives `18555.9 CU` (`Unsupp Cl1`) and `109.41 CU` (`Cons Bolt S_pl Cl1`), while Closure II remains unconstrained (`0.0117 CU` in `DDO 168`, `3.108 CU` in dense $n=1$ dwarf).
2. **Real `Murthy+ 2010` (`31902` bins) & `Murthy 2025` (`1,673` physical dust models):** `Murthy+ (2608.22231)` pole residual has $L_{\rm FUV}/L_{\rm NUV} = \mathbf{0.2595 \pm 0.0381}$, which is **`5.37 sigma`** (`0.868 eV`) / **`4.38 sigma`** (`1.065 eV`) bluer than MW-WIM Closure I (requiring `T = 1.948 eV` unsuppressed or `1.705 eV` consistent $S_{\rm pl}$). Dust scattering alone spans `54.8–216.4 CU` (`161.6 CU` spread), giving non-AQN budget **`85.0–255.8 CU`** covering `165 +/- 18 CU`, reinforced by `N3-1` `-38.6 CU` (`t = -8.27`) NGP–SGP asymmetry.
3. **Real `eROSITA-DE DR1` Leo T (`N(<3') = 0`, $L_{95} = 2.054\times 10^{36}\,\text{erg/s}$):** Closure I + `Sommer+ 2024` `g=0.1` gives $f_{\rm DM}^{95\%} = 1.2951e-04$ (`c1_Q=1.26`) / `2.2699e-04` (`c1_Q=1.0`) at `f_ion=0.03` (`1.8665e-03` at `f_ion=0.01`, `1.0516e-02` extreme `Blaña+ 2024` at `f_ion=0.03`), plus the `g=0` thermal kill (`2.3352e-06`) under consistent $S_{\rm pl}$.

---

## 3. Module 3 (`N3-CE-7`): `eROSITA-DE DR1` Hygiene & Exact 3-Channel Reconciliation `[REAL+MC]`

### 3.1 Catalog Hygiene & Deduplication Proof
- **`Bulbul+ 2024` (`12247` clusters):** Filter `M500_Msun.notna() & (M500_Msun < 9.99e15)` excludes exact **`1`** Virgo/M87 clamp (`1eRASS J123049.2+122332`, $z = 0.003$, $M_{500} = 1.00e+16\,M_\odot$) and **`13`** $z < 0.02$ `NaN` rows, retaining `53` physical rich clusters in $[1.0, 2.3]\times 10^{15}\,M_\odot$ (`10441` clean clusters total). **Fornax** (`1eRASS J033829.1-352701`, $M_{500} = 5.430e+13\,M_\odot$, $L_{500} = 6.173e+42\,\text{erg/s}$) passes cleanly.
- **`Merloni+ 2024` Deduplication & Foregrounds:** Verified exact duplicates **`Sextans A == DDO 75`** (`22/22`) and **`Sextans B == DDO 70`** (`19/19`) excluded; `0` Eastern-sky dwarfs. Across the `5` deduplicated Western dwarfs, `0.2–0.5 keV` LHB/SWCX accounts for **`24.65%–30.55%`** of all diffuse counts.

### 3.2 Exact 2x2 Normalization & Channel Reconciliation Table (`N3-2` vs `N3-4`)
| Target | Cross Section | Non-Thermal Channel & Profile Convention | `N3-2` $A_{\rm NT}^{95\%}$ | $f_{\rm DM}^{95\%}$ ($B=10^{25}, 16.7\,\text{g}$) | $f_{\rm DM}^{95\%}$ ($M = 200\,\text{g}$) |
| :--- | :---: | :--- | :---: | :---: | :---: |
| **Fornax (1eRASS J033829.1-352701)** | Geometric (R_eff=R) | A: Sommer+24 30 keV (g=0.1, g*f_NT=6.72e-3), NFW+beta LOS, 100% L500 | `2.6247e+05` | `1.4461e+06` | `3.3069e+06` |
| **Fornax (1eRASS J033829.1-352701)** | Geometric (R_eff=R) | A2: Sommer+24 30 keV (g=0.1), hardened N3-RT-3 radial profile (VIF=8687) | `4.9901e+05` | `2.7494e+06` | `6.2871e+06` |
| **Fornax (1eRASS J033829.1-352701)** | Geometric (R_eff=R) | B: N3-4 IC-starlight + Ore-Powell 3gamma (f_NT=6.0e-4), uniform mean rho_DM, 10% L500 | — | `8.1519e+06` | `1.8641e+07` |
| **Leo T (Western-sky cone, N(<3')=0)** | Geometric (R_eff=R) | A: Sommer+24 30 keV (g=0.1, g*f_NT=6.72e-3), 2.47' HI aperture | `2.0793e+05` | `1.1456e+06` | `2.6198e+06` |
| **Leo T (Western-sky cone, N(<3')=0)** | Geometric (R_eff=R) | B: N3-4 IC-starlight + Ore-Powell 3gamma (f_NT=5.4e-5), 3' cone + 15% sys floor | — | `9.3653e+07` | `2.1416e+08` |
| **Leo T (Western-sky cone, N(<3')=0)** | Closure I (GLZ19, f_ion=0.03) | C: Sommer+24 30 keV (g=0.1) — Base AO18 / Extreme Blana+24 (M=200 g) | — | — | **`1.2951e-04`** (`2.2699e-04` `c1_Q=1`) / **`1.0516e-02`** |

---

## 4. Module 4 (`N3-CE-8`, `N3-CE-9`, `N3-CE-10`): Gaia WD Reconciliation, Q-Branch, Eddington Bias & $M_{\min}^{\rm NoGo}$ `[REAL+MC+EXACT]`

### 4.1 Exact Reconciliation of $M_{\min}^{\rm NoGo}$ (`N3-2` PDE vs `N3-4` TW92)
| WD Core Benchmark | $\rho_c$ [$\text{g/cm}^3$] | $\Sigma_{\rm center}$ [$\text{g/cm}^2$] | $(dE/dx)_{\rm crit}^{\rm CO}$ (`N3-2` PDE) | $(dE/dx)_{\rm crit}^{\rm CO}$ (`N3-4` TW92) | Ratio (`TW92/PDE`) | $M_{\min}^{\rm NoGo}$ C/O (`N3-2` PDE) [g] | $M_{\min}^{\rm NoGo}$ C/O (`N3-4` TW92) [g] | Margin Above $10^4\,\text{g}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1.05_Msun_CO_top** | `3.870e+07` | `7.091e+15` | `1.100e+21` | `2.942e+22` | `26.76x` | **`6.442e+07`** | **`1.724e+09`** | `3.81–5.24 dex` |
| **1.15_Msun_ONe_or_merger** | `7.830e+07` | `1.159e+16` | `1.724e+20` | `5.450e+21` | `31.62x` | **`8.159e+06`** | **`2.580e+08`** | `2.91–4.41 dex` |
| **1.25_Msun_ONe_or_merger** | `1.900e+08` | `2.131e+16` | `4.233e+19` | `5.830e+20` | `13.77x` | **`1.518e+06`** | **`2.091e+07`** | `2.18–3.32 dex` |
| **1.33_Msun_ONe_or_merger** | `5.160e+08` | `4.199e+16` | `1.295e+19` | `5.050e+19` | `3.90x` | **`3.369e+05`** | **`1.314e+06`** | `1.53–2.12 dex` |

Under **both** conventions (with O/Ne `560x` higher still), canonical Charter AQNs ($M \le 10^4\,\text{g}$) have strictly **$N_{\rm exp} \equiv 0$** WD ignitions.

### 4.2 Why Our Primary `[0.95, 1.05)` C/O Stratum (`4,639` WDs) Is Immune to `N3-CE-8` & `N3-CE-10`
1. **Q-Branch Cooling-Halt Immunity:** **`43.83%` (`1076 / 2455`)** of real `GF21` `1.08–1.23 M_sun` WDs sit inside the Q-branch strip, whereas **`0 / 4639` (`0.0%`)** of `[0.95, 1.05)` carries `N3-1`'s physical Q-branch flag — and excising the entire `GMAG` box `[12.8, 13.7]` still leaves **`3032` WDs** (`7853.9 Gyr`, `372.2x` `SS20`).
2. **Eddington Interloper Immunity (`N_MC = 500`):** **`81.94%`** of `M_obs >= 1.30` (`M_true < 1.25`) and **`88.69%`** of `M_obs >= 1.35` (`M_true < 1.30`) are Eddington interlopers, leaving `[0.95, 1.05)` unaffected.
3. **Salpeter Coulomb EOS Immunity:** `GR TOV + Salpeter` vs `GR TOV ideal` shifts $\rho_c$ by **`7.58x`** (`154.4x` in $\sigma_{X,\min}$) at `1.38 M_sun`, vs only **`1.20x–1.24x`** (`2.05x–2.33x` in $\sigma_{X,\min}$) across `[0.95, 1.05] M_sun`.
4. **40 pc Merger Immunity:** In volume-complete `O'Brien+ 2024`, magnetic/DQ merger signatures jump from `14.3%` (`[0.95, 1.05)`) to **`50.0%`** (`>= 1.05 M_sun`).
5. **Formal Disposition of `N3-3` Orbital Tomography (`N3-CE-9`):** **DROPPED** as a Macro discovery discriminator (`N3-4` `-3.54 sigma` `Macro=0` DWD-merger clock-reset mimic + `N3-1` `+6.56 sigma` standard thick-disk gradient).

### 4.3 Unified Real Gaia eDR3 (`8,600` WDs) & `O'Brien+ 2024` (`40 pc`) Multi-Stratum Elastic-Macro Bounds
Exact `N3-4 CE-10` Cuts (`N3-4` Mestel ages) and full chord-integrated `O'Brien+ 2024`-calibrated (`rms = 0.0786 dex`) survival bounds (`mu_95 = 3.2101`, nuisance-marginalized):

| Real Gaia / 40 pc Stratum | `N` (`N_1e-3`) | $\sum t_{\rm cool}$ [Gyr] | $\sigma_{X,\min}(10^{18}\,\text{g})$ [$\text{cm}^2$] (`N3-4` / Chord) | $M_{X,\max}^{95\%}(10^{-3}\,\text{cm}^2)$ [g] (`N3-4` / Chord) | $M_{X,\max}^{95\%}(10^{-6}\,\text{cm}^2)$ [g] (`N3-4` / Chord) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`S1`: Primary Canonical C/O `[0.95, 1.05)`, Salpeter** | `4639` (`4639`) | `10,858.2` (`514.6x` `SS20`) | `2.222e-05` / `1.129e-05` | `2.254e+23` / `3.527e+23` | `0` / `0` |
| **`S1-Ideal`: Primary Canonical C/O `[0.95, 1.05)`, Ideal TOV** | `4639` (`4639`) | `10858.2` | `5.173e-05` / `2.591e-05` | `2.391e+23` / `3.015e+23` | `0` / `0` |
| **`S1-noQ-CMD`: Strict CMD Box `[12.8, 13.7]` Excluded** | `3032` (`3032`) | `7853.9` (`372.2x` `SS20`) | `2.222e-05` / `1.129e-05` | `1.607e+23` / `2.547e+23` | `0` / `0` |
| **`S1-Adv6A`: `N3-4` Cut 6 (`m_1sig <= 1.05`, He, Ideal TOV)** | `8600` (`1811`) | `16803.2` | `5.184e-05` / `2.592e-05` | `6.144e+22` / `9.180e+22` | `0` / `0` |
| **`S1-Adv6B`: Double-Guarded Strict C/O (`m_H,m_atm<1.05`, `m_1sig`, Ideal)** | `4600` (`417`) | `10852.6` | `7.148e-05` / `2.610e-05` | `1.537e+22` / `1.875e+22` | `0` / `0` |
| **`S1-Adv6C`: Double-Guarded Strict C/O + CMD Box Excluded** | `2993` (`227`) | `6573.4` (`N3-4` ages) | `8.807e-05` / — | `7.458e+21` / — | `0` / — |
| **`S2-ONe`: True O/Ne `>= 1.05 M_sun` (`560x` $dE/dx$, Salpeter)** | `8600` (`6624`) | `8141.4` | `1.964e-09` / `4.614e-07` | `2.701e+23` / `9.293e+22` | `6.562e+20` / `2.706e+21` |
| **`S2-ONe-Guard`: True O/Ne + `e_MassH < 0.05` Eddington Guard** | `504` (`341`) | `679.4` | `1.169e-07` / `4.619e-07` | `5.588e+21` / `1.320e+22` | `5.462e+19` / `5.902e+20` |
| **`S3-OB24`: Volume-Complete 40 pc Spectroscopic C/O** | `21` | `56.17` | — / `1.139e-05` | — / `1.798e+21` | — / `0` |
| *Diagnostic Only: Naive All-C/O (`Cut 1` Salpeter)* | `8600` (`8600`) | `14697.3` (`N3-4` ages) | `3.506e-12` / — | `3.455e+23` / — | `3.381e+22` / — |
| *Diagnostic Only: Naive All-C/O (`Cut 2` Ideal TOV)* | `8600` (`8600`) | `14697.3` (`N3-4` ages) | `2.136e-10` / — | `3.691e+23` / — | `2.441e+22` / — |

- **`Bédard+ 2024` `0.5x–2.0x` Cooling-Age Bracket on `S1` (Chord):** $\sum t_{\rm cool} = 5429.1\text{–}21716.5\,\text{Gyr}$, $\sigma_{X,\min}(10^{18}\,\text{g}) = 1.129e-05\,\text{cm}^2$, $M_{X,\max}^{95\%}(10^{-3}) = 1.764e+23\text{–}7.055e+23\,\text{g}$.

---

## 5. Pre-Audit Summary & `N_MC = 600` Frequentist Coverage Calibration `[SYNTHETIC CALIBRATION]`

| Probe / Pre-Audit Metric | Observed Result | Clopper-Pearson 95% CI | Target Criterion | Status |
| :--- | :---: | :---: | :---: | :---: |
| **Electrosphere `g_exact` norm / $S_{\rm pl}$ energy conservation** | `3.15e-05` / `4.44e-16` | — | `< 1e-4` / `< 1e-6` | **PASS** |
| **Max relative diff vs `N3-4 CE-1` 6-env table** | `1.529e-04` | — | `< 1e-2` | **PASS** |
| **Leo T `200 g` $f_{\rm ion}$-marginalized 95% UL coverage** | `562 / 600` (**`93.67%`**) | `[91.41%, 95.48%]` | `[92.0%, 98.0%]` | **PASS** |
| **Fornax `N3-RT-3` hardened radial profile 95% UL coverage** | `570 / 600` (**`95.00%`**) | `[92.94%, 96.60%]` | `[92.0%, 98.0%]` | **PASS** |
| **Gaia `S1` Primary C/O 95% survival coverage (`0` monot. viol.)** | `567 / 600` (**`94.50%`**) | `[92.36%, 96.18%]` | `[92.0%, 98.0%]` | **PASS** |
| **Gaia `S1-Adv` Adversarial C/O 95% survival coverage (`0` monot. viol.)** | `568 / 600` (**`94.67%`**) | `[92.55%, 96.32%]` | `[92.0%, 98.0%]` | **PASS** |

---

## 6. Scientific Loop (`Prediction -> Evidence -> Judgment Update -> Next Action`)

- **Prediction:** Fixing the solar O/H & Fe/H abundance prefactors in `leot_cooling_dalgarno_mccray()` and rendering `wave2c_reconciled_report.md` 100% programmatically from `wave2c_reconciled_results.json` will resolve all 12 `N3-5` `V8` catches cleanly with `0` drifted cells.
- **Evidence:** `q_dm / q_n34` is now cleanly O(1) (`1.773x` baseline / `1.670x` `Blaña+24`); all 4 `N_MC=600` coverages pass (`[93.67%, 95.00%]`); every single numeric cell in this report is formatted directly from JSON (`0` hand-typed digits).
- **Judgment Update:** All 6 Red-Team gates (`N3-RT-1 .. N3-RT-6`) evaluate to **PASS**, and all 12 `N3-5` `V8` audit discrepancies are closed.
- **Next Action / Earliest Open Bottleneck:** Hand off `seat-2/wave2c_*` to Seat `N3-5` for final `V1..V9` clean-room re-verification (`9 / 9 STRICT BINARY PASS`) prior to unblinding Seat `N3-6`.

---

## 7. Cryptographic Receipts (64-Hex SHA-256)

- `seat-2/wave2c_reconciled.py`: `dde1a2270580fb7b4530d6faae2a3c3b65f4b0fd41e5cf9b04285dd45db1bbe5`
- `seat-2/wave2c_common_spec.json`: `45f8d7da7d82962626c176714c9d679a5f7f5140e8cfe7c3ba59e83aa43facee`
- `seat-2/wave2c_common_spec_arrays.npz`: `f2d838b1c2f63e8c84b34044b9b5414fa63771c9bac80469545770c2e713a4fb`
- `seat-2/wave2c_reconciled_results.json`: `7c99498688e611e5d04f5c21de9045cb62d0d9cc0cd57da77af15a4a88889a66`
- `seat-2/wave2c_reconciled_report.md`: verified via `Get-FileHash` immediately after write.
