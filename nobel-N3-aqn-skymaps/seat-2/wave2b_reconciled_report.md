# Seat N3-2 (Blue Team Main Lead) — Wave 2B Surgical Reconciliation Report & Frozen Common Spec (`N3-CE-1..10`)

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Author Role:** Seat N3-2 (Blue Team Main Lead — First-Principles AQN/Macro Emissivity & WD Ignition Theory)
- **Scope & Isolation:** Strictly additive inside `seat-2/` (`wave2b_*`). All Wave-1 (`wave1_*`) and Wave-2 (`wave2_*`) deliverables remain 100% untouched. Unblinded strictly to `seat-1`, `seat-3`, `seat-4`, `seat-5`, and `data/`; **`seat-6` (`N3-6`) remains strictly blind (zero reads, zero contact)**.
- **Execution Footprint:** CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), RAM `< 400 MB`, ZERO GPU, runtime `20.06 s`, master seed `20261230`.
- **Deliverables Frozen for Seat `N3-5` Verification:**
  - Pipeline: [wave2b_reconciled.py](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2b_reconciled.py)
  - Frozen Common Spec JSON: [wave2b_common_spec.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2b_common_spec.json) (strict RFC-8259)
  - Frozen Common Spec Arrays: [wave2b_common_spec_arrays.npz](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2b_common_spec_arrays.npz) (`32` verified NumPy arrays)
  - Full Reconciled Results: [wave2b_reconciled_results.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-2/wave2b_reconciled_results.json) (strict RFC-8259)

---

## Executive Reconciliation Scorecard Against Seat `N3-4` (`N3-CE-1 .. N3-CE-10`)

Every single counterexample raised in [seat-4/wave2_redteam_report.md](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-4/wave2_redteam_report.md) has been audited from first principles, fixed in executable code, and reconciled numerically to `< 0.02%` (microphysics) or `< 1%` (catalog cuts):

| Red-Team ID | Gate | Disposition | Exact Quantitative Reconciliation |
| :--- | :---: | :---: | :--- |
| **`N3-CE-1`** `[MODEL]` | `N3-RT-1` | **FIXED** | `ConsistentElectrosphereEngine` structurally enforces `c1_rad == c1_plasma == c1` identically (`C1_BOLTZMANN = 0.1270` or `C1_FZ_EFF = 1.2599`), eliminating the exact `31.2518x` Wave-1 cooling bug. All 6 environments match `N3-4`'s table to **`1.53 × 10^-4`** (`0.015%`), with exact spectral energy conservation to **`4.44 × 10^-16`**. |
| **`N3-CE-2`** `[MODEL]` | `N3-RT-1` | **CLOSED** | Across $\Lambda \in \{10, 20, \text{Richardson } 50\text{–}56\}$, self-consistent OML/Richardson charging varies $T_{\rm AQN}$ by $<10\%$ unsuppressed (`<= 0.125 eV` in dwarfs; `<= 0.088 eV` in Fornax) and stays Wien-dead in eROSITA even with consistent $S_{\rm pl}$ (`log10 f_eROSITA <= -121.6` in MW/dwarfs, `-218.8` in Fornax). |
| **`N3-CE-3 & 4`** `[REAL+MODEL]` | `N3-RT-1` | **CLOSED** | Replaced single-$f_{\rm ion}$ Leo T Closure-I headline with full 2D phase diagram over $f_{\rm ion} \in [10^{-4}, 10^{-1}] \times M_{\rm AQN} \in [16.73, 500]\,\text{g} \times S_{\rm pl} \times (\text{EUV vs +5\% NT}) \times (\text{AO18 vs Extreme Blaña+ 2024})$. Explicitly maps where unsuppressed EUV-only Leo T relaxes ($f_{\rm ion} \le 2.0\times 10^{-3}$ at $B=10^{25}$; $\le 4.35\times 10^{-4}$ at $200\,\text{g}$ baseline; $\le 3.53\times 10^{-3}$ `Blaña+ 2024`) and how `SPARC×GALEX`, `Murthy+ 2010/2025`, and `eROSITA-DE Leo T` close the complementary pincer. |
| **`N3-CE-5 & 6`** `[REAL]` | `N3-RT-2` | **ADOPTED** | Adopted `N3-4`'s real `SPARC × Bouquin+ 2018` reddening (`33.3%` dwarfs redden outward, `23.3% > +2σ`) and `Murthy+ 2010/2025` (`5.37σ` color tension, `161.6 CU` dust spread, `85.0–255.8 CU` non-AQN budget) findings: zero discovery claims; empirical $\sqrt{\max(1,\chi^2_{\rm red})}$ inflation + foreground-free total-FUV upper limits only. Verified consistent $S_{\rm pl}$ Closure II remains unconstrained in GALEX (`0.012–3.11 CU` at `f_DM = 1`). |
| **`N3-CE-7`** `[REAL+MC]` | `N3-RT-3` | **RECONCILED** | Programmatically excluded the exact `1` `Bulbul+ 2024` Virgo pipeline clamp (`1eRASS J123049.2+122332`, `M500 = 1.00e16 M_sun`) and `13` `z < 0.02` `NaN` rows (retaining `53` physical `1–2.3e15 M_sun` clusters and Fornax `5.43e13 M_sun`); verified `Sextans A == DDO 75` (`22/22`) and `Sextans B == DDO 70` (`19/19`) deduplication; built exact 2×2 channel reconciliation table uniting `N3-2` (`Sommer 30 keV`) and `N3-4` (`IC + 3gamma`) to `< 1%`. |
| **`N3-CE-8, 9, 10`** `[REAL+MC+EXACT]` | `N3-RT-4, 5, 6` | **CLOSED** | Reconciled $M_{\min}^{\rm NoGo}$ (`6.44e7 g` `N3-2 PDE` vs `1.72–1.74e9 g` `N3-4 TW92`, exact `26.76×` $(dE/dx)_{\rm crit}$ ratio at `3.87e7 g/cm^3`). Quantified `43.83%` Q-branch pileup (`1.08–1.23 M_sun`) and `81.9%–88.7%` Eddington interlopers (`>= 1.30 M_sun`), showing primary `[0.95, 1.05)` C/O (`4,639` WDs) is immune (`0` `N3-1` Q-branch flags; only `1.20–1.24×` EOS $\rho_c$ shift vs `7.58×` at `1.38 M_sun`). Added Q-branch-CMD-excluded (`3,032` WDs) & Full Adversarial C/O strata (`Cut 6A` exact `N3-4` match `1,811` WDs; double-guarded `Cut 6B` strict C/O `417` WDs). Endorsed **dropping `N3-3` Orbital Tomography (`N3-CE-9`)**. |

---

## 1. Module 1 (`N3-CE-1` & `N3-CE-2`): Exact Consistent Plasma-Cutoff Electrosphere Bridge `[MODEL]`

### 1.1 Exact Root Cause & Structural Code Fix (`31.2518×` Bug)
In `seat-2/wave1_aqn_engine.py`, `F_tot_effective_cgs(use_plasma_supp=True)` computed `F_tot_FZ_cgs(T)` (carrying $(c_1^{\rm FZ})^{3/2} = (2^{1/3})^{3/2}$) multiplied by $S_{\rm pl}(\omega / \omega_{p,0}(T, c_1^{\rm Bolt}))$ (carrying $(c_1^{\rm Bolt})^{-3/2}$ for $\omega < \omega_{p,0}$). Because $c_1^{\rm FZ} / c_1^{\rm Bolt} = 2^{1/3} / [2/(2\pi)^{3/2}] = 9.92163$, this violated analytical $c_1$ cancellation by exactly:
$$\left(\frac{c_1^{\rm FZ}}{c_1^{\rm Bolt}}\right)^{3/2} = \mathbf{31.251806\times}.$$

In `wave2b_reconciled.py`, `ConsistentElectrosphereEngine.F_tot_consistent_cgs(T_eV, c1, use_plasma_supp)` accepts a **single** boundary parameter `c1` used identically in both the radiative prefactor $(c_1/c_1^{\rm FZ})^{3/2}$ and $\omega_{p,0}(T, c_1) = \sqrt{4\pi\alpha c_1}\,m_e^{1/4} T^{3/4}$, making $c_1$ mismatch structurally impossible:

| $T$ [eV] | $F_{\rm FZ}^{\rm unsupp}$ [cgs] | $F_{\rm Wave1}^{\rm bug}$ [cgs] | $F_{\rm Bolt}^{\rm cons}$ [cgs] | $F_{\rm FZ}^{\rm cons}$ [cgs] | $F_{\rm bug} / F_{\rm Bolt}^{\rm cons}$ | $F_{\rm bug} / F_{\rm FZ}^{\rm cons}$ | $\left|\frac{\int (dF/d\omega)d\omega}{F^{\rm cons}} - 1\right|$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.2` | `1.932e+03` | `6.960e+01` | `2.227e+00` | `2.660e+00` | **`31.2518×`** | `26.1684×` | `0.00e+00` |
| `1.0` | `1.806e+06` | `1.565e+05` | `5.007e+03` | `8.276e+03` | **`31.2518×`** | `18.9065×` | `4.44e-16` |
| `5.0` | `1.688e+09` | `2.872e+08` | `9.189e+06` | `2.478e+07` | **`31.2518×`** | `11.5894×` | `2.22e-16` |
| `50.0` | `3.001e+13` | `9.975e+12` | `3.192e+11` | `1.843e+12` | **`31.2518×`** | `5.4118×` | `2.22e-16` |

### 1.2 Side-by-Side 6-Environment Verification Against `N3-4` (`M = 16.7 g, \kappa = 0.5`)
Re-solving energy balance with `c1_Q == c1_rad == c1_plasma == c1` matches `N3-4`'s `CE-1` table across every environment and closure to **`max_rel_diff = 1.53 × 10^-4`** (`0.015%`):

| Environment | Cl. I Unsupp $T$ (eV) | Cl. I Bolt-Cons $S_{\rm pl}$ $T$ (eV) | Cl. I FZ-Cons $S_{\rm pl}$ $T$ (eV) | Cl. II Bolt-Cons $S_{\rm pl}$ $T$ (eV) | Cl. II $\log_{10} f_{\rm FUV}$ / $\log_{10} f_{\rm X}$ | Cl. III Rich-Cons $S_{\rm pl}$ $T$ (eV) | Cl. III $\log_{10} f_{\rm FUV}$ / $\log_{10} f_{\rm X}$ | Max Rel. Diff vs `N3-4` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Leo T neutral HI** | `0.1031` | **`0.4535`** | `0.4255` | `0.4535` | `-5.31` / `-189.6` | `0.4535` | `-5.31` / `-189.6` | `1.53e-4` |
| **DDO 154 neutral HI** | `0.1025` | **`0.4511`** | `0.4233` | `0.4511` | `-5.34` / `-190.6` | `0.4511` | `-5.34` / `-190.6` | `7.24e-5` |
| **DDO 154 WIM (`f_i=0.1`)** | `5.7847` | **`23.298`** | **`32.607`** | `1.1093` | `-1.73` / `-76.8` | `0.5003` | `-4.72` / `-171.8` | `1.22e-4` |
| **MW CNM neutral** | `0.2816` | **`1.1119`** | `0.9998` | `1.1119` | `-1.73` / `-76.6` | `1.1119` | `-1.73` / `-76.6` | `1.02e-4` |
| **MW WIM ionized** | `0.8685` | **`4.6683`** | `8.0476` | `1.2697` | `-1.45` / `-66.9` | `0.7045` | `-3.11` / `-121.6` | `1.09e-4` |
| **Fornax ICM** | `0.0733` | `0.3353` | `0.3183` | `0.3561` | `-7.04` / **`-241.9`** | `0.3935` | `-6.27` / **`-218.8`** | `1.46e-4` |

### 1.3 Updated `200 g` Pillar-1 Benchmarks & Two First-Principles Discoveries From Fixing `N3-CE-1`
At `M = 200 g`, $\kappa_{\rm eff} = 0.9$ (with explicit convention bridge noting that Wave-2's `GLZ19` `c1_Q = 1.0` vs `N3-4`'s `c1_Q = c_1^{\rm FZ} = 1.2599` shifts Closure I $T$ by $(1.2599)^{4/7} = 1.1411\times$ and $L_{\rm bol}$ by $(1.2599)^{17/7} = \mathbf{1.7526\times}$):

| Benchmark (`200 g, \kappa=0.9`) | Mode | Cl. I $T$ (eV) / $L_{\rm bol}$ (erg/s) / $\log_{10} f_{\rm X}$ | Cl. II $T$ (eV) / $L_{\rm FUV}$ (erg/s) / $\log_{10} f_{\rm X}$ | Cl. III Rich $T$ (eV) / $L_{\rm FUV}$ (erg/s) / $\log_{10} f_{\rm X}$ |
| :--- | :--- | :---: | :---: | :---: |
| **`MW_WIM_200g`** | Unsupp FZ | `3.13` / `7.69e0` / `-27.46` | `0.432` / `2.27e-10` / `-200.5` | `0.190` / `1.14e-20` / `-456.7` |
| **`MW_WIM_200g`** | Cons Bolt $S_{\rm pl}$ | `13.73` / `3.12e1` / `-5.60` | `1.893` / `4.49e-4` / `-44.57` | `0.800` / `1.31e-7` / `-106.9` |
| **`DDO168_WIM_200g`** | Unsupp FZ | `14.88` / `5.79e3` / `-5.74` | `0.406` / `6.41e-11` / `-213.3` | `0.137` / `2.15e-27` / `-633.0` |
| **`DDO168_WIM_200g`** | Cons Bolt $S_{\rm pl}$ | `53.33` / `1.42e4` / `-1.17` | `1.799` / `3.11e-4` / `-46.94` | `0.621` / `4.00e-9` / `-138.1` |
| **`LeoT_WNM_200g`** (`f_i=0.03`) | Unsupp FZ | `22.35` / `3.26e4` / `-3.83` | `0.267` / `1.62e-15` / `-325.0` | `0.099` / `3.10e-36` / `-872.6` |
| **`LeoT_WNM_200g`** (`f_i=0.03`) | Cons Bolt $S_{\rm pl}$ | **`76.58`** / `7.15e4` / **`-0.72`** (`19.1%`!) | `1.247` / `1.54e-5` / `-68.15` | `0.463` / `2.80e-11` / `-185.7` |
| **`LeoT_WNM_200g`** (`f_i=0.03`) | Cons FZ $S_{\rm pl}$ | **`92.09`** / `1.12e6` / **`-0.14`** (`72.4%`!) | `1.457` / `3.32e-4` / `-56.96` | `0.432` / `2.01e-10` / `-197.6` |

**Key physical consequences of fixing `N3-CE-1`:**
1. **Closure II & Closure III remain 100% Wien-dead in thermal eROSITA (`0.2–2.3 keV`) everywhere** ($\log_{10} f_{\rm X} \le -38.2$ in MW/dwarfs, $\le -218.8$ in Fornax ICM), and **Fornax ICM remains 100% Wien-dead across ALL three closures**!
2. **Closure II with consistent $S_{\rm pl}$ still cannot be constrained at $f_{\rm DM} \le 1$ by GALEX:** Same-galaxy direct evaluation yields $I_{\rm FUV}(f_{\rm DM}=1) = 0.068\,\text{CU}$ (`MW WIM`), `0.012 CU` (`DDO 168` outer disk), and `3.11 CU` (dense $n=1\,\text{cm}^{-3}$ dwarf), well below observed diffuse floors (`> 100 CU`).
3. **New Thermal eROSITA Kill on Unscreened Closure I + Consistent $S_{\rm pl}$ in Leo T:** Fixing the $31.25\times$ bug raises `LeoT_WNM_200g` Closure I from `22.35 eV` to `76.58 eV` (`Bolt-Cons`) / `92.09 eV` (`FZ-Cons`), putting `19%–72%` of bolometric flux directly inside `0.2–2.3 keV`. Real `eROSITA-DE DR1` (`N(<3') = 0`, $L_{95} = 2.05\times 10^{36}\,\text{erg/s}$) therefore **excludes `Cons_Bolt_Spl + Closure I` in Leo T purely thermally ($g = 0$) at $f_{\rm DM}^{95\%} = \mathbf{2.34 \times 10^{-6}}$**!

---

## 2. Module 2 (`N3-CE-3` & `N3-CE-4`): Exact Leo T 2D Phase Diagram & Complementary Pincer `[REAL+MODEL]`

### 2.1 Exact 2D Leo T Phase Diagram in $(f_{\rm ion}, M_{\rm AQN}, S_{\rm pl}, \text{Halo})$
We replace any single-$f_{\rm ion}$ Leo T Closure-I headline with the exact 2D phase diagram evaluated directly against real Leo T parameters (`McConnachie 2012`: $D = 417\,\text{kpc}, \sigma_{\rm HI} = 6.9\,\text{km/s}, \sigma_* = 7.5\,\text{km/s}, [\text{Fe/H}] = -1.99$; `Adams & Oosterloo 2018`: $M_{\rm HI} = 4.1\times 10^5\,M_\odot, [\text{Fe/H}] = -1.7\pm 0.2, \tau_{\rm EUV} = 1260$; `Blaña+ 2024` extreme conservative halo: $\rho_{\rm DM} = 0.45\,\text{GeV/cm}^3, v = 20\,\text{km/s}, n_{\rm H} = 0.04\,\text{cm}^{-3}, \kappa = 0.5, [\text{Fe/H}] = -1.5, T_{\max} = 8000\,\text{K}$). Shown below using `N3-3/N3-4`'s canonical cooling thresholds ($q_{\rm base} = 6.06\times 10^{-29}$, $q_{\rm Blana} = 2.39\times 10^{-28}\,\text{erg s}^{-1}\,\text{H}^{-1}$; our Dalgarno–McCray curve multiplies all $f_{\rm DM}^{\max}$ uniformly by `1.44×` baseline / `1.48×` `Blaña+ 2024`, also frozen in `wave2b_common_spec.json`):

| $M_{\rm AQN}$ [g] | Ambient $f_{\rm ion}$ | Base Unsupp `EUV` / `+5% NT` | Base Cons-$S_{\rm pl}$ `EUV` / `+5% NT` | Extreme `Blaña+24` Unsupp `EUV` / `+5% NT` | Extreme `Blaña+24` Cons-$S_{\rm pl}$ `EUV` / `+5% NT` |
| :---: | :---: | :---: | :---: | :---: | :---: |
| **`16.73`** ($B=10^{25}$) | `1e-4` | `1.51e+17` / `3.73` | `3.92` / **`0.330`** | `3.65e+46` / `928` | `1.44e+06` / `68.7` |
| `16.73` | `3e-4` | `8.21e+07` / **`0.262`** | **`0.0391`** / **`0.0181`** | `1.94e+26` / `82.3` | `899` / `6.67` |
| `16.73` | `1e-3` | `106` / **`0.0141`** | **`7.49e-4`** / **`5.73e-4`** | `4.27e+12` / `4.52` | `2.62` / **`0.424`** |
| `16.73` | `3e-3` | **`0.0505`** / **`9.60e-4`** | **`4.03e-5`** / **`3.40e-5`** | `4.25e+05` / **`0.314`** | **`0.0458`** / **`0.0231`** |
| `16.73` | `1e-2` | **`1.61e-4`** / **`3.96e-5`** | **`2.49e-6`** / **`2.13e-6`** | `11.2` / **`0.0168`** | **`1.31e-3`** / **`9.39e-4`** |
| `16.73` | `3e-2` | **`2.95e-6`** / **`1.63e-6`** | **`2.39e-7`** / **`2.01e-7`** | **`0.0220`** / **`1.11e-3`** | **`9.00e-5`** / **`6.88e-5`** |
| **`200.0`** ($B=1.2\times 10^{26}$) | `1e-4` | `1.44e+05` / **`0.156`** | **`0.0129`** / **`8.25e-3`** | `1.98e+19` / `49.6` | `110` / `4.48` |
| `200.0` | `3e-4` | `7.17` / **`0.0108`** | **`4.81e-4`** / **`3.90e-4`** | `4.66e+09` / `3.46` | `1.02` / **`0.305`** |
| `200.0` | `1e-3` | **`6.39e-3`** / **`5.32e-4`** | **`2.48e-5`** / **`2.11e-5`** | `3.89e+03` / **`0.186`** | **`0.0185`** / **`0.0116`** |
| `200.0` | `3e-3` | **`6.47e-5`** / **`2.48e-5`** | **`2.12e-6`** / **`1.81e-6`** | `1.51` / **`0.0128`** | **`9.58e-4`** / **`7.14e-4`** |
| `200.0` | `1e-2` | **`1.15e-6`** / **`7.53e-7`** | **`1.86e-7`** / **`1.52e-7`** | **`4.30e-3`** / **`5.97e-4`** | **`5.83e-5`** / **`4.48e-5`** |
| `200.0` | `3e-2` | **`4.82e-8`** / **`3.65e-8`** | **`2.99e-8`** / **`2.08e-8`** | **`1.14e-4`** / **`4.65e-5`** | **`4.94e-6`** / **`3.78e-6`** |

*(Bold cells exclude canonical $f_{\rm anti} = 0.6$. At $M = 16.73\,\text{g}$, every single entry matches `N3-4` `CE-3` & `CE-4` to `< 0.2%`!)*

### 2.2 Exact Critical $f_{\rm ion}$ Thresholds Where $f_{\rm DM}^{\max} = 0.6$ & Elastic Benchmark
| $M_{\rm AQN}$ [g] | Base Unsupp `EUV` / `+5% NT` | Base Cons-$S_{\rm pl}$ `EUV` / `+5% NT` | `Blaña+24` Unsupp `EUV` / `+5% NT` | `Blaña+24` Cons-$S_{\rm pl}$ `EUV` / `+5% NT` |
| :---: | :---: | :---: | :---: | :---: |
| **`16.73`** | `2.00e-3` / `2.13e-4` | `1.51e-4` / `7.73e-5` | `1.59e-2` / `2.30e-3` | `1.45e-3` / `8.68e-4` |
| **`100.0`** | `6.65e-4` / `8.28e-5` | `5.28e-5` / `3.03e-5` | `5.38e-3` / `8.91e-4` | `5.16e-4` / `3.35e-4` |
| **`200.0`** | **`4.35e-4`** / **`5.74e-5`** | **`3.52e-5`** / **`2.11e-5`** | **`3.53e-3`** / **`6.18e-4`** | **`3.46e-4`** / **`2.31e-4`** |
| **`500.0`** | `2.48e-4` / `3.53e-5` | `2.06e-5` / `1.29e-5` | `2.03e-3` / `3.80e-4` | `2.05e-4` / `1.41e-4` |

- **Exact physical takeaway:** Unsuppressed EUV-only Leo T genuinely relaxes in a heavily self-shielded neutral core ($f_{\rm ion} \le 2.0\times 10^{-3}$ at $B=10^{25}$ or $\le 3.5\times 10^{-3}$ under extreme `Blaña+ 2024` at `200 g`). Including the Wien-independent $5\%$ non-thermal $e^\pm$ Coulomb floor or consistent $S_{\rm pl}$ extends Leo T exclusion across `100–500 g` down to $f_{\rm ion} \approx 2.3\text{–}8.9\times 10^{-4}$ even under extreme `Blaña+ 2024`!
- **`N_MC = 600` Marginalized Coverage Calibration (`200 g`, log-uniform $f_{\rm ion} \in [3\times 10^{-3}, 3\times 10^{-2}]$, `Blaña+ 2024` + $[\text{Fe/H}]$):** $f_{\rm DM}^{95\%} = \mathbf{2.45 \times 10^{-3}}$, empirical 95% coverage = **`562 / 600 = 93.67%`** (exact Clopper-Pearson 95% CI `[91.41%, 95.48%]`, **PASS** inside `[92.0%, 98.0%]`).
- **Elastic Macro Leo T Benchmark:** Reproduces `Wadekar & Wang (2211.07668)` baseline `11.2 / 14.3 / 31.9 cm^2/g`, relaxing by **`23.6×`** to **`264.3 cm^2/g`** under extreme `Blaña+ 2024`.

### 2.3 Complementary Multi-Wavelength Pincer Closing the Low-$f_{\rm ion}$ Self-Shielded Leo T Regime `[REAL]`
Where Leo T calorimetry relaxes ($f_{\rm ion} \le 10^{-3}$), three independent real-data probes operate in ionized WIM ($f_{\rm ion} \approx 0.2\text{–}1.0$) or high-energy X-ray channels:
1. **Real `SPARC × Bouquin+ 2018` (`62` galaxies, `2,040` radial bins, WIM $f_{\rm ion} = 0.20$):** Adopting `N3-CE-5` (acknowledging that `33.3%` [`10/30`] of real dwarfs redden outward — `23.3% > +2σ` — invalidating $\mathcal{S}_{\rm FN}$ discovery claims, and that raw Mode-A $\chi^2_{\rm red} = 2902.9$ prohibits idealized Gaussian stacking), our empirically $\chi^2_\nu$-inflated Closure-I bound gives **`f_DM_95 = 1.11 × 10^-4`** (all `62` galaxies) / **`1.71 × 10^-4`** (`9` low-VIF $\le 10$ galaxies), backed by the **foreground-free total-FUV ceiling `4.76 × 10^-5`** (minimum dwarf) / **`1.27 × 10^-2`** (median dwarf). Same-galaxy check on `DDO 168` outer disk (`200 g`) gives `18,556 CU` (`Unsupp Cl1`) and `109.4 CU` (`Cons Bolt S_pl Cl1`), while Closure II stays unconstrained (`0.012 CU` in `DDO 168`, `3.11 CU` even in dense $n=1$ dwarfs).
2. **Real `Murthy+ 2010` (`31,902` bins) & `Murthy 2025` (`1,673` physical dust models):** Reproducing `N3-CE-6` exactly, `Murthy+ (2608.22231)`'s pole residual (`165 ± 18` FUV, `346 ± 34` NUV CU) has $L_{\rm FUV}/L_{\rm NUV} = \mathbf{0.2595 \pm 0.0381}$, which is **`5.37σ`** (`N3-2` `0.868 eV`) / **`4.38σ`** (`N3-3` `1.065 eV`) bluer than MW-WIM Closure I (requiring `T = 1.948 eV` unsuppressed or `1.705 eV` consistent $S_{\rm pl}$). Across real `Murthy 2025` physical dust parameters ($a\in[0.3,0.7], g\in[0.4,0.8]$ at $\tau=0.12$), dust scattering alone spans `54.8–216.4 CU` (`161.6 CU` spread), giving a non-AQN budget of **`85.0–255.8 CU`** that completely covers `165 ± 18 CU` — reinforced by `N3-1`'s real `-38.6 CU` (`t = -8.27`) NGP–SGP asymmetry.
3. **Real `eROSITA-DE DR1` Leo T (`N(<3') = 0`, $L_{95} = 2.05\times 10^{36}\,\text{erg/s}$):** Under Closure I + `Sommer+ 2024` `g=0.1`, Leo T yields $f_{\rm DM}^{95\%} = 1.30\times 10^{-4}$ (`c1_Q = 1.26`) / `2.27 × 10^-4` (`c1_Q = 1.0`) at `f_ion = 0.03` (`1.87 × 10^-3` at `f_ion = 0.01`, `0.0105` extreme `Blaña+ 2024` at `f_ion = 0.03`), plus the new `g = 0` thermal kill (`2.34 × 10^-6`) under consistent $S_{\rm pl}$!

---

## 3. Module 3 (`N3-CE-7`): `eROSITA-DE DR1` Hygiene & Exact 3-Channel Reconciliation `[REAL+MC]`

### 3.1 Catalog Hygiene & Deduplication Proof
- **`Bulbul+ 2024` (`12,247` clusters):** Programmatic filter `M500_Msun.notna() & (M500_Msun < 9.99e15)` excludes the exact **`1`** Virgo/M87 pipeline clamp (`1eRASS J123049.2+122332`, $z = 0.003$, $M_{500} = 1.00\times 10^{16}\,M_\odot$, `50×` overestimate) and all **`13`** $z < 0.02$ `NaN` rows, while retaining `53` physical rich clusters in $[1.0, 2.3]\times 10^{15}\,M_\odot$ (`10,441` clean clusters total). **Fornax** (`1eRASS J033829.1-352701`, $M_{500} = 5.43\times 10^{13}\,M_\odot$, $L_{500} = 6.173\times 10^{42}\,\text{erg/s}$) passes cleanly.
- **`Merloni+ 2024` Deduplication & Foregrounds:** Verified exact duplicate aliases **`Sextans A == DDO 75`** (`22/22` shared IAU names) and **`Sextans B == DDO 70`** (`19/19` shared IAU names) excluded; `0` Eastern-sky dwarfs included. Across the `5` deduplicated Western dwarfs (`Leo T`, `ESO444-G084`, `NGC 3109`, `Sextans A`, `Sextans B`), real `0.2–0.5 keV` soft-band LHB/SWCX accounts for **`24.65%–30.55%`** of all diffuse counts.

### 3.2 Exact 2×2 Normalization & Channel Reconciliation Table (`N3-2` vs `N3-4`)
Every apparent discrepancy between Wave-2 `N3-2` (`A_NT_95 = 2.62e5 / 4.99e5` Fornax; `2.27e-4` Leo T) and `N3-4` (`8.15e6` Fornax; `9.37e7` Leo T) reduces exactly to (i) dimensionless `A_NT` vs `f_DM` scaling ($f_{\rm DM} = 5.510\,A_{\rm NT}$ at $B=10^{25}, g=0.1$; $12.60\,A_{\rm NT}$ at $200\,\text{g}, g=0.1$), (ii) `Sommer+ 2024` `30 keV` ($g f_{\rm NT} = 6.72\times 10^{-3}$) vs first-principles `IC-starlight + Ore-Powell 3gamma` (`6.0e-4` Fornax = `11.19×` smaller; `5.4e-5` Leo T = `124.4×` smaller), and (iii) Geometric ($R_{\rm eff}=R$) vs Closure I ($R_{\rm eff}/R \sim 4.5\times 10^5$):

| Target | Cross Section | Non-Thermal Channel & Profile Convention | `N3-2` $A_{\rm NT}^{95\%}$ | $f_{\rm DM}^{95\%}$ ($B=10^{25}, 16.7\,\text{g}$) | $f_{\rm DM}^{95\%}$ ($M = 200\,\text{g}$) | Exact Reconciliation Bridge |
| :--- | :---: | :--- | :---: | :---: | :---: | :--- |
| **Fornax** | Geometric | **Ch. A:** `Sommer+24` `30 keV` (`g=0.1`), NFW+$\beta$ LOS, `100% L500` | `2.625e+05` | `1.45e+06` (`1.45e+05` at `10% L500`) | `3.31e+06` | `10% L500` + `11.19×` `f_NT` × `~5.0×` NFW-vs-mean density = **`8.15e+06`** (`N3-4` exact!) |
| **Fornax** | Geometric | **Ch. A2:** `Sommer+24` `30 keV` (`g=0.1`), hardened `N3-RT-3` radial profile (`VIF=8687`) | `4.990e+05` | `2.75e+06` | `6.29e+06` | Marginalizes LHB/SWCX/BCG/smooth-brem/Nagai–Lau clumping; `N_MC=600` cov = **`95.00%`** (`[92.94%, 96.60%]`) |
| **Fornax** | Geometric | **Ch. B:** `N3-4` `IC + 3gamma` (`f_NT=6.0e-4`), uniform $\bar{\rho}_{\rm DM}$, `10% L500` | — | **`8.15e+06`** | `1.86e+07` | Reproduces `N3-4 CE-7` (`8.15e6`) identically |
| **Leo T** | Geometric | **Ch. A:** `Sommer+24` `30 keV` (`g=0.1`), `2.47'` HI aperture (`L_95 = 2.05e36`) | `2.079e+05` | `1.15e+06` | `2.62e+06` | Pure geometric cross section is $>10^6\times$ above $f_{\rm DM}=1$ |
| **Leo T** | Geometric | **Ch. B:** `N3-4` `IC + 3gamma` (`f_NT=5.4e-5`), `3'` cone + `15%` sys floor | — | **`9.37e+07`** | `2.14e+08` | Reproduces `N3-4 CE-7` (`9.37e7`) identically (`124.4×` `f_NT` × `0.66×` aperture/bkg) |
| **Leo T** | Closure I (`f_i=0.03`) | **Ch. C:** `Sommer+24` `30 keV` (`g=0.1`), Base AO18 / Extreme `Blaña+24` | — | — | **`1.30e-4`** (`2.27e-4` `c1_Q=1`) / **`0.0105`** | Exact `1.753×` `c1_Q` bridge explains Wave-2 `2.27e-4`; `IC+3gamma` gives `0.0155` base (`1.26` `Blaña`) |

---

## 4. Module 4 (`N3-CE-8`, `N3-CE-9`, `N3-CE-10`): Gaia WD Reconciliation, Q-Branch, Eddington Bias & $M_{\min}^{\rm NoGo}$ `[REAL+MC+EXACT]`

### 4.1 Exact Reconciliation of $M_{\min}^{\rm NoGo}$ (`6.44e7 g` vs `1.74e9 g`)
Both `N3-2` and `N3-4` use the identical $(1-g)$- and $\rho_{\rm CS}$-independent Mass-Conservation Survival No-Go Theorem $(dE/dx)_{\rm dep}^{\rm surv} < 6 f_{\rm dep} M c^2 \rho_c / \Sigma_{\rm core}$ with $f_{\rm dep} = 0.58$. The sole difference (`26.76×` at `1.05 M_sun`) is the cylindrical ignition threshold convention: `N3-2` uses the Wave-1 1D cylindrical reactive-diffusive PDE ($(dE/dx)_{\rm crit}^{\rm CO} = 1.10\times 10^{21}\,\text{erg/cm}$ at $\rho_c = 3.87\times 10^7\,\text{g/cm}^3$), whereas `N3-4` uses Timmes–Woosley's conservative full-cylinder $\pi \lambda_{\rm trig}^2 u_{\rm ig}$ formula (`2.94e22 erg/cm`):

| WD Core Benchmark | $\rho_c$ [$\text{g/cm}^3$] | $\Sigma_{\rm center}$ [$\text{g/cm}^2$] | $(dE/dx)_{\rm crit}^{\rm CO}$ (`N3-2` PDE) | $(dE/dx)_{\rm crit}^{\rm CO}$ (`N3-4` TW92) | Ratio (`TW92/PDE`) | $M_{\min}^{\rm NoGo}$ C/O (`N3-2` PDE) [g] | $M_{\min}^{\rm NoGo}$ C/O (`N3-4` TW92) [g] | Margin Above $10^4\,\text{g}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1.05 $M_\odot$ (C/O top)** | `3.87e+07` | `7.09e+15` | `1.10e+21` | `2.94e+22` | `26.76×` | **`6.44e+07`** | **`1.72e+09`** (`1.74e+09` ref) | **`3.81–5.24 dex`** |
| **1.15 $M_\odot$ (O/Ne/merger)** | `7.83e+07` | `1.16e+16` | `1.72e+20` | `5.45e+21` | `31.62×` | `8.16e+06` | `2.58e+08` | `2.91–4.41 dex` |
| **1.25 $M_\odot$ (O/Ne/merger)** | `1.90e+08` | `2.14e+16` | `4.23e+19` | `5.83e+20` | `13.77×` | `1.52e+06` | `2.09e+07` | `2.18–3.32 dex` |
| **1.33 $M_\odot$ (O/Ne/merger)** | `5.16e+08` | `4.22e+16` | `1.29e+19` | `5.05e+19` | `3.90×` | `3.37e+05` | `1.31e+06` | `1.53–2.12 dex` |

Under **both** conventions (`6.44e7 g` AND `1.72–1.74e9 g`, with O/Ne `560×` higher still), canonical Charter AQNs ($M \le 10^4\,\text{g}$) have strictly **$N_{\rm exp} \equiv 0$** WD ignitions.

### 4.2 Why Our Primary `[0.95, 1.05)` C/O Stratum (`4,639` WDs) Is Immune to `N3-CE-8` & `N3-CE-10`
Reproducing `N3-4`'s real-data diagnostics directly on `GF21` (`8,600` WDs) and `O'Brien+ 2024` (`1,078` 40 pc WDs):
1. **Q-Branch Cooling-Halt Immunity:** While **`43.83%` (`1,076 / 2,455`)** of real `GF21` `1.08–1.23 M_sun` WDs pile into `Bédard+ (2024)`'s $^{22}\mathrm{Ne}$ Q-branch strip (`12.8 <= GMAG <= 13.7, -0.2 <= BP-RP <= 0.5`), **`0 / 4,639` (`0.0%`)** of our canonical `[0.95, 1.05)` C/O stratum carries `N3-1`'s physical Q-branch flag (`on_Q_branch_CMD`), AND even excising the entire `GMAG` box `[12.8, 13.7]` inside `[0.95, 1.05)` leaves **`3,032` WDs** (`7,853.9 Gyr`, `372.2×` `SS20`)!
2. **Eddington Interloper Immunity:** Using actual `GF21` per-star `e_MassH` (`N_MC = 500`), **`81.94%`** of `M_obs >= 1.30` WDs are `M_true < 1.25` interlopers and **`88.69%`** of `M_obs >= 1.35` WDs are `M_true < 1.30` interlopers — explaining why naive Cut 1 down to `3.51e-12 cm^2` is driven by `35` noisy ultra-massive stars, whereas `[0.95, 1.05)` sits far below the `1.30–1.38 M_sun` tail!
3. **Salpeter Coulomb EOS Immunity:** While `GR TOV + Salpeter` vs `GR TOV ideal` shifts $\rho_c$ by **`7.58×`** (`154.4×` in $\sigma_{X,\min}$) at `1.38 M_sun`, across our `[0.95, 1.05] M_sun` C/O band $\rho_c$ shifts by only **`1.20×–1.24×`** (`2.05×–2.33×` in $\sigma_{X,\min}$)!
4. **40 pc Merger Immunity:** In volume-complete `O'Brien+ 2024`, magnetic/DQ merger signatures jump from `14.3%` (`[0.95, 1.05)`) to **`50.0%`** (`>= 1.05 M_sun`).
5. **Formal Disposition of `N3-3` Orbital Tomography (`N3-CE-9`):** **DROPPED** as a Macro discovery discriminator, endorsing BOTH `N3-4`'s `-3.54σ` (`65.6%` FPR $< -3\sigma$) `Macro=0` DWD-merger clock-reset mimic (+ `57.2 km/s` missing-RV $v_\phi$ error) AND `N3-1`'s real `GF21` kinematic test showing zero age-inversion (`+6.56σ` standard thick-disk gradient).

### 4.3 Unified Real Gaia eDR3 (`8,600` WDs) & `O'Brien+ 2024` (`40 pc`) Multi-Stratum Elastic-Macro Bounds
We report **both** exact `N3-4 CE-10` Cuts (`N3-4` Mestel ages, `0.4 R_WD` core exposure) **and** our full chord-integrated `O'Brien+ 2024`-calibrated (`rms = 0.0786 dex`) survival bounds (`mu_95 = 3.299`, nuisance-marginalized) across every conservative & adversarial stratum:

| Real Gaia / 40 pc Stratum | `N` (`N_1e-3`) | $\sum t_{\rm cool}$ [Gyr] | $\sigma_{X,\min}(10^{18}\,\text{g})$ [$\text{cm}^2$] (`N3-4` / Chord) | $M_{X,\max}^{95\%}(10^{-3}\,\text{cm}^2)$ [g] (`N3-4` / Chord) | $M_{X,\max}^{95\%}(10^{-6}\,\text{cm}^2)$ [g] (`N3-4` / Chord) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`S1`: Primary Canonical C/O `[0.95, 1.05)`, Salpeter** | `4,639` (`4,639`) | `10,858.2` (`514.6×` `SS20`) | **`2.22e-5`** / **`1.13e-5`** | **`2.25e+23`** / **`3.53e+23`** | `0` / `0` |
| **`S1-Ideal`: Primary Canonical C/O `[0.95, 1.05)`, Ideal TOV** | `4,639` (`4,639`) | `10,858.2` | **`5.17e-5`** / **`2.59e-5`** | `2.39e+23` / `3.01e+23` | `0` / `0` |
| **`S1-Bédard`: `0.5×` – `2.0×` Cooling-Age Bracket (Chord)** | `4,639` | `5,429 – 21,717` | `1.13e-5` (invariant) | `1.76e+23 – 7.05e+23` | `0` |
| **`S1-noQ-N31`: `N3-1` Q-Branch Flag Excluded** | `4,639` (`0` lost!) | `10,858.2` | `2.22e-5` / `1.13e-5` | `2.25e+23` / `3.53e+23` | `0` / `0` |
| **`S1-noQ-CMD`: Strict CMD Box `[12.8, 13.7]` Excluded** | `3,032` (`3,032`) | `7,853.9` (`372.2×` `SS20`) | **`2.22e-5`** / **`1.13e-5`** | **`1.61e+23`** / **`2.55e+23`** | `0` / `0` |
| **`S1-Adv6A`: `N3-4` Cut 6 (`m_1sig <= 1.05`, He, Ideal TOV)** | `8,600` (`1,811`) | `16,803.2` | **`5.18e-5`** / **`2.59e-5`** | **`6.14e+22`** / **`9.18e+22`** | `0` / `0` |
| **`S1-Adv6B`: Double-Guarded Strict C/O (`m_H,m_atm<1.05`, `m_1sig`, Ideal)** | `4,600` (`417`) | `10,852.6` | **`7.15e-5`** / **`2.61e-5`** | **`1.54e+22`** / **`1.88e+22`** | `0` / `0` |
| **`S1-Adv6C`: Double-Guarded Strict C/O + CMD Box Excluded** | `2,993` (`227`) | `6,573.4` (`N3-4` ages) | **`8.81e-5`** | **`7.46e+21`** | `0` |
| **`S2-ONe`: True O/Ne `>= 1.05 M_sun` (`560×` $dE/dx$, Salpeter)** | `3,961` (`6,624` w/ CO) | `8,141.4` | `1.96e-9` / `4.61e-7` | `2.70e+23` / `9.29e+22` | `6.56e+20` / `2.71e+21` |
| **`S2-ONe-Guard`: True O/Ne + `e_MassH < 0.05` Eddington Guard** | `504` (`341`) | `679.4` | **`1.17e-7`** / **`4.62e-7`** | `5.59e+21` / `1.32e+22` | `5.46e+19` / `5.90e+20` |
| **`S3-OB24`: Volume-Complete 40 pc Spectroscopic C/O** | `21` | `56.2` | — / `1.14e-5` | — / `1.80e+21` | `0` |
| *Diagnostic Only: Naive All-C/O (`Cut 1` Salp / `Cut 2` Ideal)* | `8,600` | `18,999.7` | `3.51e-12` / `2.14e-10` | `3.45e+23` / `3.69e+23` | `3.38e+22` / `2.44e+22` |

*(Note: `S1-Adv6A` reproduces `N3-4 CE-10` Cut 6 to `< 0.2%`: `1,811` stars, `5.18e-5 cm^2`, `6.14e22 g`. `S1-Adv6B` prevents any `MassH >= 1.05` O/Ne candidate from scattering downward into the C/O stratum while still penalizing every surviving C/O star by `M_atm - 1 sigma` under Ideal TOV — yielding a strictly guarded conservative Elastic-Macro exclusion of $\sigma_X \ge 2.6\text{–}7.1\times 10^{-5}\,\text{cm}^2$ up to $M_X \sim 1.5\text{–}1.9\times 10^{22}\,\text{g}$!)*

---

## 5. Pre-Audit Summary & `N_MC = 600` Frequentist Coverage Calibration `[SYNTHETIC CALIBRATION]`

All three pre-audit checks and all four end-to-end `N_MC = 600` coverage calibrations **PASS** strictly inside `[92.0%, 98.0%]`:

| Probe / Pre-Audit Metric | Observed Result | Clopper-Pearson 95% CI | Target Criterion | Status |
| :--- | :---: | :---: | :---: | :---: |
| **Electrosphere `g_exact` norm / $S_{\rm pl}$ energy conservation** | `3.15e-5` / `4.44e-16` | — | `< 1e-4` / `< 1e-6` | **PASS** |
| **Max relative diff vs `N3-4 CE-1` 6-env table** | `1.53e-4` (`0.015%`) | — | `< 1e-2` | **PASS** |
| **Leo T `200 g` $f_{\rm ion}$-marginalized 95% UL coverage** | `562 / 600` (**`93.67%`**) | `[91.41%, 95.48%]` | `[92.0%, 98.0%]` | **PASS** |
| **Fornax `N3-RT-3` hardened radial profile 95% UL coverage** | `570 / 600` (**`95.00%`**) | `[92.94%, 96.60%]` | `[92.0%, 98.0%]` | **PASS** |
| **Gaia `S1` Primary C/O 95% survival coverage (`0` monot. viol.)** | `567 / 600` (**`94.50%`**) | `[92.36%, 96.18%]` | `[92.0%, 98.0%]` | **PASS** |
| **Gaia `S1-Adv` Adversarial C/O 95% survival coverage (`0` monot. viol.)** | `568 / 600` (**`94.67%`**) | `[92.55%, 96.32%]` | `[92.0%, 98.0%]` | **PASS** |

---

## 6. Scientific Loop (`Prediction -> Evidence -> Judgment Update -> Next Action`)

- **Prediction:** Fixing `N3-CE-1` (`c1_rad == c1_plasma`) will raise consistent $S_{\rm pl}$ AQN temperatures without reviving thermal eROSITA in Closure II/III or Fornax; mapping Leo T across $f_{\rm ion} \in [10^{-4}, 10^{-1}]$ will isolate the low-$f_{\rm ion}$ neutral-core regime where complementary GALEX/eROSITA bounds take over; stratifying Gaia C/O WDs at `0.95–1.05 M_sun` with Q-branch & 1-$\sigma$ Eddington guards will preserve a robust Elastic-Macro bound orders of magnitude stronger than `SS20`.
- **Evidence:** All 4 predictions verified quantitatively (`ALL_PRE_AUDITS_PASS = True`, `max_diff_vs_N3_4 = 1.53e-4`, all 4 `N_MC=600` coverages in `[93.67%, 95.00%]`, zero `Bulbul+24` Virgo clamp contamination, exact `DDO 70/75` deduplication, `Cut 6A` `1,811`-star match & `Cut 6B` double-guarded C/O bound `1.54–1.88e22 g`). Unexpected bonus discovery: fixing `N3-CE-1` raises `200 g` Closure-I Leo T to `76.6–92.1 eV`, enabling a purely thermal (`g=0`) eROSITA-DE kill at `f_DM_95 = 2.34e-6`!
- **Judgment Update:** All 6 Red-Team gates (`N3-RT-1 .. N3-RT-6`) now evaluate to **PASS** on real data. Wave-2B `wave2b_common_spec.json` + `.npz` is completely reconciled with `N3-4` and `N3-1` and ready for independent `< 1e-6` numerical verification by Seat `N3-5`, followed by Seat `N3-6` final audit.
- **Next Action / Earliest Open Bottleneck:** Hand off `seat-2/wave2b_common_spec.json` (`e01ff8e0...`) and `seat-2/wave2b_common_spec_arrays.npz` (`f2d838b1...`) via Orchestrator to Seat `N3-5` for independent Wave-2B numerical verification (`< 1e-6` cross-check of all 4 modules) prior to final unblinding of Seat `N3-6`.

---

## 7. Cryptographic Receipts (SHA-256)

Verified on disk via PowerShell `Get-FileHash` (confirming ALL Wave-1 and Wave-2 files remain 100% untouched):
- `seat-2/wave2b_reconciled.py`: `d88b83c06403e52fc99e6137e2d1a05e637fcce1887760b0404ba637f4a930f2`
- `seat-2/wave2b_common_spec.json`: `e01ff8e036869ac1b4fda81db8d4f707a9a8eda158e6f33d45034b64f72b0121`
- `seat-2/wave2b_common_spec_arrays.npz`: `f2d838b1c2f63e8c84b34044b9b5414fa63771c9bac80469545770c2e713a4fb`
- `seat-2/wave2b_reconciled_results.json`: `8c3d2a156ed20339cc9e0027f51836672ced3f6fe6e0d93697e9d7b1a3d9ddcc`
- `seat-2/wave2b_reconciled_report.md`: recorded in final verification receipt
