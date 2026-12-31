# Seat N3-2 (Blue Team Main Lead) — Wave 4 Paper A Radiation & Dwarf-Calorimetry Package

- **Paper A Target (JCAP):** *Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget Constraints from Ultraviolet Observations of Nearby Dwarf Galaxies*
- **Scope & Provenance:** Strictly Paper A radiation, microphysics, matched literature benchmarks, Leo T calorimetry, and UV/X-ray contextual hygiene. **ALL White Dwarf calculations (#23-#34) and withdrawn diffuse eROSITA exclusions are excluded.** Reads ONLY raw `data/` via portable relative paths (`17/17` raw manifest files authenticated, `20584163` bytes; `data/manifest.json` SHA-256 `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3`). CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), runtime `274.62 s`, master seed `20261231`.

## 0. Executive Verification Matrix (`Recomputed Directly from Raw JSON Arrays`)

- **Corrected Leo T Exclusivity Scope (`R2 §4.2` Fixed):** Across the 6-point ambient ionization grid (`f_ion in [0, 0.03]`, `200 g`, `F_anti = 0.6`), **Baseline Closure I self-consistent `FS22` retains `2/6` conditional exclusions** (`f_DM^max(0.01) = 7.48802e-02`, `f_DM^max(0.03) = 3.06393e-04`), whereas **Perturbed `Blaña+ 2024` self-consistent `FS22` (`0/6`)** and **ballistic Closure II (`0/6`)** remove exclusion across the entire sampled grid. Closure I electrostatic capture and ambient ionization equilibrium remain explicit open microphysical assumptions.

| Audit Module | Computed Verdict | Raw-Array Quantitative Verification |
| :--- | :---: | :--- |
| **Raw `data/manifest.json` Audit** | **`PASS`** | `17/17` files, `20584163` B verified |
| **M1: Full Complex BH Mie & Gould** | **`PASS`** | `max(BH vs mp50)=1.3842e-15`, `FZ08 E-cons=9.9920e-15`, `FS22 E-cons=2.6645e-15`, `Sommer f_X=0.02513782` |
| **M2: Matched Literature Benchmarks (`G4`)** | **`PASS`** | `FS22 slope=4.35381`, `WW23 6D MC err=2.5955e-03`, `Majidi Cl.I slope=0.571429` |
| **M3: Leo T & `+/-30%` `eta_heat` Sweep** | **`PASS`** | `Base FS22=2/6`, `Blana+24 FS22=0/6`, `Cl.II=0/6`; fixed-`f_ion` cov `94.6667%` / `95.0000%` |
| **M4: Murthy Poles & eROSITA Context** | **`PASS`** | Clean `NGP/SGP=343/374`, `12-sec t=-2.84905`; Bulbul `10441` clean, Leo T `N(<3')=0` |

---

## 1. Module 1: Full Complex-Index Bohren–Huffman Mie Everywhere, Exact Gould Attribution & `FS22` Feedback `[MODEL]`

- **Exact Gould vs Piecewise Kernel Attribution (`R2 §10.1 #5`):** $I_{\rm Gould} = 59.9632783197$ (**`-0.06120%`** below `60`), whereas the `FZ08` Eq. (24) piecewise kernel integrates to $I_{\rm pw} = 62.1684760106$ (**`+3.61413%`** above `60` and **`+3.67758%`** above $I_{\rm Gould}$). Consistent plasma-suppressed `FZ/Bolt` flux ratio at `1 eV` is **`1.65296x`** (vs incompatible `c1` mismatch `31.25178x`). Exact `Sommer+ 2024` Eqs. (21)-(23) X-ray fraction: **`f_X = 0.02513782`** (`2.67155x` smaller than the erroneous exponential approximation).
- **Zero-Switchover Full Complex-Index BH Mie (`R2 §4.1`):** Production uses exact Wronskian complex-index Bohren–Huffman Mie across the entire frequency grid (NO impedance approximation, NO `x_M = 400` Fresnel switchover). Maximum discrepancy vs independent 50-digit `mpmath` scaled-Bessel BH Mie across `x_M in [0.01, 1000]` (`16.7 g` & `200 g`) is **`1.3842e-15`**; continuity across `x_M = 399.9, 400.0, 400.1` has relative curvature kink `2.1818e-08` (completely removing Wave 3B's `0.4183%` Mie-to-Fresnel discontinuity!).
- **Leo T `200 g` Self-Consistent `FS22` Feedback & Nonzero `DDO154` FUV:** Unsuppressed `FZ08` reaches `T = 22.34918 eV` (`f_EUV = 0.494485`); fixed-power `FS22` yields `T = 8.13962 eV` (`f_EUV = 0.923580`, `1.86776x` fraction boost); **self-consistent full-BH-Mie `FS22`** settles at **`T = 2.224976 eV`** (`f_EUV = 0.183147`), yielding **`863.3619x`** EUV luminosity suppression (`L_FS22/L_FZ = 1.15826e-03`). Ballistic Closure II cools to `1.24726 eV`; OML–Richardson Closure III cools to `0.46288 eV`. `DDO154_WIM_fion0p1` retains nonzero full-BH-Mie `FS22` `f_FUV = 0.0036334`.

| $T$ [eV] | $F_{\rm FZ,unsupp}$ [cgs] | $F_{\rm FS22,BH}$ [cgs] | $F_{\rm FS22}/F_{\rm FZ}$ | `FZ08` E-Cons Err | `FS22` Full-BH E-Cons Err |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0.2` | `1.93200e+03` | `9.12451e+04` | `47.2284x` | `2.8866e-15` | `2.2204e-16` |
| `0.5` | `9.48968e+04` | `5.12540e+06` | `54.0103x` | `1.7764e-15` | `2.2204e-16` |
| `1.0` | `1.80563e+06` | `1.01017e+08` | `55.9455x` | `1.5543e-15` | `0.0000e+00` |
| `2.0` | `3.43563e+07` | `2.05265e+09` | `59.7460x` | `9.9920e-16` | `0.0000e+00` |
| `5.0` | `1.68753e+09` | `1.15753e+11` | `68.5934x` | `1.6653e-15` | `0.0000e+00` |
| `10.0` | `3.21092e+10` | `2.48744e+12` | `77.4683x` | `3.1086e-15` | `4.4409e-16` |
| `50.0` | `3.00090e+13` | `2.86778e+15` | `95.5639x` | `9.9920e-15` | `2.6645e-15` |

---

## 2. Module 2 (`R2 §11.3 G4`): Two Genuine Matched Literature Benchmarks `[BENCHMARK]`

### 2.1 Benchmark 1 — `Flambaum & Samsonov (2022, PRD 105, 123011; arXiv:2112.07201)` Emissivity & Asymptotics
- **Skin-Depth Scaling & Enhancement:** Across `T in [0.5, 5.0] eV` ($\omega \ll \gamma = 475\,\text{eV}$), full-BH-Mie bolometric power scales as $F_{\rm FS22} \propto T^{4.35381}$ (strictly between `FZ08` `4.25` and the flat-slab skin-depth limit `4.50`, softened slightly by curved-sphere Mie $O(x_M^{-2/3})$ low-frequency enhancement), enhancing radiation over `FZ08` by `47x-96x` (`R = 2.25e-5 cm`) and up to `>100x` at `R = 1e-5 cm`, reproducing `FS22`'s published $O(10^2)\times$ enhancement.
| $x_M$ (`16.7 g`) | $Q_{\rm abs}^{\rm BH}$ (Prod) | `Eq.(30b)` vs BH Rel Diff | Dipole $6\,\mathrm{Re}(1/m)$ Rel Diff | BH / Flat Fresnel Excess |
| :---: | :---: | :---: | :---: | :---: |
| `0.005` | `3.060902e-06` | `2.0833e-08` | `1.9950e-04` | `+12.4788%` |
| `0.01` | `4.329068e-06` | `1.0415e-08` | `1.2578e-04` | `+12.4876%` |
| `0.1` | `1.371775e-05` | `1.0247e-09` | `2.0014e-03` | `+12.7306%` |
| `1` | `7.297299e-05` | `1.3394e-11` | `4.0722e-01` | `+89.8094%` |
| `10` | `1.343012e-04` | `2.2028e-10` | `1.0099e-02` | `+11.4153%` |
| `100` | `3.551682e-04` | `2.8936e-09` | `1.1212e-01` | `+1.2542%` |
| `400` | `5.482710e-04` | `2.2658e-08` | `1.2194e-01` | `+0.4183%` |
| `1e+03` | `6.133614e-04` | `1.2063e-07` | `1.2371e-01` | `+0.293573%` |
| `4e+03` | `6.329673e-04` | `1.8569e-06` | `1.2310e-01` | `+0.485132%` |

### 2.2 Benchmark 2A — `Wadekar & Farrar (2021)` / `Wadekar & Wang (2023)` Eq. (18) Spatial Leo T Integral (`r <= 350 pc`)
- **Spatial Form-Factor & Cooling Discrepancy Budget:** 6D Maxwellian Monte Carlo agrees with the exact analytic collision kernel to `2.5955e-03`. Integrating spatially over `r <= 350 pc` (Burkert DM halo + Plummer/Gaussian HI) relaxes the 1-zone bound by `+12.0%` (`AO18` Gaussian) to `+30.6%` (`Faerman+13` Plummer). Our unshielded Dalgarno–McCray cooling at `x_e = 0.01` (`4.69919e-30 erg cm^-3 s^-1`) exceeds `Wadekar & Farrar (2021)`'s Cloudy value (`1.4000e-30`) by `3.3566x`, transparently bracketing `WW23`'s `O(1 cm^2/g)` bound.
| Radial Profile (`r <= 350 pc`) | $\sigma_{\rm DM}$ [km/s] | $n_{\rm H}(0)$ [cm$^{-3}$] | Spatial Form Factor | $\sigma/M$ (WF21 Cloudy) [cm$^2$/g] | $\sigma/M$ (Dalgarno–McCray) [cm$^2$/g] |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Homogeneous_1zone_n0p07` | `6.9` | `0.0700` | `1.00000` | `1.27429` | `4.27724` |
| `Homogeneous_1zone_n0p07` | `7.5` | `0.0700` | `1.00000` | `1.03393` | `3.47045` |
| `Spatial_AO18_Gaussian_sig210pc` | `6.9` | `0.150466` | `1.11973` | `1.42687` | `4.78937` |
| `Spatial_AO18_Gaussian_sig210pc` | `7.5` | `0.150466` | `1.11973` | `1.15772` | `3.88597` |
| `Spatial_Faerman13_Plummer_rc200pc` | `6.9` | `0.273246` | `1.30646` | `1.66481` | `5.58806` |
| `Spatial_Faerman13_Plummer_rc200pc` | `7.5` | `0.273246` | `1.30646` | `1.35079` | `4.53401` |

### 2.3 Benchmark 2B — `Majidi et al. (2024, arXiv:2406.12122)` Eqs. (3.5)–(3.6) Non-Tautological Discrepancies
- **Ionized Scaling Slopes (`v = 220 km/s, WIM`):** Unbounded Closure I gives $d\ln T / d\ln n_{\rm ion} = 0.571429$ (exact analytic `4/7 = 0.571429`), whereas Ballistic Closure II gives `0.303494` (approaching asymptotic `1/3 = 0.333333` for $e\Phi \gg E_{\rm kin}$). Neutral-gas exact-integral shifts vs the rounded `I = 60` analytical formula:
| $n_{\rm H}$ [cm$^{-3}$] | $T_{\rm pub,I=60}$ [eV] | `I_Gould` Shift | `I_pw` Shift | `S_pl (Bolt)` Shift | Full-BH `FS22` Shift |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `1e-03` | `0.0554257` | `+0.0144061%` | `-0.83190%` | `+372.9580%` | `-50.7784%` |
| `1e-02` | `0.09528` | `+0.0144061%` | `-0.83190%` | `+343.6384%` | `-52.4423%` |
| `1e-01` | `0.16379` | `+0.0144061%` | `-0.83190%` | `+317.7342%` | `-54.6005%` |
| `1e+00` | `0.28157` | `+0.0144061%` | `-0.83190%` | `+294.9012%` | `-57.3429%` |
| `1e+01` | `0.48405` | `+0.0144061%` | `-0.83190%` | `+274.8078%` | `-59.5612%` |

---

## 3. Module 3 (`R2 §4.2, #1, #8, #9`): Leo T Gas-Consistent Diagram & Explicit `+/-30%` `eta_heat` Sweep `[REAL+MODEL]`

- **Exclusion Counts (`f_DM^max < 1`, recomputed from raw rows):** Base Cl.I `FZ` Unsupp = **`4/6`**, Base Cl.I `FZ` ConsBolt = **`5/6`**, **Base Cl.I `FS22` Self = `2/6`**, Perturbed `Blaña+24` Cl.I `FZ` Unsupp = **`2/6`**, **Perturbed `Blaña+24` Cl.I `FS22` Self = `0/6`**, **Base Cl.II Ballistic = `0/6`**, Base Cl.III OML–Rich = **`0/6`**.

| Ambient $f_{\rm ion}$ | Base Cl.I `FZ` Unsupp | Base Cl.I `FZ` ConsBolt | Base Cl.I `FS22` Self | Base Cl.II Ballistic | `Blaña+24` Cl.I `FZ` Unsupp | `Blaña+24` Cl.I `FS22` Self |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0e+00` | `>1e30` | `5.2640e+15` | `>1e30` | `5.2640e+15` | `>1e30` | `>1e30` |
| `1e-04` | `9.3352e+05` | `2.1586e-02` | `>1e30` | `1.9715e+15` | `1.2724e+21` | `>1e30` |
| `1e-03` | `1.5098e-02` | `2.3421e-05` | `2.5519e+11` | `4.7254e+12` | `1.4311e+04` | `>1e30` |
| `3e-03` | `1.2010e-04` | `1.9170e-06` | `3.6396e+03` | `1.1497e+10` | `3.0932e+00` | `2.0893e+20` |
| `1e-02` | `2.3325e-06` | `1.8658e-07` | `7.4880e-02` | `1.5433e+07` | `7.9158e-03` | `1.3059e+08` |
| `3e-02` | `1.4972e-07` | `3.5394e-08` | `3.0639e-04` | `1.2681e+05` | `1.9718e-04` | `2.0050e+02` |

### 3.1 Explicit `+/-30%` Heating-Efficiency Sensitivity Sweep (`eta_heat_mult in [0.7, 1.0, 1.3]`, Closing `R2 §10.1 #9`)
| Ambient $f_{\rm ion}$ | Base `FZ` Unsupp (`0.7 / 1.0 / 1.3`) | Base `FS22` Self (`0.7 / 1.0 / 1.3`) | `Blaña+24` `FZ` Unsupp (`0.7 / 1.0 / 1.3`) | `Blaña+24` `FS22` Self (`0.7 / 1.0 / 1.3`) |
| :---: | :---: | :---: | :---: | :---: |
| `0e+00` | `>1e30` / `>1e30` / `>1e30` | `>1e30` / `>1e30` / `>1e30` | `>1e30` / `>1e30` / `>1e30` | `>1e30` / `>1e30` / `>1e30` |
| `1e-04` | `1.3336e+06` / `9.3352e+05` / `7.1810e+05` | `>1e30` / `>1e30` / `>1e30` | `1.8177e+21` / `1.2724e+21` / `9.7877e+20` | `>1e30` / `>1e30` / `>1e30` |
| `1e-03` | `2.1569e-02` / `1.5098e-02` / `1.1614e-02` | `3.6456e+11` / `2.5519e+11` / `1.9630e+11` | `2.0444e+04` / `1.4311e+04` / `1.1008e+04` | `>1e30` / `>1e30` / `>1e30` |
| `3e-03` | `1.7157e-04` / `1.2010e-04` / `9.2384e-05` | `5.1995e+03` / `3.6396e+03` / `2.7997e+03` | `4.4188e+00` / `3.0932e+00` / `2.3794e+00` | `2.9847e+20` / `2.0893e+20` / `1.6071e+20` |
| `1e-02` | `3.3322e-06` / `2.3325e-06` / `1.7943e-06` | `1.0697e-01` / `7.4880e-02` / `5.7600e-02` | `1.1308e-02` / `7.9158e-03` / `6.0891e-03` | `1.8656e+08` / `1.3059e+08` / `1.0045e+08` |
| `3e-02` | `2.1389e-07` / `1.4972e-07` / `1.1517e-07` | `4.3770e-04` / `3.0639e-04` / `2.3569e-04` | `2.8169e-04` / `1.9718e-04` / `1.5168e-04` | `2.8643e+02` / `2.0050e+02` / `1.5423e+02` |

- **Conditional Calibration & Open Assumptions:** Holding `f_ion = 0.003` fixed gives `568/600 = 94.6667%` (`[92.5540%, 96.3238%]`) at fixed `eta_heat`, and `570/600 = 95.0000%` (`[92.9389%, 96.6014%]`) with `+/-30%` log-normal `eta_heat` nuisance scatter. Prior-averaged Leo T limits remain withdrawn (fixed `f_ion = 0.003` coverage `146/300 = 48.6667%`). Note explicitly: ambient ionization equilibrium under AQN EUV irradiation remains an open coupled microphysical assumption.

---

## 4. Module 4: `Murthy+ 2010/2025` Spatial Warning & `eROSITA-DE DR1` Catalog Hygiene Only `[REAL]`

- **`Murthy+ 2010/2025` (Foreground Warning Only — NOT a Refutation of `Murthy+ 2026`):** Clean `FUV > 0` poles (`N_NGP = 343`, median `329.9800 CU`; `N_SGP = 374`, median `360.7150 CU`) give unblocked `t = -6.41649` (`6.31234 sigma`), dropping under 12-longitude-sector spatial blocking to **`t = -2.84905` (`p = 0.0110315`)**. Common isotropic monopoles cancel identically in $I_N - I_S$. `Murthy 2025` dust-model `p90-p10` spreads: `161.6419 CU` (`1,673` models, $\tau=0.12$), `60.9342 CU` (`441` models, $\tau=0.10$; full range `105.9241 CU`), and `30.9231 CU` (`165` models, $\tau=0.10$; full range `73.5133 CU`).
- **`eROSITA-DE DR1` Catalog Hygiene Only (`Tubin-Arenas+ 2024, A&A 682, A35`):** `Bulbul+ 2024`: `10441/12247` clean (`1` boundary `1e16` Virgo, `1805` missing `M500`); `Merloni+ 2024`: `847` unique IAU sources (`888` rows), Leo T `N(<3') = 0` (nearest `6.05790'`). **No diffuse X-ray AQN exclusions are claimed.**

---

## 5. Post-Render Strict Relative-Tolerance Check (`<= 1e-4`) & `6/6` Raw-Array Negative Controls

- **Raw-Array Corruption Negative Controls (`R2 §9.1-9.2`):** **`6 / 6`** caught (every corruption mutates an underlying raw array WITHOUT touching cached summaries, recomputes all predicates from raw arrays, and verifies BOTH gate flip `PASS -> FAIL` AND rendered-Markdown change / strict `rel_tol <= 1e-4` detection):
  - `NC1_R2_9p1_FS22_10eV_econs_to_7e-4`: caught=`True` (gate_flipped=`True`, md_changed_or_caught=`True`)
  - `NC2_R2_9p1_Perturbed_LeoT_FS22_0p03_to_0p1`: caught=`True` (gate_flipped=`True`, md_changed_or_caught=`True`)
  - `NC3_Mie_mpmath50_err_to_1e-6`: caught=`True` (gate_flipped=`True`, md_changed_or_caught=`True`)
  - `NC4_LeoT_eta_sweep_corrupt_0p7`: caught=`True` (gate_flipped=`True`, md_changed_or_caught=`True`)
  - `NC5_Benchmark_WW23_6D_MC_err_to_0p25`: caught=`True` (gate_flipped=`True`, md_changed_or_caught=`True`)
  - `NC6_R2_9p2_zero_out_3e-4_in_markdown`: caught=`True` (gate_flipped=`True`, md_changed_or_caught=`True`)

---

## 6. Cryptographic Receipts (64-Hex SHA-256)

- `seat-2/wave4_paperA_radiation.py`: `0975c94f1bdc17fc3efdc633233fc1c3fa77c260ba2efa735edd4b91cdb9d174`
- `seat-2/wave4_paperA_radiation.json`: `a027e9a2ced431c89340500d113f39be003119e2cbf48f8f32b10040fa0761ba`
- `seat-2/wave4_paperA_radiation.md`: verified via SHA-256 immediately after write.
