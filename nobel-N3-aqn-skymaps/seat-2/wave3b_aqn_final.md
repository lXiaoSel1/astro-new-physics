# Seat N3-2 (Blue Team Main Lead) — Wave 3B Final Surgical Patch Report (`N3-W3-KILL-1..4` Closed)

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Standalone Provenance (`Codex #37`):** Reads **ONLY** `7` immutable raw files in `data/` (zero imports from `seat-1` or any prior `wave*` file; all 26 prior `wave1..wave3` files untouched). CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), runtime `290.84 s`, master seed `20261231`.
- **Zero-Drift & Negative-Control Guarantee:** Rendered **100% programmatically** from parsed `wave3b_aqn_final.json` (strict RFC-8259). Every verdict is recomputed directly from parsed JSON numeric arrays and verified by a built-in `4/4` raw-array mutation negative-control suite.

## 0. Executive Summary, Priority-0 Withdrawals & `KILL-1..4` Closure Matrix

- **Prominent Leo T Scope Disclosure (`KILL-4`):** Under our gas-state-consistent, energy-dependent photoelectron-heating calorimetry (`F_anti = 0.6`, `200 g`), **Leo T AQN exclusion vanishes completely (`0/6` `f_ion` points exclude `f_DM = 1`) under Perturbed `Blaña+ 2024` + Self-Consistent `FS22` AND under ballistic Closure II (`0/6`)**, and fails at `f_ion <= 0.003` under Base + Self-Consistent `FS22`. Exclusion survives strictly inside the double-optimistic **(Closure I `GLZ19` + `FZ08` + `f_ion >= 0.001` unperturbed OR `f_ion >= 0.01` `Blaña+ 2024`)** corner.
- **Priority-0 Withdrawals Preserved:** (1) Leo T `9.0449e-5` frequentist bound; (2) observational eROSITA Leo T `2.335e-6` & Fornax proxy diffuse limits; (3) hardcoded `560x` O/Ne bias; (4) universal `(1-g)`-independent No-Go wording; (5) `402.16x Picker+26` & `514.61x SS20` exposure claims + `verified C/O exposure`; (6) refutation of `Murthy+ (2026)`.

| Module / Kill Target | Computed Status | Verified Raw-JSON Quantitative Summary |
| :--- | :---: | :--- |
| **M1: Electrosphere & Fixed `FS22` Mie** | **`PASS`** | `g_norm=1.64e-14`, `FZ08 E-cons=9.99e-15`, `FS22 E-cons=2.25e-13`, `Mie vs full=2.27e-08`, `Sommer fX=0.02513782` |
| **M2: 3 Independent Benchmarks (`G4`)** | **`PASS`** | `WW22 6D MC err=2.60e-03`, `Majidi err=2.00e-15`, `Picker Tab.I=39.196 Gyr` |
| **M3: Leo T (`KILL-4` + `Codex #7-#10`)** | **`PASS`** | `Blana+FS22=0/6`, `Cl.II=0/6`; prior-avg failure `48.67%`; fixed-`f_ion` cov `94.67%` (fixed $\eta$) / `95.00%` (`+/-30%` $\eta$) |
| **M4: `Murthy` Poles & `eROSITA` Hygiene** | **`PASS`** | Clean NGP/SGP `343/374`, `6.3123 sigma` -> `12-sec t=-2.8491`; Bulbul `10,441` clean, Leo T `N(<3')=0` |
| **M5: WD Final (`KILL-1, KILL-2, KILL-3`)** | **`PASS`** | `KILL-1` `1e7` `P_rad/P_deg=2.73/5.32`; `KILL-2` exact `4.85519e7` (`1e6 g` drag-safe); `KILL-3` `OB24` `Massc=1.014` (`2.160e-5`); matched MC `95.00%`/`93.33%` |

---

## 1. Module 1 & 2 Summary (`FZ08`, Fixed `FS22` Mie, `Sommer+24`, & 3 Benchmarks) `[MODEL+BENCHMARK]`

- **Exact `FZ08` & `FS22`:** $I_{\rm Gould} = 59.963278319716$, $I_{\rm pw} = 62.168476010626$ (`+3.61413%` vs `60`; `+3.67758%` vs $I_{\rm Gould}$); consistent `FZ/Bolt` `1 eV` ratio `1.6530x` vs incompatible `31.2518x` mismatch; fixed `b_l = xi_l - i zeta xi_l'` matches exact full complex-index Mie to `2.27e-08` across `x_M in [0.01, 400]` (`4.3290675626e-6` vs `4.3290676077e-6` at `x_M = 0.01`); **`FS22` spectral energy conservation `<= 2.25e-13`** across `0.2-50 eV`; self-consistent Leo T `FS22/FZ` EUV luminosity ratio = **`1.158e-03x`** (`863x` drop); `Sommer+24` `f_X = 0.02513782`.
- **3 Published Benchmarks:** `Wadekar & Wang (2211.07668v2)` 6D collision integral (MC err `2.60e-03`) gives Leo T WNM `sigma_X/M_X <= 3.145 cm^2/g` (`7.5 km/s`); `Majidi+24` scaling err `2.00e-15`; `Picker+26` Table I = `39.196 Gyr`.

---

## 2. Module 3 (`KILL-4` Closed): Leo T Gas-Consistent Conditional Diagram & `eta_heat` Nuisance Audit `[REAL+MODEL]`

| Ambient $f_{\rm ion}$ | Base Cl.I `FZ` Unsupp | Base Cl.I `FZ` ConsBolt | Base Cl.I `FS22` Self | Base Cl.II Ballistic | `Blaña+24` Cl.I `FZ` Unsupp / `FS22` Self |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0e+00` | `>1e30` | `5.264e+15` | `>1e30` | `5.264e+15` | `>1e30` / `>1e30` |
| `1e-04` | `9.335e+05` | `2.159e-02` | `>1e30` | `1.972e+15` | `1.272e+21` / `>1e30` |
| `1e-03` | `1.510e-02` | `2.342e-05` | `2.552e+11` | `4.725e+12` | `1.431e+04` / `>1e30` |
| `3e-03` | `1.201e-04` | `1.917e-06` | `3.640e+03` | `1.150e+10` | `3.093e+00` / `2.089e+20` |
| `1e-02` | `2.333e-06` | `1.866e-07` | `7.488e-02` | `1.543e+07` | `7.916e-03` / `1.306e+08` |
| `3e-02` | `1.497e-07` | `3.539e-08` | `3.064e-04` | `1.268e+05` | `1.972e-04` / `2.005e+02` |

- **Explicit `eta_heat` Caveat (`KILL-4`):** Holding `f_ion = 0.003` AND `eta_heat` fixed yields `568/600 = 94.67%` (`[92.55%, 96.32%]`); adding `+/-30%` log-normal photoionization/SvS85 `eta_heat` nuisance scatter (still conditional on fixed `f_ion = 0.003`) yields `570/600 = 95.00%` (`[92.94%, 96.60%]`). Prior-averaged `9.0449e-5` remains formally withdrawn (`48.67%` at fixed `f_ion = 0.003`).

---

## 3. Module 4: Clean `Murthy+ 2010/2025` Spatial Warning & Honest `eROSITA-DE DR1` Hygiene `[REAL]`

- **`Murthy+ 2010/2025`:** `N_NGP = 343` (`329.98 CU`) vs `N_SGP = 374` (`360.72 CU`), unblocked `t = -6.4165` (`6.3123 sigma`) -> 12-sector spatial block **`t = -2.8491` (`p = 0.01103`)**. `Murthy 2025` `p90-p10`: `161.64 CU` (`1,673` models, $\tau=0.12$) and `60.93 CU` (`441` models, $\tau=0.10$; full range `105.92 CU`).
- **`eROSITA-DE DR1`:** `Bulbul+24` `10441/12247` clean (`1` Virgo `1e16 M_sun`, `1805` missing); `Merloni+24` `847` unique sources; Leo T `N(<3') = 0` (nearest `6.0579'`, expected 3' bkg `10.71` cts). No diffuse X-ray exclusion claimed without raw photon/exposure maps.

---

## 4. Module 5 (`KILL-1, KILL-2, KILL-3` Closed): First-Principles White-Dwarf Final Results `[REAL+MODEL+PDE]`

### 4.1 Verified `50/50 C/O` (`4.3 GK`) PDE & `KILL-1` `O/Ne` Isochoric Breakdown / $T_{\rm hot}$ Sensitivity Warning
| $\rho$ [g/cm$^3$] | C/O `4.3 GK` PDE / Lit | `O/Ne / C/O` (`4.5 / 5.5 / 6.5 / 7.5 / 10.0 GK`) | `4.5->10 GK` Drift | $P_{\rm rad}/P_{\rm deg}$ (`5.5 / 6.5 GK`) | w/ Exact FD $e^+e^-$ (`5.5 / 6.5 GK`) | Valid (`Prad` / `+FD`)? |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1.00e+07` | `0.87x` | `4405x` / `404x` / `93x` / `38.1x` / `15.31x` | **`288x`** | `2.728` / `5.321` | `6.52` / `12.95` | **`False` / `False`** |
| `4.86e+07` | `1.29x` | `3673x` / `287x` / `58x` / `22.0x` / `8.03x` | **`457x`** | `0.291` / `0.567` | `1.00` / `1.62` | **`True` / `False`** |
| `1.00e+08` | `1.98x` | `3227x` / `230x` / `44x` / `15.7x` / `5.38x` | **`600x`** | `0.107` / `0.209` | `0.52` / `0.79` | **`True` / `True`** |
| `1.00e+09` | `1.22x` | `1942x` / `101x` / `14x` / `4.1x` / `1.05x` | **`1841x`** | `0.005` / `0.009` | `0.09` / `0.13` | **`True` / `True`** |

- **Downgrade Statement (`KILL-1`):** At 1e7 g/cm^3, P_rad/P_deg = 2.73 (5.5 GK) and 5.32 (6.5 GK) (6.53 / 12.95 with exact Fermi-Dirac e+e- pairs), violating the isochoric approximation; at 1e9 g/cm^3, omitting e+e- heat capacity, pair/plasma neutrino cooling, and 20Ne/16O photodisintegration yields a 1,841x monotonic drift across T_hot in [4.5, 10.0] GK. Even at `1.05 M_sun` (`4.86e7 g/cm^3`), adding exact Fermi-Dirac $e^+e^-$ pressure pushes thermal pressure to `1.00-1.62 P_deg` (`isochoric_valid_with_FD_pairs = False`), restricting strict isochoric validity to `>= 1e8 g/cm^3` where `O/Ne` still drifts `600-1841x` across `T_hot in [4.5, 10.0] GK`. Accordingly, `O/Ne` 1D PDE values are retained strictly as an **isochoric fixed-$T_{\rm hot}$ order-of-magnitude warning** against naive C/O bounds above `1.05 M_sun`, NOT as a precision O/Ne threshold. By contrast, `50/50 C/O` at `4.3 GK` has $P_{\rm rad}/P_{\rm deg} = 0.109$ (`0.551` w/ pairs) at `1.05 M_sun`, matches `Fedderke+ 2020` within `0.87-2.09x`, and pion/EM transport gives `R_trig / L_95_EM = 1473` (`f_dep = 0.606` at `f_ax=1/3`, `0.909` at `f_ax=0`).

### 4.2 Exact Mass-Matched Conditional Survival Theorem (`1.05 M_sun`) & `KILL-2` Crust-Drag Counterexamples
- **Exact `1.050000 M_sun` Salpeter TOV Benchmark:** $\rho_c = 4.855190e+07\,\text{g/cm}^3$, $\Sigma_c = 8.312906e+15\,\text{g/cm}^2$, $M_{\min}^{\rm cond} = \mathbf{3.31560e+07\,\text{g}}$ (Fedderke, `f_dep=0.58`) / **`9.36079e+08 g`** (TW92) / `3.1749e+07 g` (derived `f_dep=0.606`) / `1.9230e+07 g` (`f_dep=1` ceiling). Core thermal diffusion speed $v_{\rm diff} = D_{\rm th}/R_{\rm trig} = 8.879\,\text{km/s}$. Under full geometric crust drag (`C_D = 1` & ram-pressure `C_D = 2`), surface infall kinetic energy is completely dissipated in the crust, leaving gravity-driven terminal sinking $v(r)$: at exact center $r = 0$ ($g \to 0$), $v(0) = L_{\rm drag}\sqrt{8\pi G\rho_c/3}$ stalls below `1 km/s` (`0.092 / 0.046 km/s` for `10^4 g`, `0.438 / 0.219 km/s` for `10^6 g`), whereas across the dense core $r = 0.1 R_{\rm WD}$ ($\rho = 0.964\,\rho_c$), `10^6 g` maintains highly impulsive sinking (`Pe = 3.9 / 2.7 >> 1`) with $dE/dx = 37.7-153\times$ Fedderke — proving Hypothesis `H3` (non-increasing $f_{\rm ann}(\rho)$) is strictly required even with full crust drag.
| Exact `1.050000 M_sun` Counterexample | $M_0$ (`% M_min`) | $f_{\rm env} \to f_{\rm core}$ | Surviving $R_c$ [cm] | $v(0.1 R_{\rm WD})$ (`C_D=1/2`) | $v(0)$ (`C_D=1/2`, `<1`?) | Core / `0.1R` $dE/dx$ (`x Fed`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `10^4 g` (low $f_{\rm env}$, stalls at $r=0$) | `1e+04 g` (`0.030%`) | `1.00e-06 -> 1` | `1.8371e-04` | `15.78` / `11.16 km/s` (`Pe=1.8`) | `0.092` / `0.046` (`True`) | **`8.86x`** / `6.87x` |
| `10^6 g` (low $f_{\rm env}$, core-impulsive) | `1e+06 g` (`3.016%`) | `1.00e-06 -> 1` | `8.7433e-04` | `34.31` / `24.26 km/s` (`Pe=3.9`) | `0.438` / `0.219` (`True`) | **`200.71x`** / `153.29x` |
| `10^6 g` (mod $f_{\rm env}$, core-impulsive) | `1e+06 g` (`3.016%`) | `1.05e-04 -> 1` | `2.5680e-04` | `24.15` / `17.08 km/s` (`Pe=2.7`) | `0.129` / `0.064` (`True`) | **`17.31x`** / `37.65x` |

### 4.3 `KILL-3` Closed: Consistent Tier-A `OB24` `(Massc, Agec)` Benchmarks & Tier-B Cousins–Highland Scope
- **Tier-A Consistent `OB24` Single-Star Benchmarks (Ascertainment-Free):** (1) `Picker+26` `1.00 M_sun, 3.0 Gyr, 90% CL`: $\sigma_{X,\min} = 3.1594e-05\,\text{cm}^2$, $M_{X,\max} = 1.4038e+20\,\text{g}$; (2) **`WDJ072251.38-304234.38`** (`DA`, consistent **`Massc = 1.014 M_sun, Agec = 9.01 Gyr`**, 95% CL): $\sigma_{X,\min} = \mathbf{2.1596e-05\,\text{cm}^2}$, $M_{X,\max} = 3.2384e+20\,\text{g}$ (`mu=3.2139` marg) / `3.4742e+20 g` (`mu=2.9957` pure Poisson; eliminating the `5.136x` mixup from pairing uncorrected `Mass = 0.950` with `Agec = 9.01`); (3) **Column-invariant `WDJ131924.74-214754.87`** (`DA`, `Mass = 0.989, Massc = 0.987, Agec = 6.33 Gyr`, 95% CL): $\sigma_{X,\min} = \mathbf{4.3920e-05\,\text{cm}^2}$, $M_{X,\max} = \mathbf{1.9722e+20\,\text{g}}$ (`mu=3.2139` marg) / **`2.1158e+20 g`** (`mu=2.9957` pure Poisson).
- **Tier-B Cousins–Highland Nuisance-Marginalized Scope & Selection Fragility (`KILL-3`):** Converged 40-bin Nominal C/O (`4639` candidates, `40 vs 64` diff `1.28%`) gives $\sigma_{X,\min} = 8.2770e-06\,\text{cm}^2$, $M_{X,\max} = 3.5149e+23\,\text{g}$, dropping by **`26.37x`** to `1.3327e+22 g` on the `305` strictly guarded H-C/O stars (`4290/4639` cross `1.05 M_sun` at $+1\sigma$). Crucially, `mu_95 = 3.213866` is a **nuisance-marginalized (Cousins–Highland) bound** — NOT a worst-case fixed-nuisance frequentist bound: exact analytic Poisson coverage $1 - e^{-3.213866\,\nu}$ falls below `92%` for all fixed $\nu < 0.7859$ (`nu=0.5`: `79.95%`, `nu=0.6`: `85.46%`, `nu=0.7`: `89.46%`, `nu=0.786`: `92.00%`, `nu=1`: `95.98%`, `nu=1.3`: `98.47%`). Matched-estimator marginalized boundary coverage: Elastic **`570/600 = 95.00%`**, Anti-Macro `1e14 g` **`560/600 = 93.33%`** (adaptive onset `3e13 g`: `f_DM^95 = 2.8438e-10`).

---

## 5. Built-In Raw-Array Negative-Control Audit (`Zero Hardcoded Status Literals`)

- **Negative-Control Score:** **`4 / 4`** mutations caught (each mutation directly corrupts a raw JSON numerical field, re-evaluates `evaluate_wave3b_predicates`, re-renders Markdown in-memory, and asserts BOTH predicate flip `PASS -> FAIL` AND rendered-Markdown `FAIL` presence):
  - `NC1_corrupt_FS22_econs_to_1e-3`: caught=`True` (flipped_module=`PASS_M1_microphysics`, md_reflects_FAIL=`True`)
  - `NC2_corrupt_KILL2_stale_rho_3p87e7`: caught=`True` (flipped_module=`PASS_M5_wd_kill123`, md_reflects_FAIL=`True`)
  - `NC3_corrupt_KILL3_OB24_mixed_0p950`: caught=`True` (flipped_module=`PASS_M5_wd_kill123`, md_reflects_FAIL=`True`)
  - `NC4_corrupt_LeoT_fixed_fion_cov_0pct`: caught=`True` (flipped_module=`PASS_M3_leot_kill4`, md_reflects_FAIL=`True`)

---

## 6. Cryptographic Receipts (64-Hex SHA-256)

- `seat-2/wave3b_aqn_final.py`: `7bc1138b7348b1c462b316eec126ee238902b07ca16a85e40c17aa9adb95b225`
- `seat-2/wave3b_aqn_final.json`: `8b424f6ce9cae9228422e4e82735a564dcb047353887d831432e627237aa05f8`
- `seat-2/wave3b_aqn_final.md`: verified via SHA-256 immediately after write.
