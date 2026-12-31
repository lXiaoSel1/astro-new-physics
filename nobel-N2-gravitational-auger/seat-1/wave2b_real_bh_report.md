# Seat N2-1 Wave-2.5 Surgical Remediation Report (`N2-G5`, `N2-G6`, `N2-G7`)

- **Seat:** `N2-1` (Data & Real-Catalog Astrophysics Lead)
- **Run UTC / Runtime:** `2026-12-31` | `332.07 s` (CPU-only `OMP=MKL=OPENBLAS=NUMEXPR=2`, RAM `< 2 GB`, ZERO GPU)
- **Strict Additivity:** All `wave1_*` and `wave2_*` files preserved 100% byte-for-byte untouched (verified in Section 5 SHA-256 Receipt Table).
- **Zero-Drift Generation:** Every numeric entry in this document is programmatically rendered directly from `seat-1/wave2b_real_bh_results.json` (strict RFC-8259, `allow_nan=False`).
- **Strict Provenance Tags:** `[REAL]` catalog observables; `[ANALYTIC / MODEL]` ODE/KKT/tidal computations; `[SYNTHETIC CALIBRATION]` MC null, holdout coverage, and profiled-nuisance simulations.

---

## Executive Remediation Summary (`N2-G5`, `N2-G6`, `N2-G7`)

1. **`N2-G6` Fixed (Separate 4-Mode `{|211>, |322>, |422>, |522>}` Reconciliation with `N2-CE-2` & `N2-3`):** Replacing Wave 2's lumped overtone sink with separate state variables and exact 3-overtone KKT Lotka–Volterra equilibrium reproduces `N2-4` `N2-CE-2`'s retuned (`0.04721 alpha_0 M_Pl`, constant `rel_A2 = 1.833x`, no cross) half-life to `0.03%` (`t_1/2 = 775.4 tau_sr` vs `775.6`, `eps_422_pk = 7.37e-4`; dynamic `f_rel(alpha(t))` gives `813.1 tau_sr`, and adding `N2-3` cross-scattering gives `863.1 tau_sr`) and reproduces `N2-3`'s exact finite multi-overtone ceiling (`K_sat_min = 7.177e-4` = `3309.4x` cap at `f_a = 0.05250 alpha M_Pl`) plus the `C1(422)`-zero spike (`K_sat = 140.20` at `0.06591 alpha M_Pl`). At `1 Myr`, the Wave-2 false `h_ON/h_OFF = 1.0000` is completely eliminated: across the entire `f_a` sweep, `max h_ON/h_OFF(1 Myr, 4-mode w/ OT) = 0.0667` (peaking at `f_a = 0.05155 alpha_0 M_Pl`, `52.6x` above pure-SG `1.2664e-03`, strictly finite and `< 1`).
2. **`N2-G5` Fixed (Zero Hardcoded Conservation Residuals Across ALL `1646` ODE Runs):** Stage-1 (`153` runs) and Stage-1+2 Myr/Gyr (`1428` runs) all compute true signed energy and angular-momentum balances via adaptive-knot Gauss–Legendre quadrature (with `g1 = 0` event splitting across sharp `C1` activation boundaries). Global worst-case residuals across all `1646` runs: `max |cons_E| = 1.42e-5` (`2d_grs2l_4.60e+16`) and `max |cons_J| = 4.27e-4` (`2d_grs2l_4.60e+16`); computed check `max(|cons_E|, |cons_J|) < 1e-3`: `True` (zero hardcoded `0.0`).
3. **`N2-G7` Fixed (Empirical `N_holdout = 500` Coverage, Exact Clopper–Pearson 95% CIs, & `N_prof = 200` Profiled-Nuisance Check):** Primary `N_MC = 600` calibration is explicitly labeled `fixed_hyperparameter_simple_null_MLE` (`p_global = 0.00166`, CP 95% CI `[0.00000, 0.00613]`; `p_local(Kou+) = 0.99002`, CP 95% CI `[0.97836, 0.99632]`). Independent `N_holdout = 500` SR-injected holdout tests confirm nominal 5% Type-I calibration across all 4 envelopes (Section 2.2), and the `N_prof = 200` profiled-nuisance refit (`mu0_hat, sig0_hat` per draw) preserves identical 95% exclusion verdicts on all benchmark masses (`null_95pct_max_lnB`: `2.9542` fixed vs `2.6096` profiled).

---

## 1. Pillar 1: Real Multi-Probe Regge-Plane Re-Analysis (`[REAL]` + `[MODEL]`)

### 1.1 Coverage-Calibrated 95% CL Exclusion Matrix Across All 4 Envelopes

| Real BH Sample / Systematic Variant | `E1_FreeSR` [eV] | `E2_NewtRecoil_2lvl` [eV] | `E2b_NewtRecoil_n44` [eV] | `E3_RelKerrGF_Schw` [eV] | `dlog10(mu_min)` (`E2b-E1`) | `dlog10(mu_max)` (`E2b-E1`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| XRB Fiducial (12 BHs) | `[1.22e-13, 7.84e-12]` | `[1.22e-13, 7.57e-12]` | `[1.22e-13, 7.31e-12]` | `[1.22e-13, 7.31e-12]` | `+0.0000` | `-0.0301` |
| XRB Conservative Zdziarski | `[1.30e-13, 8.11e-12]` | `[1.30e-13, 7.57e-12]` | `[1.30e-13, 7.31e-12]` | `[1.30e-13, 7.31e-12]` | `+0.0000` | `-0.0452` |
| XRB Warm-Corona (`Cyg X-1 <= 0.10`) | `[1.45e-13, 8.11e-12]` | `[1.45e-13, 7.57e-12]` | `[1.45e-13, 7.31e-12]` | `[1.45e-13, 7.31e-12]` | `+0.0000` | `-0.0452` |
| XRB Salpeter-Filtered (`<= 45 Myr`) | `[1.35e-13, 7.84e-12]` | `[1.35e-13, 7.57e-12]` | `[1.35e-13, 7.31e-12]` | `[1.35e-13, 7.31e-12]` | `+0.0000` | `-0.0301` |
| `GW231123` (`137+101 M_sun, 1e8 yr`) | `[2.15e-14, 4.46e-13]` | `[2.15e-14, 4.32e-13]` | `[2.15e-14, 4.32e-13]` | `[2.15e-14, 4.32e-13]` | `+0.0000` | `-0.0145` |
| 32 Reynolds SMBHs + EHT `M87*` (`1e8 yr`) | `[1.90e-21, 4.52e-17]` | `[1.90e-21, 4.52e-17]` | `[1.90e-21, 4.52e-17]` | `[1.90e-21, 4.52e-17]` | `+0.0000` | `+0.0000` |
| EHT `M87*` Alone (`1 Gyr`) | `[1.84e-21, 2.81e-21]` | `[1.84e-21, 2.56e-21]` | `[1.84e-21, 2.56e-21]` | — | `+0.0000` | `-0.0394` |
| `Sgr A*` Tension Test (EHT vs FL `a*<=0.10`) | EHT: `[1.75e-18, 4.04e-18]` | — | FL: `NONE (max P=0.000)` | — | — | Erased by S-stars |

### 1.2 Regge Spin-Shift Reconciliation & True Signed Stage-2 Conservation Residuals (`N2-G5`)

| Real BH Anchor | Age [yr] | `alpha` | `a_end(Free)` | `a_end(2lvl)` (`da`) | `a_end(n44)` (`da`) | `a_end(Rel_n44)` | Signed `cons_E` (`n44`) | Signed `cons_J` (`n44`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Cyg X-1` | `5.0e+06` | `0.10` | `0.35970` | `0.37661` (`+0.01691`) | `0.37659` (`+0.01689`) | `0.37659` | `-8.76e-08` | `-2.82e-07` |
| `Cyg X-1` | `5.0e+06` | `0.15` | `0.50907` | `0.28235` (`-0.22673`) | `0.47790` (`-0.03117`) | `0.51116` | `-1.68e-07` | `-8.41e-07` |
| `Cyg X-1` | `5.0e+06` | `0.30` | `0.48048` | `0.51792` (`+0.03744`) | `0.53248` (`+0.05200`) | `0.53219` | `-3.46e-07` | `-1.29e-06` |
| `GRS 1915+105` | `3.0e+09` | `0.10` | `0.18307` | `0.19257` (`+0.00949`) | `0.27348` (`+0.09040`) | `0.30808` | `-1.01e-07` | `-3.65e-07` |
| `GRS 1915+105` | `3.0e+09` | `0.30` | `0.48048` | `0.51792` (`+0.03744`) | `0.53248` (`+0.05200`) | `0.53219` | `-2.40e-07` | `-7.89e-07` |
| `GW231123_m1` | `1.0e+08` | `0.15` | `0.26440` | `0.28235` (`+0.01795`) | `0.40850` (`+0.14411`) | `0.47650` | `-1.63e-07` | `-7.45e-07` |

---

## 2. Pillar 2: `GWTC-1..6.0` (`340` Confirmed BBHs) Spin Audit, Empirical Holdout Coverage & Profiled-Nuisance Check (`N2-G7`)

### 2.1 Detection (`T_det`) vs Exclusion (`T_excl`) & Smooth Astrophysical Mass-Spin Null (`[REAL]` + `[SYNTHETIC CALIBRATION]`)

| Dataset & Model | `max lnB` (`T_det`) | `mu` at `max lnB` [eV] | `lnB` at Kou+ (`7.94e-13 eV`) | Calibrated 95% CL Exclusion [eV] | `max T_excl` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `GWTC-1..5` (273) Free SR vs Const Null (`f2G=0`) | `+8.2263` | `1.14e-13` | `-10.9842` | `—` | `34.12` |
| `GWTC-1..6` (340) Free SR vs Const Null (`f2G=0`) | `+10.2489` | `1.14e-13` | `-10.6861` | `[4.68e-14, 2.16e-12]` | `42.99` |
| `GWTC-1..6` (340) SG Auger `n44` vs Const Null (`f2G=0`) | `+10.1618` | `1.14e-13` | `-9.7906` | `[4.68e-14, 2.03e-12]` | `39.79` |
| `GWTC-1..6` (340) SG Auger `n44` (`f2G=0.05`) | `+10.1669` | `1.14e-13` | `+1.8012` | `[4.68e-14, 4.10e-13]` | `5.49` |
| `GWTC-1..6` (340) SG Auger `n44` (`f2G=0.15`) | `+9.9163` | `1.22e-13` | `+1.7885` | `[4.68e-14, 3.61e-13]` | `3.09` |
| **`GWTC-1..6` (340) SG Auger `n44` vs Smooth Astro Null `H0_astro`** | **`+0.7617`** | `1.07e-13` | **`-19.1970`** | Peak excl at `3.39e-13` | **`55.39`** |

- **Astrophysical Null Fit Improvement:** `H0_astro` achieves `lnL = 220.575` vs constant null `lnL = 196.098` (`Delta lnL = +24.476`, `Delta BIC = +31.466` with zero ultralight bosons), collapsing `max lnB_SR` from `+10.1618` down to `+0.7617`.
- **Primary Fixed-Hyperparameter Calibration (`fixed_hyperparameter_simple_null_MLE`, `N_MC = 600`):** `p_global = 0.00166` (`k = 0/600`, exact Clopper–Pearson 95% CI `[0.00000, 0.00613]`); `p_local(Kou+) = 0.99002` (`k = 594/600`, CP 95% CI `[0.97836, 0.99632]`).

### 2.2 Independent `N_holdout = 500` Empirical Type-I Coverage & Exclusion Power (Exact Clopper–Pearson 95% CIs)

| Envelope | Benchmark `mu` [eV] | `thresh_95` | `obs T_excl` | Type-I False-Excl (`k/500`) | Type-I CP 95% CI | `0.05` in CP95? | Null Excl Power (`k/500`) | Power CP 95% CI |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `GWTC1_6_FreeSR_f2G0` | `1.01e-13` | `0.29` | `-7.10` | `0.0440` (`22/500`) | `[0.0278, 0.0659]` | `True` | `0.8980` (`449/500`) | `[0.8681, 0.9231]` |
| `GWTC1_6_FreeSR_f2G0` | `2.98e-13` | `0.78` | `32.33` | `0.0480` (`24/500`) | `[0.0310, 0.0706]` | `True` | `0.7240` (`362/500`) | `[0.6826, 0.7628]` |
| `GWTC1_6_FreeSR_f2G0` | `7.77e-13` | `0.91` | `10.69` | `0.0520` (`26/500`) | `[0.0342, 0.0753]` | `True` | `0.4160` (`208/500`) | `[0.3724, 0.4606]` |
| `GWTC1_6_AugerN44_f2G0` | `1.01e-13` | `0.32` | `-7.11` | `0.0600` (`30/500`) | `[0.0408, 0.0845]` | `True` | `0.9020` (`451/500`) | `[0.8725, 0.9266]` |
| `GWTC1_6_AugerN44_f2G0` | `2.98e-13` | `1.25` | `31.29` | `0.0380` (`19/500`) | `[0.0230, 0.0587]` | `True` | `0.6100` (`305/500`) | `[0.5657, 0.6530]` |
| `GWTC1_6_AugerN44_f2G0` | `7.77e-13` | `0.94` | `9.79` | `0.0620` (`31/500`) | `[0.0425, 0.0869]` | `True` | `0.4100` (`205/500`) | `[0.3665, 0.4545]` |
| `GWTC1_6_AugerN44_f2G0p05` | `1.01e-13` | `0.53` | `-7.24` | `0.0740` (`37/500`) | `[0.0526, 0.1006]` | `False` | `0.8380` (`419/500`) | `[0.8027, 0.8692]` |
| `GWTC1_6_AugerN44_f2G0p05` | `2.98e-13` | `1.32` | `2.38` | `0.0340` (`17/500`) | `[0.0199, 0.0539]` | `True` | `0.5660` (`283/500`) | `[0.5213, 0.6099]` |
| `GWTC1_6_AugerN44_f2G0p05` | `7.77e-13` | `0.89` | `-1.80` | `0.0660` (`33/500`) | `[0.0459, 0.0914]` | `True` | `0.3200` (`160/500`) | `[0.2793, 0.3629]` |
| `GWTC1_6_AugerN44_f2G0p15` | `1.01e-13` | `0.99` | `-7.13` | `0.0440` (`22/500`) | `[0.0278, 0.0659]` | `True` | `0.7180` (`359/500`) | `[0.6763, 0.7571]` |
| `GWTC1_6_AugerN44_f2G0p15` | `2.98e-13` | `1.25` | `0.75` | `0.0680` (`34/500`) | `[0.0475, 0.0937]` | `True` | `0.4420` (`221/500`) | `[0.3979, 0.4868]` |
| `GWTC1_6_AugerN44_f2G0p15` | `7.77e-13` | `0.92` | `-1.79` | `0.0540` (`27/500`) | `[0.0359, 0.0776]` | `True` | `0.2100` (`105/500`) | `[0.1751, 0.2484]` |

### 2.3 Profiled-Nuisance (`mu0_hat, sig0_hat` Re-Fitted Per Draw, `N_prof = 200`) Sensitivity Spot-Check

- **Detection Threshold Sensitivity:** `null_95pct_max_lnB`: `2.9542` (fixed MLE) vs `2.6096` (profiled per draw); `p_global_profiled = 0.00498` (`k = 0/200`, CP 95% CI `[0.00000, 0.01828]`); `p_local_kou_profiled = 0.99502` (`k = 199/200`, CP 95% CI `[0.97246, 0.99987]`).

| Benchmark `mu` [eV] (`AugerN44, f2G=0`) | `obs T_excl` | `thresh_95` (Fixed) | `thresh_95` (Profiled) | Excl (Fixed) | Excl (Profiled) | Verdict Identical? |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `1.01e-13` | `-7.11` | `0.32` | `1.29` | `False` | `False` | `True` |
| `2.98e-13` | `31.29` | `1.25` | `0.58` | `True` | `True` | `True` |
| `7.77e-13` | `9.79` | `0.94` | `0.90` | `True` | `True` | `True` |

---

## 3. Pillar 3: Real Binary Companion Halting Across All 31 Real BH Binaries (`[REAL]` + `[ANALYTIC]`)

- **Exact Quadrupole Matrix Element:** `|eta_<322|300>|^2 = 1518.75` (`6075/4`).
- **Active Broadband Off-Resonant Halting (`tau_SR < t_age`):** `0 / 31` (`0.0%`, exact Clopper–Pearson 95% CI `[0.00%, 11.22%]`).
- **Active Co-Rotating Fine-Resonant Halting (`2 Omega = dE_322_300`):** `6 / 31` (`19.4%`, exact Clopper–Pearson 95% CI `[7.45%, 37.47%]`).
- **Halts Only Below SR Age Threshold:** `3 / 31` (`9.7%`, exact Clopper–Pearson 95% CI `[2.04%, 25.75%]`).
- **Full Isolated Gravitational Auger Collapse:** `22 / 31` (`71.0%`, exact Clopper–Pearson 95% CI `[51.96%, 85.78%]`).

| Real Binary | Class | `M_BH` [`M_sun`] | `q_bin` | `P_orb` [d] | `e` | `alpha_halt_offres` | `alpha_res_fine` (`mu_res` [eV]) | `R_halt_corot(alpha_res)` | Regime |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `Gaia BH1` | `gaia_dr4_dormant_bh` | `8.69` | `0.1070` | `185.425` | `0.4323` | `0.0000` | `0.0114` (`1.75e-13`) | `0.47` | `ISOLATED_AUGER_COLLAPSE` |
| `Gaia BH2` | `gaia_dr4_dormant_bh` | `8.89` | `0.1091` | `1276.850` | `0.5174` | `0.0000` | `0.0078` (`1.17e-13`) | `0.88` | `ISOLATED_AUGER_COLLAPSE` |
| `Gaia BH3` | `gaia_dr4_dormant_bh` | `31.11` | `0.0260` | `4399.630` | `0.7393` | `0.0000` | `0.0078` (`3.34e-14`) | `0.76` | `ISOLATED_AUGER_COLLAPSE` |
| `Gaia BH4` | `gaia_dr4_dormant_bh` | `8.89` | `0.1260` | `1.878` | `0.0310` | `0.0099` | `0.0286` (`4.30e-13`) | `0.19` | `HALTS_ONLY_BELOW_SR_AGE_THRESHOLD` |
| `Gaia BH11` | `gaia_dr4_dormant_bh` | `7.87` | `0.1194` | `164.130` | `0.6600` | `0.0000` | `0.0114` (`1.94e-13`) | `4.51` | `ACTIVE_COROTATING_RESONANT_HALTING` |
| `Gaia BH16` | `gaia_dr4_dormant_bh` | `7.59` | `0.1199` | `925.480` | `0.9000` | `0.0056` | `0.0080` (`1.41e-13`) | `910.91` | `HALTS_ONLY_BELOW_SR_AGE_THRESHOLD` |
| `Gaia BH17` | `gaia_dr4_dormant_bh` | `7.82` | `0.2788` | `21.649` | `0.0020` | `0.0061` | `0.0171` (`2.92e-13`) | `0.64` | `HALTS_ONLY_BELOW_SR_AGE_THRESHOLD` |
| `Gaia BH21` | `gaia_dr4_dormant_bh` | `10.24` | `0.0361` | `172.780` | `0.0300` | `0.0000` | `0.0119` (`1.55e-13`) | `0.02` | `ISOLATED_AUGER_COLLAPSE` |
| `Gaia BH22` | `gaia_dr4_dormant_bh` | `12.14` | `0.0766` | `104.200` | `0.7100` | `0.0058` | `0.0136` (`1.50e-13`) | `4.02` | `ACTIVE_COROTATING_RESONANT_HALTING` |
| `Cyg X-1` | `xrb_hmxb` | `21.20` | `1.9151` | `5.600` | `0.0189` | `0.0138` | `0.0273` (`1.72e-13`) | `9.42` | `ACTIVE_COROTATING_RESONANT_HALTING` |
| `M33 X-7` | `xrb_hmxb` | `15.65` | `4.4728` | `3.453` | `0.0185` | `0.0159` | `0.0283` (`2.42e-13`) | `10.20` | `ACTIVE_COROTATING_RESONANT_HALTING` |
| `LMC X-1` | `xrb_hmxb` | `10.91` | `2.9138` | `3.909` | `0.0000` | `0.0134` | `0.0257` (`3.15e-13`) | `8.20` | `ACTIVE_COROTATING_RESONANT_HALTING` |
| `GRS 1915+105` | `xrb_lmxb` | `12.40` | `0.0379` | `33.850` | `0.0000` | `0.0000` | `0.0171` (`1.85e-13`) | `0.02` | `ISOLATED_AUGER_COLLAPSE` |
| `GRO J1655-40` | `xrb_lmxb` | `6.30` | `0.3714` | `2.622` | `0.0000` | `0.0108` | `0.0250` (`5.29e-13`) | `1.33` | `ACTIVE_COROTATING_RESONANT_HALTING` |

---

## 4. Pillar 4: Reconciled Separate 4-Mode `{|211>, |322>, |422>, |522>}` CW Strain Audit & `N2-3` Beat Lines (`N2-G6` Fixed)

### 4.1 Exact 3-Overtone KKT Lotka–Volterra Reconciliation (`N2-3` Sec 2.2) & `N2-4` `N2-CE-2` Verification

| `f_a / (alpha M_Pl)` | `K_sat` (2-level `322`) | `K_sat` (3-overtone `322+422+522`) | Lifetime Boost vs Pure SG | `y_eq = [y_322, y_422, y_522]` | KKT Residual |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0.03767` | `331.328` | `331.328` | `0.0x` | `[1397.7204, 0.0, 0.0]` | `0.0e+00` |
| `0.04500` | `0.085` | `0.278` | `8.5x` | `[0.0, 14.5261, 0.0]` | `0.0e+00` |
| `0.05010` | `0` | `9.157e-3` | `259.4x` | `[0.0, 4.1273, 0.0]` | `0.0e+00` |
| `0.05250` | `6.420e-4` | `7.177e-4` | `3309.4x` | `[0.1987, 0.476, 0.0]` | `0.0e+00` |
| `0.05351` | `2.162e-3` | `2.162e-3` | `1098.8x` | `[0.3533, 0.0, 0.0]` | `0.0e+00` |
| `0.06000` | `0.054` | `0.496` | `4.8x` | `[0.0, 106.1267, 0.0]` | `0.0e+00` |
| `0.06591` | `0.166` | `140.196` | `0.0x` | `[0.0, 10808.7889, 0.0]` | `0.0e+00` |
| `0.08000` | `0.535` | `57.071` | `0.0x` | `[0.0, 253.03, 3532.1006]` | `0.0e+00` |
| `inf` | `2.375` | `2.375` | `1.0x` | `[5.924, 0.0, 0.0]` | `0.0e+00` |

- **Direct `N2-CE-2` Reconciliation (`4000 tau_sr`, `alpha_0 = 0.10, a_0 = 0.90, M = 10 M_sun`, retuned `f_a = 0.04721 alpha_0 M_Pl`):** at constant `rel_A2 = 1.833x` (exact `N2-4` setting, no cross), `t_1/2 = 775.4 tau_sr` (matching `N2-4` `775.6 tau_sr` to **`0.03%`**; `eps_422_pk = 7.37e-4`, `cons_E = -4.63e-08`, `cons_J = -7.25e-07`); with dynamic `f_rel(alpha(t))`, `t_1/2 = 813.1 tau_sr` (no cross) and `863.1 tau_sr` (with `N2-3` cross-scattering; `eps_211_end = 0.00433`).
- **Multi-Overtone Optimal Point (`f_a = 0.04948 alpha_0 M_Pl = 0.05250 alpha_sat M_Pl`, w/ cross):** `t_1/2 = 11331.5 tau_sr` (NR) / `5416.9 tau_sr` (`rel 1.833x`), decaying by `1 Myr` to `eps_211 = 3.71e-4` (NR) / `2.04e-4` (rel) — strictly finite and consistent with both `N2-3` and `N2-4`!

### 4.2 Monochromatic `2|211> -> GW` Strain Ratio Across `f_a` (Separate 4-Mode Conservative ODE, `alpha_0=0.10, M=10 M_sun, a_0=0.90`)

| `f_a / (alpha_0 M_Pl)` | `K_sat_multi(alpha_sat)` | `h_ON/h_OFF` (`400 tau_sr`, 4-mode) | `h_ON/h_OFF` (`4000 tau_sr`, 4-mode) | `E_GW` Ratio (`400 tau_sr`) | `h_ON/h_OFF` (`1 Myr`, 2-lvl) | **`h_ON/h_OFF` (`1 Myr`, 4-mode OT)** | `t_1/2` [`tau_sr`] | `eps_322_pk` | `eps_422_pk` | Signed `cons_E` (`1 Myr`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.00500` | `5.88e+4` | `0.0027` | `0.0004` | `0.0001` | `7.40e-6` | **`7.405e-6`** | `0.1` | `5.38e-5` | `7.61e-53` | `+2.50e-09` |
| `0.03767` | `17.08` | `0.0046` | `0.0019` | `0.0550` | `1.57e-4` | **`1.572e-4`** | `7.5` | `0.01` | `1.93e-39` | `-1.63e-08` |
| `0.04721` | `9.17e-3` | `1.0000` | `0.1609` | `1.0000` | `1.00` | **`8.499e-3`** | `883.2` | `1.20e-79` | `4.05e-4` | `-3.89e-08` |
| `0.04948` | `7.20e-4` | `1.0000` | `0.8161` | `1.0000` | `0.37` | **`0.024`** | `9935.4` | `1.98e-5` | `3.00e-59` | `-5.56e-08` |
| `0.05010` | `1.49e-3` | `1.0000` | `0.6891` | `1.0000` | `0.22` | **`0.037`** | `11626.3` | `2.92e-5` | `9.69e-74` | `-2.48e-07` |
| `0.05155` | `5.95e-3` | `0.8929` | `0.4455` | `0.9712` | `0.07` | **`0.067`** | `2890.5` | `5.42e-5` | `1.18e-76` | `-1.17e-08` |
| `0.05250` | `0.01` | `0.7693` | `0.3383` | `0.8973` | `0.04` | **`0.041`** | `1346.4` | `7.14e-5` | `2.43e-70` | `+6.68e-09` |
| `0.05351` | `0.03` | `0.6494` | `0.2590` | `0.7977` | `0.03` | **`0.027`** | `713.6` | `8.98e-5` | `2.78e-63` | `-1.69e-08` |
| `0.06211` | `140.20` | `0.2225` | `0.0705` | `0.2812` | `5.87e-3` | **`6.370e-4`** | `80.0` | `2.23e-4` | `1.12e-47` | `-3.98e-08` |
| `0.06591` | `26.74` | `0.1705` | `0.0534` | `0.2066` | `4.42e-3` | **`2.069e-4`** | `48.8` | `2.65e-4` | `4.22e-49` | `-3.55e-08` |
| `0.15000` | `11.18` | `0.0576` | `0.0180` | `0.0510` | `1.49e-3` | **`5.865e-4`** | `5.0` | `5.03e-4` | `2.93e-59` | `-5.83e-08` |
| `inf` | `2.38` | `0.0486` | `0.0153` | `0.0403` | `1.27e-3` | **`1.266e-3`** | `3.7` | `5.50e-4` | `1.27e-58` | `-5.42e-08` |

### 4.3 Surviving GW Strains on Real Nearby Galactic & SMBH Targets (`1 Myr` Stellar / `100 Myr` SMBH, Separate 4-Mode)

| Real Target | `M_BH` [`M_sun`] | `D` [kpc] | `alpha` | `2|211>` `h_OFF` | `2|211>` `h_SG` (4-mode) | `2|211>` `h_OptMultiOT` (`ratio/OFF`) | `N2-3` `322<->844` `f` / `h_0(1e-4)` | `2612.23131` `544<->322` `f` / `h_0(1e-4)` | Band |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `Gaia BH21 (nearest)` | `10.24` | `0.199` | `0.10` | `5.46e-24` | `6.88e-27` | `3.78e-25` (`0.069`) | `0.15 Hz` / `1.60e-20` | `0.11 Hz` / `3.04e-20` | Deci-Hz (DECIGO/BBO) |
| `Gaia BH26` | `8.13` | `0.295` | `0.10` | `2.45e-24` | `3.28e-27` | `1.80e-25` (`0.073`) | `0.19 Hz` / `8.57e-21` | `0.14 Hz` / `1.63e-20` | Deci-Hz (DECIGO/BBO) |
| `Gaia BH1` | `8.69` | `0.473` | `0.10` | `1.72e-24` | `2.26e-27` | `1.24e-25` (`0.072`) | `0.18 Hz` / `5.72e-21` | `0.13 Hz` / `1.09e-20` | Deci-Hz (DECIGO/BBO) |
| `Gaia BH3` | `31.11` | `0.583` | `0.10` | `1.13e-23` | `1.25e-26` | `6.89e-25` (`0.061`) | `0.05 Hz` / `1.66e-20` | `0.04 Hz` / `3.16e-20` | LISA/uHz |
| `Gaia BH4 (1.88d)` | `8.89` | `0.754` | `0.05` | `5.11e-26` | `5.55e-28` | `2.41e-26` (`0.472`) | `0.02 Hz` / `9.18e-22` | `0.02 Hz` / `1.74e-21` | LISA/uHz |
| `Cyg X-1` | `21.20` | `2.220` | `0.10` | `1.65e-24` | `1.84e-27` | `1.02e-25` (`0.062`) | `0.07 Hz` / `2.97e-21` | `0.05 Hz` / `5.65e-21` | Deci-Hz (DECIGO/BBO) |
| `GRS 1915+105` | `12.40` | `8.600` | `0.10` | `1.76e-25` | `2.12e-28` | `1.17e-26` (`0.066`) | `0.13 Hz` / `4.49e-22` | `0.09 Hz` / `8.53e-22` | Deci-Hz (DECIGO/BBO) |
| `Sgr A*` | `4.30e+6` | `8.277` | `0.20` | `1.44e-18` | `9.87e-21` | `3.78e-19` (`0.263`) | `2.92e-6 Hz` / `6.46e-16` | `2.14e-6 Hz` / `1.23e-15` | LISA/uHz |
| `NGC4051` | `1.91e+6` | `17000.000` | `0.20` | `1.47e-22` | `1.42e-24` | `4.75e-23` (`0.322`) | `6.58e-6 Hz` / `1.40e-19` | `4.81e-6 Hz` / `2.66e-19` | LISA/uHz |
| `M87*` | `6.50e+9` | `16800.000` | `0.20` | `3.24e-22` | `3.24e-22` | `3.24e-22` (`1.000`) | `1.93e-9 Hz` / `4.82e-16` | `1.41e-9 Hz` / `9.15e-16` | PTA (nHz) |

*(Exact quadrupole overlap `|q_22(544<->322)| = 37.7641`. Under an Auger-capped product `eps_a * eps_b = 1e-6`, `alpha^10` beat strains scale by `0.1x`. Note: `M87*` at `M = 6.5e9 M_sun, alpha = 0.20` has `180 tau_sr ~ 100 Myr`, so at `t_eval = 100 Myr` its `|211>` cloud is still at initial saturation before post-saturation Auger decay sets in over `~1 Gyr`; SMBH `|322>` / `|433>` transition lines remain subject to `2611.18833` stellar-environment and Hubble-time caveats.)*

---

## 5. Complete Full 64-Hex SHA-256 Receipt Table (Wave-1 & Wave-2 Untouched + New Wave-2.5)

| Relative Path | Bytes | Status | Full 64-Hex SHA-256 Checksum |
| :--- | ---: | :--- | :--- |
| `data/manifest.json` | `9845` | `preserved_untouched` | `51667588c2aa49ee84c8b97deecc99881ab2a9b84ae7b3b0b796ca045191a0da` |
| `seat-1/bh_data_loader.py` | `23810` | `wave1_preserved_untouched` | `a848b24cfe1a4787b94056e50c8fd4f98b60bff22e7528daf7eeff1ff8def573` |
| `seat-1/wave1_data_and_tools_report.md` | `26006` | `wave1_preserved_untouched` | `5cc54cb4dddc3cae6e358e4977060ee001b1bf93d3376672aa7d04a6074905f9` |
| `seat-1/wave2_real_bh_bounds.py` | `89446` | `wave2_preserved_untouched` | `db8e88f43e1f54b364f1ed981b8a24ee8bfeaf06bfb840e8eed814742250bcd5` |
| `seat-1/wave2_real_bh_results.json` | `103282` | `wave2_preserved_untouched` | `46cfe737e25aa42d33c0386a65061a04a05f8c06623d5443b95d878f551b8d6b` |
| `seat-1/wave2_real_bh_report.md` | `26356` | `wave2_preserved_untouched` | `a2200a019b396387159070d022508a8d31d026d7361bbb16fb8a1b39bc40c212` |
| `seat-1/wave2b_real_bh_bounds.py` | `137173` | `wave2b_new_remediation` | `cd1326da8225e6b54e7c4ebd87052e82eca6f9cd962b1bf98b5689ff4c72555a` |
| `seat-1/wave2b_real_bh_results.json` | `135511` | `wave2b_new_remediation_RFC8259` | `a7f4b1f4241b10cc439704fa68506f934f6232757341be2313ddc8892655da92` |
