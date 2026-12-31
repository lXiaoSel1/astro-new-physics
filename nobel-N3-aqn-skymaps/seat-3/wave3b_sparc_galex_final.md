# Seat N3-3 (Wild-Brain) — Wave-3B Final Surgical Patch (`SPARC x GALEX` Closing Red-Team `N3-W3-KILL-5..7`)

- **Seat:** `N3-3 (Wild-Brain)` (Wave 3B final patch — strictly additive; all 21 prior `wave1..wave3` files verified byte-identical untouched; `seat-6/` strictly unread)
- **UTC Timestamp:** `2026-12-31T05:40:21Z` (runtime `83.392 s`, CPU-only `2` threads, `SeedSequence = 2026123132`)
- **Standalone & Zero-Drift Discipline:** Zero imports outside `data/`; 5/5 raw `data/` files SHA-256 matched against `data/manifest.json`; report rendered 100% dynamically from parsed JSON raw values (zero hardcoded verdicts).
- **Results JSON Exact 64-Hex SHA-256:** `41c78fed64ce7feb9a061654abb0ff28c095f9a3da46bed53075d0db57986fdd`
- **Dynamic Gate Verdicts:** Full-Complex Mie & `<1e-8` E-Cons = **`PASS`** (`Q_abs` rel diff `1.63e-10`, E-cons `2.83e-13`); `KILL-6` Design-Weight Calibration = **`PASS`** (`FPR 3.00%–5.67%`, `U_pub` cov `94.17%–96.67%`); `FZ08_unsupp (200 g)` = **`ROBUST_EXCLUSION_ALL_14_VARIANTS`**; `FS22_c1FZ (200 g)` = **`CONDITIONAL_BASELINE_ONLY_SENSITIVITY`**.

---

## 1. `KILL-5A`: Full Complex-Index Bohren–Huffman Mie (`x_M = 400`) & Exact `268 A` GALEX FUV Bandpass `[MODEL]`

- **Exact Full Complex-Index Mie Verification:** At `x_M = 0.01, M = 16.7 g`, exact Wronskian Bohren–Huffman Mie gives `Q_abs = 4.3290675626e-06` vs `N3-4` reference `4.3290675619e-06` (**`rel_diff = 1.63e-10`**; at `M = 1e25 m_p = 16.7262 g`, `Q_abs = 4.3279360001e-06`). Contiguous band-sum energy conservation across `T in [0.2, 20.0] eV` achieves **`max rel err = 2.83e-13`** (`< 1e-8` = `True`).
- **Bandpass Over-Integration Fix:** Replacing the wide `442 A` (`1344–1786 A`) top-hat over `268 A` normalization with the exact centered **`268 A` effective passband (`1394–1662 A`, `7.460–8.894 eV`)** removes a **`1.620x`** FUV flux inflation on `FS22 (200 g)` (`T = 1.606 eV`) and **`1.605x`** on `FZ08_unsupp (200 g)` (`T = 15.61 eV`).

---

## 2. `KILL-5B & KILL-6`: Primary Deterministic Design-Weight Wu LOO Mass Sweep (`Exact 268 A`, `F_anti = 0.6`) `[REAL]`

Deterministic design weights $w_{0,g} = d_{0,g}/(1 + d_{0,g}/c_{0.75})$ built strictly from noiseless model Fisher norms $d_{0,g} = \|\mathbf{t}_{p,0}^{(g)}\|^2$ eliminate random $s_{2,f}$ feedback into LOO weights (`KILL-6`). Hard `alpha_max = 0.10` Full-Refit & Frozen-Cap bounds are reported alongside for complete Codex `#13/#14` traceability:

| Microphysics Model (`Exact 268 A`, `F_anti = 0.6`) | `16.73 g` Primary Design `f_DM_95` | `100 g` Primary Design `f_DM_95` | **`200 g` Primary Design `f_DM_95`** (`G_eff`) | `500 g` Primary Design `f_DM_95` | `200 g` Hard-0.10 Refit (Wide-442A Refit) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Closure_I_FZ08_unsupp` | `8.264e-03` | `1.254e-03` | **`6.183e-04`** (`10.99`) | `2.463e-04` | `8.787e-04` (`5.494e-04`) |
| `Closure_I_FZ08_consBolt` | `4.324` | `3.709` | **`3.515`** (`16.63`) | `3.287` | `4.166` (`2.676`) |
| `Closure_I_FZ08_consFZ` | `3.365` | `3.213` | **`3.162`** (`16.94`) | `3.041` | `3.626` |
| `Closure_II_FZ08_consBolt` | `1.999e+04` | `1.345e+04` | **`1.145e+04`** (`11.16`) | `1.018e+04` | `1.325e+04` |
| `Closure_II_FZ08_consFZ` | `5444.694` | `4829.769` | **`4871.750`** (`13.47`) | `5001.030` | `5383.086` |
| `Closure_I_FS22_repaired_c1FZ` | `1.063` | `0.319` | **`0.245`** (`14.24`) | `0.185` | `0.183` (`0.117`) |
| `Closure_I_FS22_repaired_c1Bolt` | `459.427` | `20.545` | **`6.119`** (`10.44`) | `3.963` | `38.469` |
| `Closure_II_FS22_repaired_c1FZ` | `4.195e+22` | `3.124e+19` | **`8.426e+17`** (`10.26`) | `6.973e+15` | `2.414e+18` |

- **Exact Bandpass Provenance Bridge (`200 g`, Hard-0.10 Refit):** `Closure_I_FS22_repaired_c1FZ` shifts from wide `442 A` `0.1169` to exact `268 A` **`0.1825`** (`1.561x`; Primary Design-Weight = **`0.2448`**); `Closure_I_FZ08_unsupp` shifts from `5.4943e-04` to **`8.7873e-04`** (`1.599x`; Primary Design-Weight = **`6.1834e-04`**).

---

## 3. `KILL-6 & KILL-7`: Exact Nominal Calibration (`N_MC = 600`) & Adversarial Negative Off-Template UL Coverage `[SYNTHETIC CALIBRATION]`

### 3.1 Primary Deterministic Design-Weight Wu LOO vs Hard-0.10 Refit (`N_MC = 600`, Separate RNG Streams)

| Model & Mass (`Noise Regime`) | Test $\theta_{\rm bdry}$ | **Primary Design Null 1s FPR (Target `5%`)** | **Primary Design `U_pub` Cov. (Target `95%`)** | Diag. Hard-0.10 Refit FPR / `U_pub` Cov. |
| :--- | :---: | :---: | :---: | :---: |
| `Closure_I_FZ08_unsupp_16.73g` (`C_infl_empirical`) | `8.264e-03` (exact U_pub) | `21/600` (`3.50%`, CP `[2.18%, 5.30%]`) | `575/600` (`95.83%`, CP `[93.91%, 97.29%]`) | `0.67%` / `99.50%` |
| `Closure_I_FZ08_unsupp_16.73g` (`C_longcorr_stress`) | `8.264e-03` (exact U_pub) | `18/600` (`3.00%`, CP `[1.79%, 4.70%]`) | `566/600` (`94.33%`, CP `[92.17%, 96.04%]`) | `1.17%` / `99.33%` |
| `Closure_I_FZ08_unsupp_200g` (`C_infl_empirical`) | `6.183e-04` (exact U_pub) | `18/600` (`3.00%`, CP `[1.79%, 4.70%]`) | `565/600` (`94.17%`, CP `[91.98%, 95.90%]`) | `1.50%` / `99.00%` |
| `Closure_I_FZ08_unsupp_200g` (`C_longcorr_stress`) | `6.183e-04` (exact U_pub) | `26/600` (`4.33%`, CP `[2.85%, 6.29%]`) | `580/600` (`96.67%`, CP `[94.90%, 97.95%]`) | `0.50%` / `99.33%` |
| `Closure_I_FS22_repaired_c1FZ_200g` (`C_infl_empirical`) | `0.245` (exact U_pub) | `33/600` (`5.50%`, CP `[3.82%, 7.64%]`) | `574/600` (`95.67%`, CP `[93.71%, 97.15%]`) | `3.67%` / `97.67%` |
| `Closure_I_FS22_repaired_c1FZ_200g` (`C_longcorr_stress`) | `0.245` (exact U_pub) | `30/600` (`5.00%`, CP `[3.40%, 7.06%]`) | `566/600` (`94.33%`, CP `[92.17%, 96.04%]`) | `3.83%` / `96.67%` |
| `Closure_I_FZ08_consBolt_200g` (`C_infl_empirical`) | `1.000` (cap 1.0) | `32/600` (`5.33%`, CP `[3.68%, 7.45%]`) | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) | `4.33%` / `98.67%` |
| `Closure_I_FZ08_consBolt_200g` (`C_longcorr_stress`) | `1.000` (cap 1.0) | `34/600` (`5.67%`, CP `[3.96%, 7.83%]`) | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) | `5.50%` / `99.50%` |
| `Closure_I_FZ08_consFZ_200g` (`C_infl_empirical`) | `1.000` (cap 1.0) | `19/600` (`3.17%`, CP `[1.92%, 4.90%]`) | `599/600` (`99.83%`, CP `[99.07%, 100.00%]`) | `3.67%` / `99.17%` |
| `Closure_I_FZ08_consFZ_200g` (`C_longcorr_stress`) | `1.000` (cap 1.0) | `21/600` (`3.50%`, CP `[2.18%, 5.30%]`) | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) | `4.33%` / `98.33%` |
| `Closure_II_FZ08_consBolt_200g` (`C_infl_empirical`) | `1.000` (cap 1.0) | `25/600` (`4.17%`, CP `[2.71%, 6.09%]`) | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) | `2.67%` / `100.00%` |
| `Closure_II_FZ08_consBolt_200g` (`C_longcorr_stress`) | `1.000` (cap 1.0) | `28/600` (`4.67%`, CP `[3.12%, 6.67%]`) | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) | `3.00%` / `100.00%` |

- **Calibration Summary (`KILL-6`):** Deterministic Design-Weight Wu LOO eliminates the 9-galaxy cliff completely: across all `12` null checks, Type-I FPR spans **`3.00%–5.67%`** (`9/12` CP 95% CIs cover `5.0%`), and across all `6` physically constrained (`U_pub <= 1`) interior-boundary checks at $\theta_{\rm inj} = U_{\rm pub}$, coverage spans **`94.17%–96.67%`** (`6/6` CP 95% CIs cover `95.0%`, gate = **`PASS`**).

### 3.2 `KILL-7`: Adversarial Negative-Projected Off-Template UL Coverage at $\theta_{\rm true} = U_{\rm pub}$ (`N_MC = 600`)

Injecting negative-projected `Blitz & Rosolowsky (2006)` hydrostatic SFR ($\Sigma_{\rm HI}\sqrt{\rho_{\rm DM}}$) and radial dust attenuation gradient ($I_{\rm FUV} e^{-r/R_d}$) strictly outside `span(B_5)` directly at $\theta_{\rm true} = U_{\rm pub}$:

| Model (`200 g`, Exact `268 A`, $\theta_{\rm true} = U_{\rm pub}$) | Negative Off-Template Mode | **Primary Design Wu LOO Cov.** | Hard-0.10 Refit Cov. | Hard-0.10 Frozen Cov. |
| :--- | :--- | :---: | :---: | :---: |
| `Closure_I_FZ08_unsupp_200g` (`U_des=6.183e-04`) | `BlitzRosolowsky_hydrostatic_frac30pct` | `519/600` (`86.50%`, CP `[83.50%, 89.13%]`) | `97.67%` | `87.67%` |
| `Closure_I_FZ08_unsupp_200g` (`U_des=6.183e-04`) | `BlitzRosolowsky_hydrostatic_frac60pct` | `508/600` (`84.67%`, CP `[81.53%, 87.46%]`) | `94.83%` | `85.00%` |
| `Closure_I_FZ08_unsupp_200g` (`U_des=6.183e-04`) | `Dust_atten_grad_frac30pct` | `569/600` (`94.83%`, CP `[92.75%, 96.46%]`) | `99.83%` | `94.33%` |
| `Closure_I_FZ08_unsupp_200g` (`U_des=6.183e-04`) | `Dust_atten_grad_frac60pct` | `547/600` (`91.17%`, CP `[88.60%, 93.31%]`) | `100.00%` | `90.17%` |
| `Closure_I_FS22_repaired_c1FZ_200g` (`U_des=2.448e-01`) | `BlitzRosolowsky_hydrostatic_frac30pct` | `522/600` (`87.00%`, CP `[84.04%, 89.59%]`) | `90.17%` | `86.33%` |
| `Closure_I_FS22_repaired_c1FZ_200g` (`U_des=2.448e-01`) | `BlitzRosolowsky_hydrostatic_frac60pct` | `463/600` (`77.17%`, CP `[73.60%, 80.47%]`) | `83.83%` | `81.67%` |
| `Closure_I_FS22_repaired_c1FZ_200g` (`U_des=2.448e-01`) | `Dust_atten_grad_frac30pct` | `525/600` (`87.50%`, CP `[84.58%, 90.04%]`) | `87.33%` | `83.67%` |
| `Closure_I_FS22_repaired_c1FZ_200g` (`U_des=2.448e-01`) | `Dust_atten_grad_frac60pct` | `463/600` (`77.17%`, CP `[73.60%, 80.47%]`) | `78.00%` | `71.50%` |

- **Honest `KILL-7` Verdict (Global Physical Sign, `30%–60%` of Observed Physical FUV):** On `Closure_I_FZ08_unsupp (200 g)`, minimum coverage across the four negative off-template attacks is **`84.67%`** (Primary Design-Weight) and **`94.83%`** (Hard-0.10 Refit). On `Closure_I_FS22_repaired_c1FZ (200 g)`, minimum coverage drops to **`77.17%`** (Primary Design-Weight) and **`78.00%`** (Hard-0.10 Refit), directly corroborating `N3-4`'s `KILL-7` finding that `FS22_c1FZ (200 g)` cannot be claimed as a robust calibrated 95% exclusion without an astrophysical off-template systematic inflation factor.

---

## 4. `KILL-5C`: Complete Gas-Richness Subsets & 14-Variant Systematics Including `Closure_I_FS22_c1FZ (200 g)` `[REAL]`

### 4.1 Strict Measured Gas-Richness & Quality Subsets (`Exact 268 A`, `F_anti = 0.6`, Primary Design-Weight / Hard-0.10 Refit)

| Subset | `N_gal` | `Cl1_FZ08_unsupp` (`16.73 g`) | `Cl1_FZ08_unsupp` (`200 g`) | **`Cl1_FS22_c1FZ` (`200 g`)** | `Cl1_FZ08_consBolt` (`200 g`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `All_34_Dwarfs_Baseline` | `34` | `8.264e-03` (`0.013`) | `6.183e-04` (`8.787e-04`) | **`0.245`** (`0.183`) | `3.515` |
| `Strict_Gas_Dominated_fgas_ge_0p50` | `24` | `9.918e-03` (`0.032`) | `7.429e-04` (`2.300e-03`) | **`0.259`** (`0.328`) | `4.164` |
| `High_Gas_MHI_L36_ge_1p0` | `14` | `4.495e-03` (`0.115`) | `3.769e-04` (`8.013e-03`) | **`0.423`** (`1.181`) | `6.273` |
| `Clean_RC_Quality_Q1` | `13` | `0.023` (`0.057`) | `1.570e-03` (`3.528e-03`) | **`0.329`** (`0.434`) | `4.506` |

### 4.2 Complete 14-Variant Astrophysical Systematics (`Exact 268 A`, `F_anti = 0.6`, Primary Design-Weight / Hard-0.10 Refit)

| Systematic Variant | `Cl1_FZ08_unsupp` (`16.73 g`) | `Cl1_FZ08_unsupp` (`200 g`) | **`Cl1_FS22_c1FZ` (`200 g`)** | `Cl1_FZ08_consBolt` (`200 g`) |
| :--- | :---: | :---: | :---: | :---: |
| `Baseline_fion0p05_Exact268A` | `8.264e-03` | `6.183e-04` | **`0.245`** (`0.183`) | `3.515` |
| `HI_ScaleHeight_0p5x` | `3.853e-03` | `3.080e-04` | **`0.248`** (`0.197`) | `4.608` |
| `HI_ScaleHeight_2p0x` | `0.019` | `1.267e-03` | **`0.281`** (`0.217`) | `2.697` |
| `Inclination_minus5` | `0.010` | `7.366e-04` | **`0.214`** (`0.160`) | `3.649` |
| `Inclination_plus5` | `7.425e-03` | `5.928e-04` | **`0.261`** (`0.207`) | `3.578` |
| `Halo_Pure_pISO` | `8.373e-03` | `6.722e-04` | **`0.384`** (`0.252`) | `5.352` |
| `Halo_Pure_NFW` | `1.910e-03` | `1.723e-04` | **`0.138`** (`0.153`) | `2.495` |
| `Stellar_ML_0p3` | `8.133e-03` | `5.986e-04` | **`0.198`** (`0.145`) | `2.849` |
| `Stellar_ML_0p7` | `0.012` | `9.542e-04` | **`0.377`** (`0.295`) | `5.022` |
| `HI_Rg_minus30pct` | `2.858e-03` | `2.361e-04` | **`0.178`** (`0.150`) | `3.902` |
| `HI_Rg_plus30pct` | `0.017` | `1.176e-03` | **`0.372`** (`0.264`) | `3.765` |
| `Combined_fion0p02_Hr2x` | `0.153` | `8.589e-03` | **`1.363`** (`1.759`) | `4.808` |
| `Ambient_fion_0p01` | `0.307` | `0.017` | **`2.726`** (`3.517`) | `9.617` |
| `Ambient_fion_0p10` | `1.927e-03` | `1.540e-04` | **`0.124`** (`0.099`) | `2.304` |

- **Honest Downgrade & Surviving Pillar Verdict (`KILL-5`):**
  - **`Closure_I_FZ08_unsupp (200 g)` -> `ROBUST_EXCLUSION_ALL_14_VARIANTS`:** Primary Design-Weight spans `[1.72e-04, 1.27e-03]` at fixed $f_{\rm ion}=0.05$, and `[1.54e-04, 1.72e-02]` across ALL 14 variants including $f_{\rm ion} = 0.01$ and `Combined_fion0p02_Hr2x` (excluding `f_DM = 1` across 100% of variants and subsets!).
  - **`Closure_I_FS22_repaired_c1FZ (200 g)` -> `CONDITIONAL_BASELINE_ONLY_SENSITIVITY`:** Formally downgraded from a firm exclusion. Under exact `268 A` bandpass, while Baseline `f_ion = 0.05` gives `0.245` (refit `0.183`), the limit crosses `f_DM > 1` under `High_Gas_MHI_L36_ge_1p0` (refit `1.181`, design `0.423`), `Combined_fion0p02_Hr2x` (`1.363` / refit `1.759`), `Ambient_fion_0p01` (`2.726` / refit `3.517`), and `c1_Bolt` (`6.12`), AND suffers negative off-template coverage down to `77.17%`.

---

## 5. Retained Honest Galactic-Pole Caution & Raw-Array Negative-Control Audit `[REAL+AUDIT]`

- **Cleaned `Murthy+ 2010` (`FUV_CU > 0`, `|b| >= 80 deg`):** `N = 343` vs `374`, pixel Welch `t = -6.4165` (`p = 2.7484e-10`, exact `6.3123 sigma`), 12-longitude-sector block **`t = -2.8491`, `p = 0.01103`** (`2.5417 sigma`). `Murthy 2025` dust spreads: full physical (`tau=0.12`) `p90-p10 = 161.64 CU` (`min-max 317.15 CU`), restricted box (`tau=0.10`) `p90-p10 = 30.92 CU` (`min-max 73.51 CU`). Framed strictly as a foreground & spatial-covariance caution (not a refutation of `Murthy+ 2026`).
- **Built-In In-Memory Raw-Array Negative Control Suite:** **`3/3` NEGATIVE CONTROLS CAUGHT** (mutating raw JSON values in memory dynamically flipped Mie gate `True`, `KILL-6` calibration gate `True`, and `FZ08_unsupp` exclusion verdict & rendered prose `True`).
