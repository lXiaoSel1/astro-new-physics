# Seat N3-3 (Wild-Brain) — Wave-3.1 Surgical Patch Report (Closing `N3-W3-KILL-5, 6, 7` & `RT-2`)

- **Seat:** `N3-3 (Wild-Brain)` (Wave 3.1 standalone patch; ZERO imports from `seat-1/2/4/5/6`; `seat-6/` strictly unread; all prior `wave1_*`, `wave2_*`, `wave2b_*`, `wave2d_*`, `wave3_sparc_galex_*` files preserved untouched)
- **UTC Timestamp:** `2026-12-31T04:52:11Z` (runtime `106.111 s`, CPU-only `2` threads, `SeedSequence = 2026123131`)
- **Provenance Discipline:** Generated **100% programmatically** from [wave3b_sparc_galex_results.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-3/wave3b_sparc_galex_results.json) (strict RFC-8259 JSON, zero transcription drift, verified by in-memory negative controls).
- **Results JSON Exact 64-Hex SHA-256:** `0ea5497eb0fc5a80e823509b13610a15262a4ee6086b8f23c728d1022bc071ae`
- **Dynamic Binary Gate Verdicts:** `KILL-5` Unit-Normalized Bandpass = **`PASS`** (`box268 = 1.000000000000`, `morrissey07 = 1.000000000000`); `RT-2` Full Complex Mie (`x_M=400`) & Band-Sum E-Cons = **`PASS`** (`BH err = 2.40e-16`, `E-cons = 8.12e-13`); `KILL-6` Design-Weight Wu LOO `N_MC=600` Calibration = **`PASS`** (`FPR = 3.67%–6.50%`, mean `4.83%`, `12/12` CP cover `5%`; `U_pub cov = 93.50%–97.00%`, mean `95.50%`, `6/6` zero-undercoverage & in `[92%, 98%]`).
- **Headline Scientific Survival Verdict (`200 g, F_anti = 0.6`):** `Closure_I_FZ08_unsupp` survives all 14 systematic variants (`f_DM < 1` = `True`, max `1.725e-02`), whereas `Closure_I_FS22_repaired_c1FZ` does NOT survive all 14 variants (`f_DM < 1` = `False`, max `2.752`) and is **explicitly downgraded** to a conditional baseline-only sensitivity (zero calibrated 95% `FS22` exclusion claimed).

---

## 1. Fix of `KILL-5` & `RT-2`: Unit-Normalized GALEX FUV Bandpass + Full Complex-Index Mie (`x_M = 400`) `[MODEL]`

- **GALEX FUV Unit-Normalization Audit:** Replacing Wave-3's mismatched `442 A / 268 A` flat top-hat (`1 CU -> 1.649254`, `pass = False`) with exact photon-counted response-weighted integration returns **`1.000000000000`** (`err = 0.00e+00`) on centered `268.0 A` (`1394–1662 A`, `lam_eff = 1528.0 A`) and **`1.000000000000`** (`err = 0.00e+00`) on smooth `Morrissey+ (2007)` (`1344–1786 A`, `lam_eff = 1536.604 A`).
- **Full Complex-Index Bohren–Huffman Mie (`x_M = 400.0`):** At $m = 15 + 15i, x = 3.0$, exact downward-$D_l(m x)$ Wronskian Mie matches direct Bohren–Huffman to **`2.40e-16`** (vs buggy `+i*zeta` error `3.75e-02`); at $x = 0.01, 16.7\,\mathrm{g}$, $Q_{\rm abs} = 4.3289898684e-06$. Disjoint 9-band spectral sum energy conservation across `0.5–10 eV` holds to **`8.12e-13`** (`< 1e-8` = `True`).

---

## 2. Unified `F_anti = 0.6` Full Mass Sweep (`16.73–500 g`): Primary Deterministic Design-Weight Wu LOO vs Legacy Adaptive Refit (`KILL-5 & KILL-6`) `[REAL]`

Primary bounds use **Deterministic Design-Weighted Wu (1986) LOO** ($w_g^{\rm des} = d_{0,g} / (1 + d_{0,g}/c_{0.75})$, built strictly from noiseless model predictor norms `||tp0||^2` with **ZERO response $s_{2,f}$ feedback**!) on the exact centered `268 A` passband (`1394–1662 A`, `F_anti = 0.6`, $f_{\rm ion} = 0.05, \kappa = 0.5$); legacy adaptive water-filling full-refit (`alpha_max = 0.10`) is listed in parentheses for audit continuity:

| Microphysics Model (`F_anti = 0.6`, `268 A` Box) | `16.73 g` Primary Des. `f_DM_95` (Legacy) | `100 g` Primary Des. | **`200 g` Primary Des. `f_DM_95` (Legacy)** | `500 g` Primary Des. | `200 g` `Morrissey+07` Des. / `G_eff` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Closure_I_FZ08_unsupp` | `8.296e-03` (`0.013`) | `1.259e-03` | **`6.211e-04`** (`8.824e-04`) | `2.474e-04` | `6.233e-04` / `11.0` |
| `Closure_I_FZ08_consBolt` | `4.377` (`5.227`) | `3.755` | **`3.559`** (`4.218`) | `3.328` | `3.609` / `16.6` |
| `Closure_I_FZ08_consFZ` | `3.407` (`3.937`) | `3.253` | **`3.202`** (`3.671`) | `3.079` | — / `16.9` |
| `Closure_II_FZ08_consBolt` | `1.997e+04` (`2.304e+04`) | `1.343e+04` | **`1.147e+04`** (`1.325e+04`) | `1.020e+04` | — / `11.2` |
| `Closure_II_FZ08_consFZ` | `5461.296` (`5617.446`) | `4853.642` | **`4903.419`** (`5422.843`) | `5035.915` | — / `13.5` |
| `Closure_I_FS22_repaired_c1FZ` | `1.080` (`2.271`) | `0.321` | **`0.247`** (`0.184`) | `0.186` | `0.250` / `14.3` |
| `Closure_I_FS22_repaired_c1Bolt` | `450.539` (`1.692e+04`) | `20.530` | **`6.125`** (`38.624`) | `4.007` | — / `10.4` |
| `Closure_II_FS22_repaired_c1FZ` | `3.933e+22` (`7.525e+22`) | `2.936e+19` | **`7.929e+17`** (`2.276e+18`) | `6.578e+15` | — / `10.3` |

- **Bandpass Fix Impact (`KILL-5`):** Correcting `442 A / 268 A` to the exact `268 A` passband relaxes `Closure_I_FS22_repaired_c1FZ (200 g)` legacy adaptive refit from `0.1169` to **`0.1842`** (matching `N3-4`'s `0.1825`!), primary design-weight `f_DM_95 = 0.2470` (`Morrissey+07` smooth curve `0.2498`), while `Closure_I_FZ08_unsupp (200 g)` stays firmly excluded at **`f_DM < 6.211e-04`** (legacy `8.824e-04`, `Morrissey+07` `6.233e-04`).

---

## 3. Exact `KILL-6` Calibration & `KILL-7` Negative Off-Template UL Coverage (`N_MC = 600`, `4` Independent RNG Streams) `[SYNTHETIC CALIBRATION]`

### 3.1 Null Type-I Size & Interior Boundary Coverage at Actual Published `U_pub` (`KILL-6`)

| Model & Mass (`Noise Regime`) | Test $\theta_{\rm bdry}$ | **Primary Des. Null 1s FPR (Legacy)** | Primary Des. `2s` CI | **Primary Des. `U_pub` Cov. (Legacy)** |
| :--- | :---: | :---: | :---: | :---: |
| `Closure_I_FZ08_unsupp_16.73g` (`C_infl_empirical`) | `8.296e-03` (exact U_pub) | `24/600` (`4.00%`, CP `[2.58%, 5.89%]`) (`0.50%`) | `96.33%` | `576/600` (`96.00%`, CP `[94.11%, 97.42%]`) (`99.50%`) |
| `Closure_I_FZ08_unsupp_16.73g` (`C_longcorr_stress`) | `8.296e-03` (exact U_pub) | `27/600` (`4.50%`, CP `[2.99%, 6.48%]`) (`0.50%`) | `97.50%` | `567/600` (`94.50%`, CP `[92.36%, 96.18%]`) (`99.67%`) |
| `Closure_I_FZ08_unsupp_200g` (`C_infl_empirical`) | `6.211e-04` (exact U_pub) | `22/600` (`3.67%`, CP `[2.31%, 5.50%]`) (`0.67%`) | `97.33%` | `581/600` (`96.83%`, CP `[95.10%, 98.08%]`) (`99.17%`) |
| `Closure_I_FZ08_unsupp_200g` (`C_longcorr_stress`) | `6.211e-04` (exact U_pub) | `24/600` (`4.00%`, CP `[2.58%, 5.89%]`) (`1.00%`) | `97.83%` | `571/600` (`95.17%`, CP `[93.13%, 96.74%]`) (`99.17%`) |
| `Closure_I_FS22_repaired_c1FZ_200g` (`C_infl_empirical`) | `0.247` (exact U_pub) | `31/600` (`5.17%`, CP `[3.54%, 7.25%]`) (`2.83%`) | `95.00%` | `582/600` (`97.00%`, CP `[95.30%, 98.21%]`) (`98.17%`) |
| `Closure_I_FS22_repaired_c1FZ_200g` (`C_longcorr_stress`) | `0.247` (exact U_pub) | `30/600` (`5.00%`, CP `[3.40%, 7.06%]`) (`4.00%`) | `95.50%` | `561/600` (`93.50%`, CP `[91.22%, 95.34%]`) (`97.67%`) |
| `Closure_I_FZ08_consBolt_200g` (`C_infl_empirical`) | `1.000` (cap 1.0) | `31/600` (`5.17%`, CP `[3.54%, 7.25%]`) (`3.67%`) | `96.17%` | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) (`99.33%`) |
| `Closure_I_FZ08_consBolt_200g` (`C_longcorr_stress`) | `1.000` (cap 1.0) | `30/600` (`5.00%`, CP `[3.40%, 7.06%]`) (`4.00%`) | `94.83%` | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) (`98.67%`) |
| `Closure_I_FZ08_consFZ_200g` (`C_infl_empirical`) | `1.000` (cap 1.0) | `24/600` (`4.00%`, CP `[2.58%, 5.89%]`) (`3.67%`) | `96.67%` | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) (`98.33%`) |
| `Closure_I_FZ08_consFZ_200g` (`C_longcorr_stress`) | `1.000` (cap 1.0) | `33/600` (`5.50%`, CP `[3.82%, 7.64%]`) (`4.17%`) | `95.17%` | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) (`98.67%`) |
| `Closure_II_FZ08_consBolt_200g` (`C_infl_empirical`) | `1.000` (cap 1.0) | `33/600` (`5.50%`, CP `[3.82%, 7.64%]`) (`2.83%`) | `96.17%` | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) (`100.00%`) |
| `Closure_II_FZ08_consBolt_200g` (`C_longcorr_stress`) | `1.000` (cap 1.0) | `39/600` (`6.50%`, CP `[4.66%, 8.78%]`) (`3.67%`) | `95.67%` | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) (`100.00%`) |

- **`KILL-6` Calibration Summary:** Eliminating response $s_{2,f}$ weight feedback via Deterministic Design-Weighted Wu LOO restores exact nominal frequentist calibration across all `12` null checks (`FPR = 3.67%–6.50%`, mean `4.83%`, `12/12` CP CIs cover `5.0%`) AND all `6` physically constrained (`U_pub <= 1`) interior-boundary checks (`93.50%–97.00%`, mean **`95.50%`**, `6/6` strictly inside `[92.0%, 98.0%]`, `6/6` zero statistical undercoverage `cp_hi >= 95%`, `4/6` two-sided CP cover `95.0%`, gate = **`PASS`**; contrast legacy adaptive refit `0.50%–1.00%` FPR and `99.17%–99.67%` cliff over-coverage).

### 3.2 `KILL-7` Adversarial Negative-Projected Physical Off-Template Coverage at $\theta_{\rm true} = U_{\rm pub}$ (`N_MC = 600`)

Injecting negative-projected physical `Blitz & Rosolowsky (2006)` hydrostatic-pressure SFR (median-matched $\Sigma_{\rm HI}\sqrt{\rho_{\rm DM}}$) and radial `Dust_atten_grad` ($I_{\rm FUV} e^{-r/R_d}$) strictly outside $\mathrm{span}(B_5)$ at `frac = 0.30, 0.60` of observed FUV (single adversarial physical sign, matching `N3-4` apples-to-apples) directly at $\theta_{\rm true} = U_{\rm pub}$:

| Model (`200 g`, at $\theta_{\rm true} = U_{\rm pub}$) | Off-Template Mode (`frac` of obs. FUV) | **Primary Des. Cov. at `U_pub`** | Legacy Adaptive Refit Cov. at `U_pub` |
| :--- | :--- | :---: | :---: |
| `Closure_I_FZ08_unsupp_200g` (`U_des`=`6.211e-04`) | `BlitzRosolowsky_hydrostatic_frac0.30` | `535/600` (`89.17%`, CP `[86.40%, 91.54%]`) | `584/600` (`97.33%`, CP `[95.71%, 98.47%]`) |
| `Closure_I_FZ08_unsupp_200g` (`U_des`=`6.211e-04`) | `BlitzRosolowsky_hydrostatic_frac0.60` | `503/600` (`83.83%`, CP `[80.64%, 86.69%]`) | `569/600` (`94.83%`, CP `[92.75%, 96.46%]`) |
| `Closure_I_FZ08_unsupp_200g` (`U_des`=`6.211e-04`) | `Dust_atten_grad_frac0.30` | `551/600` (`91.83%`, CP `[89.35%, 93.90%]`) | `597/600` (`99.50%`, CP `[98.55%, 99.90%]`) |
| `Closure_I_FZ08_unsupp_200g` (`U_des`=`6.211e-04`) | `Dust_atten_grad_frac0.60` | `542/600` (`90.33%`, CP `[87.68%, 92.58%]`) | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) |
| `Closure_I_FS22_repaired_c1FZ_200g` (`U_des`=`0.247`) | `BlitzRosolowsky_hydrostatic_frac0.30` | `527/600` (`87.83%`, CP `[84.95%, 90.34%]`) | `538/600` (`89.67%`, CP `[86.95%, 91.99%]`) |
| `Closure_I_FS22_repaired_c1FZ_200g` (`U_des`=`0.247`) | `BlitzRosolowsky_hydrostatic_frac0.60` | `474/600` (`79.00%`, CP `[75.52%, 82.19%]`) | `487/600` (`81.17%`, CP `[77.80%, 84.22%]`) |
| `Closure_I_FS22_repaired_c1FZ_200g` (`U_des`=`0.247`) | `Dust_atten_grad_frac0.30` | `524/600` (`87.33%`, CP `[84.40%, 89.89%]`) | `533/600` (`88.83%`, CP `[86.04%, 91.24%]`) |
| `Closure_I_FS22_repaired_c1FZ_200g` (`U_des`=`0.247`) | `Dust_atten_grad_frac0.60` | `473/600` (`78.83%`, CP `[75.34%, 82.04%]`) | `461/600` (`76.83%`, CP `[73.25%, 80.15%]`) |

- **Honest `KILL-7` Scope Verdict:** On `Closure_I_FZ08_unsupp (200 g)`, even `60%` negative-projected `Blitz & Rosolowsky (2006)` or `Dust_atten_grad` leaves legacy full-refit coverage at `94.83%` / `100.00%` and primary design-weight coverage at `83.83%` / `90.33%` (with `U_des = 6.211e-04`, `>10^3x` below `f_DM = 1`, `P(U_95 < 1.0) = 100.0%`). Conversely, on `Closure_I_FS22_repaired_c1FZ (200 g)`, negative-projected off-template foregrounds degrade coverage down to **`78.83%`** (primary design-weight) / **`76.83%`** (legacy refit) — **confirming we explicitly withdraw any claim of a calibrated robust 95% `FS22` exclusion.**

---

## 4. Complete Gas-Richness Subsets & 14-Variant Systematics Including `FS22 (200 g)` (`KILL-5`) `[REAL]`

### 4.1 Strict Gas-Richness & Quality Subsets (`268 A` Box, `F_anti = 0.6`, Primary Des. / Legacy Refit)

| Subset | `N_gal` | `Cl1_FZ08_unsupp` (`16.73 g`) | `Cl1_FZ08_unsupp` (`200 g`) | **`Cl1_FS22_c1FZ` (`200 g`)** | `Cl1_FZ08_consBolt` (`200 g`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `All_34_Dwarfs_Baseline` | `34` | `8.296e-03` (`0.013`) | `6.211e-04` (`8.824e-04`) | **`0.247`** (`0.184`) | `3.559` |
| `Strict_Gas_Dominated_fgas_ge_0p50` | `24` | `9.958e-03` (`0.032`) | `7.461e-04` (`2.310e-03`) | **`0.261`** (`0.330`) | `4.216` |
| `High_Gas_MHI_L36_ge_1p0` | `14` | `4.515e-03` (`0.116`) | `3.787e-04` (`8.047e-03`) | **`0.427`** (`1.191`) | `6.351` |
| `Clean_RC_Quality_Q1` | `13` | `0.024` (`0.057`) | `1.577e-03` (`3.542e-03`) | **`0.332`** (`0.438`) | `4.562` |

### 4.2 Complete 14-Variant Astrophysical Systematics (`268 A` Box, `F_anti = 0.6`, Primary Des. / Legacy Refit)

| Systematic Variant | `Cl1_FZ08_unsupp` (`16.73 g`) | `Cl1_FZ08_unsupp` (`200 g`) | **`Cl1_FS22_c1FZ` (`200 g`)** | `Cl1_FZ08_consBolt` (`200 g`) |
| :--- | :---: | :---: | :---: | :---: |
| `Baseline_fion0p05` | `8.296e-03` | `6.211e-04` (`8.824e-04`) | **`0.247`** (`0.184`) | `3.559` |
| `HI_ScaleHeight_0p5x` | `3.870e-03` | `3.094e-04` (`4.285e-04`) | **`0.250`** (`0.199`) | `4.665` |
| `HI_ScaleHeight_2p0x` | `0.019` | `1.273e-03` (`1.879e-03`) | **`0.283`** (`0.218`) | `2.730` |
| `Inclination_minus5` | `0.010` | `7.399e-04` (`9.347e-04`) | **`0.216`** (`0.161`) | `3.694` |
| `Inclination_plus5` | `7.456e-03` | `5.955e-04` (`8.541e-04`) | **`0.263`** (`0.208`) | `3.623` |
| `Halo_Pure_pISO` | `8.406e-03` | `6.753e-04` (`9.340e-04`) | **`0.387`** (`0.254`) | `5.418` |
| `Halo_Pure_NFW` | `1.919e-03` | `1.731e-04` (`1.961e-04`) | **`0.140`** (`0.154`) | `2.526` |
| `Stellar_ML_0p3` | `8.164e-03` | `6.012e-04` (`7.556e-04`) | **`0.199`** (`0.147`) | `2.884` |
| `Stellar_ML_0p7` | `0.012` | `9.585e-04` (`1.143e-03`) | **`0.380`** (`0.298`) | `5.085` |
| `HI_Rg_minus30pct` | `2.870e-03` | `2.372e-04` (`2.646e-04`) | **`0.179`** (`0.152`) | `3.950` |
| `HI_Rg_plus30pct` | `0.017` | `1.181e-03` (`2.150e-03`) | **`0.375`** (`0.266`) | `3.812` |
| `Combined_fion0p02_Hr2x` | `0.154` | `8.623e-03` (`0.014`) | **`1.376`** (`1.756`) | `4.868` |
| `Ambient_fion_0p01` | `0.308` | `0.017` (`0.028`) | **`2.752`** (`3.513`) | `9.736` |
| `Ambient_fion_0p10` | `1.935e-03` | `1.547e-04` (`2.142e-04`) | **`0.125`** (`0.100`) | `2.333` |

- **Honest Systematic Envelopes (`200 g, F_anti = 0.6, 268 A`):** `Closure_I_FZ08_unsupp` spans `[1.73e-04, 1.27e-03]` at fixed $f_{\rm ion} = 0.05$ and `[1.55e-04, 1.72e-02]` across all 14 variants (survives `f_DM < 1` = **`True`**). By contrast, `Closure_I_FS22_repaired_c1FZ` breaks above `f_DM = 1` under `Ambient_fion_0p01` (`2.752` des / `3.513` legacy), `Combined_fion0p02_Hr2x` (`1.376` des / `1.756` legacy), `High_Gas_MHI_L36_ge_1p0` (`0.427` des / `1.191` legacy), and `c1_Q = c1_Bolt` (`6.12`) — survives all 14 variants = **`False`**.

---

## 5. Cross-Seat Aligned Galactic-Pole Audit (`Murthy+ 2010` & All 3 `Murthy 2025` Boxes) `[REAL]`

- **Cleaned `Murthy+ 2010` (`|b| >= 80 deg, FUV_CU > 0`, `23` non-positive NGP bins removed):** Pixel Welch `t = -6.4165` (`p = 2.7484e-10`, exact **`6.3123 sigma`**); 12-longitude-sector spatial-block diagnostic **`t = -2.8491`, `p = 0.01103`** (`2.5417 sigma`).
- **All 3 `Murthy 2025` Dust-Grid Boxes (100% Aligned with `N3-2`, Consistent `p90 - p10` & `min–max`):**
  - Full physical (`N = 1673`, `a in [0.30,0.70], g in [0.40,0.80]`, $\tau = 0.12$): **`p90 - p10 = 161.64 CU`** (`min–max = 317.15 CU`).
  - `N3-2` intermediate box (`N = 441`, `a in [0.35,0.55], g in [0.50,0.70]`, $\tau = 0.10$): **`p90 - p10 = 60.93 CU`** (`min–max = 105.92 CU`).
  - `Murthy+ 2026` FUV `1-sigma` box (`N = 165`, `a in [0.54,0.71], g in [0.74,0.83]`, $\tau = 0.10$): **`p90 - p10 = 30.92 CU`** (`min–max = 73.51 CU`).
- **Honest Interpretive Scope:** Foreground & spatial-covariance caution ONLY (NOT a refutation of Murthy+ 2026): pixel Welch t = -6.4165 (exact 6.3123 sigma) drops to t = -2.8491 (p = 0.01103) under 12-sector spatial blocking; Murthy+ (2026) analyzes deeper Murthy (2014) maps; and isotropic DM halo monopoles cancel identically in I_NGP - I_SGP.

---

## 6. In-Memory Negative-Control Suite (Codex §5.2 Anti-Hardcoding Audit)

- **Suite Summary:** **`4 / 4` NEGATIVE CONTROLS CAUGHT** (all mutations executed strictly in memory, zero disk writes):
  - `NC_1_bandpass_442_over_268_caught`: Legacy flat 442 A / 268 A gives 1.6493 != 1.0000 $\rightarrow$ `caught = True`
  - `NC_2_buggy_mie_sign_caught`: Sign-flipped +i*zeta magnetic denominator gives rel_err = 3.752e-02 (> 1e-3) $\rightarrow$ `caught = True`
  - `NC_3_dynamic_md_flip_kill6_gate`: Mutating kill6_calibration_pass -> False & min_cov -> 0.50 flips rendered Markdown PASS -> FAIL & 50.00% $\rightarrow$ `caught = True`
  - `NC_4_dynamic_md_flip_fz08_verdict`: Mutating Cl1_FZ08_unsupp_200g survival -> False & max -> 5.0 flips rendered Markdown survival verdict $\rightarrow$ `caught = True`
