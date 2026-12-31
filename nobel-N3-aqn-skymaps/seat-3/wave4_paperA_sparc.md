# Seat N3-3 — Wave-4 Paper A Standalone SPARC x Bouquin+ 2018 Analysis

## Paper A Scope: *Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget Constraints from Ultraviolet Observations of Nearby Dwarf Galaxies*

- **Provenance & Execution:** Standalone relative-path script (`seat-3/wave4_paperA_sparc.py`, ZERO cross-seat imports, ZERO hardcoded drive paths); UTC `2026-12-31T07:09:36Z`; runtime `60.219 s`; CPU-only `2` threads; `SeedSequence = 2026123140`; `seat-6/` strictly unread; all prior `wave1..wave3b` files preserved untouched.
- **Authenticated Raw Data (`data/manifest.json`):** **`17/17`** raw datasets SHA-256 & byte-count verified (`20,584,163` bytes exact; manifest SHA-256 `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3`).
- **Results JSON 64-Hex SHA-256 (`wave4_paperA_sparc.json`):** `4d882aa1066f3d5589031db04bfbde2a7418d967d3ac1f4c87b4ac466285051b`
- **Dynamic Gate Summary:** Manifest `17/17` = **`PASS`** | Complex Mie (`<1e-12`) & E-Cons (`<=1e-12`) = **`PASS`** (`121-pt max err = 5.96e-16`, `FS22 E-cons = 1.44e-13`) | Passband Unit-Norm = **`PASS`** | `B_5` Foreground Failure Exposed = **`PASS`** | `B_10` Foreground Restoration (`<=6%`) = **`PASS`** | Poles & X-ray Hygiene = **`PASS`**.

### Executive Summary — Explicit Withdrawal of Overclaimed `B_5` Calibration & Dual-Tier Scientific Findings

1. **Explicit Withdrawal for Baseline 5-Basis (`B_5`) Estimator (`R2 §5.3–§5.4`):** We explicitly **withdraw** prior claims of "exact nominal frequentist calibration" and "robust 95% astrophysical exclusion" for the 5-basis (`B_5`) estimator. Under `N_MC = 10,000` full-bin correlated realizations, `B_5` exhibits **`99.97%`** (`FZ08 200 g`) and **`94.92%`** (`FS22 200 g`) false-detection rates under the unmodeled `off_template_null_dusty_KS` foreground at true `f_DM = 0`, AND erroneously excludes **true unity (`f_DM = 1`)** in **`14.96%`** (`FZ08`) / **`23.09%`** (`FS22`) of realizations under `60%` Blitz–Rosolowsky hydrostatic SFR and **`8.76%`** (`FZ08`) / **`20.60%`** (`FS22`) under `60%` radial dust-attenuation gradient. `B_5` outputs are therefore strictly labeled **`CONDITIONAL_MODEL_SENSITIVITY_UNDER_FIXED_5BASIS_ASSUMPTIONS`**.
2. **Tier-2 Augmented Response-Free Foreground-Marginalized Estimator (`B_10`, `R2 §5.3–§5.4`):** Expanding the orthogonal projection to 10 strictly response-free astrophysical modes (`B_5` + `BR06` hydrostatic + nonlinear `Dusty_KS` + 3-mode radial dust screen `{exp(-r/Rd), Sig_star*exp(-r/Rd), Sig_HI*exp(-r/Rd)}`, zero `I_FUV` leakage, `dof_full >= 2` across all `34/34` dwarfs) restores `N_MC = 10,000` `dusty_KS` FPR to **`4.40%`** (`FZ08`) / **`4.53%`** (`FS22`), and restores `true f_DM = 1` erroneous-exclusion rates to **`4.46%`** (`BR60`) and **`1.80%`** (out-of-basis `Dust60`) on `FZ08 200 g` (and **`4.46%`** / **`3.99%`** on `FS22 200 g`).
3. **Real-Data `SPARC x Bouquin` (`34` Dwarfs, `1,056` Bins, `F_anti = 0.6`, `200 g`) Sensitivity & Irreducible Degeneracy Ceiling:** Even after `B_10` foreground marginalization, `Closure_I_FZ08_unsupp (200 g)` remains cleanly below unity at **`U_fix = 2.2446e-03`** / **`U_ref = 2.2323e-03`** (vs `B_5` `6.2108e-04` / `9.0337e-04`, `+45.45%`), remaining `< 1` across all 14 systematic variants (`max = 5.8933e-02`). Conversely, `Closure_I_FS22_repaired_c1FZ (200 g)` weakens to **`0.7420`** (fixed-cap) and **`1.0313`** (refit-cap, crossing unity). Residual out-of-basis leakage (`6.41%` / `6.20%` on unseen steep `0.5 R_d` dust screens) and the exact $\rho_{\rm DM}\Sigma_{\rm HI}$ radial degeneracy ceiling remain explicitly documented.

---

## 1. Exact Complex-Index Bohren–Huffman Mie (`R2 §4.1`) & Passband Honesty (`R2 §5.1`) `[MODEL]`

- **Exact Complex-Index Mie Precision (Eliminating `1.795e-5` Recurrence Defect):** At `(16.7 g, x_M = 0.01)`, `Q_abs = 4.329067563257e-06` vs independent Fortran AMOS `scipy.special.jve` `4.329067563257e-06` (**`rel_err = 1.96e-16`**; Codex R2 ref `4.329067562606e-06`, `rel_err = 1.50e-10`). At `(200 g, x_M = 20)`, `Q_abs = 1.194036147706e-04` (`rel_err = 2.27e-16`).
- **Full 121-Point GALEX FUV Grid (`1344–1786 A`) Across `16.7–500 g`:** Maximum discrepancy vs independent AMOS `jve` across ALL 5 masses is **`5.96e-16`** (`< 1e-12` = `True`): `16.7 g: 4.37e-16`, `16.73 g: 2.21e-16`, `100 g: 4.20e-16`, `200 g: 5.79e-16`, `500 g: 5.96e-16`.
- **Spectral Energy Conservation (`<= 1e-12`) & Transition Disclosure:** Disjoint-band sums conserve bolometric flux to **`1.44e-13`** (`FS22 200 g`, `T in [0.2, 20] eV`) and **`7.12e-14`** (`FZ08`; `<= 1e-12` = `True`). The Mie-to-Fresnel transition at `x_M = 400` has an explicitly disclosed `0.371%` step.
- **Passband Honesty (`R2 §5.1`):** Both `box268` (`1394–1662 A`, `lam_eff = 1528.000 A`, uniform 1 CU output = `1.000000000000`) and `morrissey07` (`1344–1786 A`, `lam_eff = 1536.604 A`, uniform 1 CU output = `1.000000000000`) are strictly unit-normalized. **`morrissey07` is an analytic smooth approximation to the GALEX FUV transmission curve rather than a tabulated measured instrument throughput file.** (Legacy wide `442/268 A` control = `1.649254` CU -> `FAIL`.)

---

## 2. Dual-Tier Mass Sweep (`F_anti = 0.6`, `box268`) & Fixed-Cap vs Refitted-Cap Wu Jackknife (`R2 §5.5`) `[REAL]`

Evaluated on all **`34`** real `SPARC x Bouquin+ 2018` dwarfs (`1,056` radial bins, `min n_bins = 12`, `B_10 min dof_full = 2`). **Note (`R2 §5.5`):** Primary `C_w2` whitening covariance uses measured FUV intensities; both fixed 75th-percentile soft-cap (`U_fix`) and fully recomputed-per-deletion soft-cap (`U_ref`) Wu jackknife limits are tabulated side-by-side below, followed by a strictly response-free whitening check.

### 2.1 Tier 1 (`B_5` Fixed 5-Basis Baseline — Conditional Sensitivity Only)

| Microphysics Model (`B_5`, `F_anti = 0.6`) | `16.73 g` `U_fix` (`U_ref`) | `100 g` `U_fix` | **`200 g` `U_fix` / `U_ref` (`Shift`)** | `500 g` `U_fix` | `200 g` `morrissey07` (approx.) `U_fix` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Closure_I_FZ08_unsupp` | `8.296e-03` (`0.016`) | `1.259e-03` | **`6.2108e-04`** / **`9.0337e-04`** (`+45.45%`) | `2.474e-04` | `6.2330e-04` |
| `Closure_I_FZ08_consBolt` | `4.377` (`4.483`) | `3.755` | **`3.5591`** / **`3.6288`** (`+1.96%`) | `3.328` | `3.6090` |
| `Closure_I_FZ08_consFZ` | `3.407` (`3.454`) | `3.253` | **`3.2017`** / **`3.2020`** (`+0.01%`) | `3.079` | — |
| `Closure_II_FZ08_consBolt` | `1.997e+04` (`2.007e+04`) | `1.343e+04` | **`1.1470e+04`** / **`1.1922e+04`** (`+3.93%`) | `1.020e+04` | — |
| `Closure_II_FZ08_consFZ` | `5461.305` (`5446.086`) | `4853.650` | **`4903.4272`** / **`5018.7863`** (`+2.35%`) | `5035.923` | — |
| `Closure_I_FS22_repaired_c1FZ` | `1.080` (`2.718`) | `0.321` | **`0.2470`** / **`0.2708`** (`+9.63%`) | `0.186` | `0.2498` |
| `Closure_I_FS22_repaired_c1Bolt` | `450.535` (`2.716e+04`) | `20.530` | **`6.1250`** / **`28.0935`** (`+358.67%`) | `4.007` | — |
| `Closure_II_FS22_repaired_c1FZ` | `3.932e+22` (`4.061e+22`) | `2.936e+19` | **`7.9284e+17`** / **`8.8178e+17`** (`+11.22%`) | `6.578e+15` | — |

### 2.2 Tier 2 (`B_10` Augmented 10-Mode Response-Free Foreground-Marginalized Estimator)

| Microphysics Model (`B_10`, `F_anti = 0.6`) | `16.73 g` `U_fix` (`U_ref`) | `100 g` `U_fix` | **`200 g` `U_fix` / `U_ref` (`Shift`)** | `500 g` `U_fix` | `200 g` `morrissey07` (approx.) `U_fix` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Closure_I_FZ08_unsupp` | `0.028` (`0.028`) | `4.498e-03` | **`2.2446e-03`** / **`2.2323e-03`** (`-0.55%`) | `9.048e-04` | `2.2530e-03` |
| `Closure_I_FZ08_consBolt` | `15.804` (`16.048`) | `13.475` | **`13.1336`** / **`13.2538`** (`+0.92%`) | `12.374` | `13.3185` |
| `Closure_I_FZ08_consFZ` | `12.845` (`13.034`) | `12.368` | **`12.1847`** / **`12.3358`** (`+1.24%`) | `11.911` | — |
| `Closure_II_FZ08_consBolt` | `2.388e+05` (`2.380e+05`) | `1.496e+05` | **`1.2677e+05`** / **`1.2560e+05`** (`-0.92%`) | `1.027e+05` | — |
| `Closure_II_FZ08_consFZ` | `4.857e+04` (`4.824e+04`) | `4.967e+04` | **`5.0821e+04`** / **`5.0462e+04`** (`-0.71%`) | `5.329e+04` | — |
| `Closure_I_FS22_repaired_c1FZ` | `4.043` (`4.044`) | `1.137` | **`0.7420`** / **`1.0313`** (`+39.00%`) | `0.515` | `0.7474` |
| `Closure_I_FS22_repaired_c1Bolt` | `5068.691` (`5.731e+04`) | `55.265` | **`30.2289`** / **`33.5257`** (`+10.91%`) | `12.344` | — |
| `Closure_II_FS22_repaired_c1FZ` | `7.451e+22` (`7.885e+23`) | `9.009e+19` | **`3.2710e+18`** / **`1.4113e+19`** (`+331.46%`) | `4.338e+16` | — |

- **Projection Cost (`B_5 -> B_10`) & Strictly Response-Free Whitening Check (`R2 §5.5`):** Marginalizing 5 additional physical foreground modes reduces median per-galaxy Fisher norm by `98.6%` (`VIF = 74.05x`) on `FZ08 200 g` (`U_fix` `3.61x`, `U_ref` `2.47x`) and `98.0%` (`VIF = 50.54x`) on `FS22 200 g`. Replacing measured-FUV whitening (`C_w2`) with strictly response-free radial whitening (`C_rf`, zero `I_FUV`/`e_mu` weights) gives `FZ08 200 g` **`1.5439e-03`** (`B_10`, refit `1.6918e-03`; `B_5` `1.7356e-03`) and `FS22 200 g` **`0.9037`** (`B_10`, refit `0.9192`), confirming that measured-FUV whitening does not artificially create the `FZ08` sensitivity.

---

## 3. Decisive `N_MC = 10,000` Foreground Identifiability & True-Unity Coverage Audit (`R2 §5.3 & §5.4`) `[SYNTHETIC CALIBRATION]`

### 3.1 Prominently Surfaced `off_template_null_dusty_KS` False-Detection Audit (`true f_DM = 0`, `N_MC = 10,000`)

| Benchmark Model (`true f_DM = 0`) | **`B_5` `dusty_KS` FPR (`>3 sigma`)** | **`B_10` `dusty_KS` FPR (`>3 sigma`)** | `B_5` Gauss. FPR (`C_infl` / `C_long`) | `B_10` Gauss. FPR (`C_infl` / `C_long`) | `B_10` Gauss. `U_pub` Cov. (`C_infl` / `C_long`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Closure_I_FZ08_unsupp_16.73g` | **`99.98%`** (`68.84%`) | **`3.98%`** (`0.03%`) | `4.10%` / `3.95%` | `3.90%` / `4.21%` | `95.37%` / `95.66%` |
| `Closure_I_FZ08_unsupp_200g` | **`99.97%`** (`76.81%`) | **`4.40%`** (`0.03%`) | `4.04%` / `3.88%` | `4.69%` / `4.36%` | `95.86%` / `95.71%` |
| `Closure_I_FS22_repaired_c1FZ_200g` | **`94.92%`** (`22.76%`) | **`4.53%`** (`0.06%`) | `4.42%` / `4.83%` | `4.69%` / `4.65%` | `96.17%` / `95.53%` |
| `Closure_I_FZ08_consBolt_200g` | **`76.59%`** (`11.49%`) | **`4.26%`** (`0.10%`) | `4.39%` / `4.99%` | `4.61%` / `4.38%` | `100.00%` / `100.00%` |
| `Closure_I_FZ08_consFZ_200g` | **`62.53%`** (`5.62%`) | **`4.29%`** (`0.06%`) | `4.78%` / `4.46%` | `4.68%` / `4.11%` | `100.00%` / `100.00%` |
| `Closure_II_FZ08_consBolt_200g` | **`98.87%`** (`42.41%`) | **`3.74%`** (`0.00%`) | `4.74%` / `4.36%` | `4.15%` / `3.90%` | `100.00%` / `100.00%` |

### 3.2 Foreground Stress at `true f_DM = 0`, `U_pub`, AND **`true f_DM = 1`** (`N_MC = 10,000`, `B_5` vs `B_10`)

Explicitly separates `Blitz–Rosolowsky` from `Dust_atten_grad` (fixing the R2 dossier swap where `FS22`'s `~78%` dust-gradient coverage was misattributed to `BR06`) and tests BOTH in-basis (`BR06`) and **strictly out-of-basis** (`Dust_atten_grad`, `Unseen_Tilted_KS165`, `Unseen_ShortDust_0p5Rd`, `Unseen_DM_Coupled_SF`) foregrounds directly at **`true f_DM = 1`**:

| Model (`200 g`) & Foreground Stress (`Relation to B_10`) | `B_5` Null FPR (`f_DM=0`) | `B_5` `U_pub` Cov. | **`B_5` Err. Excl. `f_DM=1`** | `B_10` Null FPR (`f_DM=0`) | `B_10` `U_pub` Cov. | **`B_10` Err. Excl. `f_DM=1` (Fixed / Refit)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `FZ08` `BlitzRosolowsky_hydrostatic_frac30pct` (`in_B10_span`) | `11.26%` | `87.93%` | **`11.28%`** | `4.26%` | `95.89%` | **`4.18%`** / `1.75%` |
| `FZ08` `BlitzRosolowsky_hydrostatic_frac60pct` (`in_B10_span`) | `15.70%` | `84.73%` | **`14.96%`** | `4.46%` | `95.73%` | **`4.46%`** / `1.95%` |
| `FZ08` `Dust_atten_grad_frac30pct` (`out_of_basis_I_FUV`) | `7.66%` | `92.09%` | **`7.49%`** | `3.17%` | `96.87%` | **`3.26%`** / `1.21%` |
| `FZ08` `Dust_atten_grad_frac60pct` (`out_of_basis_I_FUV`) | `8.88%` | `91.22%` | **`8.76%`** | `1.93%` | `98.31%` | **`1.80%`** / `0.42%` |
| `FZ08` `Unseen_Tilted_KS165_frac60pct` (`unseen_out_of_basis`) | `5.34%` | `95.03%` | **`5.38%`** | `3.98%` | `95.88%` | **`4.34%`** / `1.85%` |
| `FZ08` `Unseen_ShortDust_0p5Rd_frac60pct` (`unseen_out_of_basis`) | `28.44%` | `71.91%` | **`27.62%`** | `6.10%` | `94.18%` | **`6.41%`** / `3.22%` |
| `FZ08` `Unseen_DM_Coupled_SF_frac60pct` (`unseen_degeneracy_ceiling`) | `1.37%` | `100.00%` | **`1.46%`** | `4.93%` | `94.76%` | **`4.99%`** / `1.83%` |
| `FS22` `BlitzRosolowsky_hydrostatic_frac30pct` (`in_B10_span`) | `14.34%` | `85.55%` | **`14.62%`** | `4.85%` | `95.87%` | **`4.42%`** / `2.52%` |
| `FS22` `BlitzRosolowsky_hydrostatic_frac60pct` (`in_B10_span`) | `23.26%` | `76.98%` | **`23.09%`** | `4.76%` | `96.01%` | **`4.46%`** / `2.54%` |
| `FS22` `Dust_atten_grad_frac30pct` (`out_of_basis_I_FUV`) | `12.21%` | `87.74%` | **`12.11%`** | `4.32%` | `95.86%` | **`4.81%`** / `2.46%` |
| `FS22` `Dust_atten_grad_frac60pct` (`out_of_basis_I_FUV`) | `20.81%` | `79.01%` | **`20.60%`** | `3.55%` | `96.50%` | **`3.99%`** / `1.51%` |
| `FS22` `Unseen_Tilted_KS165_frac60pct` (`unseen_out_of_basis`) | `5.26%` | `95.21%` | **`5.02%`** | `4.10%` | `96.14%` | **`4.31%`** / `2.65%` |
| `FS22` `Unseen_ShortDust_0p5Rd_frac60pct` (`unseen_out_of_basis`) | `27.22%` | `72.49%` | **`27.74%`** | `6.25%` | `94.10%` | **`6.20%`** / `4.34%` |
| `FS22` `Unseen_DM_Coupled_SF_frac60pct` (`unseen_degeneracy_ceiling`) | `28.14%` | `100.00%` | **`27.42%`** | `5.18%` | `95.53%` | **`5.01%`** / `2.86%` |

---

## 4. Complete Dual-Tier (`B_5` vs `B_10`) Gas-Richness Subsets & 14-Variant Systematics `[REAL]`

### 4.1 Strict Gas-Richness & Rotation-Curve Quality Subsets (`box268`, `F_anti = 0.6`, Fixed-Cap / Refit-Cap)

| Subset (`N_gal`) | `B_5` `FZ08 200 g` (`U_fix` / `U_ref`) | **`B_10` `FZ08 200 g` (`U_fix` / `U_ref`)** | `B_5` `FS22 200 g` (`U_fix` / `U_ref`) | **`B_10` `FS22 200 g` (`U_fix` / `U_ref`)** |
| :--- | :---: | :---: | :---: | :---: |
| `All_34_Dwarfs_Baseline` (`34`) | `6.211e-04` / `9.034e-04` | **`2.245e-03`** / `2.232e-03` | `0.247` / `0.271` | **`0.742`** / `1.031` |
| `Strict_Gas_Dominated_fgas_ge_0p50` (`24`) | `7.461e-04` / `2.142e-03` | **`3.539e-03`** / `3.610e-03` | `0.261` / `0.275` | **`1.278`** / `1.330` |
| `High_Gas_MHI_L36_ge_1p0` (`14`) | `3.787e-04` / `7.561e-04` | **`2.884e-03`** / `2.511e-03` | `0.427` / `0.484` | **`1.135`** / `1.130` |
| `Clean_RC_Quality_Q1` (`13`) | `1.577e-03` / `3.612e-03` | **`2.628e-03`** / `2.552e-03` | `0.332` / `0.307` | **`0.904`** / `0.919` |

### 4.2 Complete 14-Variant Astrophysical Systematics (`box268`, `F_anti = 0.6`, Fixed-Cap / Refit-Cap)

| Systematic Variant | `B_5` `FZ08 200 g` | **`B_10` `FZ08 200 g` (`U_fix` / `U_ref`)** | `B_5` `FS22 200 g` | **`B_10` `FS22 200 g` (`U_fix` / `U_ref`)** |
| :--- | :---: | :---: | :---: | :---: |
| `Baseline_fion0p05` | `6.211e-04` | **`2.245e-03`** / `2.232e-03` | `0.247` | **`0.742`** / `1.031` |
| `HI_ScaleHeight_0p5x` | `3.094e-04` | **`1.133e-03`** / `1.128e-03` | `0.250` | **`0.701`** / `0.740` |
| `HI_ScaleHeight_2p0x` | `1.273e-03` | **`4.516e-03`** / `4.489e-03` | `0.283` | **`1.029`** / `1.172` |
| `Inclination_minus5` | `7.399e-04` | **`1.591e-03`** / `1.606e-03` | `0.216` | **`0.657`** / `0.657` |
| `Inclination_plus5` | `5.955e-04` | **`3.732e-03`** / `3.737e-03` | `0.263` | **`0.720`** / `0.732` |
| `Halo_Pure_pISO` | `6.753e-04` | **`2.679e-03`** / `2.720e-03` | `0.387` | **`0.730`** / `0.793` |
| `Halo_Pure_NFW` | `1.731e-04` | **`3.681e-03`** / `3.692e-03` | `0.140` | **`0.725`** / `0.748` |
| `Stellar_ML_0p3` | `6.012e-04` | **`1.348e-03`** / `1.328e-03` | `0.199` | **`0.451`** / `0.559` |
| `Stellar_ML_0p7` | `9.585e-04` | **`3.673e-03`** / `4.935e-03` | `0.380` | **`1.159`** / `1.146` |
| `HI_Rg_minus30pct` | `2.372e-04` | **`6.079e-04`** / `6.226e-04` | `0.179` | **`0.455`** / `0.446` |
| `HI_Rg_plus30pct` | `1.181e-03` | **`5.659e-03`** / `5.770e-03` | `0.375` | **`1.407`** / `1.752` |
| `Combined_fion0p02_Hr2x` | `8.623e-03` | **`0.029`** / `0.029` | `1.376` | **`4.112`** / `4.207` |
| `Ambient_fion_0p01` | `0.017` | **`0.059`** / `0.059` | `2.752` | **`8.224`** / `8.415` |
| `Ambient_fion_0p10` | `1.547e-04` | **`5.665e-04`** / `5.639e-04` | `0.125` | **`0.350`** / `0.370` |

- **Dual-Tier Systematic Envelope Verdict:** Under `B_10`, `Closure_I_FZ08_unsupp (200 g)` spans `[6.079e-04, 5.659e-03]` at fixed `f_ion = 0.05` and `[5.665e-04, 5.893e-02]` across ALL 14 variants (refit max `5.860e-02`; verdict = **`SURVIVES_ALL_14_VARIANTS_BELOW_UNITY_WITH_RESIDUAL_OUTOFBASIS_CAVEAT`**). Under `B_10`, `Closure_I_FS22_repaired_c1FZ (200 g)` spans `[0.350, 8.224]` (refit max `8.415`; verdict = **`MARGINAL_CONDITIONAL_SENSITIVITY_CROSSES_UNITY_UNDER_REFIT_AND_SYSTEMATICS`**).

---

## 5. Galactic-Pole Foreground-Covariance Diagnostic & eROSITA Catalog Hygiene ONLY (`R2 §6`) `[REAL]`

- **`Murthy+ (2010)` High-Latitude Pole Diagnostic (`31,902` total rows; `|b| >= 80 deg, FUV > 0`):** Clean `N_NGP = 343` vs `N_SGP = 374` (medians `329.98` vs `360.715 CU`); unblocked pixel Welch `t = -6.416487` (`p = 2.74845e-10`, exact Gaussian **`6.3123 sigma`**); 12-longitude-sector spatially blocked **`t = -2.8491`, `p = 0.01103`** (`2.5417 sigma`).
- **`Murthy (2025)` Dust-Scattering Boxes:** Full (`N = 1,673`, `tau = 0.12`) `p90-p10 = 161.64 CU` (`min-max 317.15 CU`); Intermediate (`N = 441`, `tau = 0.10`) `p90-p10 = 60.93 CU` (`min-max 105.92 CU`); Restricted (`N = 165`, `tau = 0.10`) `p90-p10 = 30.92 CU` (`min-max 73.51 CU`). **Scope:** Foreground-covariance diagnostic ONLY; explicitly does NOT refute Murthy+ (2026), which uses deeper Murthy (2014) maps and where isotropic halo monopoles cancel identically in I_NGP - I_SGP.
- **`eROSITA-DE DR1` Catalog Hygiene Audit ONLY (`CATALOG_HYGIENE_ONLY_ZERO_DIFFUSE_EXCLUSIONS_CLAIMED`):** `Bulbul+ (2024)`: `12,247` total clusters (`1,805` missing `M500` incl. `13` at `z < 0.02`, `1` Virgo `1e16 M_sun` boundary entry, **`10,441`** clean retained). `Merloni+ (2024)`: **`888`** rows (**`847`** unique `IAUName` sources); Leo T has **`0`** cataloged sources within `3'` (nearest `6.0579'`, expected 3' background diagnostic `10.71` counts). **Zero observational diffuse eROSITA exclusions are claimed.**

---

## 6. Internal Post-Render Self-Check & Raw-Array Negative Control Audit `[AUDIT]`

- **4-Case In-Memory Raw-Array Negative Control Suite:** **`4/4` NEGATIVE CONTROLS CAUGHT (`all_caught = True`)** — mutating raw JSON fields dynamically flipped Mie gate (`True`), Passband gate (`True`), `B_10` foreground restoration gate (`True`), and `FZ08 B_10` 14-variant verdict & rendered prose (`True`).
- **Post-Render Numeric Self-Check (`rel_tol <= 1e-4`), Zero-Hype & Path Audit:** **`11/11`** rendered numbers verified back against disk JSON (`max_rel_err = 1.59e-05`); banned hype hits = **`0`**; hardcoded Windows drive-letter paths = **`0`**.
