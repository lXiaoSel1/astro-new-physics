# Seat N3-3 (Wild-Brain) — Wave-3 First-Principles Standalone Rebuild of External `SPARC x GALEX` Wu-LOO Estimator & Pole Audit

- **Seat:** `N3-3 (Wild-Brain)` (Wave 3 standalone rebuild closing Codex Round-1 items `#10–#17` & `#37`)
- **UTC Timestamp:** `2026-12-31T04:01:16Z` (runtime `57.802 s`, CPU-only `2` threads, `SeedSequence = 2026123103`)
- **Standalone & Immutability Discipline:** Zero imports from `seat-1/2/4/5/6`; reads ONLY 5 SHA-256-verified raw datasets in `data/`; `seat-6/` strictly unread; all prior `wave1_*`, `wave2_*`, `wave2b_*`, `wave2d_*` files preserved untouched.
- **Provenance Discipline:** Generated **100% programmatically** from [wave3_sparc_galex_results.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-3/wave3_sparc_galex_results.json) (strict RFC-8259 JSON, zero transcription drift, zero hardcoded status literals).
- **Results JSON Exact 64-Hex SHA-256:** `6813e158ba9f48ef051f33a0b7500efce13abd2089f7d82c816d7c5e572685cc`
- **Unified Convention (`#10`):** **`F_anti = 0.6`** applied consistently across EVERY model and mass (`f_DM` = total AQN dark matter fraction; `f_DM = 1` corresponds to `60%` anti-AQNs + `40%` quark-AQNs).

---

## 1. Repaired `FS22` Drude/Mie Verification (`#11`) & Raw Dataset Manifest Integrity (`#37`) `[MODEL+REAL]`

- **Repaired Magnetic Denominator Verification (`xi_l - i*zeta*xi_l'`):** Against exact Bohren–Huffman Mie scattering at $m = 15 + 15i, x = 3.0$ ($Q_{\rm BH} = 0.231325$), the repaired denominator yields $Q = 0.231242$ (`rel err = 3.57e-04`), cutting error by **`105.0x`** relative to the sign-flipped denominator (`rel err = 3.75e-02`). At $\omega = 10\,\mathrm{eV}, x = 250$ (`FS22` Drude $\omega_p = 2\,\mathrm{MeV}, \gamma = 475\,\mathrm{eV}$), $Q_{\rm Mie} / Q_{\rm Fresnel} = 1.0049$.
- **Standalone Raw Data Verification:** `5/5` raw `data/` files matched `data/manifest.json` SHA-256 and byte sizes exactly.

| $T$ [eV] | $F_{\rm FZ08}^{\rm unsupp}$ [cgs] | $F_{\rm FZ08}^{\rm Bolt\text{-}cons}$ [cgs] | $F_{\rm FZ08}^{\rm FZ\text{-}cons}$ [cgs] | $F_{\rm FS22}^{\rm rep}$ (`16.73 g`) | $F_{\rm FS22}^{\rm rep}$ (`200 g`) | $F_{\rm FS22}(16.73\,\mathrm{g}) / F_{\rm FZ08}^{\rm unsupp}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.2` | `1931.997` | `2.227` | `2.660` | `9.125e+04` | `8.454e+04` | `47.2x` |
| `1.0` | `1.806e+06` | `5007.046` | `8276.459` | `1.010e+08` | `8.975e+07` | `55.9x` |
| `5.0` | `1.688e+09` | `9.189e+06` | `2.478e+07` | `1.157e+11` | `1.120e+11` | `68.6x` |
| `20.0` | `6.110e+11` | `5.160e+09` | `2.222e+10` | `5.302e+13` | `5.247e+13` | `86.8x` |

---

## 2. Unified `F_anti = 0.6` Full Mass Sweep (`16.73–500 g`) & Full-Refit vs Frozen-Cap Wu LOO (`#10, #11, #14`) `[REAL]`

All bounds below use **Cochran-orthogonal full-model empirical scatter** (`dof = n_g - 6`) and **Full-Refit Wu (1986) 34-fold LOO Jackknife** (re-solving the exact analytic water-filling leverage cap $\alpha_h^{(-g)} \le 0.10$ inside every deletion fold!) across the `34` real SPARC × `Bouquin+ 2018` dwarfs (`1,056` radial bins, baseline $f_{\rm ion} = 0.05, \kappa = 0.5$):

| Microphysics Model (`F_anti = 0.6`) | `16.73 g` Full-Refit `f_DM_95` (Frozen) | `100 g` Full-Refit `f_DM_95` | **`200 g` Full-Refit `f_DM_95` (Frozen)** | `500 g` Full-Refit `f_DM_95` | `200 g` $z_{\rm Wu}$ / `G_eff` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Closure_I_FZ08_unsupp` | `8.300e-03` (`8.835e-03`) | `1.140e-03` | **`5.494e-04`** (`5.865e-04`) | `2.140e-04` | `+0.64` / `10.7` |
| `Closure_I_FZ08_consBolt` | `3.316` (`3.322`) | `2.830` | **`2.676`** (`2.675`) | `2.495` | `+0.81` / `12.6` |
| `Closure_I_FZ08_consFZ` | `2.498` (`2.522`) | `2.370` | **`2.329`** (`2.348`) | `2.263` | `+0.76` / `12.7` |
| `Closure_II_FZ08_consBolt` | `1.396e+04` (`1.334e+04`) | `9277.444` | **`8180.893`** (`8084.533`) | `7869.343` | `-0.85` / `12.1` |
| `Closure_II_FZ08_consFZ` | `3514.956` (`3287.524`) | `3333.771` | **`3443.020`** (`3240.507`) | `3638.171` | `+0.08` / `13.1` |
| `Closure_I_FS22_repaired_c1FZ` | `1.374` (`1.476`) | `0.156` | **`0.117`** (`0.119`) | `0.093` | `+0.43` / `12.6` |
| `Closure_I_FS22_repaired_c1Bolt` | `7365.637` (`4521.867`) | `46.560` | **`24.812`** (`8.671`) | `3.453` | `+0.19` / `10.9` |
| `Closure_II_FS22_repaired_c1FZ` | `2.282e+21` (`1.567e+21`) | `4.241e+18` | **`1.525e+17`** (`6.819e+16`) | `1.802e+15` | `+0.02` / `10.7` |

- **Exact Codex Cross-Check (`#10, #14`):** At `16.73 g`, `Closure_I_FZ08_unsupp` yields frozen-cap `f_DM_95 = 0.008835` (`0.005301` at `F_anti=1`) and full-refit `f_DM_95 = 0.008300` (`0.004980` at `F_anti=1`, ratio `0.9395`); at `200 g`, frozen-cap `0.000586` (`0.000352` at `F_anti=1`) shifts to full-refit **`0.000549`** (`0.000330` at `F_anti=1`, ratio `0.9368`).
- **Key Physics Finding Across the `100–500 g` Target Window (`#11`):** Across the `100–500 g` window targeted by `Sekatchev+ 2025` / `Murthy+ 2026` (`F_anti = 0.6`), external `SPARC x GALEX` dwarfs firmly exclude **two** distinct Closure I regimes: (1) **unsuppressed `FZ08` Closure I** by `880x–4,670x` (`100 g`: `< 1.14e-03`, **`200 g`: `< 5.49e-04`**, `500 g`: `< 2.14e-04`), AND (2) **repaired `FS22` Drude/Mie Closure I (`c1_Q = c1_FZ`)** by `6.4x–10.8x` (`16.73 g`: `1.37` unconstrained $\to$ `100 g`: **`< 0.156`**, **`200 g`: `< 0.117`**, `500 g`: **`< 0.093`**!), because $T_{\rm FS22} \propto M_{\rm AQN}^{1/3}$ rises from `0.62 eV` (`16.73 g`) into `1.61 eV` (`200 g`, boosting GALEX FUV flux `2,255x`). Conversely, **consistent-$S_{\rm pl}$ `FZ08` Closure I** remains above `f_DM = 1` on GALEX FUV across all masses (`200 g`: `Bolt-Cons` `2.68`, `FZ-Cons` `2.33`) because consistent $S_{\rm pl}$ heats AQNs to `24–56 eV`, draining `>99%` of power into EUV (the **FUV–EUV Seesaw**, where Leo T calorimetry dominates); **`FS22` with `c1_Q = c1_Bolt`** (`200 g`: `24.81`) and all **Closure II** models (`> 10^3`) remain unconstrained by GALEX FUV.

---

## 3. Coherent 3-Part Validation Suite (`N_MC = 600`, `3` Independent RNG Streams, Full-Refit Inside Every Draw) (`#12, #13`) `[SYNTHETIC CALIBRATION]`

We strictly separate (a) **null Type-I discovery FPR** $\mathbb{P}_{\theta=0}(\hat{\theta}/s_{\rm Wu} > t_{0.95,33})$ (target `5.0%`), (b) **interior boundary coverage** at the ACTUAL published upper limit $\theta_{\rm test} = \min(U_{\rm pub}, 1.0)$ (target `95.0%`), and (c) **off-template foreground misspecification** strictly outside $\mathrm{span}(B_5)$. Naive clamped null coverage $\mathbb{P}_0(\max(0,\hat{\theta}) + t\,s \ge 0)$ equals `100.0%` identically (verified across all runs) and is NEVER used as a calibration metric.

### 3.1 Null Type-I Size & Interior Boundary Coverage at Actual Published `U_pub` (`N_MC = 600`)

| Model & Mass (`Noise Regime`) | Test $\theta_{\rm bdry}$ (`Cap<=1`?) | **Full-Refit Null 1s FPR (Frozen)** | Full-Refit Null `2s` CI | **Full-Refit Interior Bdry UL Cov. (Frozen)** |
| :--- | :---: | :---: | :---: | :---: |
| `Closure_I_FZ08_unsupp_16.73g` (`C_infl_empirical`) | `8.300e-03` (exact U_pub) | `0/600` (`0.00%`, CP `[0.00%, 0.61%]`) (`3.83%`) | `100.00%` | `597/600` (`99.50%`, CP `[98.55%, 99.90%]`) (`95.17%`) |
| `Closure_I_FZ08_unsupp_16.73g` (`C_longcorr_stress`) | `8.300e-03` (exact U_pub) | `2/600` (`0.33%`, CP `[0.04%, 1.20%]`) (`4.50%`) | `99.83%` | `598/600` (`99.67%`, CP `[98.80%, 99.96%]`) (`95.67%`) |
| `Closure_I_FZ08_unsupp_200g` (`C_infl_empirical`) | `5.494e-04` (exact U_pub) | `6/600` (`1.00%`, CP `[0.37%, 2.16%]`) (`5.33%`) | `99.67%` | `591/600` (`98.50%`, CP `[97.17%, 99.31%]`) (`94.17%`) |
| `Closure_I_FZ08_unsupp_200g` (`C_longcorr_stress`) | `5.494e-04` (exact U_pub) | `4/600` (`0.67%`, CP `[0.18%, 1.70%]`) (`4.00%`) | `99.33%` | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) (`95.83%`) |
| `Closure_I_FS22_repaired_c1FZ_200g` (`C_infl_empirical`) | `0.117` (exact U_pub) | `13/600` (`2.17%`, CP `[1.16%, 3.68%]`) (`4.50%`) | `97.83%` | `577/600` (`96.17%`, CP `[94.30%, 97.55%]`) (`95.00%`) |
| `Closure_I_FS22_repaired_c1FZ_200g` (`C_longcorr_stress`) | `0.117` (exact U_pub) | `19/600` (`3.17%`, CP `[1.92%, 4.90%]`) (`6.33%`) | `97.33%` | `579/600` (`96.50%`, CP `[94.70%, 97.82%]`) (`94.17%`) |
| `Closure_I_FZ08_consBolt_16.73g` (`C_infl_empirical`) | `1.000` (capped 1.0) | `14/600` (`2.33%`, CP `[1.28%, 3.88%]`) (`5.17%`) | `97.67%` | `585/600` (`97.50%`, CP `[95.91%, 98.59%]`) (`96.17%`) |
| `Closure_I_FZ08_consBolt_16.73g` (`C_longcorr_stress`) | `1.000` (capped 1.0) | `26/600` (`4.33%`, CP `[2.85%, 6.29%]`) (`5.17%`) | `96.00%` | `587/600` (`97.83%`, CP `[96.32%, 98.84%]`) (`96.83%`) |
| `Closure_I_FZ08_consBolt_200g` (`C_infl_empirical`) | `1.000` (capped 1.0) | `17/600` (`2.83%`, CP `[1.66%, 4.50%]`) (`4.00%`) | `98.50%` | `578/600` (`96.33%`, CP `[94.50%, 97.69%]`) (`95.50%`) |
| `Closure_I_FZ08_consBolt_200g` (`C_longcorr_stress`) | `1.000` (capped 1.0) | `23/600` (`3.83%`, CP `[2.45%, 5.70%]`) (`5.17%`) | `96.67%` | `577/600` (`96.17%`, CP `[94.30%, 97.55%]`) (`94.50%`) |
| `Closure_I_FZ08_consFZ_200g` (`C_infl_empirical`) | `1.000` (capped 1.0) | `34/600` (`5.67%`, CP `[3.96%, 7.83%]`) (`7.33%`) | `96.17%` | `582/600` (`97.00%`, CP `[95.30%, 98.21%]`) (`95.50%`) |
| `Closure_I_FZ08_consFZ_200g` (`C_longcorr_stress`) | `1.000` (capped 1.0) | `20/600` (`3.33%`, CP `[2.05%, 5.10%]`) (`4.33%`) | `96.50%` | `574/600` (`95.67%`, CP `[93.71%, 97.15%]`) (`94.33%`) |
| `Closure_II_FZ08_consBolt_200g` (`C_infl_empirical`) | `1.000` (capped 1.0) | `16/600` (`2.67%`, CP `[1.53%, 4.29%]`) (`5.00%`) | `97.67%` | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) (`100.00%`) |
| `Closure_II_FZ08_consBolt_200g` (`C_longcorr_stress`) | `1.000` (capped 1.0) | `22/600` (`3.67%`, CP `[2.31%, 5.50%]`) (`5.33%`) | `97.00%` | `600/600` (`100.00%`, CP `[99.39%, 100.00%]`) (`100.00%`) |

- **Exact Finite-Sample Full-Refit vs Frozen-Cap Calibration Physics (`#12, #14`):** Across all `14` null checks, Full-Refit Wu LOO one-sided Type-I FPR spans **`0.00%–5.67%`** (strictly conservative `<= 8%` = `True`, zero false-positive inflation), while Frozen-Cap conditional Wu LOO spans **`3.83%–7.33%`** (centered near nominal `5%`). Across all `6` physically constrained (`U_pub <= 1`) interior-boundary checks evaluated at the ACTUAL published upper limit $\theta_{\rm inj} = U_{\rm pub}$, Full-Refit clamped 95% UL coverage spans **`96.17%–100.00%`** (strictly conservative `>= 92%` = `True`, `2/6` exact CP CIs cover `95.0%`), whereas Frozen-Cap spans **`94.17%–95.83%`** (all in `[92%, 98%]` = `True`, `6/6` CP CIs cover `95.0%`). **Mathematical explanation of full-refit conservatism on `Closure_I_FZ08_unsupp`:** Because `den_g` spans `>4` decades and `k = 9` galaxies saturate $\alpha_{\max} = 0.10$ ($1 - 9\alpha_{\max} = 0.10$), deleting any saturated galaxy inside a LOO refit fold halves the water-filling cap (`c -> 0.5 c`) and amplifies noisy rank-10 galaxy fluctuations across all 9 folds, making full-refit Wu LOO strictly super-covering (`98.5%–100%`) rather than anti-conservative; on smoother-weight models (`Closure_I_FS22_repaired_c1FZ` at `200 g`, `Closure_I_FZ08_consBolt/consFZ`), full-refit coverage sits cleanly near `95%–97%`.

### 3.2 Off-Template Foreground-Only Misspecification Resistance (`#13, #15`, $\theta_{\rm true} = 0$, Outside $\mathrm{span}(B_5)$)

Injecting substantial unmodeled foreground residuals (`0.50 * ||res_w2||` RMS strictly orthogonal to `span(B_5)`) confirms two critical operational boundaries: (1) on **`Closure_I_FZ08_unsupp` (`16.73 g` & `200 g`)**, fake `>3 sigma` discovery rates remain `<= 0.17%` and `95%` upper limits stay `< 0.0015` at `200 g` (robust `>650x` exclusion even under severe misspecification); (2) on flat consistent-$S_{\rm pl}$ templates (`Closure_I_FZ08_consBolt/consFZ`), coherent same-sign dusty-KS leakage can trigger fake `>3 sigma` positive pulls (`~60%`), proving that `SPARC x GALEX` NKOP must be framed strictly as **conservative upper limits** rather than a discovery claim:

| Model & Mass | Off-Template Foreground Model | 1-Sided FPR (`z > t_95`) | Fake $>3\sigma$ Rate | Median `U_pub^fg` / Real `U_pub` | 95th-Pct `U_pub^fg` |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `Closure_I_FZ08_unsupp_16.73g` | `Dusty_Patchy_KS_offB5` | `6/600` (`1.00%`, CP `[0.37%, 2.16%]`) | `0.00%` | `1.77x` | `0.020` |
| `Closure_I_FZ08_unsupp_16.73g` | `Outer_IMF_Break_offB5` | `33/600` (`5.50%`, CP `[3.82%, 7.64%]`) | `0.17%` | `0.87x` | `0.012` |
| `Closure_I_FZ08_unsupp_200g` | `Dusty_Patchy_KS_offB5` | `3/600` (`0.50%`, CP `[0.10%, 1.45%]`) | `0.00%` | `1.97x` | `1.441e-03` |
| `Closure_I_FZ08_unsupp_200g` | `Outer_IMF_Break_offB5` | `58/600` (`9.67%`, CP `[7.42%, 12.32%]`) | `0.17%` | `0.92x` | `8.421e-04` |
| `Closure_I_FS22_repaired_c1FZ_200g` | `Dusty_Patchy_KS_offB5` | `239/600` (`39.83%`, CP `[35.89%, 43.88%]`) | `0.67%` | `2.54x` | `0.402` |
| `Closure_I_FS22_repaired_c1FZ_200g` | `Outer_IMF_Break_offB5` | `14/600` (`2.33%`, CP `[1.28%, 3.88%]`) | `0.00%` | `1.19x` | `0.221` |
| `Closure_I_FZ08_consBolt_16.73g` | `Dusty_Patchy_KS_offB5` | `585/600` (`97.50%`, CP `[95.91%, 98.59%]`) | `57.17%` | `1.66x` | `7.181` |
| `Closure_I_FZ08_consBolt_16.73g` | `Outer_IMF_Break_offB5` | `5/600` (`0.83%`, CP `[0.27%, 1.93%]`) | `0.00%` | `0.80x` | `3.855` |
| `Closure_I_FZ08_consBolt_200g` | `Dusty_Patchy_KS_offB5` | `590/600` (`98.33%`, CP `[96.96%, 99.20%]`) | `60.83%` | `1.67x` | `5.855` |
| `Closure_I_FZ08_consBolt_200g` | `Outer_IMF_Break_offB5` | `9/600` (`1.50%`, CP `[0.69%, 2.83%]`) | `0.17%` | `0.81x` | `3.120` |
| `Closure_I_FZ08_consFZ_200g` | `Dusty_Patchy_KS_offB5` | `577/600` (`96.17%`, CP `[94.30%, 97.55%]`) | `59.83%` | `1.70x` | `5.073` |
| `Closure_I_FZ08_consFZ_200g` | `Outer_IMF_Break_offB5` | `12/600` (`2.00%`, CP `[1.04%, 3.47%]`) | `0.00%` | `0.83x` | `2.830` |
| `Closure_II_FZ08_consBolt_200g` | `Dusty_Patchy_KS_offB5` | `303/600` (`50.50%`, CP `[46.42%, 54.57%]`) | `1.00%` | `3.92x` | `4.194e+04` |
| `Closure_II_FZ08_consBolt_200g` | `Outer_IMF_Break_offB5` | `77/600` (`12.83%`, CP `[10.26%, 15.78%]`) | `0.33%` | `1.76x` | `2.109e+04` |

---

## 4. Explicit Gas-Richness Selection Audit & Astrophysical Systematic Budget (`#15`) `[REAL]`

- **Selection Audit (`34 / 62` matched SPARC × `Bouquin+ 2018` galaxies with `>= 8` bins):** Criterion `(0 < V_flat <= 110 km/s) OR (Hubble type T >= 7), >= 8 radial FUV bins` selects `34` dwarfs with median $f_{\rm gas} = 0.684$, median $M_{\rm HI}/L_{[3.6]} = 0.823\,M_\odot/L_\odot$, median $V_{\rm flat} = 82.20\,\mathrm{km/s}$ (`24/34` have $f_{\rm gas} \ge 0.50$; `14/34` have $M_{\rm HI}/L_{[3.6]} \ge 1.0$; `13/34` have `Q == 1`). Lowest-$f_{\rm gas}$ members retained by the $V_{\rm flat}/T$ rule: `NGC2976` ($f_{\rm gas}=0.12$), `NGC7793` ($f_{\rm gas}=0.245$), `NGC4010` ($f_{\rm gas}=0.305$), `NGC0024` ($f_{\rm gas}=0.316$), `NGC0247` ($f_{\rm gas}=0.388$).

### 4.1 Strict Measured Gas-Richness & Quality Subsets (`F_anti = 0.6`, Full-Refit Wu LOO)

| Subset | `N_gal` | `Cl1_unsupp` (`16.73 g`) | `Cl1_unsupp` (`200 g`) | `Cl1_consBolt` (`200 g`) | `Cl1_consFZ` (`200 g`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `All_34_Dwarfs_Baseline` | `34` | `8.300e-03` | `5.494e-04` | `2.676` | `2.329` |
| `Strict_Gas_Dominated_fgas_ge_0p50` | `24` | `0.020` | `1.439e-03` | `2.605` | `2.221` |
| `High_Gas_MHI_L36_ge_1p0` | `14` | `0.072` | `5.012e-03` | `5.316` | `4.595` |
| `Clean_RC_Quality_Q1` | `13` | `0.035` | `2.205e-03` | `3.269` | `3.229` |

### 4.2 Astrophysical Systematic Propagation (`H_r`, Inclination, Halo, $M/L$, $R_g$, $f_{\rm ion}$; `F_anti = 0.6`)

| Systematic Variant | `Cl1_unsupp` (`16.73 g`) | `Cl1_unsupp` (`200 g`) | `Cl1_consBolt` (`200 g`) | `Cl1_consFZ` (`200 g`) |
| :--- | :---: | :---: | :---: | :---: |
| `Baseline_fion0p05` | `8.300e-03` | `5.494e-04` | `2.676` | `2.329` |
| `HI_ScaleHeight_0p5x` | `3.620e-03` | `2.670e-04` | `3.496` | `3.210` |
| `HI_ScaleHeight_2p0x` | `0.021` | `1.168e-03` | `2.060` | `1.692` |
| `Inclination_minus5` | `8.864e-03` | `5.819e-04` | `2.474` | `2.254` |
| `Inclination_plus5` | `7.945e-03` | `5.318e-04` | `2.940` | `2.640` |
| `Halo_Pure_pISO` | `8.670e-03` | `5.816e-04` | `2.809` | `2.527` |
| `Halo_Pure_NFW` | `1.814e-03` | `1.221e-04` | `1.434` | `1.381` |
| `Stellar_ML_0p3` | `7.111e-03` | `4.705e-04` | `2.352` | `2.066` |
| `Stellar_ML_0p7` | `0.011` | `7.119e-04` | `3.399` | `2.974` |
| `HI_Rg_minus30pct` | `2.498e-03` | `1.648e-04` | `3.070` | `3.031` |
| `HI_Rg_plus30pct` | `0.023` | `1.338e-03` | `2.658` | `2.121` |
| `Ambient_fion_0p01` | `0.433` | `0.017` | `7.367` | `5.573` |
| `Ambient_fion_0p10` | `1.810e-03` | `1.335e-04` | `1.748` | `1.605` |

- **Full Systematic Envelopes (`200 g`, `F_anti = 0.6`):** Fixing $f_{\rm ion} = 0.05$, astrophysical geometry/halo/HI systematics span `[1.22e-04, 1.34e-03]` (`Cl1_unsupp`), `[1.434, 3.496]` (`Cl1_consBolt`), and `[1.381, 3.210]` (`Cl1_consFZ`). Varying ambient warm-ionized fraction $f_{\rm ion} \in [0.01, 0.10]$ expands the full envelope to `[1.22e-04, 1.72e-02]` (`Cl1_unsupp`), `[1.434, 7.367]` (`Cl1_consBolt`), and `[1.381, 5.573]` (`Cl1_consFZ`).

---

## 5. Honest Galactic-Pole Audit (`Murthy+ 2010` & `Murthy 2025`) (`#16, #17`) `[REAL]`

- **Cleaned `Murthy+ 2010` (`|b| >= 80 deg`, `FUV_CU > 0`, `23` non-positive NGP bins removed):**
  - Pixel-level Welch test (`N_ngp = 343` med `329.98 CU`, `N_sgp = 374` med `360.72 CU`, $\Delta = -30.74\,\mathrm{CU}$): **`t = -6.4165`**, `p = 2.7484e-10`, exact Gaussian two-sided equivalent **`6.3123 sigma`**.
  - **12-Longitude-Sector Spatial-Block Diagnostic (`30 deg` bins):** `N_ngp = 12` vs `N_sgp = 12` sector means give **`t = -2.8491`**, **`p = 0.01103`** (`2.5417 sigma`) — demonstrating strong intra-pole spatial covariance that inflates pixel-level significance.
- **`Murthy 2025` NGP Dust-Scattering Grid (Consistent `p90 - p10` AND `min–max` Spreads):**
  - Full physical grid (`a in [0.30, 0.70], g in [0.40, 0.80]`, `N = 1673`): at $\tau = 0.12$, **`p90 - p10 = 161.64 CU`** (`p10/med/p90 = 54.77/110.92/216.41`, `min–max = 317.15 CU`); at $\tau = 0.10$, `p90 - p10 = 135.45 CU` (`min–max = 266.38 CU`).
  - Restricted `Murthy+ 2026` FUV `1-sigma` box (`a in [0.54, 0.71], g in [0.74, 0.83]`, `N = 165`): at $\tau = 0.10$, **`p90 - p10 = 30.92 CU`** (`p10/med/p90 = 52.11/64.23/83.03`, **`min–max = 73.51 CU`**).
- **Honest Interpretive Scope (`#17`):** Foreground & spatial-covariance caution ONLY (NOT a refutation of Murthy+ 2026): (1) pixel-level Welch t = -6.4165 (exact 6.3123 sigma) drops to t = -2.8491 (p = 0.01103, 2.5417 sigma) under 12-longitude-sector spatial blocking due to intra-pole spatial correlation; (2) Murthy+ (2026) analyzes the deeper Murthy (2014) all-sky visit maps rather than Murthy+ (2010); (3) any common isotropic DM halo monopole cancels identically in the hemispherical difference I_NGP - I_SGP.
