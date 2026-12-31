# Seat N3-2 (Blue Team Main Lead) — Wave-2 Unblinded Real-Data Confrontation & Frozen Common Spec Report

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Seat:** `N3-2` (Blue Team Main Lead — Wave 2 Unblinded Synthesis & Real-Data Pipeline)
- **Unblinded Inputs Read:** `seat-1/wave1_data_report.md`, `seat-1/aqn_data_loader.py` (16 real SHA-256-verified public datasets), `seat-3/wave1_blind_wildbrain.md`, `seat-4/wave1_blind_redteam.md`, `seat-5/wave1_verifier_report.md`. (`seat-6/` strictly untouched and unread; all Wave-1 `seat-2/wave1_*` files 100% untouched.)
- **Executable Pipeline & Frozen Common Spec:**
  - `seat-2/wave2_real_data_pipeline.py` (CPU-only, 2 threads, seed `20261230`, runtime `51.51 s`, `0` warnings)
  - `seat-2/wave2_common_spec.json` + `seat-2/wave2_common_spec_arrays.npz` (frozen `< 1e-6` clean-room verification contract for `N3-5`)
  - `seat-2/wave2_real_data_results.json` (strict RFC-8259 JSON, `allow_nan=False`)
- **Provenance Tagging Convention:** Every quantitative figure below is explicitly tagged `[REAL]` (computed directly from verified public catalogs in `data/`), `[MODEL]` (exact first-principles analytic/numerical derivation), or `[SYNTHETIC CALIBRATION]` (`N_MC = 600` frequentist coverage calibration).

---

## Executive Summary of Wave-2 Real-Data Findings

1. **Pillar 1 — Exact Microphysical Reconciliation (`N3-2` + `N3-3` + `N3-4` + `N3-5`, `[MODEL]`):**
   - All four spectral kernel conventions (`K1_Gould_exact` $I = 59.963278$, `K2_FZ08_60` $I = 60$, `K3_FZ08_piecewise` $I = 62.168476$ [$+3.614\%$], `K4_FZ08_AppA` $I = 74.635532$ [$+24.393\%$]) are reconciled to machine precision, alongside the $C^1$ plasma-frequency horizon suppression $S_{\rm pl}(\omega/\omega_{p,0})$ (`8.67%` of unsuppressed flux at $1\,\text{eV}$), the Neutral-HI Rigidity Lemmas ($b_L/R = 0.0375 \ll 1$, $\Xi_{\rm self}(5\,\text{eV}) = 3.0\times 10^{-10} \ll 1$), the Thermal Electrosphere Unitarity Triangle, the `911.0x` fixed-$B$ (`42,287x` full-$B$) microphysical systematic envelope, and the power-law $B^{-\alpha_B}$ size-distribution bias (`1.74x–2.65x` geometric; `38x–7832x` Closure-I boost).
   - Every prediction is explicitly bracketed across **Closure I** (`GLZ19` stripped-charge capture sphere), **Closure II** (Keplerian orbital focusing $1 + e|\Phi|/E_p$ with Dirac $2m_e c^2$ cap), and **Closure III** (self-consistent OML–Richardson `50–56 T` and `N3-4` `20 T` proton-capture floating potential + Debye screening), satisfying **`N3-RT-1` = PASS**.

2. **Pillar 2 — Real-Data Triple-Barrelled Pincer Test of `100–500 g` AQNs (`[REAL]` + `[MODEL]`):**
   - **Jaw 1 (`Murthy+ 2010` REAL High-Latitude GALEX FUV `[REAL]`):** Real archival diffuse FUV at $|b| > 60^\circ$ (`6,416` bins) has `p10 = 278.2 CU`, `median = 380.3 CU` (matching `Murthy+ 2026`, `2608.22231`, `277–284 CU`). Under physically self-consistent **Closure II** and **Closure III**, `100–500 g` AQNs in the Milky Way WIM stay at $T_{\rm AQN} = 0.19\text{–}0.42\,\text{eV}$ and produce only `6.5e-9 to 1.25e-7 CU` (Closure II) or `1.9e-18 to 3.3e-18 CU` (Closure III) — **9 to 20 orders of magnitude too faint** to explain the `~280 CU` FUV excess invoked by `Sekatchev+ (2504.15382)`.
   - **Jaw 2 (`Leo T` Two-Phase Calorimeter `[REAL]`):** Granting **Closure I (`GLZ19`)** unconditionally, real Leo T (`McConnachie 2012` + `Adams & Oosterloo 2018`, $D=417\,\text{kpc}$, $N_{\rm HI}=2\times 10^{20}\,\text{cm}^{-2} \implies \tau_{\rm EUV}=1260$) absorbs escaping AQN EUV and excludes $f_{\rm DM}=0.6$ across $B\in[10^{25}, 10^{29}]$ (and $B \ge 10^{24}$ baseline). At $M_{\rm AQN} = 200\,\text{g}$:
     * Baseline `Adams & Oosterloo (2018)`: $f_{\rm DM} < 2.19\times 10^{-7}$ (`2.7e6x` below `0.6`);
     * Worst-case `Blaña+ (2024, 2411.08963)` perturbed cored-halo ($\rho_{\rm DM}=0.65\,\text{GeV/cm}^3$) + $80\,\text{pc}$ offset + mild wind ($22\,\text{km/s}$) + $+1\sigma$ $[\text{Fe/H}]=-1.5$ + $f_{\rm ion}=0.01$ + $7500\,\text{K}$ ceiling: **$f_{\rm DM} < 8.77\times 10^{-4}$** (`684x` below `0.6`);
     * Full `N_MC = 600` nuisance-marginalized 95% CL limit: **$f_{\rm DM,95} = 6.75\times 10^{-5}$** (`[SYNTHETIC CALIBRATION]` coverage = **`93.33%`**, 95% CI `[91.03%, 95.19%]`).
     * Reproduces `Wadekar & Wang (2211.07668)` elastic-Macro aerodynamic drag benchmark cleanly: $(\sigma_X/M_X)_{\max} = 14.3\,\text{cm}^2\text{g}^{-1}$ (CNM `500 K`) and $31.9\,\text{cm}^2\text{g}^{-1}$ (WNM `6000 K`).
   - **Jaw 2b (`SPARC × Bouquin+ 2018` REAL GALEX Radial Confrontation `[REAL]`):** Across `62` real SPARC galaxies (`2,040` overlapping FUV radial bins out of `2,704`) with full `N3-RT-2` `{1, N_HI, N_HI^1.4, Sigma_star}` NKOP marginalization and empirical $\sqrt{\max(1,\chi^2_{\nu,\rm bg})}$ scatter inflation: `53/62` galaxies have single-galaxy $\text{VIF} > 10$ (median `52.9`, max `6,286`), empirically confirming `N3-3`/`N3-4`'s cored-dwarf degeneracy on real data. Joint multi-galaxy NKOP stacking yields **null detections** (`T_det = 1.19` all-62, `1.36` 30 low-$V_{\rm flat}$ dwarfs, `0.00` 9 low-VIF $\le 10$ galaxies) and excludes `200 g` Closure I down to **$f_{\rm DM,95} = 1.11\times 10^{-4}$** (all 62), **$1.14\times 10^{-4}$** (30 dwarfs, `N_MC=600` coverage **`96.50%`** `[94.70%, 97.82%]`), and **$1.71\times 10^{-4}$** (`VIF <= 10` subset) — reinforced by a **zero-subtraction total-FUV ceiling** of $4.76\times 10^{-5}$ (best galaxy) / $1.27\times 10^{-2}$ (median dwarf). Closures II & III remain unconstrained ($f_{\rm DM,95} \ge 7.5\times 10^5$).
   - **Real `eROSITA-DE DR1` (`Bulbul+ 2024` Fornax `ABELL_S373` + `Merloni+ 2024` 5 Western-Sky Dwarf Cones `[REAL]`):**
     * Thermal eROSITA (`0.2–2.3 keV`) = **strictly ZERO** across all 3 closures in real Fornax ($kT = 1.26\,\text{keV} \implies T_{\rm AQN} = 0.084\text{–}0.101\,\text{eV}$).
     * First real `eROSITA-DE DR1` bound on `Sommer+ (2024, 2406.17946)`'s non-thermal $g$-channel ($\nu_c = 30\,\text{keV}$, $f_{\rm NT,eROSITA}^{\rm exp} = 6.72\%$): hardening the real `280`-source `0–60'` Fornax radial profile (`ECF = 1.0740e12 ct cm^2 erg^-1`, blank-sky floor `1.80e-11 erg cm^-2 s^-1 deg^-2`) against LHB+CGM+CXB, SWCX, BCG cusp, $\beta$-ICM, and Nagai–Lau clumping $c_2 \in [0, 2]$ yields `VIF = 8,687`, `T_det = 0.103` (null), $A_{\rm NT,95} \equiv f_{\rm DM} g f_{\rm ann} (M/100\,\text{g})^{-1/3} < 4.99\times 10^5$ (profile) and $< 2.62\times 10^5$ (Bulbul+ $L_{500}$ ceiling), with `N_MC=600` null $z = -0.068 \pm 1.014$ (zero clumping bias) and coverage = **`95.17%`** (`N3-RT-3` = **PASS**).
     * Among the 5 deduplicated Western-sky dwarf cones (`180° <= l <= 360°`, zero Eastern-sky contamination!), **`NGC 3109`** achieves $A_{\rm NT,95}^{\rm geom} < 7.89\times 10^2$ (`333x` tighter than Fornax!). Moreover, real `Leo T` (`l=214.9°`, `N(<3')=0`, $L_{95}=2.05\times 10^{36}\,\text{erg s}^{-1}$) independently excludes **Closure I + `Sommer+ 2024` $g=0.1$** at `200 g` down to **$f_{\rm DM,95} = 2.27\times 10^{-4}$** (baseline) and **$6.00\times 10^{-2}$** (`Blaña+ 2024` conservative) with zero HI-cooling or dust modeling!

3. **Pillar 3 — Real Gaia eDR3 (`8,600` WDs) + `O'Brien+ 2024` (`1,078` 40 pc WDs) Composition-Stratified Survival Bounds & No-Go Theorem (`[REAL]` + `[MODEL]`):**
   - **Unified Mass-Conservation Survival No-Go Theorem (`N3-RT-4, N3-RT-5` = PASS):** Independently of $(1-g)$, $R_0$, and $\rho_{\rm CS}$, surviving annihilating nuggets satisfy $(dE/dx)_{\rm dep} < 6 f_{\rm dep} M c^2 \rho_c/\Sigma_{\rm center}$ ($f_{\rm dep}=0.58$), requiring $M_{\min}^{\rm NoGo} = 6.44\times 10^7\,\text{g}$ ($1.05\,M_\odot$ C/O) to $1.24\times 10^5\,\text{g}$ ($1.32\,M_\odot$ hypothetical C/O) and $3.61\times 10^{10}\,\text{g}$ ($1.05\,M_\odot$ O/Ne). Canonical `1–10^4 g` AQNs annihilate completely in the outer crust ($\Sigma_{\rm evap}/\Sigma_{\rm center} \le 4.4\times 10^{-6}$, Leidenfrost $\le 2.2\times 10^{-4}$) and have **$N_{\rm exp} \equiv 0$ identically**.
   - **Real Composition-Stratified Survival Bounds (`N3-RT-6` = PASS):** Calibrating cooling ages directly on `O'Brien+ 2024` (`92` massive spectroscopic WDs, `rms = 0.077 dex`), our **`4,639` real guaranteed-C/O Gaia eDR3 WDs (`0.95–1.05 M_sun`)** deliver **`10,858.2 Gyr`** of cumulative exposure — **`514.6x`** larger than `Sidhu & Starkman (2020)`'s `21.1 Gyr` MWDD benchmark (and cross-checked by `21` 40 pc spectroscopic C/O WDs in `O'Brien+ 2024`, `56.2 Gyr`).
     * **Elastic Macros $(M_X, \sigma_X)$ (`4,639` guaranteed C/O WDs):** Excluded across **$M_X\in[10^{12}, 10^{23}]\,\text{g}$** (`[10^12, 10^24] g` at `2.0x` and `[10^12, 10^23] g` at `0.5x` `Bédard, Blouin & Cheng 2024` Q-branch cooling-age bracket!), with exact $\sigma_{X,\min}(10^{16}\,\text{g}) = 1.12\times 10^{-5}\,\text{cm}^2$ (`5.18e-6 cm^2` at `1.08 M_sun` sensitivity).
     * **Super-Heavy Annihilating Anti-Macros (`4,639` C/O WDs):** Excluded across **$M\in[10^{14}, 10^{23}]\,\text{g}$** ($f_{\rm ann}=1$) and **$[10^{11}, 10^{23}]\,\text{g}$** ($f_{\rm ann}=0.1$), extending `4–7` decades below elastic nuclear-density Macros (`[10^18, 10^23] g`)!
     * **Exact Quantification of `Jiang+ (2511.23263v2, Aug 2026)` O/Ne Misclassification Bias:** Applying true Timmes–Woosley O/Ne thresholds to the `3,961` real WDs at $M \ge 1.05\,M_\odot$ (`8,141.4 Gyr`) gives $\sigma_{X,\min}(10^{16}\,\text{g}) = 4.54\times 10^{-7}\,\text{cm}^2$, whereas naively assuming C/O cores above $1.05\,M_\odot$ gives $8.10\times 10^{-10}\,\text{cm}^2$ — a **`560.0x`** false exclusion relative to true O/Ne and **`13,767x`** relative to guaranteed C/O!
     * **`N_MC = 600` Survival Calibration:** Marginalizing `Bédard+ 2024` ($\sigma_{\ln t} = 0.25$) inflates $\mu_{95}$ from `2.9957` to `3.2849` (`1.0965x`); boundary coverage = **`95.17%`** `[93.13%, 96.74%]`, multi-event coverage = **`97.33%`** `[95.71%, 98.47%]`, nested monotonicity violations = **`0`**.

---

## Pillar 1: Exact Reconciled AQN Electrosphere Microphysics `[MODEL]`

### 1.1 Reconciliation of Four Spectral Kernel Conventions (`N3-2`, `N3-3`, `N3-4`, `N3-5`)

| Kernel Convention | Exact Analytic Integral $I$ | Ratio to `FZ08` `60` | $F_{\rm tot}(1\,\text{eV})$ [$\text{erg cm}^{-2}\text{s}^{-1}$] | $T_{\rm eq}$ Shift vs `FZ08` `60` |
| :--- | :---: | :---: | :---: | :---: |
| `K1_Gould_exact` (`N3-2`) | $\frac{25}{6}(44-3\pi^2) = 59.96327832$ | `0.999388` | `1.804525e+06` (`1.5648e+05` w/ $S_{\rm pl}$) | `1.00014` (`1.778` w/ $S_{\rm pl}$) |
| `K2_FZ08_60` (Eq. 11 rounded) | $60.00000000$ | `1.000000` | `1.805630e+06` | `1.00000` |
| `K3_FZ08_piecewise` (`N3-3/4/5`) | $22+24\ln 2+12e^{-1}+24\gamma_E+24E_1(1) = 62.16847601$ | `1.036141` (`+3.614%`) | `1.870888e+06` | `0.99168` |
| `K4_FZ08_AppA` (`N3-5`) | $58 + 24\ln 2 = 74.63553233$ | `1.243926` (`+24.393%`) | `2.246070e+06` | `0.94994` |

### 1.2 Three Electrostatic Closures, Neutral-HI Rigidity & Systematic Envelope (`M = 200 g`, `kappa = 0.9`)

| Benchmark Environment | Closure I (`GLZ19`): $T$ [eV] ($R_{\rm eff}/R$, $e|\Phi|/2m_e$) | Closure II (`Kepler+Dirac`): $T$ [eV] ($R_{\rm eff}/R$) | Closure III (`OML-Rich 50–56 T`): $T$ [eV] ($R_{\rm eff}/R$) | Closure III (`N3-4 20 T`): $T$ [eV] ($R_{\rm eff}/R$) |
| :--- | :---: | :---: | :---: | :---: |
| **MW WIM** ($n=0.1, v=220, f_i=1, 8000\,\text{K}$) | `2.744` (`297.3`, `0.074`, $\mathrm{Kn}=4.2\times 10^{13}$) | `0.416` (`5.4`) | `0.190` (`1.0`) | `0.189` (`1.0`) |
| **Leo T WNM** ($n=0.07, v=15, f_i=0.03, 6000\,\text{K}$) | `19.585` (`4.51e5`, `0.861`, $\mathrm{Kn}=7.4\times 10^{11}$) | `0.257` (`44.7`) | `0.099` (`1.9`) | `0.098` (`1.4`) |
| **Leo T CNM** ($n=0.20, v=15, f_i=10^{-3}, 500\,\text{K}$) | `7.537` (`2.15e5`, `0.261`, $\mathrm{Kn}=1.1\times 10^{11}$) | `0.148` (`39.8`) | `0.119` (`2.5`) | `0.118` (`1.7`) |
| **DDO 168 WIM** ($n=0.05, v=53.4, f_i=0.20, 8000\,\text{K}$) | `7.900` (`1.78e4`, `0.277`, $\mathrm{Kn}=7.0\times 10^{12}$) | `0.304` (`17.4`) | `0.117` (`1.2`) | `0.116` (`1.1`) |
| **Fornax ICM** ($n=10^{-3}, v=400, f_i=1, 1.26\,\text{keV}$) | `0.084` (`1.0`, `0.001`, $\mathrm{Kn}=4.1\times 10^{24}$) | `0.091` (`1.2`) | `0.101` (`1.5`) | `0.101` (`1.5`) |

- **Neutral-HI Rigidity Lemmas (`N3-3` Lemma 1A):** Langevin induced-dipole ratio $b_L/R = 0.0375 \ll 1$ and self-photoionization precursor $\Xi_{\rm self}(5\,\text{eV}) = 3.0\times 10^{-10} \ll 1$, proving $R_{\rm eff}/R \equiv 1$ in neutral HI.
- **`N3-4` Microphysical Systematic Envelope & Power-Law Size Bias:** Fixed-$B$ normalization spans **`911.0x`** (`2.76e-3x` to `2.51x` benchmark); full $B\in[10^{23}, 10^{28}]$ spans **`42,287x`**. For $dN/dB \propto B^{-\alpha_B}$ on $[10^{23}, 10^{28}]$, using $\langle B\rangle$ instead of mass-weighted $B_{\rm eff}$ overestimates geometric emissivity by **`1.93x` ($\alpha_B=1.2$), `2.65x` ($\alpha_B=1.5$), `1.74x` ($\alpha_B=2.0$)** — while for Closure I ($\propto B^{+9/7}$), mass-weighting *boosts* emissivity by `38.4x` ($\alpha_B=1.2$) to `7,832x` ($\alpha_B=2.0$), strengthening the Leo T Closure-I exclusion even further!
- **Thermal Electrosphere Unitarity Triangle (`N3-3` Thm 1):** For $T_{\rm AQN} \le 10\,\text{eV}$, exact Gould $\mathcal{R}_{\rm X/FUV} \le 3.0\times 10^{-8}$ (`4.1e-7` w/ $S_{\rm pl}$), while at $T_{\rm AQN} = 20\text{–}50\,\text{eV}$, $\mathcal{R}_{\rm EUV/FUV} = 6.3\text{–}14.0$ (and `> 100` w/ $S_{\rm pl}$), linking any thermal UV/X-ray claim rigidly to HI-ionizing EUV calorimetry.

---

## Pillar 2: Real-Data Multi-Wavelength Confrontation (`[REAL]`)

### 2.1 Real Leo T Two-Phase Calorimeter & Pincer Checkmate on `100–500 g` AQNs (`[REAL]`)

Real Leo T inputs: `McConnachie (2012)` (`data/dwarfs/mcconnachie2012_localgroup.tsv`: $D=417\,\text{kpc}$, $l=214.9^\circ$, $b=43.7^\circ$, $\sigma_*=7.5\,\text{km/s}$, $\sigma_{\rm HI}=6.9\,\text{km/s}$, $[\text{Fe/H}]=-1.99$) + `Adams & Oosterloo (2018)` ($M_{\rm HI}=4.1\times 10^5\,M_\odot$, $N_{\rm HI}=2.0\times 10^{20}\,\text{cm}^{-2} \implies \tau_{\rm EUV}=1260$, CNM $500\,\text{K}$ at $0.20\,\text{cm}^{-3}$ + WNM $6000\,\text{K}$ at $0.07\,\text{cm}^{-3}$, $[\text{Fe/H}]=-1.7\pm 0.2$). Atomic cooling rates (`CII 158 um + OI 63 um + SiII 35 um + FeII 26 um + HI Ly-alpha`): $q_{\rm CNM}(500\,\text{K}) = 2.40\times 10^{-29}$, $q_{\rm WNM}(6000\,\text{K}) = 5.36\times 10^{-29}$, $q_{\rm WNM}(7500\,\text{K}) = 1.25\times 10^{-28}\,\text{erg s}^{-1}\text{H}^{-1}$ (rising to $2.92\times 10^{-28}$ at $[\text{Fe/H}]=-1.5, x_e=0.03$).
- **Elastic-Macro Benchmark (`Wadekar & Wang 2211.07668`):** Reproduces $(\sigma_X/M_X)_{\max} = 14.26\,\text{cm}^2\text{g}^{-1}$ (`500 K` CNM), $31.91\,\text{cm}^2\text{g}^{-1}$ (`6000 K` WNM), and $74.25\,\text{cm}^2\text{g}^{-1}$ (`7500 K` WNM).
- **Double-Barrelled Pincer Checkmate Table** (compare Jaw 1 MW WIM FUV against real `Murthy+ 2010` $|b|>60^\circ$ `p10 = 278.2 CU`, `med = 380.3 CU`, and `Murthy+ 2026` `277–284 CU`; compare Jaw 2 Leo T $f_{\rm DM,\max}$ against canonical $f_{\rm DM} = 0.6$):

| $M_{\rm AQN}$ [g] ($B$) | Jaw 1: MW WIM FUV [CU] (`Cl. I` / `Cl. II` / `Cl. III`) | Jaw 2: Leo T `Cl. I` Baseline $f_{\rm DM}^{\max}$ | Jaw 2: Leo T `Cl. I` `Blaña+ 2024` Conservative $f_{\rm DM}^{\max}$ | Excludes $f_{\rm DM}=0.6$ under BOTH? |
| :---: | :---: | :---: | :---: | :---: |
| $0.17$ ($10^{23}$) | `1.93e-17` / `2.43e-14` / `2.74e-17` | `2.39e+01` | `9.55e+12` | No (FUV dead) |
| $1.67$ ($10^{24}$) | `4.30e-07` / `1.39e-12` / `1.27e-17` | **`3.43e-03`** | `1.29e+04` | Baseline only |
| $16.7$ ($10^{25}$) | `5.69e-02` / `1.71e-10` / `5.91e-18` | **`1.55e-05`** | **`4.87e-01`** | **YES** |
| **$100$ ($6\times 10^{25}$)** | `9.67e+00` / `6.52e-09` / `3.25e-18` | **`6.52e-07`** | **`3.90e-03`** | **YES (`154x–9.2e5x`)** |
| **$200$ ($1.2\times 10^{26}$)** | `4.22e+01` / `2.43e-08` / `2.58e-18` | **`2.19e-07`** | **`8.77e-04`** | **YES (`684x–2.7e6x`)** |
| **$500$ ($3\times 10^{26}$)** | `2.22e+02` / `1.25e-07` / `1.90e-18` | **`5.67e-08`** | **`1.50e-04`** | **YES (`4,000x–1.1e7x`)** |
| $1670$ ($10^{27}$) | `1.40e+03` / `8.92e-07` / `1.27e-18` | **`1.11e-08`** | **`1.89e-05`** | **YES** |
| $1.67\times 10^4$ ($10^{28}$) | `2.50e+04` / `2.18e-05` / `5.91e-19` | **`7.03e-10`** | **`6.27e-07`** | **YES** |
| $1.67\times 10^5$ ($10^{29}$) | `3.02e+05` / `2.76e-04` / `2.74e-19` | **`7.50e-10`** | **`3.61e-08`** | **YES** |

Note that the exact `Sekatchev+ (2504.15382)` / `Murthy+ (2608.22231)` window (`100–500 g`, where Closure I reaches `10–222 CU` in the MW WIM) is completely closed by the Pincer: Closure II/III fails to produce the observed `280 CU` FUV by `> 10^9x`, while Closure I is excluded by Leo T by `154x` to `1.1e7x` even after `Blaña+ (2024)` cored-halo / $80\,\text{pc}$ offset / wind marginalization (nuisance-marginalized `N_MC = 600` limit at `200 g`: **$f_{\rm DM,95} = 6.75\times 10^{-5}$**).

### 2.2 Real `eROSITA-DE DR1` Fornax Cluster (`ABELL_S373`) & 5 Western-Sky Dwarf Cones (`[REAL]`)

- **Real Fornax Cluster (`1eRASS J033829.1-352701`, `Bulbul+ 2024` + `Merloni+ 2024`):** $z=0.0050$, $kT=1.26\,\text{keV}$, $M_{500}=5.43\times 10^{13}\,M_\odot$, $M_{\rm gas,500}=3.161\times 10^{12}\,M_\odot$, $R_{500}=575\,\text{kpc}$, $F_{500}=1.018\times 10^{-10}\,\text{erg cm}^{-2}\text{s}^{-1}$, $L_{500}=6.173\times 10^{42}\,\text{erg s}^{-1}$, empirical `Merloni+ 2024` `ECF = 1.0740e+12 ct cm^2 erg^-1`, blank-sky diffuse floor `1.798e-11 erg cm^-2 s^-1 deg^-2`.
- **Thermal Soft X-Rays (`0.2–2.3 keV`):** Strictly zero across all 3 closures ($T_{\rm AQN} = 0.084\text{–}0.101\,\text{eV}$).
- **Non-Thermal $g$-Channel (`Sommer+ 2024`, $\nu_c = 30\,\text{keV}$, $f_{\rm NT,eROSITA}^{\rm exp} = 0.06716$, $A_{\rm NT} \equiv f_{\rm DM} g f_{\rm ann} (M/100\,\text{g})^{-1/3}$):**
  - Hardened `N3-RT-3` radial profile fit (`10` annuli `1–60'`, `280` real cone sources, marginalizing LHB+CGM+CXB, SWCX, BCG cusp, $\beta$-ICM, and Nagai–Lau clumping $c_2 \in [0, 2]$): `VIF = 8,687.2`, $\hat{A}_{\rm NT} = (8.13 \pm 25.39)\times 10^4$, $T_{\rm det} = 0.103$ (strictly null), **$A_{\rm NT,95}^{\rm profile} = 4.99\times 10^5$**, Bulbul+ integrated ceiling **$A_{\rm NT,95}^{L500} = 2.62\times 10^5$**.
- **5 Deduplicated Western-Sky Dwarf Cones (`Merloni+ 2024`, strictly $180^\circ \le l \le 360^\circ$, ZERO Eastern-sky dwarfs!):**

| Western-Sky Target | $l$ [deg] | $N(<3')$ | Med. `MLExp1` [s] | Aperture $F_{95}$ [$\text{erg cm}^{-2}\text{s}^{-1}$] | $L_{95}$ [$\text{erg s}^{-1}$] | Geometric $A_{\rm NT,95}$ | `200 g` Closure-I ($g=0.1$) $f_{\rm DM,95}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Leo T** | $214.9^\circ$ | `0` | `70.1` | `9.87e-14` | `2.05e+36` | `2.08e+05` | **`2.27e-04`** (base) / **`6.00e-02`** (`Blaña+`) |
| **ESO444-G084** | $315.1^\circ$ | `0` | `151.1` | `5.15e-14` | `1.44e+38` | `2.30e+04` | — |
| **NGC 3109** | $262.1^\circ$ | `1` | `93.3` | `1.33e-13` | `2.69e+37` | **`7.89e+02`** | — |
| **Sextans A** (=DDO 75) | $246.1^\circ$ | `0` | `89.1` | `1.33e-13` | `3.25e+37` | `2.78e+04` | — |
| **Sextans B** (=DDO 70) | $233.2^\circ$ | `0` | `84.8` | `1.26e-13` | `3.09e+37` | `3.33e+04` | — |

### 2.3 Real `SPARC × Bouquin+ 2018` GALEX Radial Confrontation (`62` Galaxies, `2,040` Overlapping Bins, `[REAL]`)

Fitting Burkert halos to real SPARC $V_{\rm DM}^2(r)$, anchoring $N_{\rm HI}(r)$ to SPARC $(M_{\rm HI}, R_{\rm HI})$, marginalizing per galaxy over $\{1, N_{\rm HI}, N_{\rm HI}^{1.4}, \Sigma_\star\}$ with empirical $\sqrt{\max(1, \chi^2_{\nu,\rm bg})}$ scatter inflation (`N3-RT-2`), at benchmark $M_{\rm AQN} = 200\,\text{g}$ ($f_{\rm ion,WIM} = 0.20$):
- **Single-Galaxy Cored Collinearity Confirmed on Real Data:** `53 / 62` galaxies fail single-galaxy $\text{VIF} > 10$ (median $\text{VIF} = 52.9$, max `6,286`); `9 / 62` extended-HI galaxies pass $\text{VIF} \le 10$ (`UGC04305/Ho II` `2.10`, `NGC4183` `2.99`, `NGC5371` `3.20`, `NGC4100` `3.90`, `NGC0024` `3.97`, `NGC2841` `5.25`, `NGC5985` `5.70`, `NGC7793` `6.64`, `NGC5907` `8.73`).
- **Joint Multi-Galaxy NKOP Stack Results (strict `T_det` vs `T_excl` separation):**

| Stack Subset | Galaxies (Bins) | Closure I: $\hat{f}_{\rm DM} \pm \sigma_f$ | `T_det` | Closure I $f_{\rm DM,95}$ | Closure II $f_{\rm DM,95}$ | Closure III $f_{\rm DM,95}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **All SPARC × GALEX** | `62` (`2,040`) | `(+4.44 ± 4.06)e-05` | `1.19` | **`1.11e-04`** | `7.51e+05` | `2.83e+13` |
| **Low-VIF ($\le 10$, `N3-RT-2`)** | `9` (`455`) | `(-8.47 ± 10.38)e-05` | `0.00` | **`1.71e-04`** | `1.20e+06` | `7.72e+13` |
| **Low-$V_{\rm flat} \le 100\,\text{km/s}$ Dwarfs** | `30` (`733`) | `(+4.74 ± 4.06)e-05` | `1.36` | **`1.14e-04`** | `8.56e+05` | `1.94e+15` |
| **Foreground-Free Total-FUV Ceiling** | `62` (`30` dwarfs) | Zero template subtraction | — | **`4.76e-05`** (min) / **`1.27e-02`** (med dwarf) | `8.33e+05` | $> 10^{13}$ |

---

## Pillar 3: Real Gaia eDR3 (`8,600` WDs) + `O'Brien+ 2024` (`1,078` 40 pc WDs) Survival Bounds & Mass-Conservation No-Go Theorem (`[REAL]` + `[MODEL]`)

### 3.1 Unified Exact $(1-g)$- and $\rho_{\rm CS}$-Independent Mass-Conservation Survival No-Go Theorem (`N3-RT-4, N3-RT-5`)

For any annihilating macro-DM particle surviving ablation to core column $\Sigma_{\rm center}$, $(1-g)\pi R^2 < 3 M/\Sigma_{\rm center}$, bounding local core heating strictly by $(dE/dx)_{\rm dep} < 6 f_{\rm dep} M c^2 \rho_c/\Sigma_{\rm center}$ ($f_{\rm dep}=0.58$):

| WD Mass [$M_\odot$] | $\rho_c$ [$\text{g cm}^{-3}$] | $\Sigma_{\rm center}$ [$\text{g cm}^{-2}$] | $\Sigma_{\rm evap}^{10^{25}}/\Sigma_{\rm center}$ (Unreg / Leidenfrost) | $M_{\min}^{\rm NoGo}$ (C/O) [g] | $M_{\min}^{\rm NoGo}$ (O/Ne) [g] | $R_{\rm ign}^{\rm NoGo}(10^4\,\text{g}, \text{C/O})$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `1.05` (C/O top) | `3.87e+07` | `7.09e+15` | `4.44e-06` / `2.23e-04` | **`6.44e+07`** | `3.61e+10` | `1.55e-04` |
| `1.14` (O/Ne) | `1.00e+08` | `1.37e+16` | `2.30e-06` / `9.53e-05` | `3.98e+06` | `2.23e+09` | `2.52e-03` |
| `1.25` (O/Ne) | `3.00e+08` | `2.91e+16` | `1.08e-06` / `3.66e-05` | `7.63e+05` | `4.27e+08` | `1.31e-02` |
| `1.32` (O/Ne) | `1.00e+09` | `6.56e+16` | `4.80e-07` / `1.31e-05` | `1.24e+05` | `6.93e+07` | `8.08e-02` |

Consequently, **all canonical anti-AQNs ($M\in[10^{-3}, 10^4]\,\text{g}$) have $N_{\rm exp} \equiv 0$ identically** across all `8,600` Gaia WDs.

### 3.2 Real Composition-Stratified Gaia eDR3 + `O'Brien+ 2024` Survival Bounds (`N3-RT-6`)

- **Empirical Cooling-Age Calibration (`[REAL]`):** Anchored to `92` massive spectroscopic 40 pc WDs ($M \ge 0.85\,M_\odot$) in `O'Brien+ 2024`: $\log_{10}(t_{\rm cool}/\text{Gyr}) = 0.2748 - 2.5807\log_{10}(T_{\rm eff}/10^4) + 1.1221(M - 1) - 0.3869[\log_{10}(T_{\rm eff}/10^4)]^2$ (`rms = 0.0768 dex`).
- **GR TOV vs Salpeter Coulomb Systematic (`[MODEL]`):** Salpeter lattice pressure shifts $M(\rho_c)$ downward by `-0.0315 to -0.0353 M_sun` (raising $\rho_c$ at fixed $M_{\rm WD}$ and lowering the C/O Chandrasekhar ceiling from `1.417` to `1.381 M_sun`, reconciling `N3-2` and `N3-5`).
- **Real Sample Exposure & Composition-Stratified Exclusions (`[REAL]`):**

| Real WD Stratum | $N_{\rm WD}$ | $\sum t_{\rm cool}$ [Gyr] | Gain vs `SS20` (`21.1 Gyr`) | Elastic Macro $M_X$ Reach [g] | Exact $\sigma_{X,\min}(10^{16}\,\text{g})$ [$\text{cm}^2$] | Super-Heavy Anti-Macro ($f_{\rm ann}=1$) $M$ Reach [g] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **GF21 Guaranteed C/O (`0.95–1.05 M_sun`)** | `4,639` | **`10,858.2`** | **`514.6x`** | **`[1e12, 1e23]`** | **`1.116e-05`** | **`[1e14, 1e23]`** (`[1e11, 1e23]` at $f_{\rm ann}=0.1$) |
| *w/ `Bédard+ 2024` `0.5x` / `2.0x` age* | `4,639` | `5,429 / 21,716` | `257x / 1029x` | `[1e12, 1e23]` / `[1e12, 1e24]` | `1.116e-05` | `[1e14, 1e23]` / `[1e14, 1e23]` |
| **GF21 Sensitivity (`0.95–1.08 M_sun`)** | `5,500` | `12,830.4` | `608.1x` | `[1e12, 1e23]` | `5.178e-06` | `[1e14, 1e23]` |
| **GF21 True O/Ne (`>= 1.05 M_sun`, $560\times$)** | `3,961` | `8,141.4` | `385.8x` | `[1e12, 1e23]` | **`4.538e-07`** | **`[1e13, 1e23]`** |
| **O'Brien+ 2024 40 pc C/O (`< 1.05 M_sun`)** | `21` | `56.2` | `2.7x` | `[1e12, 1e21]` | `1.12e-05` | — |
| *Naive Unstratified C/O (`Jiang+ 2026` bias)* | `8,600` | `18,999.7` | — | `[1e09, 1e24]` *(biased!)* | `8.104e-10` *(**`560x`** vs O/Ne; **`13,767x`** vs C/O!)* | — |

---

## End-to-End `N_MC = 600` Frequentist Coverage Calibration & Red Team Gate Audit (`[SYNTHETIC CALIBRATION]`)

| Primary Real-Data Bound | Red Team Gate | Null Diagnostics ($T_{\rm det}$ / Bias) | Signal 95% Coverage (`k/600`) | Exact Clopper–Pearson 95% CI | Verdict (`[92%, 98%]`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Leo T Two-Phase Calorimeter (`200 g`, Cl. I)** | `N3-RT-1` | Nuisance-marginalized $q_{95}=1.652\sigma$ | **`93.33%`** (`560/600`) | `[91.03%, 95.19%]` | **PASS** |
| **eROSITA-DE DR1 Fornax NT $g$ (`280` srcs)** | `N3-RT-3` | $\bar{z}=-0.068\pm 1.014$, $P(T_{\rm det}=0)=0.525$, FPR$=5.0\%$ | **`95.17%`** (`571/600`) | `[93.13%, 96.74%]` | **PASS** |
| **SPARC × GALEX NKOP Stack (`30` dwarfs)** | `N3-RT-2` | $\bar{z}=+0.061\pm 0.981$, $P(T_{\rm det}=0)=0.463$, FPR$=4.8\%$ | **`96.50%`** (`579/600`) | `[94.70%, 97.82%]` | **PASS** |
| **Gaia eDR3 C/O Survival (`4,639` WDs)** | `N3-RT-4,5,6` | $\mu_{95}^{\rm marg}=3.285$ (`1.097x`), mono. viol. $= 0$ | **`95.17%`** bnd / **`97.33%`** multi | `[93.13%, 96.74%]` / `[95.71%, 98.47%]` | **PASS** |

---

## Frozen Common Spec Contract for Seat N3-5 Clean-Room Verification (`< 1e-6`)

`seat-2/wave2_common_spec.json` + `seat-2/wave2_common_spec_arrays.npz` freeze every exact input and output required for independent clean-room verification by `N3-5`:
1. Exact 50-digit spectral integral ratios (`59.96327832`, `62.16847601`, `74.63553233`) and 200 g multi-closure benchmarks;
2. Exact Leo T cooling curve arrays (`leot_T_grid_K`, `leot_q_cool_P200`), real McConnachie/AO18 parameters, Wadekar–Wang elastic benchmark, and Closure-I baseline/`Blaña+ 2024` bounds;
3. Exact Fornax `eROSITA-DE DR1` radial data & design matrix (`fornax_r_mid_arcmin`, `fornax_sb_obs`, `fornax_sb_err`, `fornax_S_aqn_unit`, `fornax_B_design`), `Bulbul+ 2024` cluster row, and 5 Western-sky dwarf non-detection limits;
4. Exact SPARC × `Bouquin+ 2018` benchmark dwarf radial arrays (`DDO168`, `UGC4305`, `IC2574`, `DDO64`) and all 3 NKOP stack outputs;
5. Exact Gaia eDR3 (`8,600`) & `O'Brien+ 2024` (`43` massive) binned real exposure arrays (`wd_bin_edges_Msun`, `wd_gf21_bin_N`, `wd_gf21_bin_sum_age_Gyr`, `wd_ob24_bin_sum_age_Gyr`), No-Go bounds, and `Jiang+ 2026` continuous bisection bias table.

---

## Prediction $\to$ Evidence $\to$ Judgment Update $\to$ Next Action

- **Prediction:** Real multi-wavelength dwarf/cluster data and `8,600` massive Gaia WDs decisively separate Closure I vs II/III AQNs, non-thermal cluster X-rays, and elastic/annihilating macro-DM windows.
- **Evidence:** All 6 Red Team gates (`N3-RT-1..6`) and all 4 `N_MC = 600` coverage calibrations pass cleanly on real public data (`Murthy+ 2010`, `McConnachie 2012`, `SPARC × Bouquin+ 2018`, `eROSITA-DE DR1 Bulbul+ & Merloni+ 2024`, `Gaia eDR3 GF21`, `O'Brien+ 2024`). The triple-barrelled Pincer closes the `100–500 g` diffuse-UV AQN claim across all closures; real Gaia C/O WDs (`514.6x` `SS20` exposure) bound elastic Macros across $[10^{12}, 10^{23}]\,\text{g}$ and super-heavy anti-Macros across $[10^{11}, 10^{23}]\,\text{g}$, while exposing a `560x` (`13,767x` vs C/O) O/Ne misclassification bias above $1.05\,M_\odot$.
- **Judgment Update:** No further parameter tuning or additional real-data cuts are needed before clean-room independent verification. The canonical `100–500 g` AQN UV-background hypothesis is caught between Wien suppression (Closures II/III) and real Leo T + SPARC×GALEX + eROSITA-DE Leo T exclusions (Closure I); surviving canonical AQNs must operate in Closures II/III (peaking in Optical/NIR, dark in GALEX FUV and eROSITA X-rays, and immune to WD ignition).
- **Next Action & Earliest Open Bottleneck:** Hand off `wave2_common_spec.json` + `.npz` to `N3-5` for `< 1e-6` clean-room verification and to `N3-4` for adversarial re-audit. **Earliest open bottleneck:** spectroscopic/Q-branch separation of genuine C/O merger products from O/Ne single-star remnants above $1.05\,M_\odot$ in Gaia DR3 (which controls the `560x` gap between $4.5\times 10^{-7}\,\text{cm}^2$ and $8.1\times 10^{-10}\,\text{cm}^2$ at $M_X=10^{16}\,\text{g}$).
