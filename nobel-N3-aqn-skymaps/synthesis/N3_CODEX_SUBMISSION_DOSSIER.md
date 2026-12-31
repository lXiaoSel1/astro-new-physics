# Multi-Wavelength Astrophysical & White-Dwarf Survival Constraints on Axion Quark Nuggets and Penetrating Macroscopic Dark Matter

**Submission Package:** Unified Technical Dossier for Independent External Referee Audit (Wave-2D Reconciled Build)  
**Programmatic Build UTC:** `2026-12-31T02:17:06Z`  
**Reproducibility & Provenance Policy:** Every numerical entry, confidence interval, verification discrepancy, and SHA-256 checksum in this dossier is rendered programmatically by `synthesis/build_n3_dossier.py` directly from strict RFC-8259 JSON archives on disk (`allow_nan=False`). Superseded preliminary drafts (e.g., `seat-2/wave2_real_data_report.md`, `seat-2/wave2c_*`) are explicitly excluded. All primary datasets are public astronomical catalogs verified via SHA-256 and Windows read-ACL audit (`0` permission errors).

---

## 1. Scope, Core Results, and Explicit Model-Dependence Boundaries

This study conducts a multi-regime astrophysical audit of two classes of macroscopic dark matter — gram-to-kilogram **Axion Quark Nuggets (AQNs, $1\text{--}10^4\,\mathrm{g}$)** and penetrating super-heavy **Macros / anti-Macros ($10^{11}\text{--}10^{23}\,\mathrm{g}$)** — using **`17` real public astronomical datasets** (`20.5842 MB` raw catalogs, `20.5994 MB` including `data/manifest.json`), exact high-precision electrosphere microphysics, general-relativistic white-dwarf (WD) structure, and end-to-end `N_MC = 600` frequentist coverage calibration on the actual production estimators.

### 1.1 Five Verified Findings (Strictly Scoped)
1. **Exact AQN Electrosphere Consistency & `FZ08` vs `FS22` Bracketing (`N3-G1`):** Using 50-digit `mpmath` integration of the exact Gould–Maxon–Corman bremsstrahlung kernel ($I_{\rm gould} = 59.963278319716$, identity error `1.43e-51`), we isolate a **`+3.6141%`** normalization mismatch in the widely used piecewise $H(x)$ approximation of Forbes & Zhitnitsky (2008, `0802.3830v2`; `Glow I–III`) and prove the exact plasma-cutoff density consistency identity $c_{1,\rm rad} = c_{1,\rm plasma}$ (resolving an exact **`31.251776x`** flux discrepancy). Upgrading spectral integration to branch-point-split composite Gauss–Legendre / Gauss–Laguerre quadrature drives normalization error to **`1.64e-14`** and spectral energy conservation to **`9.99e-15`**. Implementing the Wronskian Riccati–Hankel Drude/Mie emissivity model of Flambaum & Samsonov (2022, `2112.07201v2`, $\omega_p = 2\,\mathrm{MeV}, \gamma = 475\,\mathrm{eV}$) shows `47.2x–94.9x` higher emissivity across $T \in [0.2, 50]\,\mathrm{eV}$ (`16.7 g`), cooling AQNs self-consistently to `0.036–0.589 eV` across 6 astrophysical environments (extinguishing thermal GALEX FUV and eROSITA X-rays everywhere) while raising fixed-$\dot{E}_{\rm ann}$ Leo T EUV heating efficiency by **`1.87x`** (`f_EUV = 92.31%` vs `49.45%`).
2. **Annihilating-AQN Leo T 2D Calorimetry & the Multi-Galaxy FUV–EUV Seesaw (`GAP-1`):** Extending the elastic hard-sphere framework of Wadekar & Wang (2023, `2211.07668v2`) to annihilating AQNs in the metal-poor dwarf Leo T across the full 2D $(M_{\rm AQN}, f_{\rm ion}, S_{\rm pl})$ phase space — incorporating Asplund et al. (2009) atomic cooling and the cored-halo / wind perturbation systematics of Blaña et al. (2024, `2411.08963v1`) — yields an actual-estimator `N_MC = 600` calibrated bound of $f_{\rm DM}^{95\%} = \mathbf{9.0449e-05}$ at $M_{\rm AQN} = 200\,\mathrm{g}$ (empirical coverage `569/600 = 94.83%`). Crucially, we explicitly report the full phase boundary: pure neutral gas ($f_{\rm ion} = 0$, geometric cross section) relaxes above $f_{\rm DM} = 1$. Combined with `34` real `SPARC x Bouquin+ 2018` gas-rich dwarfs (`1,056` radial bins; leverage-capped Wu 1986 34-fold LOO Jackknife, `16/16` `N_MC = 600` coverages in `93.83%–96.17%`), our data expose an **FUV–EUV Seesaw** confronting the `100–500 g` window of Sekatchev et al. (`2504.15382v2`) and Murthy et al. (`2608.22231v2`): unsuppressed `Closure I` is excluded by real external dwarf GALEX profiles ($f_{\rm DM}^{95\%} = \mathbf{5.3009e-03}$ at $B=10^{25}, f_{\rm ion}=0.05$), whereas consistent-$S_{\rm pl}$ `Closure I` shifts power out of GALEX FUV ($f_{\rm DM}^{95\%} = 1.51\text{--}1.99$) directly into ionizing EUV, where Leo T calorimetry excludes $f_{\rm DM} = 1$ down to $f_{\rm ion} \sim 10^{-4}\text{--}10^{-3}$.
3. **Galactic-Pole Systematic Refutation (`Murthy+ 2010/2025/2026`):** Auditing raw `data/galex/murthy2010_galex_diffuse_sky.tsv` (`31,902` rows) reveals `545` non-positive FUV sentinel rows (`544` literal `-1.00`, `1` `-0.14 CU`), including `23` missing-data sentinels at the North Galactic Pole ($b \ge +80^\circ$) and `0` at the South Galactic Pole ($b \le -80^\circ$). After rigorous `FUV > 0` filtering (`N_NGP = 343`, median `329.98 CU`, `p10 = 157.77 CU` vs `N_SGP = 374`, median `360.72 CU`), a highly significant **`6.42 sigma` hemisphere asymmetry** persists (**Welch `t = -6.4165`**, `p = 2.748e-10`, replacing the unfiltered `-8.2719`), alongside a **`161.64 CU`** (`73.51 CU` within the `1-sigma` FUV dust box) diffuse Galactic light (DGL) systematic spread in `Murthy (2025)`. Thus Milky Way pole residuals cannot isolate an isotropic AQN monopole.
4. **First Direct `eROSITA-DE DR1` Confrontation (`Sommer+ 2024` Fornax + 5 Western Dwarfs, `GAP-3`):** Using real `Bulbul+ (2024)` (`12,247` clusters; excluding `1` Virgo pipeline clamp at `1.00e16 M_sun` and `13` low-$z$ `NaN` masses) and `Merloni+ (2024)` (`888` cone rows; deduplicating `22` `Sextans A/DDO 75` and `19` `Sextans B/DDO 70` aliases and `0` Eastern-sky targets), we prove thermal eROSITA (`0.2–2.3 keV`) emission is exponentially extinguished across all 4 radiation models in Fornax ICM (`log10 f_X < -100`). Non-thermal (`g`) geometric bounds remain weak (`f_DM^95 = 1.45e6–1.86e7`), while specifically at the microphysical coordinates `(M_AQN = 200 g, f_ion = 0.03 AO18, Closure I, Cons_Bolt_Spl, T = 76.58 eV, f_eROSITA = 18.89%)`, Leo T `N(<3') = 0` provides a bonus purely thermal (`g = 0`) eROSITA limit of $f_{\rm DM}^{95\%} = \mathbf{2.3353e-06}$ (which relaxes above `1` when $f_{\rm ion} \to 0$ or under `FS22` cooling). Dual `N_MC = 600` Fornax calibration confirms `95.00%` (conditional GLS) and `95.83%` (genuine Poisson counts + nonlinear Nagai–Lau clumping outside the basis span).
5. **Composition-Filtered `Gaia` C/O White-Dwarf Bounds, `560x` O/Ne Bias & Mass-Conservation No-Go Theorem (`GAP-2`):** Building explicitly on the `1.05 M_sun` C/O-vs-O/Ne ignition boundary emphasized by Picker, Buchanan, Diamond & Bramante (Sep 2026, `2609.05626v1`, 9 MWDD WDs = `27 Gyr`), we construct a composition-filtered `Gaia EDR3/DR3` ensemble (`Gentile Fusillo+ 2021`, `8,600` massive WDs with 1:1 proper motions + `O'Brien+ 2024` 40-pc cooling-age calibration) containing **`4639` canonical C/O WDs (`0.95–1.05 M_sun`, total exposure `10858.23 Gyr` — `402.16x` `Picker+ 2026` and `514.61x` `Sidhu & Starkman 2020`)**. Using `DOP853` (`rtol=1e-11`) enthalpy GR TOV profiles, we (a) prove a `(1-g)`- and $\rho_{\rm CS}$-independent **Mass-Conservation Survival No-Go Theorem** ($M_{\min}^{\rm NoGo} = 6.4419\times 10^7\,\mathrm{g}$ [PDE] to $1.7236\times 10^9\,\mathrm{g}$ [TW92], `>= 6,400x` above `10^4 g`), verifying also that `140 MeV` hadronic pions and `20 MeV` CSC pseudo-Goldstone mesons (`Lawson & Zhitnitsky 1510.07646v2`) stop locally ($\ell_{\rm mfp} \sim 10^{-6}\,\mathrm{cm} \ll \lambda_{\rm trig}, f_{\rm dep} \approx 0.58$), thereby rigorously ruling out core WD ignition by canonical `1–10^4 g` AQNs; (b) quantify the exact **`560x`** O/Ne misclassification bias incurred by assuming pure C/O above `1.05 M_sun` (`Jiang+ 2511.23263v2`); (c) deliver 11-bin chord-integrated elastic-Macro (`S1`: $\sigma_{X,\min}(10^{18}\,\mathrm{g}) = 1.1277e-05\,\mathrm{cm}^2$, $M_{X,\max}(10^{-3}\,\mathrm{cm}^2) = 3.5256e+23\,\mathrm{g}$) and super-heavy annihilating anti-Macro (`[1e11, 1e23] g`: $f_{\rm DM}^{95\%} = 3.04\times 10^{-10}$ at $10^{14}\,\mathrm{g}$ to $0.251$ at $10^{23}\,\mathrm{g}$) bounds with stratum-specific catalog `N_MC = 600` coverage (`96.50%` on `S1`, `95.33%` on `S1-Adv6A`); and (d) **formally withdraw Orbital Tomography** above `1.05 M_sun` as a unique Macro signature due to Q-branch $^{22}\mathrm{Ne}$ pileup (`45.25%` in `1.08–1.23 M_sun`, `Bédard+ 2024`) and double-WD merger clock-reset (`N3-CE-9`).

## 2. Real Public Data Provenance, Footprint & Windows ACL Verification (`N3-G3`)

- **Total Raw Datasets:** `17` primary public catalogs (`20,584,163 B` = `20.5842 MB`; `20.5994 MB` incl. `data/manifest.json`, `< 1,500 MB` budget).
- **Cryptographic & ACL Integrity (`Seat N3-5 V1`):** `17/17` exact SHA-256 & byte-count matches; Windows `icacls` read access verified on **`18/18` (`BUILTIN\Users`)** and **`18/18` (`Everyone`)** files (`0` permission errors).
- **Cross-Matched Real Samples:** `175` SPARC galaxies (`62` matched to `Bouquin+ 2018` GALEX profiles, `2,704` bins; `34` gas-rich dwarfs / `1,056` bins in `N3-3` LOO Jackknife); `31,902` `Murthy+ 2010` diffuse GALEX bins (`31,357` clean `FUV > 0`) + `5,992` `Murthy 2025` NGP dust-grid rows; `12,247` `Bulbul+ 2024` `eROSITA-DE DR1` clusters + `888` `Merloni+ 2024` Western-sky cone rows; `8600` `Gentile Fusillo+ 2021` massive `Gaia eDR3` WDs (`4639` canonical C/O `0.95–1.05 M_sun`, `3961` `>= 1.05 M_sun`, exact 1:1 PM join) + `1,078` `O'Brien+ 2024` 40-pc WDs.

## 3. First-Principles Electrosphere Microphysics & `FZ08` vs `FS22` Bracket (`N3-G1`)

### 3.1 Bolometric Flux & Energy Conservation Audit (`16.7 g` Reference)
| $T$ [eV] | $F_{\rm FZ}^{\rm unsupp}$ [cgs] | $F_{\rm Bolt}^{\rm cons}$ [cgs] | $F_{\rm FZ}^{\rm cons}$ [cgs] | $F_{\rm FS22}^{\rm DrudeMie}$ [cgs] | $F_{\rm bug}/F_{\rm Bolt}^{\rm cons}$ | $F_{\rm FS22}/F_{\rm FZ}^{\rm unsupp}$ | Max E-Cons. Rel. Err |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.2` | `1.9320e+03` | `2.2269e+00` | `2.6595e+00` | `9.1247e+04` | `31.2518x` | `4.7229e+01` | `2.89e-15` |
| `1.0` | `1.8056e+06` | `5.0070e+03` | `8.2765e+03` | `1.0102e+08` | `31.2518x` | `5.5946e+01` | `1.55e-15` |
| `5.0` | `1.6875e+09` | `9.1893e+06` | `2.4780e+07` | `1.1545e+11` | `31.2518x` | `6.8415e+01` | `1.67e-15` |
| `50.0` | `3.0009e+13` | `3.1917e+11` | `1.8431e+12` | `2.8475e+15` | `31.2518x` | `9.4890e+01` | `9.99e-15` |

### 3.2 Six-Environment Self-Consistent Equilibrium `FZ08` vs `FS22` (`2112.07201v2`) Bracket (`16.7 g, kappa = 0.5`)
| Environment | `FZ08` Unsupp Cl.I $T$ [eV] | `FZ08` Cons-$S_{\rm pl}$ Cl.I $T$ [eV] | `FS22` Drude/Mie Cl.I $T$ [eV] | `FS22` Cl.I $f_{\rm FUV}$ / $f_{\rm EUV}$ / $\log_{10} f_{\rm X}$ | `FS22` Cl.II $T$ [eV] / $\log_{10} f_{\rm X}$ | `FS22` Cl.III $T$ [eV] / $\log_{10} f_{\rm X}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **LeoT_neutral_HI** | `0.1031` | `0.4535` | **`0.0488`** | `4.265e-56` / `2.130e-114` / `-1769.6` | `0.0488` / `-1769.6` | `0.0488` / `-1769.6` |
| **DDO154_neutral_HI** | `0.1025` | `0.4511` | **`0.0485`** | `1.990e-56` / `4.696e-115` / `-1779.4` | `0.0485` / `-1779.4` | `0.0485` / `-1779.4` |
| **DDO154_WIM_fion0p1** | `5.7847` | `23.2977` | **`0.5894`** | `3.633e-03` / `4.022e-07` / `-139.8` | `0.0617` / `-1395.7` | `0.0502` / `-1717.4` |
| **MW_CNM_neutral** | `0.2816` | `1.1119` | **`0.1201`** | `7.952e-21` / `6.409e-44` / `-713.2` | `0.1201` / `-713.2` | `0.1201` / `-713.2` |
| **MW_WIM_ionized** | `0.8685` | `4.6683` | **`0.1122`** | `1.709e-22` / `2.710e-47` / `-764.4` | `0.0818` / `-1050.8` | `0.0746` / `-1153.2` |
| **Fornax_ICM** | `0.0733` | `0.3353` | **`0.0355`** | `9.253e-79` / `2.888e-159` / `-2436.1` | `0.0356` / `-2426.0` | `0.0420` / `-2055.4` |

- **Transparent High-$T$ `FS22` Quadrature Disclosure (`Seat N3-5 V2`):** Across all `18` self-consistent 6-environment equilibrium temperatures (`0.0355–0.5894 eV`), `N3-2` and clean-room `N3-5` Wronskian Riccati–Hankel solvers reconcile to **`1.23e-08`** (`< 1e-6`), and `F_FS22(T <= 1.0 eV)` reconciles to **`7.13e-07`**. At $T \in [2, 50]\,\mathrm{eV}$ and fixed-$\dot{E}_{\rm ann}$ Leo T `200 g` (`8.1633 eV`), `N3-2`'s unsplit 24-pt Gauss–Legendre panel straddles the `2.97%` Mie-to-Fresnel switchover at $x_M = 40$, giving a **`6.54e-4` (`0.065%`)** peak flux discrepancy at $T = 10\,\mathrm{eV}$ (`9.84e-6` in Leo T fixed-$\dot{E}_{\rm ann}$ $T$, `3.80e-5` in `f_EUV`) vs `N3-5`'s $x_M=40$-split 48-pt GL (verified to `1e-11` via `scipy.integrate.quad`); retaining full un-switched Mie to $x_M = 400$ shifts high-$T$ flux by at most `1.19%` (`T = 8.1396 eV`, `f_EUV = 92.36%`) with zero impact on the `47x–95x` flux boost or `1.87x` EUV boost.

## 4. Leo T 2D Phase Diagram, External `SPARC x GALEX` Wu-LOO Jackknife & Clean `Murthy+ 2010` Poles (`GAP-1`)

### 4.1 Leo T 2D Annihilating-AQN Phase Diagram (Base `AO18` vs Extreme `Blaña+ 2024` Cored Halo)
*(Values report $f_{\rm DM}^{\max}$ under `N3-3/N3-4` cooling floor; Asplund+ 2009 atomic curve ratio = `1.773x` Base / `1.670x` `Blaña+ 2024`. Pure neutral $f_{\rm ion} = 0$ relaxes strictly above $f_{\rm DM} = 1$.)*

| $M_{\rm AQN}$ [g] | Ambient $f_{\rm ion}$ | Base Unsupp `EUV` / `+5% NT` | Base Cons-$S_{\rm pl}$ `EUV` / `+5% NT` | Extreme `Blaña+24` Unsupp `EUV` / `+5% NT` | Extreme `Blaña+24` Cons-$S_{\rm pl}$ `EUV` / `+5% NT` |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `16.73` | `1e-04` | `1.508e+17` / `3.73` | `3.92` / `0.33` | `3.409e+46` / `928` | `1.435e+06` / `68.7` |
| `16.73` | `3e-04` | `8.207e+07` / `0.262` | `0.0391` / `0.0181` | `1.731e+26` / `82.3` | `899` / `6.67` |
| `16.73` | `1e-03` | `106` / `0.0141` | `7.494e-04` / `5.728e-04` | `4.270e+12` / `4.52` | `2.62` / `0.424` |
| `16.73` | `3e-03` | `0.0505` / `9.596e-04` | `4.030e-05` / `3.396e-05` | `4.253e+05` / `0.314` | `0.0458` / `0.0231` |
| `16.73` | `1e-02` | `1.612e-04` / `3.963e-05` | `2.487e-06` / `2.130e-06` | `11.2` / `0.0168` | `1.309e-03` / `9.386e-04` |
| `16.73` | `3e-02` | `2.953e-06` / `1.632e-06` | `2.393e-07` / `2.012e-07` | `0.022` / `1.110e-03` | `9.004e-05` / `6.881e-05` |
| `200.00` | `1e-04` | `1.439e+05` / `0.156` | `0.0129` / `8.250e-03` | `1.976e+19` / `49.6` | `110` / `4.48` |
| `200.00` | `3e-04` | `7.17` / `0.0108` | `4.806e-04` / `3.899e-04` | `4.664e+09` / `3.46` | `1.02` / `0.305` |
| `200.00` | `1e-03` | `6.390e-03` / `5.319e-04` | `2.475e-05` / `2.112e-05` | `3.89e+03` / `0.186` | `0.0185` / `0.0116` |
| `200.00` | `3e-03` | `6.467e-05` / `2.481e-05` | `2.121e-06` / `1.812e-06` | `1.51` / `0.0128` | `9.581e-04` / `7.144e-04` |
| `200.00` | `1e-02` | `1.154e-06` / `7.525e-07` | `1.856e-07` / `1.516e-07` | `4.299e-03` / `5.973e-04` | `5.827e-05` / `4.479e-05` |
| `200.00` | `3e-02` | `4.818e-08` / `3.647e-08` | `2.993e-08` / `2.083e-08` | `7.466e-05` / `2.927e-05` | `5.529e-06` / `4.142e-06` |

### 4.2 Real `SPARC x Bouquin+ 2018` 34-Dwarf Leverage-Capped Wu (1986) LOO Jackknife (`B = 10^25, f_ion = 0.05`)
| Model | Dominant Galaxy (Uncapped $\alpha_{\max}$) | Uncapped $G_{\rm eff}$ / $f_{\rm DM}^{95\%}$ | **Headline Wu LOO ($\alpha \le 0.10$) $G_{\rm eff}$ / $z_{\rm Wu}$ / $f_{\rm DM}^{95\%}(t_{33})$** | Conservative $f_{\rm DM}^{95\%}(t_{G_{\rm eff}-1})$ |
| :--- | :---: | :---: | :---: | :---: |
| `Closure_I_unsupp_FZ` | `NGC0024` (`55.0%`) | `2.67` / `6.7142e-04` | `10.7` / `+0.66` / **`5.3009e-03`** | `5.5859e-03` |
| `Closure_I_cons_Bolt` | `NGC0024` (`95.8%`) | `1.09` / `1.424` | `12.6` / `+0.85` / **`1.993`** | `2.067` |
| `Closure_I_cons_FZ` | `NGC0024` (`95.9%`) | `1.09` / `1.251` | `12.7` / `+0.78` / **`1.513`** | `1.571` |
| `Closure_II_cons_Bolt` | `NGC0024` (`74.7%`) | `1.69` / `7354` | `11.8` / `-0.94` / **`8006`** | `8514` |
| `Closure_II_cons_FZ` | `NGC0024` (`89.8%`) | `1.23` / `2225` | `12.9` / `-0.15` / **`1973`** | `2078` |

### 4.3 Sentinel-Clean `Murthy+ 2010` (`FUV > 0`) Galactic Pole & `Murthy 2025` Dust Audit
- Raw `murthy2010_galex_diffuse_sky.tsv` (`31,902` rows) contains `544` literal `-1.00` missing-data sentinels + `1` `-0.14 CU` entry (`545` removed -> `31,357` clean). At $|b| \ge 80^\circ$, removing `23` NGP sentinels (`0` SGP) shifts Welch `t` from `-8.2719` (`N_NGP = 366`) to clean **`t = -6.4165`** (`p = 2.748e-10`, `N_NGP = 343`, med `329.98 CU` vs `N_SGP = 374`, med `360.72 CU`, $\Delta = -30.74\,\mathrm{CU}$), reconciling across `N3-1`, `N3-2`, `N3-3`, and `N3-5` to **`0.00e+00`**.
- `Murthy (2025)` physical NGP dust grid (`1,673` models) spans **`161.64 CU`** (`p90 - p10` at $\tau = 0.12$; `73.51 CU` inside the `1-sigma` FUV box at $\tau = 0.10$), demonstrating severe foreground degeneracy for MW-pole AQN claims.

## 5. Direct `eROSITA-DE DR1` Soft X-Ray Confrontation (`GAP-3`)

- **Catalog Hygiene:** Audited all `12247` `Bulbul+ (2024)` clusters; excluded `1` Virgo pipeline clamp (`1eRASS J123049.2+122332`, `1.00e+16 M_sun`) and `13` low-$z$ `NaN` masses; retained `10441` clean clusters (`Fornax_passes_hygiene_filter = True`, $M_{500} = 5.43e+13\,M_\odot$). Deduplicated `22/22` (`Sextans A / DDO 75`) and `19/19` (`Sextans B / DDO 70`) `Merloni+ (2024)` aliases (`0` Eastern-sky dwarfs).

| Target | Cross Section | Channel | $A_{\rm NT}^{95\%}$ | $f_{\rm DM}^{95\%}(B=10^{25})$ | $f_{\rm DM}^{95\%}(200\,\mathrm{g})$ |
| :--- | :---: | :--- | :---: | :---: | :---: |
| **Fornax (1eRASS J033829.1-352701)** | Geometric (R_eff=R) | A: Sommer+24 30 keV (g=0.1, g*f_NT=6.72e-3), NFW+beta LOS, 100% L500 | `2.6247e+05` | `1.4461e+06` | `3.3069e+06` |
| **Fornax (1eRASS J033829.1-352701)** | Geometric (R_eff=R) | A2: Sommer+24 30 keV (g=0.1), hardened N3-RT-3 radial profile (VIF=8687) | `4.9901e+05` | `2.7494e+06` | `6.2871e+06` |
| **Fornax (1eRASS J033829.1-352701)** | Geometric (R_eff=R) | B: N3-4 IC-starlight + Ore-Powell 3gamma (f_NT=6.0e-4), uniform mean rho_DM, 10% L500 | `—` | `8.1524e+06` | `1.8642e+07` |
| **Leo T (Western-sky cone, N(<3')=0)** | Geometric (R_eff=R) | A: Sommer+24 30 keV (g=0.1, g*f_NT=6.72e-3), 2.47' HI aperture | `2.0793e+05` | `1.1456e+06` | `2.6198e+06` |
| **Leo T (Western-sky cone, N(<3')=0)** | Geometric (R_eff=R) | B: N3-4 IC-starlight + Ore-Powell 3gamma (f_NT=5.4e-5), 3' cone + 15% sys floor | `—` | `9.3656e+07` | `2.1416e+08` |
| **Leo T (Western-sky cone, N(<3')=0)** | Closure I (GLZ19, f_ion=0.03) | C: Sommer+24 30 keV (g=0.1) — Base AO18 / Extreme Blana+24 (M=200 g) | `—` | `—` | `1.2952e-04` |

- **Coordinates-Locked Bonus Thermal (`g = 0`) Leo T Bound:** At `(M = 200 g, f_ion = 0.03 AO18, Closure I, Cons_Bolt_Spl, T = 76.58 eV, f_eROSITA = 18.89%)`, Leo T `N(<3') = 0` yields $f_{\rm DM}^{95\%} = \mathbf{2.3353e-06}$ (`N3-2` vs `N3-5` rel diff `2.16e-09`).

## 6. Composition-Filtered `Gaia` C/O White Dwarfs, Mass-Conservation No-Go Theorem & Anti-Macros (`GAP-2`)

- **Explicit Priority Attribution:** Picker, Buchanan, Diamond & Bramante (`2609.05626v1`, `2026-09-04 UTC`) previously adopted the `1.05 M_sun` C/O-vs-O/Ne composition cutoff on `9` MWDD WDs (`27 Gyr` exposure). Our composition-filtered `Gaia eDR3` C/O ensemble (`4639` WDs, `10858.23 Gyr` with `O'Brien+ 2024` empirical cooling ages) expands verified C/O exposure by **`402.16x`** over `Picker+ (2026)` and **`514.61x`** over `Sidhu & Starkman (2020)` (`21.1 Gyr`), while quantifying the exact **`560x`** O/Ne threshold misclassification bias of `Jiang+ (2511.23263v2)`.
- **Pion & `20 MeV` CSC Meson Transport:** Following Lawson & Zhitnitsky (1510.07646v2), color-superconducting (CSC) pseudo-Goldstone mesons (m_pi^CSC ~ 20 MeV) and secondary photons inside 10^7-10^8 g/cm^3 C/O WD cores retain stopping lengths l_mfp ~ Sigma_stop / rho_c ~ 1e-6 cm << lambda_trig^CO ~ 1e-3-1.5e-2 cm. Thus hadronic/EM annihilation products still deposit locally (f_dep ~ 0.58 after escaping axions and neutrinos), leaving the (1-g)-independent Mass-Conservation Survival No-Go Theorem completely unchanged.

### 6.1 Exact `DOP853` GR TOV `(1-g)`-Independent Mass-Conservation Survival No-Go Theorem
| WD Core Benchmark | $\rho_c$ [g/cm$^3$] | $\Sigma_{\rm center}$ [g/cm$^2$] | $(dE/dx)_{\rm crit}^{\rm CO}$ PDE | $(dE/dx)_{\rm crit}^{\rm CO}$ TW92 | $M_{\min}^{\rm NoGo}$ PDE [g] | $M_{\min}^{\rm NoGo}$ TW92 [g] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **1.05_Msun_CO_top** | `3.870e+07` | `7.0912e+15` | `1.100e+21` | `2.942e+22` | **`6.4419e+07`** | **`1.7236e+09`** |
| **1.15_Msun_ONe_or_merger** | `7.830e+07` | `1.1591e+16` | `1.724e+20` | `5.450e+21` | **`8.1584e+06`** | **`2.5794e+08`** |
| **1.25_Msun_ONe_or_merger** | `1.900e+08` | `2.1311e+16` | `4.233e+19` | `5.830e+20` | **`1.5180e+06`** | **`2.0907e+07`** |
| **1.33_Msun_ONe_or_merger** | `5.160e+08` | `4.1981e+16` | `1.295e+19` | `5.050e+19` | **`3.3685e+05`** | **`1.3136e+06`** |

### 6.2 11-Bin Chord-Integrated Real `Gaia eDR3` (`8,600` WDs) & `O'Brien+ 2024` (`40 pc`) Elastic-Macro Strata
*(Exact 64-pt Gauss–Hermite $\mu_{95} = 3.2138657866$, `N3-2` vs `N3-5` diff `0.00e+00`; max chord discrepancy across all 8 verified strata = `8.81e-08`.)*

| Stratum | $\sum t_{\rm cool}$ [Gyr] | $\sigma_{X,\min}(10^{18}\,\mathrm{g})$ [cm$^2$] | $M_{X,\max}^{95\%}(10^{-3}\,\mathrm{cm}^2)$ [g] | $M_{X,\max}^{95\%}(10^{-6}\,\mathrm{cm}^2)$ [g] |
| :--- | :---: | :---: | :---: | :---: |
| `S1_Primary_CO_4639_Salpeter` | `10858.23` | `1.1277e-05` | `3.5256e+23` | `0` |
| `S1_Primary_CO_4639_IdealTOV` | `10858.23` | `2.5871e-05` | `3.0136e+23` | `0` |
| `S1_Primary_CO_4639_Bedard_0p5xAge` | `5429.12` | `1.1277e-05` | `1.7628e+23` | `0` |
| `S1_Primary_CO_4639_Bedard_2p0xAge` | `21716.46` | `1.1277e-05` | `7.0512e+23` | `0` |
| `S1_noQ_CMDstrip_3032_Salpeter` | `7853.93` | `1.1277e-05` | `2.5459e+23` | `0` |
| `S1_Adv6A_N34Cut6_IdealTOV` | `16803.24` | `2.5874e-05` | `9.1770e+22` | `0` |
| `S1_Adv6B_DoubleGuarded_StrictCO_IdealTOV` | `10852.62` | `2.6052e-05` | `1.8751e+22` | `0` |
| `S2_ONe_3961_560x_Salpeter` | `8141.43` | `4.6150e-07` | `9.2828e+22` | `2.7166e+21` |
| `S2_ONe_eMassH_lt0p05_560x_Salpeter` | `679.36` | `4.6198e-07` | `1.3186e+22` | `5.9247e+20` |
| `S3_OBrien2024_40pc_CO_21WDs_Salpeter` | `56.17` | `1.1374e-05` | `1.7975e+21` | `0` |

### 6.3 Super-Heavy Annihilating Anti-Macro Gaia `S1` C/O Bounds (`[10^11, 10^23] g`)
| $M_{\rm anti}$ [g] | $N_{\rm exp}(S_1, f_{\rm DM}=1)$ | $f_{\rm DM}^{95\%}(S_1)$ | Excludes $f_{\rm DM} = 1$? |
| :---: | :---: | :---: | :---: |
| `1e+11` | `0.0000e+00` | `—` | `False` |
| `1e+12` | `0.0000e+00` | `—` | `False` |
| `1e+13` | `0.0000e+00` | `—` | `False` |
| `1e+14` | `1.0582e+10` | `3.0371e-10` | `True` |
| `1e+15` | `1.2802e+09` | `2.5104e-09` | `True` |
| `1e+16` | `1.2802e+08` | `2.5104e-08` | `True` |
| `1e+18` | `1.2802e+06` | `2.5104e-06` | `True` |
| `1e+20` | `1.2802e+04` | `2.5104e-04` | `True` |
| `1e+22` | `1.2802e+02` | `0.0251` | `True` |
| `1e+23` | `1.2802e+01` | `0.251` | `True` |

- **Honest Withdrawal (`N3-CE-9`):** Orbital Tomography above `1.05 M_sun` is `DROPPED_AS_DISCOVERY_DISCRIMINATOR` (`45.25%` Q-branch pileup in `1.08–1.23 M_sun` [`Bédard+ 2024`] and double-WD merger cooling-clock reset).

## 7. End-to-End Actual-Estimator `N_MC = 600` Coverage (`N3-G6`) & Clean-Room `< 1e-6` Verification (`N3-G7`)

### 7.1 `Seat N3-2` Actual-Estimator `N_MC = 600` Frequentist Coverage (Exact `scipy.stats.beta.ppf` 95% CIs)
| Actual-Estimator Calibration Suite | `k / n` | $\hat{p}$ | Exact 95% Clopper–Pearson CI | Clean-Room `N3-5` `beta.ppf` Err |
| :--- | :---: | :---: | :---: | :---: |
| `coverage_leot_200g_actual_estimator` | `569 / 600` | `94.83%` | `[92.75%, 96.46%]` | `0.00e+00` |
| `coverage_sparc_LOO_jackknife` | `580 / 600` | `96.67%` | `[94.90%, 97.95%]` | `0.00e+00` |
| `coverage_fornax_conditional_GLS` | `570 / 600` | `95.00%` | `[92.94%, 96.60%]` | `0.00e+00` |
| `coverage_fornax_poisson_nonlinear` | `575 / 600` | `95.83%` | `[93.91%, 97.29%]` | `0.00e+00` |
| `coverage_gaia_S1_4639_catalog` | `579 / 600` | `96.50%` | `[94.70%, 97.82%]` | `0.00e+00` |
| `coverage_gaia_S1Adv6A_catalog` | `572 / 600` | `95.33%` | `[93.33%, 96.88%]` | `0.00e+00` |

- **`Seat N3-3` 34-Fold Wu (1986) LOO Jackknife Coverage (`N_MC = 600`):** **`16/16`** headline `Wu t_33` one-sided 95% upper-limit cells lie strictly inside `[92.0%, 98.0%]` (`93.83%–96.17%`), with **`16/16`** exact Clopper–Pearson CIs covering `95.0%` (`N3-5` `beta.ppf` max abs error across all `40` binomial cells = `0.00e+00`).
- **`Seat N3-5` Static AST Audit (`N3-G9`):** Audited `seat-2/wave2d_reconciled.py` -> **`0`** hardcoded literal `True`/`PASS` status booleans.

### 7.2 Master `17 / 17` Clean-Room `< 1e-6` Deterministic Reconciliation (`Seat N3-5`)
| # | Deterministic Clean-Room Benchmark | Threshold | Measured Discrepancy | Computed Status |
| :---: | :--- | :---: | :---: | :---: |
| `1` | I_gould 50-digit analytic identity | `< 1e-30` | `1.43e-51` | `PASS` |
| `2` | g_exact normalization rel err | `< 1e-12` | `1.64e-14` | `PASS` |
| `3` | Spectral energy conservation rel err | `< 1e-11` | `1.03e-14` | `PASS` |
| `4` | Exact c1_mismatch (31.251776x) vs N3-2 | `< 1e-12` | `1.04e-16` | `PASS` |
| `5` | FZ08 bolometric fluxes (7 T) vs N3-2 | `< 1e-06` | `2.24e-09` | `PASS` |
| `6` | N3-3 Wave-2D branch-point quadrature (7 T) | `< 1e-10` | `8.03e-15` | `PASS` |
| `7` | 6-env FZ08 equilibrium T_AQN vs N3-2 | `< 1e-06` | `8.91e-10` | `PASS` |
| `8` | 6-env FS22 equilibrium T_FS22 (18 entries) vs N3-2 | `< 1e-06` | `1.23e-08` | `PASS` |
| `9` | Leo T 200g Cons_Bolt_Spl thermal g=0 bonus f_DM^95 | `< 1e-06` | `2.16e-09` | `PASS` |
| `10` | All 112 Leo T phase cells (EUV_only & EUV+5%NT) | `< 1e-06` | `8.40e-08` | `PASS` |
| `11` | Asplund+ 2009 Dalgarno-McCray cooling (1.7728x/1.6703x) | `< 1e-12` | `0.00e+00` | `PASS` |
| `12` | Clean Murthy+ 2010 (FUV>0) vs N3-1, N3-2, N3-3 | `< 1e-10` | `0.00e+00` | `PASS` |
| `13` | eROSITA-DE DR1 Ch.B Fornax & Leo T vs N3-2 | `< 1e-06` | `1.33e-12` | `PASS` |
| `14` | DOP853 GR TOV M_min^NoGo (PDE & TW92, 4 cores) | `< 1e-06` | `3.79e-10` | `PASS` |
| `15` | Real Gaia CE-10 cuts (exact counts + sig_min/M_max) | `< 1e-06` | `3.46e-08` | `PASS` |
| `16` | 11-bin Chord Gaia (8 strata) + 64-pt GH mu_95 | `< 1e-06` | `8.81e-08` | `PASS` |
| `17` | Super-Heavy Anti-Macro [1e11, 1e23] g Gaia S1 | `< 1e-06` | `2.09e-09` | `PASS` |

- **Row-Specific Markdown-vs-JSON Audit (`V8`):** **`507`** explicit parsed cells checked across `N3-1..4` -> **`0`** drifted cells; **`0`** banned hype hits.
- **In-Memory Negative-Control Corruption Suite (`V9`):** **`4 / 4`** deliberate in-memory corruptions flipped unmodified baseline `PASS -> FAIL` (`4 / 4 NEGATIVE CONTROLS CAUGHT`).
- **Strict Binary Clean-Room Overall Verdict (`V1..V9`):** **`PASS`** (`17/17` deterministic benchmarks `< 1e-6`).

## 8. Complete Literature Positioning, Equation-Level Overlap & Attribution Matrix (`2008–Dec 2026 UTC`, `N3-G8`)

| Reference & arXiv ID | Server UTC | Prior Published Scope | Distinct Unclaimed Addition in This Work | Priority Scope |
| :--- | :---: | :--- | :--- | :---: |
| Forbes & Zhitnitsky (`0802.3830v2`) | `2008-02-26` | Foundational thermal electrosphere emissivity `F_tot(T)` & piecewise `H(x)` | 50-digit Gould integral (`59.963278`), `+3.614%` piecewise `H(x)` fix, exact `31.2518x` plasma-cutoff identity `c1_rad = c1_plasma` | First on `31.2518x` `c1` consistency identity |
| Lawson & Zhitnitsky (`1510.07646v2`) | `2015-10-26` | CSC light pseudo-Goldstone mesons (`m_pi^CSC ~ 20 MeV`) evading Super-K bounds | Demonstrates `20 MeV` CSC mesons/photons still stop locally (`l_mfp ~ 1e-6 cm << lambda_trig`) in `10^8 g/cm^3` WD cores (`f_dep ~ 0.58`), leaving the Mass-Conservation No-Go Theorem unchanged | Credited + extended to WD core stopping |
| Sidhu & Starkman (`1912.04053v1`) & Sidhu, Scherrer & Starkman (`2006.01200v2`) | `2019-12-09 / 2020-06-01` | MWDD elastic-Macro WD ceiling (`~1e-16 cm^2/g`, `21.1 Gyr`) & 1-paragraph anti-Macro WD dismissal (`kappa ~ 1e-12`) | `514.61x` Gaia C/O exposure gain (`10,858.23 Gyr`), exact `(1-g)`-independent Mass-Conservation Survival No-Go Theorem (`6.44e7–1.72e9 g`), and local pion/meson stopping audit replacing `2006.01200` Sec 5.3 | First on Gaia C/O chord likelihood & No-Go Theorem |
| Flambaum & Samsonov (`2112.07201v2`, `FS22`) | `2021-12-14` | Metallic Drude/Mie thermal emissivity model challenging `FZ08` (`omega_p=2 MeV, gamma=475 eV`) | Full Wronskian Riccati–Hankel 6-environment & Leo T `FZ08` vs `FS22` bracket (`47x–95x` higher emissivity, `0.036–0.589 eV` cooling, `1.87x` fixed-power Leo T EUV boost) | Credited + full quantitative bracket |
| Wadekar & Wang (`2211.07668v2`) | `2022-11-14` | Leo T & G33.4-8.0 calorimetry for purely elastic hard-sphere composite DM (`dE/dt = rho sigma v^3`) | First annihilating-AQN Leo T calorimetry (`~10^8–10^9x` power boost over elastic drag) mapped over 2D `(f_ion, M_AQN, S_pl)` with Asplund+09 cooling & `Blaña+ 2024` halo systematics | First on annihilating-AQN Leo T calorimetry |
| Flambaum, Samsonov & Vong (`2405.17775v2`) | `2024-05-28` | Terrestrial/solar neutrino + seismic limits restricting AQNs to `3.35–133.8 g` (`0.1 <= kappa < 0.25`) | Independent extragalactic Leo T 2D phase diagram & real `eROSITA-DE DR1` confrontation probing the overlapping `10–500 g` mass band without terrestrial assumptions | Complementary extragalactic probe |
| Majidi+ (`2406.12122v2`, *Glow I*) | `2024-06-17` | Magneticum cosmological sim (`1.4 deg^2`); codifies `R_eff/R_AQN` Eqs. (10–19) | Dynamical 8-closure Debye/OML/Richardson `R_eff` audit & two-phase neutral-HI vs ionized WIM separation on real external dwarfs | First on multi-closure dynamical `R_eff` audit |
| Sommer+ (`2406.17946v1`, *Glow II*) | `2024-06-25` | SLOW local-Universe cluster simulation (Fornax/Virgo forecasts; no real X-ray data) | First direct confrontation with real `eROSITA-DE DR1` (`Bulbul+ 2024`, `Merloni+ 2024`) on Fornax + 5 deduplicated Western dwarfs separating dead thermal Wien tails from non-thermal `g` | First real `eROSITA-DE DR1` AQN test |
| Bédard+ (`2409.04419v1`) | `2024-09-06` | Proves Q-branch `^{22}Ne` cooling delay in `1.08–1.23 M_sun` WDs | Directly verified (`45.25%` CMD pileup in `GF21`), excised from `S1-noQ-CMD` / `S1-Adv6A/6B`, and combined with `N3-CE-9` merger clock-reset to withdraw Orbital Tomography | Credited + integrated into Gaia strata |
| Blaña+ (`2411.08963v1`) | `2024-11-13` | Hydro simulation showing Leo T is a perturbed cored dwarf (`80 pc` HI-star offset) | First quantitative integration of `Blaña+ 2024` cored-halo & wind relaxation (`23.6x` elastic relaxation, full 2D AQN relaxation contour) into DM calorimetry bounds | Credited + first DM-bound integration |
| Sekatchev+ (`2504.15382v2`, *Glow III*) | `2025-04-21` | FIRE-2 Milky Way sim (`1 kpc`); introduces `T_gas,eff`; claims `100–500 g` fits GALEX FUV | Exposes the **FUV–EUV Seesaw** on real external dwarfs (`34` `SPARC x Bouquin+ 2018` galaxies + Leo T) directly confronting the `100–500 g` window | First external dwarf SPARC+GALEX+Leo T test |
| Balaji+ (`2506.02310v3`) | `2025-06-02` | `eROSITA-DE DR1` bounds on sub-GeV particle DM & evaporating PBHs (`M < 10^17 g`) | Disjoint macroscopic AQN regime on `eROSITA-DE DR1` (Fornax + 5 Western dwarfs, exposing Virgo `1e16` clamp & `DDO 70/75` aliases) | First `eROSITA-DE DR1` AQN bounds |
| Kim, Lu & Takhistov (`2508.18344v2`) | `2025-08-25` | Leo T gas heating by gravitational wakes of EDCOs (`M > 1 M_sun ~ 2e33 g`) | Disjoint `10–10^4 g` non-gravitational annihilation regime vs `> 10^33 g` gravitational wakes | Credited (disjoint mass regime) |
| Jiang, Yang & Huang (`2511.23263v2`) | `2025-11-28` | `4,361` MWDD WDs (`0.8–1.4 M_sun`) assuming 100% C/O across all masses | Quantifies the exact `560.0x` O/Ne trigger-energy misclassification bias above `1.05 M_sun` and contrasts Salpeter vs Ideal GR TOV EOS | First quantification of exact `560x` O/Ne bias |
| Majidi+ (`2512.05401v2`, *Glow IV*) | `2025-12-05` | Modified `CLASS` CMB `mu/y` spectral distortion forecasts | Complementary late-Universe multi-wavelength sky-map & Gaia WD survival bounds | Credited (*Glow I–IV* completeness) |
| Murthy+ (`2608.22231v2`) | `2026-08-23` | Milky Way pole (`|b|>80 deg`) GALEX FUV/NUV excess (`165+/-18` FUV, `346+/-34` NUV), claims `100–500 g` AQN fit via naive free-free | Not first on MW poles; exposes `23` unfiltered NGP `-1.00` sentinels in `Murthy+ 2010` (clean `t = -6.4165`, `6.42 sigma` pole asymmetry) + `161.64 CU` `Murthy 2025` dust spread and pivots to external dwarfs | Not first on MW poles; first pole-sentinel/dust systematic refutation |
| Picker, Buchanan, Diamond & Bramante (`2609.05626v1`) | `2026-09-04` | Adopts `1.05 M_sun` C/O cutoff on **9 MWDD WDs** (`27 Gyr`) + extended-MF Macro formalism | **Not first** on the `1.05 M_sun` C/O boundary (explicitly credited); expands verified C/O exposure by **`402.16x`** (`4,639` Gaia WDs = `10,858.23 Gyr`) with Q-branch/Eddington guards & super-heavy anti-Macro bounds | Not first on `1.05 M_sun` cut; first `402.2x` Gaia C/O chord likelihood |

### 8.1 Explicit Attribution & Claim Boundaries (`May Say / Must Not Say / Must Credit`)
- **Retained Scope Boundaries:** (1) We do NOT claim priority on Milky Way diffuse GALEX FUV/NUV AQN tests (`Zhitnitsky 2021/2022`, `Sekatchev+ 2025`, `Murthy+ 2026`); (2) we do NOT claim priority on identifying the `1.05 M_sun` C/O-vs-O/Ne WD ignition boundary (`Picker+ Sep 2026`, `2609.05626v1`); (3) the bonus thermal (`g=0`) eROSITA Leo T limit (`2.335e-6`) is strictly conditional on `(200 g, f_ion=0.03 AO18, Closure I, Cons_Bolt_Spl)` and relaxes above `1` for pure neutral gas (`f_ion=0`) or `FS22` Drude/Mie cooling; (4) Orbital Tomography above `1.05 M_sun` is formally withdrawn (`N3-CE-9`); (5) internal priority/bounty metadata is archived exclusively in `seat-6/`.

## 9. Authoritative Cryptographic Artifact Manifest (Full 64-Hex SHA-256)

| Authoritative Path (`nobel-N3-aqn-skymaps/`) | Size (B) | Exact 64-Hex SHA-256 |
| :--- | :---: | :--- |
| `data/manifest.json` | `15238` | `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3` |
| `seat-1/wave2_real_catalog_report.md` | `15167` | `c311e17d85b05fab8ea265766708dd8e47ef818f056c13ca8e14102640cd0cff` |
| `seat-1/wave2_sparc_galex_matched.json` | `3611961` | `e9f2e81fb54a7db3925bcbc32e9ed13a6c8e5bdf6397d51cb68c585bd0700c27` |
| `seat-1/wave2_gaia_wd_enriched.json` | `6066679` | `842e399dc7f01cd3ba90cc7ef3801e410bdfc36d5ceb33dc6ae1065c26f9b9a8` |
| `seat-1/wave2d_murthy_pole_clean.py` | `38716` | `212fa56e93fe8e53f7ac1771feab43fcdc5bc9a67a37c3ea18294abec448cf79` |
| `seat-1/wave2d_murthy_pole_clean.json` | `20656` | `f23ad244f5c4b1849c32be5e626985e21d47ba91041862576b4a16009c50964f` |
| `seat-1/wave2d_murthy_pole_clean.md` | `8015` | `fd1fccafe9f718aa6e57da0f18b8a432479c1a3661788d61a1676c9820d9adc4` |
| `seat-2/wave2d_reconciled.py` | `162834` | `da3708f3167185aa78dd77f3c6233ea3706bd913f48f31860d4891d07f1d481a` |
| `seat-2/wave2d_common_spec.json` | `193886` | `3b852d6bd6f7d6468b4d2a0c3e1cd48378625d97c1e7b71f7840582d83362e72` |
| `seat-2/wave2d_common_spec_arrays.npz` | `16741` | `81dc578d70cd6bcff56bdf18f397365a69933b718efee7a0b66dda99e9dd880f` |
| `seat-2/wave2d_reconciled_results.json` | `193140` | `ce9c8ae559f320351d43b80db65ec1aa4339b8dcecb2c719150ea406a07be28c` |
| `seat-2/wave2d_reconciled_report.md` | `21950` | `ca3e641278ae0069e4e8a1f948ce278e92b9825badddbf820f54dcc675a70d49` |
| `seat-3/wave2d_jackknife_coverage.py` | `50728` | `7aeaaa65701b592c41cad5b969ddd297ca40152a0e75aa05c910fb3e3ef1cc8b` |
| `seat-3/wave2d_results.json` | `24624` | `ef5bbb8b17505e445f3fae69bb1c76b7962cc13764afd0999e50ad23bde56310` |
| `seat-3/wave2d_report.md` | `9829` | `4768430e6ef9d32b35808a9a15005c49ef76f74cb2374c67ee41e8894aa74053` |
| `seat-4/wave2_redteam_attack.py` | `87610` | `45d72373680461f57fa40b9ec13c806f276441ecffa1eeaaba454725306974ad` |
| `seat-4/wave2_redteam_results.json` | `41113` | `1935ffbe4cde65727a51013fd6499702e062a874e38b846f3a0fb2e9fbff7fe6` |
| `seat-4/wave2_redteam_report.md` | `30202` | `3785c50edee571134bea75452505b3801f151019857e004c816cf5fbcdd7fcd5` |
| `seat-5/wave2d_verify.py` | `180972` | `3ec93ce7432bee5dd4cabd8a67b5de37728423ab0cc11f8d45477fdb92b57415` |
| `seat-5/wave2d_verification_results.json` | `74195` | `7bb885d7f54b2a09de707ffea913979116716baeb3b11c521cb28d3154e57700` |
| `seat-5/wave2d_verification_report.md` | `17604` | `462fd30a34f4cc76d7b4d6fe1a6a96cc51de8b1e636997aeedfdfbaf634c326c` |
| `seat-6/baseline_rubric_and_priority.md` | `46624` | `f3abde6bd78c548a119f9a56fff6e7f6c6d75da8b2f64e19002e9c5f44769858` |

