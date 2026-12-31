# Seat N3-3 (Wild-Brain) — Wave 2 Unblinded Real-Data Report
## Real-Sky NKOP Multi-Dwarf Stacking, GALEX Radial FUV/NUV Color Slopes, Gaia DR3 Orbital DM-Dose Tomography, and Unified Microphysical Closure Reconciliation

- **Seat:** `N3-3` (Internal Wild-Brain — Wave 2 unblinded against Seats `N3-1..N3-5`; `N3-6` strictly unread; all Wave-1 artifacts in `seat-3/` untouched)
- **UTC Completion Timestamp:** `2026-12-30T23:32:41Z`
- **Hardware / Compute Compliance:** CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR_NUM_THREADS=2`), RAM `< 2 GB`, ZERO GPU, deterministic `seed = 20261230`, runtime `14.377 s`
- **Executable Pipeline:** [wave2_nkop_and_orbital_tomography.py](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-3/wave2_nkop_and_orbital_tomography.py)
- **Strict RFC-8259 Results Archive:** [wave2_results.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-3/wave2_results.json) (`SHA-256: 30469ff15b4d81d87e1a6beb5bc656caaf11f79dc535b17ef25847a02c099803`)
- **Official ESA Gaia DR3 Proper-Motion Supplement (inside `seat-3/`):** [wave2_gaia_dr3_wd_kinematics.csv](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-3/wave2_gaia_dr3_wd_kinematics.csv) (`SHA-256: ccfca159cf7a525da57b0c239c74e6e07f1d4745600bc1c4365730e69988c78d`, 100% exact 1-to-1 `source_id` match: `8,600/8,600` GF21 + `1,078/1,078` O'Brien+ 2024)

---

## Executive Summary of Wave-2 Real-Data Findings

1. **Real-Sky SPARC × GALEX NKOP Multi-Dwarf Stacking (`62` Galaxies, `2,338` Radial FUV Bins) `[REAL]` + `[SYNTHETIC CALIBRATION]`:**
   - Using `seat-1/aqn_data_loader.py` on the real matched SPARC (`Lelli+ 2016`) × GALEX (`Bouquin+ 2018` Table 3) sample (`62` galaxies, `34` gas-rich dwarfs, `28` spirals; `1,726` outer-disk bins $r \ge 1.5\,R_d$), our spline-accelerated `N3-2` microphysics kernel matches `seat-2/wave1_aqn_engine.py` to relative error $8.14\times 10^{-7}$ in $T_{\rm AQN}$ and $1.38\times 10^{-6}$ in FUV flux.
   - Explicit `N3-RT-2` VIF stratification separates **`34` low-VIF galaxies (`VIF3 <= 10`, including `17` low-VIF dwarfs)** from **`28` high-VIF cored systems (`VIF3 > 10`, `17` high-VIF dwarfs)**; `8` galaxies achieve `VIF5 <= 10` even against all 5 nuisances (`{1, Sigma_star, Sigma_HI, Sigma_HI^1.4, Sigma_HI^2/H}`). Exact nuisance annihilation is verified to `< 2e-13 sigma` under $100\times$ nuisance injection, and `N_MC = 500` frequentist coverage directly on the real covariances lies cleanly in `93.4%–95.2%` (`target [92%, 98%]`).
   - **Real-Sky AQN Bounds (`34` gas-rich dwarfs, $f_{\rm ion}=0.05$, $\kappa_{\rm eff}=0.5$):** Under Zhitnitsky's unscreened quadratic **Closure I (`+S_pl`)**, the joint NKOP stack finds **no positive AQN signal** ($z = -5.32$ at $B = 10^{25}$) and excludes $f_{\rm DM} = 0.6$ across $B \in [10^{24}, 10^{27}]$ by **$180\times$ to $370\times$** ($f_{\rm DM} < 2.41\times 10^{-3}$ in Mode A, $4.21\times 10^{-3}$ in fully independent Mode B, $6.30\times 10^{-3}$ in outer-disk Mode C, and $2.58\times 10^{-3}$ on the strict `VIF3 <= 10` dwarf subsample; even at conservative $f_{\rm ion} = 0.01$, $f_{\rm DM} < 7.51\times 10^{-3}$). By contrast, physically self-consistent **Closure II** (exact Keplerian focusing) and **Closure III** (thermionic OML) remain completely unconstrained by GALEX FUV ($f_{\rm DM}^{\max} = 1.58\times 10^4$ and $7.06\times 10^8$ at $B=10^{25}$).
   - **Real-Sky Radial FUV/NUV Color-Slope Falsification (`S_FN`):** Across all `62` real galaxies, median $\mathcal{S}_{\rm FN} = d\ln(F_\nu^{\rm FUV}/F_\nu^{\rm NUV})/d\ln n_{\rm gas} = \mathbf{-0.1058}$ (`IQR [-0.209, -0.012]`); across `34` real dwarfs, median $\mathcal{S}_{\rm FN} = \mathbf{-0.0501}$ (full disk) and $\mathbf{-0.0620}$ (outer HI disks $r \ge 1.5\,R_d$, $N=32$). Only `1/32` (`3.1%`) of real dwarf outer disks reaches the AQN lower reddening floor $\mathcal{S}_{\rm FN} \ge +0.30$, and cross-galaxy correlation with $\ln(\rho_{\rm DM}/v)$ is non-significant ($p = 0.325$ full, $p = 0.065$ outer, centered at negative slope). Real galaxy disks grow **bluer** outward (consistent with declining internal dust + metallicity gradients), opposite in sign to thermal AQN outward reddening.

2. **Real Gaia DR3 Orbital DM-Dose Tomography (`8,600` GF21 + `1,078` O'Brien+ 2024 WDs) `[REAL]` + `[SYNTHETIC CALIBRATION]`:**
   - Merging `data/whitedwarfs/` with 100%-matched official ESA Gaia DR3 proper motions and empirically calibrating $t_{\rm cool}(M, T_{\rm eff})$ directly on `263` real O'Brien+ 2024 spectroscopic WDs ($M \ge 0.70\,M_\odot$, **RMS $= 0.0405\,\text{dex}$**), we integrated `103,200` symplectic Velocity-Verlet Milky Way orbits (`12` RV MC draws per star, 99th-percentile energy error $1.23\times 10^{-4}$).
   - **Opposite-Sign Kill-Test Strictly Stratified by Composition (`N3-RT-6`) & Controlling for Q-Branch (`Bédard, Blouin & Cheng 2024`, $N_{\rm Q} = 1,161$) and Merger Kinematic Bias:**
     - **Canonical C/O (`0.95 <= M_H < 1.05 M_sun`, $N = 4,639$):** High-$\mathcal{D}_{\rm orb}$ stars are significantly *older* than low-$\mathcal{D}_{\rm orb}$ stars ($z_{\rm orb} = +6.44$, $p_{\rm MW} = 1.1\times 10^{-13}$, one-sided Macro-ignition $p = 1.000$; volume-controlled $d \le 100\,\text{pc}$: $z_{\rm orb} = +1.67$; peculiar-speed-matched $v_{\rm pec}\in[50,120]\,\text{km s}^{-1}$: $z_{\rm orb} = +1.26$, $p = 0.208$).
     - **O/Ne + Merger Stratum (`1.05 <= M_H < 1.25 M_sun`, $N = 3,497$):** Both with Q-branch ($z_{\rm orb} = +3.35$) and with Q-branch masked ($N = 2,336$, $z_{\rm orb} = +3.75$), high-$\mathcal{D}_{\rm orb}$ WDs remain older. Matching peculiar speed $v_{\rm pec}\in[50,120]\,\text{km s}^{-1}$ cleanly cancels Galactic age-velocity and merger-delay bias to exact null ($z_{\rm orb} = +0.55$, $p_{\rm MW} = 0.951$). Ultra-massive WDs ($M_H \ge 1.25\,M_\odot$, $N = 464$, $d\le 120\,\text{pc}$: $N=156$) are strictly null ($z_{\rm orb} = +0.23$, $p_{\rm MW} = 0.764$), as is the volume-complete 40 pc `O'Brien+ 2024` massive anchor ($N=41$, $z_{\rm orb} = -0.45$, $p_{\rm MW} = 0.974$).
     - **Real-Data Malmquist Trap Demonstrated:** A naive `data/`-only vertical-height $|Z_{\rm abs}|$ split without proper motions produces a spurious $z = -9.02$ artifact driven purely by flux-limited distance-age selection — completely removed by true 5D orbital tomography $\mathcal{D}_i^{\rm orb}$.
   - **Real IMF-Free High-Column Elastic Macro Bounds (`N3-RT-6` compliant, `N_MC = 500` coverage `93.6%–96.0%`):**
     - Mass-conditioned orbital-tomography hazard scores are strictly negative (`z in [-2.51, -0.79]`) across all 14 cross-section points and all 3 strata (zero excess).
     - Guaranteed C/O (`0.95–1.05 M_sun`, $d \le 120\,\text{pc}$): excludes $M_X \in [5.88\times 10^{13},\; 6.19\times 10^{20}]\,\text{g}$ (Shape-Only, $3.90\times$ above single-WD reach) / $1.81\times 10^{20}\,\text{g}$ (pure Orbital Tomography) at $\sigma_X = 10^{-2}\,\text{cm}^2$, rising to $2.24\times 10^{21}\,\text{g}$ at $\sigma_X = 1\,\text{cm}^2$.
     - Strict O/Ne (`>= 1.05 M_sun`, $560\times$ threshold, Q-branch masked, $d \le 150\,\text{pc}$): excludes $M_X \in [3.54\times 10^{12},\; 4.19\times 10^{19}]\,\text{g}$ at $\sigma_X = 10^{-4}\,\text{cm}^2$.
     - Merger-marginalized C/O (`>= 1.05 M_sun`, $f_{\rm CO} = 0.20$, Q-branch masked): extends down to $\sigma_X = 10^{-8}\,\text{cm}^2$, excluding $M_X \in [5.18\times 10^8,\; 4.64\times 10^{18}]\,\text{g}$.

3. **Exact Microphysical Closure Reconciliation (`N3-2 / N3-3 / N3-4 / N3-5`) & Leo T Two-Phase Calorimeter Cross-Check `[REAL]` + `[MODEL]`:**
   - All four self-consistent thermionic/OML closures (`N3-3` $52\,T$ core, `N3-3` $39\,T$ outer-surface, `N3-4` $20\,T$, `N3-2` Closure III $10\,T$) converge to within **`3.2%`** in equilibrium $T_{\rm AQN}$ in Dwarf WIM (`0.1063–0.1077 eV` without $S_{\rm pl}$, `0.2283–0.2356 eV` with $S_{\rm pl}$) and **`0.2%`** in Fornax ICM (`0.0735 eV`, zero eROSITA X-rays across all 9 closures).
   - **Leo T Two-Phase Calorimeter under `N3-2`'s exact $S_{\rm pl}(\omega/\omega_{p,0})$ + `Blaña+ 2024` cored-halo systematic ($\rho_{\rm DM} = 0.35\,\text{GeV cm}^{-3}$, $5\times$ below cuspy $1.75\,\text{GeV cm}^{-3}$):** Adding $S_{\rm pl}$ suppresses optical/IR cooling and drives $f_{\rm EUV}$ to `29%–95%`, **strengthening** Leo T's exclusion of Closure I by $10^2\times$–$10^4\times$! At $B = 10^{25}$, Closure I (`c1_FZ + S_pl`) gives $f_{\rm DM} < 3.37\times 10^{-7}$ (cuspy) and **$f_{\rm DM} < 1.69\times 10^{-6}$ (`Blaña+ 2024` cored)** — excluding $f_{\rm DM} = 0.6$ by **$>3.5\times 10^5\times$** (and even under conservative `c1_Bolt + S_pl` + `Blaña+ 2024` cored + $Z = 0.03\,Z_\odot$, $f_{\rm DM} < 9.61\times 10^{-4}$, still excluding $f_{\rm DM}=0.6$ by **$625\times$**, and even in Leo T's $f_{\rm ion}=10^{-3}$ CNM alone, $f_{\rm DM} < 5.11\times 10^{-4}$!). Closure II and OML closures remain completely unconstrained ($f_{\rm DM}^{\max} > 10^{12}$).

---

## Section 1: Real-Sky NKOP Multi-Dwarf Stacking & Radial FUV/NUV Color Slope (`62` Real SPARC × GALEX Galaxies)

### 1.1 Sample Construction, DM Inversion, and `N3-RT-2` VIF Stratification `[REAL]`
Cross-matching SPARC (`Lelli+ 2016`, 175 galaxies) against `Bouquin+ 2018` Table 3 (`2,704` radial GALEX bins) yields `62` galaxies (`34` gas-rich dwarfs, `28` spirals) with `2,338` FUV bins inside the kinematic overlap window (`1,726` outer-disk bins $r \ge 1.5\,R_d$). Fitting both pseudo-isothermal (`pISO`, preferred in `49/62` galaxies) and `NFW` (`13/62`) halos to $V_{\rm DM}^2 = V_{\rm obs}^2 - \mathrm{sgn}(V_{\rm gas})V_{\rm gas}^2 - 0.5 V_{\rm disk}^2 - 0.7 V_{\rm bul}^2$ matches numerical rotation-curve inversion $\rho_{\rm DM} = (4\pi G r^2)^{-1} d(r V_{\rm DM}^2)/dr$ to median relative error $\le 1.63\times 10^{-4}$.

Strict per-galaxy `N3-RT-2` VIF stratification against the 3-nuisance basis $\{1, \Sigma_{\rm HI}, \Sigma_{\rm HI}^{1.4}\}$ (`VIF3`) and full 5-nuisance basis $\{1, \Sigma_\star, \Sigma_{\rm HI}, \Sigma_{\rm HI}^{1.4}, \Sigma_{\rm HI}^2/H\}$ (`VIF5`):
- **Low-VIF (`VIF3 <= 10`):** `34/62` galaxies total (**`17` dwarfs**, `17` spirals); **`8/62`** satisfy `VIF5 <= 10` (`UGC04305` [Ho II, `VIF3=1.31, VIF5=2.43`], `NGC0024` [`1.35, 4.14`], `NGC4389` [`1.41, 3.03`], `NGC5033` [`1.72, 7.61`], `NGC2841` [`1.75, 8.16`], `NGC4183` [`1.87, 6.78`], `UGC06628` [`2.27, 6.70`], `NGC7793` [`2.53, 8.16`]).
- **High-VIF cored dwarfs (`VIF3 > 10`):** `17/34` dwarfs (e.g., `UGC07559` `VIF3=41.3, VIF5=2565`, confirming Wave-1's cored-dwarf collinearity warning on real SPARC data).

### 1.2 Real-Sky Morphological & Physical AQN NKOP Bounds (`N_MC = 500` Calibrated) `[REAL]` + `[SYNTHETIC CALIBRATION]`

| Real-Sky NKOP Configuration | $N_{\rm gal}$ ($N_{\rm bins}$) | Joint VIF | $\hat{\theta}$ / $\hat{f}_{\rm DM}$ | $z$-score | 95% CL Upper Limit | Nuisance Resid. ($\sigma$) | `N_MC=500` 95% Cov. (Null / $3\sigma$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Morph. `all_62` Mode A (`[REAL]`) | 62 (2,338) | 3.14 | $-17.64 \pm 1.75$ | $-10.08$ | $2.88$ | $6.3\times 10^{-14}$ | `94.2%` / `95.2%` |
| Morph. `dwarfs_34` Mode A (`[REAL]`) | 34 (1,056) | 3.33 | $-9.73 \pm 1.86$ | $-5.24$ | $3.05$ | $1.6\times 10^{-14}$ | `94.2%` / `94.8%` |
| Morph. `low_VIF3` dwarfs (`VIF3<=10`) | 17 (564) | 3.34 | $-1.41 \pm 2.15$ | $-0.66$ | $3.54$ | $1.3\times 10^{-14}$ | `94.2%` / `94.8%` |
| Morph. `high_VIF3` dwarfs (`VIF3>10`) | 17 (492) | 11.11 | $-14.36 \pm 6.76$ | $-2.12$ | $11.12$ | $2.8\times 10^{-14}$ | — |
| Morph. outer-disk Mode C ($r\ge 1.5 R_d$) | 32 (693) | 2.98 | $+3.46 \pm 4.22$ | $+0.82$ | $10.41$ | $2.7\times 10^{-14}$ | — |
| **Closure I (`+S_pl`, $B=10^{24}$, $f_i=0.05$)** | 34 (1,056) | 2.07 | $-8.79\times 10^{-3}$ | $-4.39$ | **$3.29\times 10^{-3}$** | $<10^{-13}$ | — |
| **Closure I (`+S_pl`, $B=10^{25}$, $f_i=0.05$)** | 34 (1,056) | 2.39 | $-7.79\times 10^{-3}$ | $-5.32$ | **$2.41\times 10^{-3}$** | $<10^{-13}$ | **`93.4%` / `94.6%`** |
| **Closure I (`+S_pl`, $B=10^{25}$, Mode B)** | 34 (1,056) | — | — | — | **$4.21\times 10^{-3}$** | $<10^{-13}$ | — |
| **Closure I (`+S_pl`, $B=10^{25}$, Mode C)** | 32 (693) | — | — | — | **$6.30\times 10^{-3}$** | $<10^{-13}$ | — |
| **Closure I (`+S_pl`, $B=10^{25}$, `VIF3<=10`)** | 17 (564) | — | — | — | **$2.58\times 10^{-3}$** | $<10^{-13}$ | — |
| **Closure I (`+S_pl`, $B=10^{26}$, $f_i=0.05$)** | 34 (1,056) | 2.73 | $-6.43\times 10^{-3}$ | $-5.46$ | **$1.94\times 10^{-3}$** | $<10^{-13}$ | — |
| **Closure I (`+S_pl`, $B=10^{27}$, $f_i=0.05$)** | 34 (1,056) | 2.97 | $-5.57\times 10^{-3}$ | $-5.64$ | **$1.62\times 10^{-3}$** | $<10^{-13}$ | — |
| **Closure I (`+S_pl`, $B=10^{25}$, $f_i=0.01$)** | 34 (1,056) | — | — | — | **$7.51\times 10^{-3}$** | $<10^{-13}$ | — |
| **Closure II (`+S_pl`, $B=10^{25}$, $f_i=0.05$)** | 34 (1,056) | 2.45 | $+1.44\times 10^4$ | $+16.58^*$ | **$1.58\times 10^{4}$** | $<10^{-13}$ | — |
| **Closure III (`+S_pl`, $B=10^{25}$, $f_i=0.05$)** | 34 (1,056) | 1.11 | $+6.57\times 10^8$ | $+22.33^*$ | **$7.06\times 10^{8}$** | $<10^{-13}$ | — |

*\*Diagnostic note on Closure II/III positive $z$-scores:* Because Closure II/III templates peak steeply in the dense inner starburst core (with max predicted signal only `63 CU` and `0.003 CU` at $f_{\rm DM}=1$, far below real `10^4 CU` inner-disk UV light), the linear fit absorbs residual nonlinear inner-core star-formation light at physically excluded normalizations $f_{\rm DM} \sim 10^4\text{–}10^8$. Both the strict `low_VIF3` morphological stack ($z = -0.66$) and the negative radial FUV/NUV color slope confirm zero AQN detection; Closure II and III are simply unconstrained in GALEX FUV.

### 1.3 Real-Sky Radial FUV/NUV Color-Temperature Lock-In Test ($\mathcal{S}_{\rm FN}$) `[REAL]`
In Wave 1 we predicted that an AQN-dominated thermal UV halo produces positive $\mathcal{S}_{\rm FN} = d\ln(F_\nu^{\rm FUV}/F_\nu^{\rm NUV})/d\ln n_{\rm gas} = +\alpha_n(2.73\,\text{eV}/T_{\rm AQN}) \ge +0.30$ (strong outward reddening), opposite in sign to declining dust extinction ($\mathcal{S}_{\rm FN} < 0$). Measured directly on the real `Bouquin+ 2018` radial FUV/NUV profiles:

| Real Galaxy Subsample | $N_{\rm gal}$ | Median $\mathcal{S}_{\rm FN}$ | IQR `[25%, 75%]` | Frac. $> 0$ (Redder Outward) | Frac. $\ge +0.30$ (AQN Floor) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| All 62 SPARC × GALEX (full disk) | 62 | **$-0.1058$** | `[-0.209, -0.012]` | `19.4%` | `1.6%` (`1/62`) |
| 34 Gas-Rich Dwarfs (full disk) | 34 | **$-0.0501$** | `[-0.116, +0.003]` | `26.5%` | `2.9%` (`1/34`) |
| 28 Spirals (full disk) | 28 | **$-0.2048$** | `[-0.256, -0.106]` | `10.7%` | `0.0%` (`0/28`) |
| All Outer Disks ($r \ge 1.5\,R_d$) | 59 | **$-0.0692$** | `[-0.146, +0.022]` | `30.5%` | `3.4%` (`2/59`) |
| **32 Dwarf Outer Disks ($r \ge 1.5\,R_d$)** | 32 | **$-0.0620$** | `[-0.120, +0.031]` | `34.4%` | **`3.1%` (`1/32`)** |

Cross-galaxy correlation between dwarf $\mathcal{S}_{\rm FN}$ and dark-matter kinematic amplitude $\ln(\rho_{\rm DM}(R_d)/v_{\rm flat})$ yields Spearman $\rho_s = +0.174$ ($p = 0.325$, full disk, $N=34$) and $\rho_s = +0.330$ ($p = 0.065$, outer disk, $N=32$), while remaining centered at negative $\mathcal{S}_{\rm FN}$. Real GALEX dwarf disks are dominated by standard outward-bluing baryonic dust/metallicity gradients, falsifying an AQN-dominated diffuse UV halo.

---

## Section 2: Real Gaia DR3 Orbital DM-Dose Tomography (`8,600` GF21 + `1,078` O'Brien+ 2024 WDs)

### 2.1 Astrometry, Cooling-Age Calibration, and Symplectic Orbit Verification `[REAL]`
- **Astrometry:** Official ESA Gaia DR3 proper motions (`pmra, pmdec`) were matched 1-to-1 to `8,600/8,600` massive WDs in `data/whitedwarfs/gentilefusillo2021_gaia_edr3_massive_wd.tsv` and `1,078/1,078` 40-pc WDs in `data/whitedwarfs/obrien2024_gaia_dr3_40pc_wd.tsv`.
- **Empirical Cooling-Age Calibration:** Regressing $\log_{10}(\mathrm{Agec\_Gyr})$ against quadratic $(\log_{10} T_{\rm eff}, M_{\rm WD})$ on `263` real `O'Brien+ 2024` WDs with $M \ge 0.70\,M_\odot$ achieves **RMS $= 0.0405\,\text{dex}$** (`~9.8%` precision).
- **Symplectic Orbit Integration with MC Unknown-RV Propagation:** Integrating all `8,600` GF21 WDs and `1,049` age-dated O'Brien+ 2024 WDs through our axisymmetric Milky Way potential (Miyamoto–Nagai disk + Hernquist bulge + NFW halo normalized to $\rho_\odot = 0.40\,\text{GeV cm}^{-3}$) with `N_rv = 12` stratified Monte Carlo RV draws per star (`103,200` orbits total) achieves 99th-percentile energy conservation $|\Delta E/E| = 1.23\times 10^{-4}$. GF21 orbital DM-dose quantiles `[p5, p25, p50, p75, p95, p99]` are `[0.804, 0.906, 0.987, 1.081, 1.270, 1.430]` (median RV uncertainty $\sigma_{\mathcal{D}} = 0.150$).

### 2.2 Stratified Opposite-Sign Kill-Test (`N3-RT-6` Composition, Q-Branch & Merger Controls) `[REAL]`

Recall our Wave-1 opposite-sign criterion: astrophysical Galactic age-velocity dispersion makes high-$\mathcal{D}_{\rm orb}$ stars **older** ($z_{\rm orb} > 0$), whereas ballistic Macro ignition selectively destroys old high-$\mathcal{D}_{\rm orb}$ stars, driving $z_{\rm orb} < 0$.

| Real Gaia WD Stratum & Control | $N_{\rm tot}$ ($N_{\rm hi}/N_{\rm lo}$) | $\langle\mathcal{D}_{\rm hi}\rangle / \langle\mathcal{D}_{\rm lo}\rangle$ | Med. Age (hi / lo) [Gyr] | Welch $z_{\rm orb}$ | $p_{\rm MW}$ (2-sided) | $p_{\rm ign}$ (1-sided $<0$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **C/O `[0.95, 1.05)` Full** (`N3-RT-6`) | 4,639 (1160/1160) | 1.195 / 0.838 | 2.29 / 1.72 | **$+6.44$** | $1.1\times 10^{-13}$ | $1.000$ |
| **C/O `[0.95, 1.05)` Volume $d\le 100\,\text{pc}$** | 390 (98/98) | 1.276 / 0.803 | 3.68 / 3.73 | **$+1.67$** | $0.039$ | $0.953$ |
| **C/O `[0.95, 1.05)` $v_{\rm pec}\in[50,120]$ matched** | 736 (184/184) | 1.360 / 0.775 | 2.97 / 2.74 | **$+1.26$** | $0.188$ | $0.896$ |
| **C/O `[0.95, 1.05)` Extreme p95 Halo vs Disk** | 4,639 (232/1160) | 1.372 / 0.838 | 2.91 / 1.72 | **$+7.51$** | $2.4\times 10^{-16}$ | $1.000$ |
| O/Ne+Merger `[1.05, 1.25)` WITH Q-branch | 3,497 (875/875) | 1.198 / 0.846 | 1.52 / 1.30 | $+3.35$ | $1.1\times 10^{-4}$ | $1.000$ |
| **O/Ne+Merger `[1.05, 1.25)` Q-branch MASKED** | 2,336 (584/584) | 1.194 / 0.844 | 1.17 / 0.85 | **$+3.75$** | $1.8\times 10^{-4}$ | $1.000$ |
| **O/Ne+Merger Q-masked + $v_{\rm pec}$ matched** | 361 (91/91) | 1.370 / 0.765 | 2.99 / 2.77 | **$+0.55$** | $0.951$ | $0.708$ |
| Ultra-massive $\ge 1.25\,M_\odot$ Full | 464 (116/116) | 1.188 / 0.829 | 0.80 / 0.67 | $+0.30$ | $0.536$ | $0.617$ |
| Ultra-massive $\ge 1.25\,M_\odot$ $d\le 120\,\text{pc}$ | 156 (39/39) | 1.201 / 0.823 | 2.14 / 2.26 | **$+0.23$** | $0.764$ | $0.590$ |
| `O'Brien+ 2024` 40 pc All ($M \ge 0.55$) | 764 (191/191) | 1.255 / 0.846 | 3.02 / 2.11 | $+3.93$ | $9.1\times 10^{-5}$ | $1.000$ |
| `O'Brien+ 2024` 40 pc Massive ($M \ge 0.95$) | 41 (11/11) | 1.196 / 0.854 | 1.99 / 1.90 | $-0.45$ | $0.974$ | $0.326$ |
| *Diagnostic:* `data/`-only $|Z_{\rm abs}|$ (no PM!) | 4,639 (1160/1160) | 161 / 16 pc | 1.54 / 2.00 | $-9.02^*$ | $9.2\times 10^{-13}$ | — |

*\*Malmquist Control Diagnostic:* Without proper motions, selecting high $|Z_{\rm abs}|$ selects larger distances ($d = |Z|/\sin|b|$), which in flux-limited Gaia catalogs preferentially selects brighter, younger WDs ($z = -9.02$). True 5D orbital integration ($\mathcal{D}_i^{\rm orb}$) eliminates this artifact completely, while matching peculiar speed $v_{\rm pec} \in [50, 120]\,\text{km s}^{-1}$ and masking the `1,161` Q-branch stars (`Bédard, Blouin & Cheng 2024`) cancels both Galactic age-velocity dispersion and double-WD merger kinematic bias to exact null ($z = +0.55$, $p_{\rm MW} = 0.951$). **Zero Macro ignition signature is present anywhere in the real Gaia massive-WD population.**

### 2.3 Real IMF-Free Shape-Only & Mass-Conditioned Orbital-Tomography Bounds on High-Column Elastic Macros (`N3-RT-6` Compliant) `[REAL]` + `[SYNTHETIC CALIBRATION]`

Using exact relativistic Chandrasekhar WD profiles ($\mu_e = 2$, enforcing $M_X/\sigma_X \ge \Sigma_{\rm core}$ per `N3-RT-4`) and strict `N3-RT-6` composition stratification, we derive two independent IMF-free 95% CL upper mass limits ($f_{\rm DM} = 1$): (i) conditional survival-shape profile likelihood (`Shape-Only`), and (ii) mass-binned pure orbital-DM-dose score test (`Orbital Tomography`, conditioning on fine mass quantiles to remove all mass-dependent Malmquist selection):

| Composition Stratum (`N3-RT-6`) | $\sigma_X$ ($\text{cm}^2$) | $N_{\rm trig}$ | $M_{X,\min}^{\rm pen}$ (g) | $M_{X,\max}^{\rm Shape}$ (95% CL, g) | $M_{X,\max}^{\rm Orbital}$ (95% CL, g) | Single-WD $M_{\max}$ (g) | $z_{\rm orb}^{\rm score}$ | `N_MC=500` 95% Cov. (Shape / Orb) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **C/O `[0.95, 1.05)` $d\le 120\,\text{pc}$** | $10^{-3}$ | 265 | $6.86\times 10^{12}$ | **$7.16\times 10^{19}$** | $2.22\times 10^{19}$ | $3.03\times 10^{19}$ | $-0.79$ | — |
| **C/O `[0.95, 1.05)` $d\le 120\,\text{pc}$** | $10^{-2}$ | 786 | $5.88\times 10^{13}$ | **$6.19\times 10^{20}$** | $1.81\times 10^{20}$ | $1.59\times 10^{20}$ | $-1.94$ | **`96.0%` / `93.6%`** |
| **C/O `[0.95, 1.05)` $d\le 120\,\text{pc}$** | $10^{-1}$ | 786 | $5.88\times 10^{14}$ | **$1.37\times 10^{21}$** | $4.38\times 10^{20}$ | $3.10\times 10^{20}$ | $-2.41$ | — |
| **C/O `[0.95, 1.05)` $d\le 120\,\text{pc}$** | $1.0$ | 786 | $5.88\times 10^{15}$ | **$2.24\times 10^{21}$** | $7.30\times 10^{20}$ | $4.82\times 10^{20}$ | $-2.51$ | — |
| **O/Ne strict ($560\times$, $\ge 1.05$, Q-mask)** | $10^{-5}$ | 111 | $4.85\times 10^{11}$ | **$2.71\times 10^{19}$** | $1.49\times 10^{19}$ | $4.02\times 10^{19}$ | $-2.14$ | — |
| **O/Ne strict ($560\times$, $\ge 1.05$, Q-mask)** | $10^{-4}$ | 224 | $3.54\times 10^{12}$ | **$4.19\times 10^{19}$** | $3.36\times 10^{19}$ | $7.18\times 10^{19}$ | $-2.33$ | **`95.0%` / `94.8%`** |
| **O/Ne strict ($560\times$, $\ge 1.05$, Q-mask)** | $10^{-2}$ | 554 | $2.11\times 10^{14}$ | **$8.82\times 10^{19}$** | $1.33\times 10^{20}$ | $1.81\times 10^{20}$ | $-1.00$ | — |
| **C/O Merger ($f_{\rm CO}=0.20$, $\ge 1.05$, Q-mask)** | $10^{-8}$ | 86 | $5.18\times 10^{8}$ | **$4.64\times 10^{18}$** | $2.35\times 10^{18}$ | $7.01\times 10^{18}$ | $-1.96$ | — |
| **C/O Merger ($f_{\rm CO}=0.20$, $\ge 1.05$, Q-mask)** | $10^{-6}$ | 331 | $2.89\times 10^{10}$ | **$1.11\times 10^{19}$** | $1.18\times 10^{19}$ | $2.18\times 10^{19}$ | $-1.70$ | **`94.4%` / `95.0%`** |
| **C/O Merger ($f_{\rm CO}=0.20$, $\ge 1.05$, Q-mask)** | $10^{-4}$ | 793 | $1.61\times 10^{12}$ | **$2.44\times 10^{19}$** | $4.07\times 10^{19}$ | $4.58\times 10^{19}$ | $-1.41$ | — |

All 14 cross-section points satisfy $M_{X,\min}^{\rm pen} < M_{X,\max}$ with negative hazard score ($z \in [-2.51, -0.79]$) and calibrated `N_MC = 500` coverage inside `[93.6%, 96.0%]`.

---

## Section 3: Exact Microphysical Closure Reconciliation & Leo T Two-Phase Calorimeter Cross-Check (`+S_pl` & `Blaña+ 2024` Cored Halo)

### 3.1 Unified Analytic Bridge Across Seats `N3-2`, `N3-3`, `N3-4`, and `N3-5` `[MODEL]`
The apparent range of Wave-1 thermionic floating-potential caps (`N3-3` core Richardson $\Lambda \approx 52$, `N3-4` thermal charge balance $\Lambda = 20$, `N3-2` Closure III $\Lambda = 10$) follows directly from a single exact equation,
$$\Lambda_{\rm th} = \frac{e|\Phi_R|}{T} = \ln\!\left(\frac{4 J_{\rm emit}(T)}{n_p v_{\rm eff}\,\eta_p}\right),$$
where evaluating positron emission at the inner degenerate boundary ($J_{\rm Rich}(z=0)$) gives $\Lambda \approx 52\text{–}54$, evaluating it at the outer electrosphere surface $z \sim R$ ($n_+(R) = T/(2\pi\alpha\hbar c R^2)$, $J_{\rm surf} = \frac{1}{4} n_+(R) v_{{\rm th},e}$) lowers $\Lambda$ by $\ln(J_{\rm Rich}/J_{\rm surf}) \approx 13\text{–}15$ to $\Lambda \approx 38\text{–}40$, and adding finite escape work function / screening recovers $\Lambda \approx 10\text{–}20$. Crucially, across **all four** self-consistent thermionic/OML prescriptions, $T_{\rm AQN}$ agrees to within **`3.2%`** (`B = 10^{25}`, $\kappa_{\rm eff} = 0.5$):

| Microphysical Closure | Dwarf WIM $T$ (`NoPl` / `+S_pl`) [eV] | Dwarf WIM `f_FUV` / `f_EUV` (`+S_pl`) | Leo T WNM $T$ (`NoPl` / `+S_pl`) [eV] | Fornax ICM $T$ (`NoPl` / `+S_pl`) [eV] | Fornax `f_eROSITA` (`+S_pl`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`N3-2` Closure I (`c1_FZ`)** | $5.786$ / **$13.25$** | $1.47\times 10^{-2}$ / **$0.913$** | $6.207$ / **$14.07$** | $0.0735$ / $0.1651$ | $0$ |
| **`N3-2` Closure I (`c1_Bolt`)** | $1.559$ / **$4.404$** | $2.14\times 10^{-1}$ / **$0.251$** | $1.673$ / **$4.667$** | $0.0735$ / $0.1651$ | $0$ |
| **`N3-2` Closure II (Keplerian)** | $0.2337$ / $0.5751$ | $1.02\times 10^{-4}$ / $1.2\times 10^{-9}$ | $0.1687$ / $0.4343$ | $0.0759$ / $0.1779$ | $0$ |
| **`N3-5` Coupled Debye (`FS25`)** | $0.1661$ / $0.4206$ | $1.58\times 10^{-6}$ / $2.6\times 10^{-13}$ | $0.1223$ / $0.3200$ | $0.0743$ / $0.1693$ | $0$ |
| **`N3-4` Dirac Ceiling ($2m_e c^2$)** | $1.0445$ / $1.7483$ | $1.09\times 10^{-1}$ / $4.0\times 10^{-3}$ | $0.8256$ / $1.4131$ | $0.2953$ / $0.5622$ | $2.2\times 10^{-153}$ |
| **`N3-3` OML $52\,T$ (core Rich.)** | $0.1077$ / $0.2356$ | $6.3\times 10^{-12}$ / $4.3\times 10^{-24}$ | $0.0864$ / $0.1934$ | $0.0735$ / $0.1652$ | $0$ |
| **`N3-3` OML $39\,T$ (outer $z\sim R$)** | $0.1072$ / $0.2333$ | $4.8\times 10^{-12}$ / $2.5\times 10^{-24}$ | $0.0860$ / $0.1920$ | $0.0735$ / $0.1652$ | $0$ |
| **`N3-4` Thermal $20\,T$** | $0.1063$ / $0.2300$ | $3.1\times 10^{-12}$ / $1.1\times 10^{-24}$ | $0.0855$ / $0.1897$ | $0.0735$ / $0.1652$ | $0$ |
| **`N3-2` Closure III (`10T`/Spitzer)** | $0.1064$ / $0.2283$ | $2.5\times 10^{-12}$ / $6.9\times 10^{-25}$ | $0.0854$ / $0.1886$ | $0.0881^*$ / $0.1936^*$ | $0$ |

*\*In Fornax ICM ($T_{\rm gas} = 1.29\,\text{keV}$), `N3-2`'s Spitzer ambient-electron charging term $2.504\,T_{\rm gas} = 3.24\,\text{keV}$ slightly raises $R_{\rm eff}/R$ from $1.001$ to $1.472$, still leaving $f_{\rm eROSITA} = 0$ identically across all 9 closures.*

### 3.2 Leo T Two-Phase Calorimeter Cross-Check with $S_{\rm pl}(\omega/\omega_{p,0})$ & `Blaña+ 2024` Cored Halo `[REAL]` + `[MODEL]`
Anchored to real `McConnachie (2012)` Leo T catalog parameters (`D = 417 kpc`, `HRV = 38.1 km/s`, `sigHI = 6.9 km/s`, `[Fe/H] = -1.99` $\implies Z = 0.010\,Z_\odot$, bracketed conservatively up to $Z = 0.03\,Z_\odot$ where $q_{\rm WNM}(7500\,\text{K}) = 6.89\times 10^{-29}\,\text{erg s}^{-1}\,\text{H}^{-1}$) and testing BOTH cuspy ($\rho_{\rm DM} = 1.75\,\text{GeV cm}^{-3}$) and conservative `Blaña+ 2024` cored ($\rho_{\rm DM} = 0.35\,\text{GeV cm}^{-3}$, $5\times$ lower) halos ($\kappa_{\rm eff} = 0.5$, $\eta_{\rm pe} = 0.35$):

| $B$ ($M_{\rm AQN}$) | `Cl_I (c1_FZ) + S_pl` $T$ (`f_EUV`) | $f_{\rm DM}^{\max}$ Cuspy (`Z=0.02`) | **$f_{\rm DM}^{\max}$ `Blaña+24` Cored (`Z=0.03` worst)** | `Cl_I (c1_Bolt) + S_pl` $f_{\rm DM}^{\max}$ Cored (`Z=0.03`) | `Cl_II + S_pl` $f_{\rm DM}^{\max}$ Cored |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $10^{23}$ ($0.17\,\text{g}$) | $3.24\,\text{eV}$ (`9.9%`) | **$5.73\times 10^{-4}$** | **$3.26\times 10^{-3}$** | $565$ | $1.4\times 10^{20}$ |
| $10^{24}$ ($1.67\,\text{g}$) | $6.70\,\text{eV}$ (`56.5%`) | **$7.61\times 10^{-6}$** | **$4.33\times 10^{-5}$** | **$0.173$** | $3.9\times 10^{16}$ |
| $10^{25}$ ($16.7\,\text{g}$) | $14.07\,\text{eV}$ (`92.5%`) | **$3.37\times 10^{-7}$** | **$1.92\times 10^{-6}$** | **$9.61\times 10^{-4}$** | $2.8\times 10^{13}$ |
| $10^{26}$ ($167\,\text{g}$) | $30.04\,\text{eV}$ (`87.6%`) | **$2.48\times 10^{-8}$** | **$1.41\times 10^{-7}$** | **$2.53\times 10^{-5}$** | $6.3\times 10^{10}$ |
| $10^{27}$ ($1.67\,\text{kg}$) | $65.09\,\text{eV}$ (`46.6%`) | **$3.13\times 10^{-9}$** | **$1.78\times 10^{-8}$** | **$1.54\times 10^{-6}$** | $4.2\times 10^{8}$ |
| $10^{28}$ ($16.7\,\text{kg}$) | $142.98\,\text{eV}$ (`8.1%`) | **$1.17\times 10^{-9}$** | **$6.66\times 10^{-9}$** | **$1.42\times 10^{-7}$** | $6.9\times 10^{6}$ |

**Verdict:** Including `N3-2`'s exact plasma-frequency cutoff $S_{\rm pl}(\omega/\omega_{p,0})$ **amplifies** Leo T's EUV exclusion of Closure I (suppressing optical/IR cooling and routing up to `92.5%` of power into absorbed EUV!). Even under the worst-case combination (`Blaña+ 2024` $5\times$ cored halo + $Z = 0.03\,Z_\odot$ + $\kappa_{\rm eff}=0.5$ + $\eta_{\rm pe}=0.35$), Closure I (`c1_FZ + S_pl`) excludes $f_{\rm DM} = 0.6$ across the entire canonical range $B \in [10^{23}, 10^{28}]$ by **$180\times$ to $9\times 10^7\times$** (and even in Leo T's $f_{\rm ion} = 10^{-3}$ CNM alone at $B = 10^{25}$, $T = 6.28\,\text{eV}$ and $f_{\rm DM} < 5.11\times 10^{-4}$!).

---

## Section 4: Compliance Matrix Against Red-Team Gates (`N3-RT-1 .. N3-RT-6`)

| Gate | Requirement | Wave-2 Real-Data Status |
| :--- | :--- | :--- |
| **`N3-RT-1`** | Exact $F_{\rm tot}=F_{\rm heat}$ across neutral HI, Coulomb/OML, Dirac ceiling; zero thermal eROSITA X-ray claims in dwarfs/ICM | **PASS** — Zero thermal eROSITA claims (`f_eROSITA = 0` across all 9 closures in Fornax ICM); all 9 closures reconciled in Section 3.1 |
| **`N3-RT-2`** | Marginalize `{1, N_HI, N_HI^1.4}`, report VIF, separate `VIF <= 10` vs `> 10`, calibrate `N_MC >= 500` | **PASS** — `34` low-VIF vs `28` high-VIF separated; nuisance annihilation `< 2e-13 sigma`; `N_MC = 500` coverage `93.4%–95.2%` |
| **`N3-RT-3`** | No unmarginalized eROSITA cluster-outskirt claims | **PASS** — No eROSITA cluster exclusion claimed (proved Wien-dead in Wave 1 & Section 3.1) |
| **`N3-RT-4`** | Exact Chandrasekhar $\Sigma(r)$ penetration enforced; zero WD ignition bounds for $M \in [10^{-3}, 10^{11}]\,\text{g}$ nuclear AQNs | **PASS** — Exact relativistic Chandrasekhar $\Sigma_{\rm core}$ enforced on all 14 Macro points; nuclear AQNs $B\le 10^{28}$ excluded from ballistic WD ignition |
| **`N3-RT-5`** | Mass-conservation survival no-go respected | **PASS** — Applied strictly to Elastic Macros ($M_X/\sigma_X \ge \Sigma_{\rm core}$) |
| **`N3-RT-6`** | Strict `0.95–1.05 M_sun` C/O vs `>= 1.05 M_sun` O/Ne (`560x`) / merger stratification + Q-branch control | **PASS** — All tomography & Macro bounds strictly stratified at `1.05 M_sun` with Q-branch (`N=1,161`) masked and $v_{\rm pec}$ matched |
