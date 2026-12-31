# Seat N3-1 Wave-2 Real-Catalog Confrontation & Enriched Data Handoff Report

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Seat:** `N3-1` (Data & Real-Catalog Lead — Unblinded to `seat-1..5/`; strictly blind to `seat-6/`)
- **Date (UTC):** `2026-12-30`
- **Hardware & Immutability Compliance:** Strictly CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR_NUM_THREADS=2`), RAM `< 2 GB`, ZERO GPU; all Wave-1 artifacts under `seat-1/` and all 16 Wave-1 raw files under `data/` preserved untouched; 1 additive proper-motion file (`0.837 MB`) registered in `data/manifest.json`.
- **Total `data/` Archive Size:** **`20.584 MB`** across **17 primary datasets** (`+ manifest.json` = 18 files, `< 1.38%` of 1,500 MB cap).
- **Windows ACL Verification:** `icacls "...\data" /grant "*S-1-5-32-545:(OI)(CI)R" "*S-1-1-0:(OI)(CI)R" /T /C /Q` -> **`Successfully processed 24 files; Failed processing 0 files`** (`BUILTIN\Users` & `Everyone` read grant verified on 100% of files).

---

## 0. SHA-256 Artifact & Provenance Receipt Table

| Artifact Path | Size | Tag | Strict RFC-8259 | Exact SHA-256 |
|---|---:|:---:|:---:|---|
| `data/whitedwarfs/gentilefusillo2021_gaia_edr3_massive_wd_pm.tsv` | 0.837 MB | `[REAL]` | N/A (TSV) | `a694ef512af2d1e75959ddd92626bb5b4fb963ada669009e0fcbfa9f3f65c781` |
| `data/manifest.json` (updated Wave-2) | 0.015 MB | `[REAL]` | Verified | `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3` |
| `seat-1/wave2_sparc_galex_matched.json` | 3.612 MB | `[REAL]+[MODEL]` | Verified | `e9f2e81fb54a7db3925bcbc32e9ed13a6c8e5bdf6397d51cb68c585bd0700c27` |
| `seat-1/wave2_gaia_wd_enriched.json` | 6.067 MB | `[REAL]+[MODEL]` | Verified | `842e399dc7f01cd3ba90cc7ef3801e410bdfc36d5ceb33dc6ae1065c26f9b9a8` |
| `seat-1/wave2_murthy_pole_audit.json` | 0.019 MB | `[REAL]+[MODEL]` | Verified | `e5131161461ff432b1c6c11dca67224fc1342318f498d5b4c562c790d4362119` |

Reproducible generator scripts written additively in `seat-1/`:
- [`wave2_build_sparc_galex.py`](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-1/wave2_build_sparc_galex.py)
- [`wave2_build_gaia_wd_enriched.py`](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-1/wave2_build_gaia_wd_enriched.py)
- [`wave2_murthy_pole_audit.py`](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-1/wave2_murthy_pole_audit.py)

---

## 1. SPARC × `Bouquin+ 2018` GALEX Real Radial Profile Master (`wave2_sparc_galex_matched.json`)

### 1.1 Construction & `[REAL]` vs `[MODEL]` Boundary
- **`[REAL]` Inputs:** All **62 SPARC galaxies** matched to `Bouquin+ 2018` (`table1` + `table3`: **2,704** real radial GALEX FUV/NUV surface brightness bins, **2,263** strictly overlapping SPARC rotation-curve radii; all **62/62** galaxies have $\ge 6$ overlap bins; **26** are gas-rich dwarfs). Raw SPARC $(r, V_{\rm obs}, e_{V_{\rm obs}}, V_{\rm gas}, V_{\rm disk}, V_{\rm bul}, \Sigma_{\rm disk}, \Sigma_{\rm bul})$ and Bouquin+2018 $(\mathrm{sma}, \mu_{\rm FUV}, e_{\mu_{\rm FUV}}, \mu_{\rm NUV}, e_{\mu_{\rm NUV}}, \mathrm{FN}, \mu_{3.6,\rm corr})$ are preserved verbatim alongside calibrated CU intensities (`I_FUV_CU`, `I_NUV_CU`).
- **`[MODEL]` Derived Quantities:**
  1. Exact spherical DM density inversion $\rho_{\rm DM}(r) = (4\pi G r^2)^{-1} d(r V_{\rm DM}^2)/dr$ (`Ups_disk = 0.5`, `Ups_bul = 0.7`, preserving $\mathrm{sgn}(V_{\rm gas}) V_{\rm gas}^2$) with `N_MC = 200` rotation-curve error propagation (`seed = 20261230`).
  2. Multi-start nonlinear least-squares Burkert (cored) vs NFW (cuspy) fits to $V_{\rm DM}^2(r)$ yielding exact $\Delta\chi^2 = \chi^2_{\rm NFW} - \chi^2_{\rm Bur}$, $r_c$, and $R_{\rm HI}/r_c$: across the 62 galaxies, **25** are `cored` ($\Delta\chi^2 > 4$), **11** are `cuspy` ($\Delta\chi^2 < -4$), and **26** are `ambiguous`.
  3. Exponential HI surface density $\Sigma_{\rm HI}(r)$ anchored exactly to SPARC Table 1's measured $(M_{\rm HI}, R_{\rm HI})$ ($\Sigma_{\rm HI}(R_{\rm HI}) = 1\,M_\odot\,\mathrm{pc}^{-2}$), midplane $n_{\rm HI}(r) = N_{\rm HI}/(2 H_{\rm HI})$ ($H_{\rm HI} = 0.20\,\mathrm{kpc}$ benchmark), stellar $\Sigma_\star(r)$, effective relative encounter velocity $\Delta v(r) = \sqrt{V_{\rm obs}^2 + 3\sigma_{\rm DM}^2}$, and geometric AQN spatial template $t_{\rm AQN}(r) = \rho_{\rm DM}(r) N_{\rm HI}(r) / \Delta v(r)$.

### 1.2 Direct Real-Data Confirmation of Wave-1 Predictions (`N3-3` & `N3-4`)
- **Cored-Dwarf Single-Galaxy VIF Wall Confirmed on Real SPARC Dwarfs:** Across the **26 gas-rich dwarfs**, the median single-galaxy 4-nuisance VIF ($\{1, \Sigma_\star, \Sigma_{\rm HI}, \Sigma_{\rm HI}^{1.4}\}$) is **`214.7`** (range `3.14` to `195,899`), directly validating `N3-4`'s blind synthetic warning!
  - Classic cored dwarfs hit extreme collinearity: **IC 2574** ($\Delta\chi^2 = +403.5$, $R_{\rm HI}/r_c = 0.92$, 80 overlap bins) has $r(\mathrm{AQN}, N_{\rm HI}) = 0.9920$, **`VIF_4 = 32,506`**; **DDO 168** ($\Delta\chi^2 = +56.5$, $R_{\rm HI}/r_c = 1.12$, 37 overlap bins) has $r = 0.9893$, **`VIF_4 = 4,659`**; **UGC 7577** ($R_{\rm HI}/r_c = 0.01$) has **`VIF_4 = 195,899`**.
  - **Extended-HI / Cuspy Relief Subsample Identified for Wave-2 NKOP (`N3-2`/`N3-3`):** Seven gas-rich dwarfs break the single-galaxy wall directly: **UGC 04305 / Ho II** ($R_{\rm HI}/r_c = 10.28$, 62 bins, **`VIF_4 = 3.1`**), **UGC 06628** ($R_{\rm HI}/r_c = 22.55$, **`VIF_4 = 3.3`**), **UGC 06446** ($R_{\rm HI}/r_c = 5.14$, **`VIF_4 = 7.6`**), **UGC 09992** ($R_{\rm HI}/r_c = 10.38$, **`VIF_4 = 7.7`**), **NGC 1705** (cuspy $\Delta\chi^2 = -4.2$, $R_{\rm HI}/r_c = 3.06$, **inside eROSITA-DE DR1 with 652 s exposure**, **`VIF_4 = 8.1`**), **UGC 07690** (`VIF_4 = 18.3`), and **UGC 12732** (cuspy $\Delta\chi^2 = -13.6$, `VIF_4 = 24.1`).
- **Radial FUV–NUV Color-Temperature Lock-In Test (`N3-3` Invention 2.3):** An AQN-dominated thermal UV halo requires strong outward reddening as $n_{\rm gas}$ falls ($d(\mathrm{FUV}-\mathrm{NUV})/d\ln\Sigma_{\rm HI} \approx -0.3\text{ to }-1.7\,\mathrm{mag/e\text{-}fold}$). Across the 26 real gas-rich SPARC dwarfs, the measured median slope is **`+0.025 mag/e-fold`** (slightly *bluer* outward, consistent with normal radial dust/metallicity decline; only `34.6%` have negative sign; e.g., IC 2574 `+0.265`, UGC 4305 `+0.163`, DDO 168 `-0.017`). Real dwarf GALEX profiles show **no** universal AQN outward thermal reddening signature.

---

## 2. Real `Murthy+ 2010` (`31,902` Bins) + `Murthy 2025` (`5,992` NGP Rows) Audit of `Murthy, Overduin+ (2608.22231v2, Nov 2026)`

All benchmark numbers from `2608.22231v2` (`upd 2026-11-10`) and `2405.17775v2` (`upd 2025-01-10`) were re-verified directly against `export.arxiv.org` on `2026-12-30` (`wave2_murthy_pole_audit.json`).

### 2.1 Four Independent Real-Data & Theoretical Tensions Against the AQN Pole Interpretation
1. **Spectral Temperature Contradiction (`[MODEL]` Exact Gould–Maxon–Corman & Plasma Horizon vs `[REAL]` `2608.22231v2`):**
   - `Murthy+ (Nov 2026)` reports residual Galactic-pole excesses of **`165 ± 18 CU`** (`1530 Å`, $8.104\,\mathrm{eV}$) and **`346 ± 34 CU`** (`2360 Å`, $5.254\,\mathrm{eV}$), i.e., photon-unit ratio **`NUV/FUV = 2.097 ± 0.308`** (`2.1 ± 0.5` with systematics).
   - Converting $\frac{dF}{d\omega}$ to exact photon units $I_{\rm CU}(\lambda) \propto \omega \frac{dF}{d\omega}$ yields the exact required AQN temperature $T_{\rm AQN}$:
     - **Exact Gould–Maxon–Corman (`gould_exact`):** **`T_AQN = 2.36 eV`** (`2.11–2.74 eV` 1σ stat; `1.99–3.09 eV` for `2.1 ± 0.5`).
     - **Exact Gould + `N3-2` Plasma Horizon (`gould_plasma`):** **`T_AQN = 1.95 eV`** (`1.82–2.10 eV` stat; `1.76–2.19 eV` sys).
     - **Approximate `FZ08`:** `T_AQN = 1.89 eV` (`1.72–2.12 eV` stat).
   - At Milky Way WIM canonical `Closure I` ($T_{\rm AQN} = 0.87\,\mathrm{eV}$), the predicted `NUV/FUV` ratio is **`15.81`** (`gould_exact`), **`15.06`** (`gould_plasma`), or **`11.71`** (`fz08`) — **$5.6\times\text{ to }7.5\times$ redder** than `2.10 ± 0.31`! Under physically self-consistent `Closure II` ($0.28\,\mathrm{eV}$), `NUV/FUV = 14,735` ($7,000\times$ redder).
2. **Real `Murthy+ 2010` (`31,902` Bins) Hemispheric Pole Asymmetry & Latitude Dependence (`[REAL]`):**
   - At **`|b| >= 80°`** (`366` NGP vs `374` SGP bins), real GALEX diffuse measurements show a **highly significant NGP–SGP asymmetry**:
     - `FUV_CU` median: NGP **`322.2 CU`** (`p10 = 56.0 CU`) vs SGP **`360.7 CU`** (`p10 = 277.3 CU`) $\implies \Delta = -38.6\,\mathrm{CU}$ (**Welch $t = -8.27, p = 8.4\times 10^{-16}$**).
     - `NUV_CU` median: NGP **`344.5 CU`** vs SGP **`352.1 CU`** (Welch $t = -3.49, p = 5.2\times 10^{-4}$).
     - `NUV/FUV` median: NGP **`1.057`** vs SGP **`0.985`** (Welch $t = +5.09, p = 5.7\times 10^{-7}$).
   - Across `|b| >= 30°` (`22,658` bins), `FUV_CU` and `NUV_CU` follow strong plane-parallel DGL cosecant scaling (trimmed 2–98% slopes **`+702.8 ± 6.3 CU`** [$r=+0.603$] and **`+516.7 ± 4.2 CU`** [$r=+0.642$] per unit $\csc|b|$), while **`NUV/FUV` rises systematically from `0.855` (`15°–30°`) to `1.012` (`80°–90°`)** (slope `-0.160 ± 0.004` vs $\csc|b|$, $r = -0.256$).
   - **Baseline Zodiacal/Dust Sensitivity:** Note that `Murthy+ 2010`'s pole `NUV` median is **`348.3 CU`** (`NUV/FUV = 1.012`), whereas `Murthy+ (Nov 2026)` obtains a `513–520 CU` NUV offset (`~170 CU` higher), demonstrating that the claimed `NUV/FUV = 2.1` excess ratio is directly sensitive to zodiacal-light and single-scattering baseline subtraction at `2360 Å`.
3. **Real `Murthy 2025` (`5,992` NGP Grid Rows) Dust-Scatter Systematic Uncertainty (`[REAL]`):**
   - Inside `Murthy+ (Nov 2026)`'s own `1 sigma` FUV box ($a \in [0.54, 0.71]$, $g \in [0.74, 0.83]$; `165` grid rows in `Table_par.csv`), $p_0(a, g)$ spans **`424.8–1217.6 CU/tau`** (`2.87×` spread). At typical NGP FUV optical depth $\tau = 0.10\text{–}0.15$, $S_{\rm dust}$ varies by **`73.5 CU`** (`41.2–114.7 CU` at $\tau=0.10$) to **`106.3 CU`** (`60.4–166.7 CU` at $\tau=0.15$) — **$4.1\times\text{ to }5.9\times$ larger** than the quoted `±18 CU` FUV excess uncertainty! Similarly, inside the `1 sigma` NUV box (`56` grid rows), $S_{\rm dust}(\tau=0.10)$ spans **`50.3 CU`** (`67.3–117.6 CU`).
4. **Direct Mass-Window Collision with `Flambaum, Samsonov & Vong (2405.17775v2, Jan 2025)`:**
   - `Flambaum+ (2405.17775v2)`'s solar/terrestrial neutrino + seismic bounds restrict anti-AQNs to $2\times 10^{24} < A < 8\times 10^{25}$ (**`3.35–133.8 g`**) and $0.1 \lesssim \kappa < 0.25$.
   - This **excludes `81.9%` (log-mass) / `91.5%` (linear-mass)** of `Murthy+ (Nov 2026)`'s claimed `100–500 g` window, leaving only a `[100, 133.8] g` sliver — which also suffers `2–4×` emissivity suppression from $\kappa < 0.25$, AND under `Closure I` is simultaneously excluded by $>10^6\times$ by Leo T CNM/WNM calorimetry (`N3-3`).

---

## 3. Enriched Gaia eDR3 (`8,600` Massive WDs) + `O'Brien+ 2024` (`1,078` 40 pc WDs) (`wave2_gaia_wd_enriched.json`)

### 3.1 Additive Proper-Motion Acquisition & Verification
- Verified that Wave-1 `gentilefusillo2021_gaia_edr3_massive_wd.tsv` omitted proper motions (`pmRA, pmDE`). Pulled ONLY the lightweight matched columns (`WDJname, GaiaEDR3, PM, e_PM, pmRA, e_pmRA, pmDE, e_pmDE`, **`0.837 MB`**, exact **`8,600` rows**, **`0` NaNs**, 1-to-1 join verified on `GaiaEDR3`), registered in `data/manifest.json`, and granted `icacls` read ACLs (`24/24` files passed).

### 3.2 Composition Stratification, Q-Branch Flagging & Exact 3D Galactocentric Kinematics
- **Composition Stratification (`[REAL]` `MassH`, honoring `N3-4` Front 3D O/Ne Trap):**
  - `CO_canonical_0p95_1p05` ($0.95 \le M_H < 1.05\,M_\odot$): **`4,639`** stars (safely below single-star super-AGB O/Ne boundary).
  - `ONe_or_COmerger_1p05_1p20` ($1.05 \le M_H < 1.20\,M_\odot$): **`3,001`** stars (mixed O/Ne + C/O mergers).
  - `ultra_massive_ge_1p20` ($M_H \ge 1.20\,M_\odot$): **`960`** stars (predominantly O/Ne single stars + rare C/O mergers).
- **Q-Branch Cooling-Delay Flags (`Cheng+ 2019`; `Bédard, Blouin & Cheng 2024`, `arXiv:2409.04419v1`):**
  - **`1,493`** stars fall inside the Gaia Q-branch CMD box (`on_Q_branch_CMD`: $1.05 \le M_H \le 1.26$, $12.8 \le M_G \le 14.0$, $-0.10 \le \mathrm{BP}-\mathrm{RP} \le 0.40$); **`1,379`** fall in `in_Q_branch_mass_Teff` ($1.08 \le M_H \le 1.23$, $6500 \le T_{\rm eff,H} \le 14500\,\mathrm{K}$). Wave-2 likelihoods MUST either exclude Q-branch stars or marginalize their multi-Gyr $^{22}\mathrm{Ne}$ buoyant-crystal distillation delay!
- **Empirical Cooling-Age Calibration (`[MODEL]` anchored to `[REAL]` `O'Brien+ 2024` `Agec_Gyr`):**
  - Fitted $\log_{10}(\tau/\mathrm{Gyr}) = c_0 + c_1 \log_{10}(T_{\rm eff}/10^4\,\mathrm{K}) + c_2(M - 1.0)$ directly to `O'Brien+ 2024`'s volume-complete 40 pc Gaia DR3 spectroscopic WDs with $M \ge 0.85\,M_\odot$; **53** stars in `GF21` cross-match directly to `O'Brien+ 2024` (`SpType`, `Comp`, `Agec_Gyr`; 43 massive $\ge 0.95\,M_\odot$ in 40 pc with median `Agec = 1.82 Gyr`, max `9.01 Gyr`).
- **3D Galactocentric Kinematics (`R_sun = 8.2 kpc`, `v_sun = (11.1, 244.48, 7.25) km/s`, unit-tested sign convention):**
  - Median `v_phi_zeroRV` = **`+236.28 km/s`** (5th–95th percentile `[+193.9, +257.3] km/s`), median heliocentric $v_{\rm tan} = 28.6\,\mathrm{km/s}$ (`147` stars $> 100\,\mathrm{km/s}$, `26` stars $> 150\,\mathrm{km/s}$, `6` stars $> 200\,\mathrm{km/s}$).
  - Exact analytical RV sensitivity `dvphi_dvrad` exported for every star: **`2,647`** stars satisfy `|dvphi_dvrad| < 0.40` (RV-insensitive $v_\phi$, $\sigma_{v_\phi}^{\rm RV} < 16\,\mathrm{km/s}$ at $\sigma_{\rm RV} = 40\,\mathrm{km/s}$).
  - Kinematic classes: **`8,176`** thin-disk prograde, **`417`** thick-disk (`174` with $v_\phi < 180\,\mathrm{km/s}$), **`7`** plunging/halo ($v_\phi < 80\,\mathrm{km/s}$, including **`6`** RV-insensitive and **`2`** retrograde $v_\phi < 0$, notably **`WDJ104559.42+590451.32`** at $M_H=1.049\,M_\odot, v_\phi=-192.0\,\mathrm{km/s}$ and **`WDJ152920.53+015442.42`** at $M_H=1.165\,M_\odot, T_{\rm eff}=5006\,\mathrm{K}, v_\phi=+30.8\,\mathrm{km/s}$).
- **First-Look Check of `N3-3` Orbital DM-Dose Tomography (`v_phi < 180` vs `v_phi >= 200 km/s`):**
  - Across ALL three mass strata (including `ultra_massive_ge_1p20_nonQ`), lower-$v_\phi$ thick-disk/halo WDs are **cooler and older** (positive Welch $t$ on $\tau_{\rm cool,est}$: `t = +6.56, p = 3.8e-9` in `0.95–1.05`; `t = +2.83, p = 6.4e-3` in `1.05–1.20`; `t = +0.68, p = 0.50` in `>=1.20 non-Q`; and negative Welch $t$ on $T_{\rm eff,H}$ in every stratum) — **zero** Macro-ignition age-inversion anomaly! Because massive single-star halo WDs cool below Gaia's `RPlx > 10` limit beyond $\sim 100\,\mathrm{pc}$, only `7` stars fall below $v_\phi < 80\,\mathrm{km/s}$ (`1` at $M \ge 1.20\,M_\odot$); therefore Wave-2 `N3-3` orbital-dose tomography has strongest leverage using the continuous $\mathcal{D}_i^{\rm orb}$ spectrum across the `174` $v_\phi < 180\,\mathrm{km/s}$ vs `8,000` $v_\phi \ge 200\,\mathrm{km/s}$ stars rather than a hard $v_\phi < 80$ binary cut.
