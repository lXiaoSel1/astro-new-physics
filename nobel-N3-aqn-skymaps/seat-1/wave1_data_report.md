# Seat N3-1 Wave-1 Data, Loader & Literature Radar Report

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Seat:** N3-1 (Multi-Wavelength Sky-Map & Catalog Data Hunter)
- **Date (UTC):** 2026-12-30
- **Hardware / Scope Compliance:** Strictly inside `d:\AIForMath\projects\astro-new-physics\nobel-N3-aqn-skymaps\`; CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR_NUM_THREADS=2`), RAM `< 2 GB`, ZERO GPU.
- **Total Data Archive Size:** **19.747 MB** across **16 primary datasets** (`< 1.32%` of the 1,500 MB cap).
- **Manifest:** [`data/manifest.json`](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/data/manifest.json) — SHA-256: `ecca1bfc2588090e2ffd7019aede2a387faeade90c6042167540323a796cad86`.
- **Verified Loader:** [`seat-1/aqn_data_loader.py`](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-1/aqn_data_loader.py) — self-tested (`[PASS]` across all 16 datasets, `0` schema errors, `0` unexpected NaNs).
- **Windows ACL Hygiene:** Verified via `icacls "...\data" /grant "*S-1-5-32-545:(OI)(CI)R" "*S-1-1-0:(OI)(CI)R" /T /C /Q` -> **`Successfully processed 23 files; Failed processing 0 files`** (`BUILTIN\Users` & `Everyone` read access on 100% of files and folders).

---

## 1. Verified Primary Datasets Inventory (`data/`)

| Pillar | Dataset ID | File (`data/...`) | Rows | Cols | MB | Primary Source / Filter | SHA-256 (first 16 hex) |
|---|---|---|---:|---:|---:|---|---|
| **A. SPARC & Dwarfs** | `sparc_table1` | `sparc/SPARC_Lelli2016c.mrt` | 175 | 21 | 0.028 | `astroweb.cwru.edu/SPARC/` (Lelli+ 2016, `1606.09251`) | `5aa0501f6b0d881f` |
| **A. SPARC & Dwarfs** | `sparc_mass_models` | `sparc/MassModels_Lelli2016c.mrt` | 3,391 | 11 | 0.270 | `astroweb.cwru.edu/SPARC/` (full radial $V_{\rm obs}, V_{\rm gas}, V_{\rm disk}, V_{\rm bul}$) | `9108994b12cc401b` |
| **A. SPARC & Dwarfs** | `hunter2012_littlethings` | `dwarfs/hunter2012_littlethings.tsv` | 41 | 38 | 0.018 | VizieR `J/AJ/144/134/galaxies` (Hunter+ 2012, `1208.5834`) | `220437c5d45e6984` |
| **A. SPARC & Dwarfs** | `mcconnachie2012_localgroup` | `dwarfs/mcconnachie2012_localgroup.tsv` | 102 | 97 | 0.103 | VizieR `J/AJ/144/4/catalog` (incl. Leo T, NGC 3109, WLM, Draco, Sculptor, Fornax) | `72f7f7221e6490b4` |
| **B. GALEX FUV/NUV** | `lee2011_lvls_sample` | `galex/lee2011_lvls_sample.tsv` | 463 | 37 | 0.129 | VizieR `J/ApJS/192/6/sample` (Lee+ 2011 LVLS, `1009.4705`) | `8d367a6fabb75095` |
| **B. GALEX FUV/NUV** | `lee2011_lvls_table3` | `galex/lee2011_lvls_table3.tsv` | 258 | 14 | 0.022 | VizieR `J/ApJS/192/6/table3` (LVL-aperture FUV/NUV; 255 measured) | `fcbe755fe6c99da5` |
| **B. GALEX FUV/NUV** | `gildepaz2007_galex_atlas` | `galex/gildepaz2007_galex_atlas.tsv` | 1,034 | 87 | 0.634 | VizieR `J/ApJS/173/185/galex` (Gil de Paz+ 2007 GALEX Atlas) | `fd953c637caab985` |
| **B. GALEX FUV/NUV** | `bouquin2018_s4g_galex_table1` | `galex/bouquin2018_s4g_galex_table1.tsv` | 1,931 | 28 | 0.454 | VizieR `J/ApJS/234/18/table1` (Bouquin+ 2018, `1710.00955`) | `f70b945e9eea6965` |
| **B. GALEX FUV/NUV** | `bouquin2018_sparc_radial_profiles` | `galex/bouquin2018_sparc_galex_radial_profiles.tsv` | 2,704 | 23 | 0.406 | VizieR `J/ApJS/234/18/table3` filtered to **62 SPARC galaxies** ($\mu_{\rm FUV}(r), \mu_{\rm NUV}(r)$) | `a9f8901f47c44be2` |
| **B. GALEX FUV/NUV** | `murthy2010_galex_diffuse_sky` | `galex/murthy2010_galex_diffuse_sky.tsv` | 31,902 | 11 | 2.332 | VizieR `J/ApJ/724/1389/table1` (Murthy+ 2010, `1009.4530`, CU all-sky) | `a266be5fb551a575` |
| **B. GALEX FUV/NUV** | `murthy2014_all_galex_visits` | `galex/murthy2014_all_galex_visits.fit.gz` | 100,865 | 6 | 5.502 | Zenodo `10.5281/zenodo.13337911` (Murthy 2014, `1406.5680`, visit exposure index) | `e8045dcd6d6f301b` |
| **B. GALEX FUV/NUV** | `murthy2025_ngp_dust_params` | `galex/murthy2025_ngp_dust_params.csv` | 5,992 | 4 | 0.252 | Zenodo `10.5281/zenodo.15295073` (Murthy 2025 NGP dust-scatter grid) | `7cee2dcfd4636ec2` |
| **C. eROSITA-DE DR1** | `bulbul2024_erass1_clusters` | `erosita/bulbul2024_erass1_clusters.tsv` | 12,247 | 44 | 4.692 | VizieR `J/A+A/685/A106/emain` (Bulbul+ 2024, `2402.08452`, 0.2–2.3 keV) | `f737dd074a5e7b7d` |
| **C. eROSITA-DE DR1** | `merloni2024_erass1_target_fields` | `erosita/merloni2024_erass1_target_fields.tsv` | 888 | 49 | 0.623 | VizieR `J/A+A/682/A34/erass1-m` (Merloni+ 2024, `2401.17274`, 15 Western-sky cones) | `0ef7b106d18881ec` |
| **D. Gaia White Dwarfs** | `gentilefusillo2021_gaia_edr3_massive_wd` | `whitedwarfs/gentilefusillo2021_gaia_edr3_massive_wd.tsv` | 8,600 | 42 | 3.855 | VizieR `J/MNRAS/508/3877/maincat` (`Pwd>0.75`, `MassH>=0.95`, `RPlx>10`, `2106.07669`) | `d37f7638ca3e3da5` |
| **D. Gaia White Dwarfs** | `obrien2024_gaia_dr3_40pc_wd` | `whitedwarfs/obrien2024_gaia_dr3_40pc_wd.tsv` | 1,078 | 27 | 0.427 | VizieR `J/MNRAS/527/8687/tablea1` (O'Brien+ 2024, `2312.02735`, 40 pc Gaia DR3 spec WDs) | `c4385d5b3d58c042` |

### Key Verified Cross-Matches & Sample Highlights
- **SPARC ↔ GALEX Radial Spatial Discriminator Sample (`build_sparc_galex_master()`):**
  - **62 SPARC galaxies** (out of 175) have **2,704 real measured radial GALEX FUV & NUV surface brightness bins** (`Bouquin+ 2018`) directly matched to SPARC radial $V_{\rm obs}(r), V_{\rm gas}(r), V_{\rm disk}(r)$ curves! Gas-rich DM-dominated dwarfs include **DDO 168** (38 bins down to $\mu_{\rm FUV}=30.44\,\mathrm{mag/arcsec^2}$), **IC 2574** (83 bins), **UGC 4305 / Ho II** (79 bins down to $31.37$), **UGC 7577** (41 bins down to $32.48$), **UGC 6628** (23 bins down to $32.74$), **DDO 64** (21 bins), **NGC 1705** (20 bins), **UGC 9992** (15 bins), **UGC 4483** (12 bins).
  - **47 SPARC galaxies** match **LVLS** (`Lee+ 2011`), **23** match **Gil de Paz+ 2007**, and **5** match **LITTLE THINGS** (`Hunter+ 2012`: DDO 154, DDO 168, NGC 2366, NGC 4214, WLM = SPARC `UGCA444`).
- **All-Sky GALEX Diffuse Background (`Murthy+ 2010` + `Murthy 2025`):**
  - 31,902 sky bins (`6,416` at $|b|>60^\circ$); high-latitude median FUV = **380.3 CU**, 10th percentile = **278.2 CU** (matching the latest archival Galactic-pole zero-dust offset **277–284 CU** at 1530 Å reported by Murthy et al. 2026, `arXiv:2608.22231v2`!).
- **eROSITA-DE DR1 Footprint Audit & Target Cones (`Bulbul+ 2024` + `Merloni+ 2024`):**
  - **Critical Sky-Hemisphere Boundary:** eROSITA-DE DR1 covers ONLY the **Western Galactic Hemisphere ($180^\circ \le l \le 360^\circ$)**. Confirmed **inside eROSITA-DE**: **Leo T** ($l=214.9^\circ$, `N(<3') = 0`, closest source `6.06'`, `MLExp1 = 70.1 s`, `min_Flux1 = 4.66e-14 cgs`), **NGC 3109** ($l=262.1^\circ$), **ESO 444-G084** ($l=315.1^\circ$, `N(<3') = 0`), **NGC 1705** ($l=261.1^\circ$, deep `MLExp1 = 652.3 s`), **Sextans A (= DDO 75)** & **Sextans B (= DDO 70)** (`N(<3') = 0`), **F564-V3** (`N(<3') = 0`), **Sculptor / Fornax / Carina dSphs**, **Antlia**, **Fornax Cluster** (`1eRASS J033829.1-352701`, $z=0.0050$, $M_{500}=5.43\times 10^{13}\,M_\odot$, 281 cone sources), **Hydra I / A1060** ($z=0.0114$, 147 cone sources), plus **Virgo/M87** and **Centaurus/A3526** in `Bulbul+ 2024` (307 clusters at $z<0.05$).
  - Confirmed **outside eROSITA-DE (Eastern eROSITA-RU proprietary sky, $0^\circ \le l < 180^\circ$)**: **DDO 154** ($l=35.2^\circ$), **DDO 168** ($l=110.8^\circ$), **WLM** ($l=75.9^\circ$), **IC 1613** ($l=129.7^\circ$), **Draco** ($l=86.4^\circ$), **UGCA 442** ($l=10.7^\circ$). Wave 2 MUST NOT treat Eastern-hemisphere galaxies as eROSITA-DE non-detections!
- **Gaia Massive White Dwarfs (`Gentile Fusillo+ 2021` + `O'Brien+ 2024`):**
  - **8,600** verified massive Gaia eDR3 WDs (`Pwd > 0.75`, `MassH >= 0.95 M_sun`, `RPlx > 10`, **0 NaNs** in core columns): **4,639** in the canonical C/O band (`0.95 <= M_H < 1.05 M_sun`), **3,961** at `M_H >= 1.05 M_sun` (O/Ne + C/O merger regime), `5,912` with `M_H >= 1.00 M_sun`, $T_{\rm eff,H} \in [4409, 139717]\,\mathrm{K}$, median distance `174.1 pc` (`12.9–560.8 pc`).
  - Cross-checkable against **1,078** volume-complete 40 pc Gaia DR3 spectroscopically confirmed WDs (`O'Brien+ 2024`, 43 with $M \ge 0.95\,M_\odot$, 1,049 with cooling ages `Agec_Gyr`).

---

## 2. Critical Upstream Metadata & Unit Hazards Caught (Locked in `aqn_data_loader.py`)

1. **`Bulbul+ 2024` VizieR $10^{14}\times$ Flux Unit-Label Omission:** VizieR's short unit header labels `F500` and `F300kpc` as `mW/m2`, omitting the `10-14` scale factor! Direct cosmological verification $(L_{500}\times 10^{42})/(4\pi d_L^2 F_{500}\times 10^{-14}) \in [0.92, 1.27]$ proves raw `F500`/`F300kpc` are in **$10^{-14}\,\mathrm{erg\,cm^{-2}\,s^{-1}}$**, raw `L500`/`Lbol500` are in **$10^{42}\,\mathrm{erg\,s^{-1}}$**, `M500` in $10^{13}\,M_\odot$, `Mgas500` in $10^{11}\,M_\odot$. Conversely, **`Merloni+ 2024`** `MLFlux1/P1/P2/P3` are **already** in $\mathrm{erg\,cm^{-2}\,s^{-1}}$ (median $5.0\times 10^{-14}$). `aqn_data_loader.py` standardizes both to explicit `*_cgs` columns.
2. **`O'Brien+ 2024` VizieR Unit Typo:** Column `Massc` is mislabeled `'K'` in VizieR's unit row; actual numerical values (`0.613–0.821`) are **$M_\odot$** (renamed `Massc_Msun`).
3. **`Merloni+ 2024` VizieR `MLBkgP3` Unit Typo & Duplicate Aliases:** `MLBkgP3` is mislabeled `'mW/m2'` (actual unit: `ct arcmin^-2`). Also `DDO 70 == Sextans B` and `DDO 75 == Sextans A` in our target table (deduplicate before joint likelihood stacking!).
4. **`Murthy+ 2010` SI-to-CU Identity:** VizieR unit `10+5/m2/s/sr/nm` equals **exactly `1.0 CU`** ($\mathrm{ph\,cm^{-2}\,s^{-1}\,sr^{-1}\,\AA^{-1}}$); `mu_ab_to_cu()` in `aqn_data_loader.py` matches this convention (`30.0 mag/arcsec^2` at 1528 Å $= 152.6\,\mathrm{CU}$).
5. **SPARC Name Aliases & MRT Whitespace:** `WLM` is listed as `UGCA444` in SPARC; `DDO154 = UGC8024`, `DDO168 = UGC8320`, `DDO64 = UGC5272`. `SPARC_Lelli2016c.mrt` data lines drift from header byte offsets, so `load_sparc_table()` uses strict 19-token splitting.
6. **White Dwarf Cooling Halt (Q-Branch $^{22}\mathrm{Ne}$ Distillation — `arXiv:2409.04419`):** Bédard, Blouin & Cheng (2024) showed buoyant $^{22}\mathrm{Ne}$-depleted crystals halt cooling for massive C/O WDs (`M ~ 1.08–1.23 M_sun`) for multi-Gyr delays, directly impacting both exposure time $\tau_{\rm cool}$ and C/O vs O/Ne classification above $1.05\,M_\odot$!

---

## 3. Verified Literature & Public Tool Radar (2015–Dec 2026)

Every arXiv ID and publication/update date below was directly verified against `export.arxiv.org` on **2026-12-30**.

### 3.1 Axion Quark Nuggets (AQN) Theory, Electrosphere & Multi-Wavelength Sky Signatures
| arXiv ID | Pub / Upd | Authors | Title & Key Relevance to Topic N3 |
|---|---|---|---|
| `0907.4715v1` | 2009-07 | Caron & Zhitnitsky | *Bremsstrahlung emission from quark stars* — core electrosphere thermal bremsstrahlung emissivity derivation. |
| `0910.4541v2` | 2009-10 | Forbes, Lawson & Zhitnitsky | *The Electrosphere of Macroscopic "Quark Nuclei"* — foundational electrosphere density & ionization model. |
| `1611.05900v1` | 2016-11 | Lawson & Zhitnitsky | *511 keV Line Emission from Nearby Spherical Dwarf Galaxies* — dwarf-galaxy AQN annihilation morphology. |
| `2004.00632v2` | 2020-04 | Ge, Rachmat, Siddiqui, Van Waerbeke et al. | *X-ray annual modulation observed by XMM-Newton and AQN DM* — soft X-ray AQN claim. |
| `2105.08719v1` | 2021-05 | Zhitnitsky | *Axion Quark Nuggets: theory, observations and future experiments* — canonical review ($B \sim 10^{24}\text{–}10^{28}$). |
| `2108.00652v2` | 2021-08 / 2021-09 | Flambaum & Samsonov | *Radiation from matter-antimatter annihilation in the quark nugget model* — **independent critical audit** of positron cloud & annihilation radiation! |
| `2110.05489v2` | 2021-10 / 2022-03 | Zhitnitsky | *The mysterious diffuse UV radiation and AQN dark matter model* — attributes GALEX/Henry/Murthy FUV excess (~200–300 CU) to AQNs. |
| `2112.07201v2` | 2021-12 | Flambaum & Samsonov | *Thermal and annihilation radiation in the quark nugget model of DM* — critical recalculation of thermal emission vs satellite bounds. |
| `2203.14459v1` | 2022-03 | Flambaum & Samsonov | *Radiation from cold molecular clouds and Sun chromosphere produced by anti-QN DM* — cold dense gas clouds as prime AQN probes. |
| `2302.00010v1` | 2023-01 | Zhitnitsky | *Structure Formation Paradigm and AQN dark matter model* — "chameleon" density-dependent interaction framing. |
| `2312.12500v2` | 2023-12 / 2024-03 | Zhitnitsky | *Neutron Stars as the Dark Matter detectors* — compact-object AQN heating/glitch signatures. |
| `2405.17775v2` | 2024-05 / 2025-01 | Flambaum, Samsonov & Vong | *Manifestation of antiquark nuggets in collisions with the Earth* — neutrino & seismic constraints on antibaryon number $B$. |
| **`2406.12122v2`** | 2024-06 / 2024-10 | Majidi, Liang, Van Waerbeke, Zhitnitsky et al. | ***The Glow of AQN Dark Matter: (I) Large Scale Structures*** — Magneticum hydro sims; broadband EBL/radio-to-X-ray AQN predictions (**CRITICAL PRIORITY BENCHMARK**). |
| **`2406.17946v1`** | 2024-06 | Sommer, Dolag, Böss, Khabibullin, Liang, Van Waerbeke et al. | ***The Glow of AQN Dark Matter: (II) Galaxy Clusters*** — 161 SLOW-simulated clusters vs thermal bremsstrahlung & synchrotron (**CRITICAL FOR CLUSTER X-RAY OVERLAP**). |
| **`2504.15382v2`** | 2025-04 / 2025-11 | Sekatchev, Liang, Majidi, Scully, Van Waerbeke & Zhitnitsky | ***The Glow of AQN Dark Matter: (III) The Mysteries of the Milky Way UV Background*** — FIRE-2 MW sims vs GALEX & New Horizons ALICE (**CRITICAL FOR GALEX FUV OVERLAP**). |
| **`2512.05401v2`** | 2025-12 / 2026-07 | Majidi, Liang, Sekatchev, Van Waerbeke & Zhitnitsky | ***The Glow of AQN Dark Matter: (IV) CMB Spectral and Anisotropy Signatures*** — modified `CLASS` Boltzmann code; $\mu/y$ distortions & optical depth. |
| `2602.10562v2` | 2026-02 / 2026-06 | Liang & Zhitnitsky | *Unidentified falling objects in the LHC as DM signals*. |
| `2603.29904v1` | 2026-03 | Lazanu & Zioutas | *A New Way to Detect Axions from $\mathrm{A\bar{Q}N}$s Captured in the Earth*. |

### 3.2 Macroscopic Dark Matter ("Macros"), White-Dwarf Ignition & Compact Remnants
| arXiv ID | Pub / Upd | Authors | Title & Key Relevance |
|---|---|---|---|
| `1410.2236v5` | 2014-10 / 2015-07 | Jacobs, Starkman & Lynn | *Macro Dark Matter* — canonical $(M_X, \sigma_X)$ parameter space & nuclear-density benchmark. |
| `1505.04444v1` | 2015-05 | Graham, Rajendran & Varela | *Dark Matter Triggers of Supernovae* — foundational WD thermonuclear ignition criterion $E_{\rm dep}(\lambda_{\rm trig}) \ge E_{\rm crit}$. |
| `1805.07381v2` | 2018-05 / 2018-12 | Graham, Janish, Narayan, Rajendran & Riggins | *White Dwarfs as Dark Matter Detectors* — generalizes WD ignition to particle-emitting/annihilating/macro DM. |
| `1911.08883v2` | 2019-11 | Fedderke, Graham & Rajendran | *White Dwarf Bounds on CHAMPs* — exact stopping & heating physics in degenerate C/O cores. |
| `1912.02813v2` | 2019-12 | Bai & Berger | *Nucleus Capture by Macroscopic Dark Matter* (also `1810.04360v3` Dark Quark Nuggets; `2206.07928v1` IceCube Macros). |
| `1912.04053v1` | 2019-12 | Singh Sidhu & Starkman | *Reconsidering astrophysical constraints on macroscopic DM* — conservative hydro update of WD ignition using MWDD. |
| `2006.01200v2` | 2020-06 | Singh Sidhu, Scherrer & Starkman | *Antimatter as Macroscopic Dark Matter* — direct bridge between elastic Macros and annihilating anti-macros/AQNs! |
| `2211.00013v1` | 2022-10 | Smirnov, Goobar, Linden & Mörtsell | *White Dwarfs in Dwarf Spheroidal Galaxies: A New Class of Compact-DM Detectors* — Ca-rich gap transients. |
| `2306.14981v2` | 2023-06 / 2024-06 | Nirmal Raj | *Supernovae and superbursts by dark matter clumps* — C/O WD cores & NS carbon oceans. |
| `2406.17052v2` | 2024-06 | Santarelli, Caplan & Bellinger | *Formation of Sub-Chandrasekhar Mass BHs via Hawking Stars in UFDs* (adjacent compact-remnant DM capture). |
| `2409.04419v1` | 2024-09 | Bédard, Blouin & Cheng | *Buoyant crystals halt the cooling of white dwarf stars* — critical systematic on massive C/O WD ages. |
| **`2511.23263v2`** | 2025-11 / 2026-08 | Jiang, Yang & Huang | ***Multimessenger search strategy for composite DM with WD data and GW detectors*** — **2025/2026 update to WD ignition bounds (MUST AUDIT IN WAVE 2/PRIORITY!)**. |
| `2507.21041v3` & `2606.07505v2` | 2025-07 / 2026-06 | Leung, Walther, Nomoto, Kusenko et al. | *PBH Triggered Type Ia Supernovae I & II* (also `2611.38144v1` Del Grosso, Kusenko, Leung & Rajendran, Nov 2026). |
| `2609.30335v1` | 2026-09 | Yin & Zhang | *Metastable Neutron Stars as Transient-Rate Detectors of Heavy DM*. |
| `2610.30507v1` | 2026-10 | Trivedi, Scherrer & Gurrola | *ULTRAMAN: A Proposed ultrasound detector for macroscopic DM*. |

### 3.3 Observational Benchmarks: GALEX Diffuse UV, eROSITA Soft X-Ray & Gas-Rich Dwarf Heating
| arXiv ID | Pub / Upd | Authors | Title & Key Relevance |
|---|---|---|---|
| `1311.0875v1` | 2013-11 | Hamden, Schiminovich & Seibert | *The Diffuse Galactic Far-Ultraviolet Sky* — GALEX FUV vs HI/dust correlation. |
| `1404.5714v2` | 2014-04 | Henry, Murthy, Overduin & Tyler | *The Mystery of the Cosmic Diffuse UV Background Radiation* — ~300 CU zero-dust offset. |
| `1701.07644v4` | 2017-01 | Akshaya, Murthy, Ravichandran, Henry et al. | *The Diffuse Radiation Field at High Galactic Latitudes* — GALEX NGP/SGP offsets. |
| **`2608.22231v2`** | 2026-08 / 2026-11 | Murthy, Overduin, Manas, Pathak, Saha & Henry | ***The Cosmic Ultraviolet Background at the Galactic Poles*** — archival GALEX offset **277–284 CU (1530 Å)** & **513–520 CU (2360 Å)**! |
| `2609.34955v1` | 2026-09 | Bordoloi, Shalima, Gogoi, Murthy et al. | *FUV diffuse emission as a tracer of Galactic extinction at the NGP*. |
| `1903.12190v3` | 2019-03 / 2021-06 | Wadekar & Farrar | *Gas-rich dwarf galaxies as a new probe of DM interactions* — Leo T radiative cooling floor. |
| `2111.08025v2` & `2211.07668v2` | 2021-11 / 2022-11 | Wadekar & Wang | *Constraints on DM annihilation/decay/compact DM from Leo T & MW gas clouds*. |
| **`2508.18344v2`** | 2025-08 / 2026-03 | Kim, Lu & Takhistov | ***Unified Gas Heating Constraints on Extended DM Compact Objects*** — latest Leo T extended-object heating framework! |
| `2612.19331v1` | 2026-12 | Leane & Sundaresan | *Strong Constraints on Evaporating PBHs & Sub-GeV DM with Interstellar Hα Emission* — adjacent ISM ionization probe! |
| `2401.17274v1` | 2024-01 | Merloni et al. | *SRG/eROSITA eRASS1 First X-ray Catalogues* (~930k sources, `0.2–2.3 keV`). |
| `2402.08452v1` | 2024-02 | Bulbul et al. | *SRG/eROSITA eRASS1 First Catalog of Galaxy Clusters & Groups* (12,247 systems). |
| `2401.17310v3` | 2024-01 | Zheng, Ponti, Locatelli, Sanders et al. | *eROSITA narrowband maps at soft X-ray emission lines* (O VII / O VIII / LHB / CGM). |
| `2410.23345v1` & `2605.02998v1` | 2024-10 / 2026-05 | Yeung, Ponti, Freyberg et al. | *SRG/eROSITA diffuse soft X-ray background I (Local Hot Bubble) & II (eROSITA bubbles)*. |
| `2506.02310v3` | 2025-06 / 2026-01 | Balaji, Cleaver, De la Torre Luque & Michailidis | *Dark Matter in X-rays: Revised XMM-Newton Limits and New Constraints from eROSITA*. |

### 3.4 Adjacent Fields & Public Software Tools Radar
- **Nonlinear Reaction-Diffusion PDEs & Degenerate C/O Detonation:** Dursi & Timmes (`astro-ph/0510367v2`), Sim et al. (`1003.2917v1`), Chamulak, Meakin, Seitenzahl & Truran (`1103.3062v3`), Pakmor et al. (`2203.14990v2`) — exact critical trigger radius $\lambda_{\rm trig}(\rho_c, X_C)$ and spherical shock ignition thresholds vs planar deflagration!
- **Condensed-Matter / Nuclear-Droplet / Strangelet Analogues:** Lynn, Coffey, McGee & Starkman (`2004.01706v2`, chiral nucleon liquid phase), Di Clemente, Drago & Pagliara (`2406.03137v1`, strange dwarfs), You et al. (`2406.00613v1`, compact light-quark-nugget dwarfs).
- **Public Software Tools (Verified Live):**
  - `eROdata` (Egg & Mitchell, Zenodo `21511138`, 2026-07): imports 3D eROSITA event files & IRFs into `Gammapy`.
  - `gPhoton2` v3.0.0b1 (MillionConcepts, Zenodo `24484558`, 2026-11): GALEX photon-level calibration & light curves.
  - `astropy 8.0.3`, `scipy 1.18.1` (`sph_harm_y`), `pandas 3.1.2` — locally installed in `.venv-astro`.

---

## 4. `research-discovery-coverage` Audit Matrix

| Domain / Source | Status | Exact Outcome & Explicit Gaps |
|---|---|---|
| **SPARC Official Server (`astroweb.cwru.edu/SPARC/`)** | **Searched & Acquired** | Full 175-galaxy Table 1 + 3,391-row radial Table 2 downloaded & SHA-256 verified. |
| **VizieR Mirrors (`vizier.china-vo.org`, `vizier.idia.ac.za`)** | **Searched & Acquired** | 12 primary tables downloaded (LVLS, Gil de Paz 2007, Bouquin 2018 Table 1 & SPARC Table 3, Murthy 2010, Hunter 2012, McConnachie 2012, Bulbul 2024, Merloni 2024 target cones, Gentile Fusillo 2021 massive WDs, O'Brien 2024 40 pc WDs). |
| **CDS Strasbourg (`vizier.cds.unistra.fr`, `tapvizier.cds.unistra.fr`)** | **Unavailable (Server 404/Timeout)** | Returned 404 "Page unavailable — CDS" on `/viz-bin/votable` & `/ftp/` and connect timeout on TAP on 2026-12-30; bypassed cleanly via official `vizier.china-vo.org` & `vizier.idia.ac.za` mirrors. |
| **Zenodo Primary Archives (`zenodo.org`)** | **Searched & Acquired** | Acquired Murthy 2014/2024 GALEX visit index (`13337911`) & Murthy 2025 NGP dust-scatter grid (`15295073`). Multi-GB 15" GALEX sky tiles (`13337911`, ~20 GB total) intentionally NOT downloaded (exceeds 1.5 GB cap); Murthy 2010 31,902-bin all-sky CU catalog used instead. |
| **MPE eROSITA Portal (`erosita.mpe.mpg.de`) & NRAO LITTLE THINGS (`science.nrao.edu`)** | **Unavailable (Timeout / Offline Maintenance)** | `erosita.mpe.mpg.de` timed out; `science.nrao.edu` displayed "Services Offline for maintenance". Primary eRASS1 cluster (`Bulbul+ 2024`) & source/background (`Merloni+ 2024`) tables + LITTLE THINGS table (`Hunter+ 2012`) were acquired in full from official VizieR mirrors. Raw eROSITA pixel sky-map FITS (`~several GB`) and raw LITTLE THINGS HI cubes were NOT downloaded (explicit gap: eROSITA diffuse bounds use local `MLBkg1`/`MLBkgP1` + published Zheng/Yeung 2024–2026 diffuse surface brightnesses, not raw event-list re-reduction). |
| **eROSITA-RU Eastern Galactic Sky ($0^\circ \le l < 180^\circ$)** | **Unavailable (Proprietary Data Embargo)** | Public eROSITA-DE DR1 covers ONLY $180^\circ \le l \le 360^\circ$. Eastern-sky dwarfs (`DDO 154`, `DDO 168`, `WLM`, `IC 1613`, `Draco`) lack eROSITA DR1 data; Wave 2 must restrict eROSITA dwarf bounds to Western-sky targets (`Leo T`, `NGC 3109`, `ESO 444-G084`, `NGC 1705`, `Sextans A/B`, `Sculptor/Fornax/Carina`, `Fornax/Hydra I` clusters). |
| **arXiv Live API (`export.arxiv.org`, through Dec 2026)** | **Searched** | Covered AQN theory/sky glow (`Majidi/Sekatchev/Sommer/Zhitnitsky` Parts I–IV 2024–2026; `Flambaum & Samsonov` 2021–2025), Macro-DM & WD ignition (`Graham+`, `Sidhu & Starkman`, `Fedderke+`, `Jiang+ 2025/2026`), Leo T gas heating (`Wadekar+`, `Kim/Lu/Takhistov 2025/2026`), GALEX poles (`Murthy+ 2026`), eROSITA diffuse (`Zheng/Yeung 2024–2026`), WD cooling (`Bédard+ 2024`), C/O detonation PDEs, and quark-liquid analogues. |
| **Not Searched (Explicit Scope Boundaries)** | **Not Searched** | Paid/paywalled non-arXiv journal full-text PDFs; raw HEALPix pixel maps of HI4PI (`> 1 GB` raw) and raw eROSITA event files (`> 5 GB`). |
