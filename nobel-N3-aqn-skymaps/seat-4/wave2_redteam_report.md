# Seat N3-4 — Wave 2 Unblinded Real-Data Adversarial Attack (`N3-CE-1 .. N3-CE-10`)

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Author Role:** Seat N3-4 (Red Team Adversary — Counterexample & Failure-Mode Hunter)
- **Isolation & Provenance Discipline:** Unblinded strictly to `seat-1`, `seat-2`, `seat-3`, `seat-5`, and `data/`; **`seat-6` (`N3-6`) remains strictly blind (zero reads, zero contact)**. All Wave-1 files (`seat-4/wave1_*`) remain 100% untouched.
- **Executable Attack Suite:** `d:\AIForMath\projects\astro-new-physics\nobel-N3-aqn-skymaps\seat-4\wave2_redteam_attack.py` (`2.38 s`, CPU-only, `OMP=MKL=OPENBLAS=NUMEXPR=2`, RAM `< 250 MB`, ZERO GPU)
- **Machine-Readable Audit Output:** `d:\AIForMath\projects\astro-new-physics\nobel-N3-aqn-skymaps\seat-4\wave2_redteam_results.json` (strict RFC-8259 JSON, `allow_nan=False`)

---

## Executive Kill-List Across `N3-CE-1 .. N3-CE-10`

| ID | Tag | Target Peer / Claim Attacked | Core Adversarial Finding | What Remains Alive / Required Wave-2 Fix |
| :--- | :---: | :--- | :--- | :--- |
| **`N3-CE-1`** | `[MODEL]` | `N3-2` $S_{\rm pl}(\omega/\omega_{p,0})$ plasma cutoff & Table 1.5 Closure I–III bridge | **Code-vs-equation bug (`31.25×` cooling inflation):** `seat-2/wave1_aqn_engine.py` (lines 286–290) multiplies $F_{\rm tot}^{\rm FZ}$ (using $c_1^{\rm FZ} = 1.26$) by $S_{\rm pl}(\omega/\omega_{p,0}(c_1^{\rm Bolt}))$ (using $c_1^{\rm Bolt} = 0.127$), failing to cancel $c_1$ and inflating radiative cooling by $(1.26/0.127)^{3/2} = \mathbf{31.25\times}$. Table 1.5 also swapped $c_{1,Q}$ simultaneously, inverting the sign of $S_{\rm pl}$ on Closure I! Fixing $c_1$ consistently **raises** DDO 154 WIM Closure I $T$ from `5.78 -> 23.30 eV` (Bolt) / `32.60 eV` (FZ), raises neutral-HI dwarfs to `0.451–0.453 eV` (still Wien-dead in FUV `10^-5.3` & eROSITA `10^-190`), raises Closure II DDO 154 WIM to `1.11 eV` (`f_FUV = 1.86%`, eROSITA `10^-76.8`), and raises neutral MW CNM to `1.11 eV` (`f_FUV = 1.86%`). | Fix `c1_rad == c1_plasma` in `N3-2` before `N3-5` freeze. eROSITA remains **100% Wien-dead** in dwarfs and Fornax ICM (`T <= 0.393 eV`, `log10 f_eROSITA <= -218.8`) across ALL consistent closures! |
| **`N3-CE-2`** | `[MODEL]` | `N3-3` (`50–56 T`) vs `N3-4` (`20 T`) vs `N3-2` (`10 T`) vs `N3-5` (Debye) floating-potential gap | Across ALL physically self-consistent OML / Richardson / Debye closures ($\Lambda \in [10, 56]$), unsuppressed DDO 154 WIM stays at `0.113–0.125 eV` (`log10 f_FUV <= -23.9`, `log10 f_eROSITA <= -694`); even with consistent $S_{\rm pl}$ it caps at `0.698 eV` (`log10 f_FUV = -3.14`, `log10 f_eROSITA = -122.7`). Fornax ICM caps at `0.393 eV` (`log10 f_eROSITA <= -218.8`). | Floating-potential uncertainty shifts $T_{\rm AQN}$ by $<10\%$ unsuppressed and **never rescues thermal GALEX FUV or eROSITA soft X-rays** under self-consistent OML/Richardson/Debye charging. |
| **`N3-CE-3`** | `[REAL+MODEL]` | `N3-3` Invention 3 Leo T calorimeter claim (*"10× lower $f_{\rm ion}$ leaves Regime IIIb excluded by $>10^3\times$"*) | **Direct refutation:** Because Closure I captures ONLY ambient ions ($n_p = f_{\rm ion} n_{\rm H}$), a $10\times$ drop $f_{\rm ion}: 0.03 \to 0.003$ drops unsuppressed $T_{\rm IIIb}$ from `8.68 -> 2.33 eV` and triggers exponential EUV Wien collapse, relaxing the EUV-only bound by **`1.71×10^4×`** (`f_DM^max: 2.95e-6 -> 0.0505`, only `12×` below `0.6`, NOT `>10^3×`!). At $f_{\rm ion} = 10^{-3}$ (expected inside a $\tau_{\rm EUV} = 1260$ self-shielded HI core), unsuppressed EUV-only collapses by **`3.59×10^7×`** to `f_DM^max = 105.9` (unconstrained!), and the 5% non-thermal $e^\pm$ floor fails at $f_{\rm ion} = 10^{-4}$ (`f_DM^max = 3.73`). Conversely, consistent $S_{\rm pl}$ strengthens Leo T by `12×–1.4×10^5×` down to $f_{\rm ion} = 10^{-3}$ (still failing EUV-only at $10^{-4}$ with `3.92`). | Any Wave-2 Leo T Closure I bound MUST be plotted explicitly as a 2D band over $f_{\rm ion} \in [10^{-4}, 3\times 10^{-2}]$ AND must separate EUV thermal heating from the $5\%$ non-thermal $e^\pm$ Coulomb floor. |
| **`N3-CE-4`** | `[REAL+MODEL]` | Leo T real astrophysical systematics (`Blaña+ 2024`, `Adams & Oosterloo 2018` vs `McConnachie 2012`, HM12 UVB) | Combining `Blaña+ 2024` cored DM halo + 80 pc HI offset ($\rho_{\rm DM}: 1.75 \to 0.45\,\text{GeV/cm}^3$, `3.89×`), $v = 20$ vs $15\,\text{km/s}$ (`8.13×` in Closure I $v^{-51/7}$), $n_{\rm H} = 0.04$ vs $0.07$, $+0.2\,\text{dex}$ metallicity (`1.58×`), and $8000\,\text{K}$ Ly$\alpha$ onset (`2.50×`) at $f_{\rm ion} = 3\times 10^{-3}$ collapses unsuppressed Closure I EUV-only to **`f_DM^max = 4.25×10^5`** (unconstrained!), leaving only the 5% non-thermal floor (`f_DM^max = 0.314`, vanishing below $f_{\rm ion} = 1.5\times 10^{-3}$). Elastic Macro $\sigma_X/M_X$ weakens **`23.6×`** (`11.2 -> 264.3 cm^2/g`). HM12 UVB skin heating consumes `~16.5%` of $q_{\rm WNM}^{\max}$. | Leo T Closure I survives ONLY for $f_{\rm ion} \gtrsim 3\times 10^{-3}$ (with 5% non-thermal floor or consistent $S_{\rm pl}$); elastic Macro Leo T bound degrades to $\sim 264\,\text{cm}^2/\text{g}$ under `Blaña+ 2024`. |
| **`N3-CE-5`** | `[REAL]` | `N3-3` Invention 2 NKOP stacking & outward reddening $\mathcal{S}_{\rm FN} > 0$ on real `62` SPARC × `Bouquin+ 2018` galaxies (`2,704` bins) | On **REAL** outer disks ($r > R_d$): (1) **`33.3%` (`10/30`) of real dwarfs** ALREADY exhibit outward `(FUV-NUV)` reddening — **`23.3%` (`7/30`) at $> +2\sigma$** (`UGC7577 +12.9 sigma`, `NGC300 +11.3 sigma`, `UGC4483 +10.6 sigma`, `DDO168 +8.5 sigma`) — confounding $\mathcal{S}_{\rm FN} > 0$, with marginal DM-proxy correlation ($\rho = 0.468, p = 0.058$) comparable to faint-$\mu_{\rm FUV}$ IMF truncation ($\rho = 0.335, p = 0.070$); (2) running `N3-3`'s actual NKOP Mode A across 27 real dwarfs (`741` bins) produces catastrophic background misspecification (median single-gal $\chi^2_{\rm red} = \mathbf{67.7}$, joint Mode A $\chi^2_{\rm red} = \mathbf{2902.9}$!) and a spurious **`raw Z = -300.0`** (`-5.57` even after $\chi^2$ rescaling). Also caught minor `seat-1` loader omission: `mu36corr` parsed as `str`. | Wave-2 SPARC × GALEX analysis CANNOT use idealized Gaussian photometric covariance or shared Mode A KS/dust slopes across heterogeneous dwarfs; MUST add empirical intrinsic-scatter covariance + per-galaxy outer-disk upper-limit framing (zero discovery claims). |
| **`N3-CE-6`** | `[REAL]` | `Murthy+ (2608.22231)` Galactic-pole residual (`165±18` FUV, `346±34` NUV CU) vs real `Murthy+ 2010` (`31,902` bins) & `Murthy 2025` dust grid (`5,992` params) | (1) **Unitarity Triangle tension:** Observed pole residual gives $L_{\rm FUV}/L_{\rm NUV} = \mathbf{0.2595 \pm 0.0381}$, which is **`5.37 sigma`** (vs `N3-2`) / **`4.38 sigma`** (vs `N3-3`) BLUER than unsuppressed MW-WIM Closure I (`T = 0.87–1.07 eV`, requiring `T = 1.95 eV` unsuppressed or `1.71 eV` consistent $S_{\rm pl}$) and unreachable by Closure II/III; (2) Real `Murthy 2025` dust grid (`1,673` physical `a in [0.3,0.7], g in [0.4,0.8]` models at $\tau = 0.12$) spans **`161.6 CU`** (`54.8–216.4 CU`, median `110.9 CU`) in dust scatter alone — combined with EBL (`60–110 CU`) + two-photon/H$_2$ (`25–65 CU`), mundane astrophysics covers **`85.0–255.8 CU`**, encompassing `165 ± 18 CU`; (3) Real `Murthy+ 2010` correlates tightly with $\csc|b|$ ($\rho = 0.812$ FUV, `0.857` NUV). | Galactic-pole UV residual CANNOT be claimed as an AQN detection; only conservative **upper limits** on AQN MW-halo flux survive (bounding Closure I $B$ / $f_{\rm DM}$ from above). |
| **`N3-CE-7`** | `[REAL+MC]` | Real `eROSITA-DE DR1` (`Bulbul+ 2024` & `Merloni+ 2024`) cluster/dwarf X-ray bounds & data-hygiene traps | (1) **Critical `Bulbul+ 2024` bug:** Virgo/M87 (`1eRASS J123049.2+122332`, `z=0.003`) hits the pipeline clamp at **`M500 = 1.00×10^16 M_sun`** (`R500 = 3272 kpc`, **`50×` overestimate** vs physical `2e14 M_sun`), and `13` clusters at `z < 0.02` have `NaN` `M500`; (2) `Merloni+ 2024` duplicates `Sextans A == DDO 75` (`22/22` shared sources) and `Sextans B == DDO 70` (`19/19` shared); (3) Real soft-band (`0.2–0.5 keV`) LHB/SWCX accounts for **`24.6%–30.6%`** of diffuse counts across 7 Western dwarfs; (4) Non-thermal `g`-channel (`IC-starlight + Ore-Powell 3gamma`) yields real eRASS1 limits **`f_DM^max = 9.37×10^7`** (Leo T) and **`8.15×10^6`** (Fornax, 10% clumping/CXB floor, MC-verified `9.75%`) at $B = 10^{25}$. | Filter `M500 < 1e15` (exclude Virgo from automated `Bulbul+ 24` scaling), deduplicate `DDO 70/75`, and frame eROSITA DR1 strictly as a **null consistency check** (thermal Wien-dead; non-thermal `>10^6×` above `f_DM = 1`). |
| **`N3-CE-8`** | `[REAL+MC]` | Real `GF21` (`8,600` massive WDs) & `O'Brien+ 2024` (`40 pc`, `1,078` WDs): Q-branch halt, `e_MassH` Eddington bias, H/He shift & Malmquist bias | (1) **`43.83%` (`1,076 / 2,455`)** of real `GF21` `1.08–1.23 M_sun` WDs sit inside the `Bédard+ 2024` $^{22}\mathrm{Ne}$ Q-branch cooling-halt strip (`12.8 <= M_G <= 13.7`); (2) Real `GF21` photometric mass errors `e_MassH = 0.130–0.144 M_sun` at $M \ge 1.30\,M_\odot$ create severe Eddington bias (`N_MC = 500`): **`82.0%`** of `M_obs >= 1.30` are `M_true < 1.25` interlopers and **`88.7%`** of `M_obs >= 1.35` are `M_true < 1.30` interlopers!; (3) Malmquist bias drives median `TeffH` from `9,929 K` (`[0.95,1.05)`) to **`27,309 K`** (`>= 1.35 M_sun`); (4) `MassH - MassHe = +0.027 to +0.062 M_sun` (`16–26%` prefer He); (5) Volume-complete `OB24` 40 pc shows magnetic/DQ merger fraction jumping **`14.0% -> 50.0%`** above `1.05 M_sun` while median `Agec` drops **`2.63 -> 1.03 Gyr`**. | Wave-2 Gaia WD bounds MUST deconvolve `e_MassH` Eddington bias (or apply $1\sigma$ lower-mass / strict `e_MassH < 0.03` cuts), flag Q-branch stars (`1.08–1.23 M_sun`), and check `MassHe` where `chisqHe < chisqH`. |
| **`N3-CE-9`** | `[REAL+MC]` | `N3-3` Invention 4C Orbital DM-Dose Tomography sign-uniqueness claim | **Direct refutation:** (1) Downloaded `GF21` & `OB24` tables have **zero proper motions and zero RVs**, and even full Gaia DR3 has zero RVS RVs for WDs — on real `GF21` `M >= 1.20` coordinates (`N = 960`), `57.8%` have $|\sin l \cos b| > 0.5$, inducing **`57.2 km/s` rms $v_\phi$ projection error** on halo WDs; (2) On a **100% $\text{Macro} \equiv 0$ Milky Way sky** (`N_MC = 500`, `N = 960`, `f_merger = 0.40` calibrated to real `OB24`), **double-WD merger clock-reset** (older dynamically heated progenitors $\to$ high $\mathcal{D}_{\rm orb}$; recent merger $\to$ reset young $t_{\rm cool}$) produces **`mean Welch Z = -3.54 ± 1.20`** (`delta_age = -0.724 Gyr`, **`90.0%` FPR $< -2\sigma$ and `65.6%` FPR $< -3\sigma$**) — mimicking the **EXACT negative sign** `N3-3` claimed was uniquely opposite to Galactic age-kinematics bias! | Drop Orbital Tomography as a Macro discovery discriminator unless restricted to **spectroscopically confirmed non-magnetic, non-DQ, low-rotation single WDs with measured gravitational-redshift-corrected RVs** (currently unavailable in Gaia DR3 alone). |
| **`N3-CE-10`** | `[REAL+EXACT]` | `Jiang+ (2511.23263v2)` O/Ne contamination & GR TOV vs Salpeter Coulomb `7.5×` $\rho_c$ sensitivity on ALL `8,600` real `GF21` WDs | Exact GR TOV integration directly on ALL `8,600` real `GF21` WDs: (1) Salpeter Coulomb vs ideal TOV shifts $\rho_c$ by **`7.52×`** at $1.38\,M_\odot$ (`1.294e10` vs `1.722e9 g/cm^3`), shifting single-star $\sigma_{X,\min}$ by **`153.0×`** and full-sample $\sigma_{X,\min}(M=10^{18}\,\text{g})$ by **`61.2×`** (`3.51e-12` $\to$ `2.15e-10 cm^2`); (2) Strict single-star C/O stratification ($M \le 1.05\,M_\odot$, `N = 4,639`) shifts $\sigma_{X,\min}$ by **`6.34×10^6×`** (to **`2.22×10^-5 cm^2`**) and eliminates ALL exclusion at $\sigma_X = 10^{-6}\,\text{cm}^2$; (3) Applying true O/Ne thresholds (`560×` higher $dE/dx$) above `1.05 M_sun` shifts $\sigma_{X,\min}$ by **`560×`** (`1.96e-9 cm^2`) and shrinks $M_{X,\max}(10^{-6})$ by **`51.5×`** (`3.38e22 -> 6.57e20 g`); (4) Full adversarial cut (`1-sigma` lower mass + He atm + ideal TOV + C/O $\le 1.05$) gives **`sigma_X_min = 5.19×10^-5 cm^2`** (`1.48×10^7×` weaker than naive, `1,811` stars, `M_X_max(1e-3) = 6.15e22 g`). | **Surviving solid Gaia DR3 Elastic-Macro bound:** Publish a **tiered exclusion band**: (a) Ironclad single-star C/O bound (`M <= 1.05 M_sun`, `e_MassH`-protected: $\sigma_X \gtrsim 2.2\text{–}5.2\times 10^{-5}\,\text{cm}^2$, $M_X$ up to $6.1\times 10^{22}\text{–}2.3\times 10^{23}\,\text{g}$), PLUS (b) O/Ne-corrected / merger-marginalized (`f_CO = 0.30` with `e_MassH` deconvolution & EOS envelope) extension, explicitly flagging that `35` noisy `M >= 1.35` stars drive `10^6×` artificial sensitivity if left uncleaned! |

---

## Detailed Quantitative Audit by Counterexample

### 1. Front 1 Attacks — `N3-CE-1` & `N3-CE-2` (`[MODEL]`)

#### `N3-CE-1`: Exact Audit of `N3-2`'s `31.25×` $S_{\rm pl}$ Normalization Bug & Consistent Bridge
In `seat-2/wave1_aqn_theory.md` Section 1.3, `N3-2` analytically proved that for $\omega < \omega_{p,0}(T)$, the boundary parameter $c_1$ cancels identically in $F_{\rm tot}^{\rm pl}(T) \propto c_1^{3/2} \cdot c_1^{-3/2} = c_1^0$. However, in `seat-2/wave1_aqn_engine.py` lines 286–290, `F_tot_effective_cgs(use_plasma_supp=True)` evaluates `F0 = F_tot_FZ_cgs(T)` (which carries $(c_1^{\rm FZ})^{3/2} = 1.2599^{3/2}$) while evaluating $\omega_{p,0}$ with $c_1^{\rm Bolt} = 0.1270$ (carrying $(c_1^{\rm Bolt})^{-3/2}$), inflating $F_{\rm tot}^{\rm pl}$ by $(1.25992/0.12699)^{3/2} = \mathbf{31.2518\times}$ across all $T \in [0.2, 50]\,\text{eV}$:

| $T$ [eV] | $F_{\rm FZ}^{\rm unsupp}$ | $F_{\rm N3\text{-}2}^{\rm bug}$ | $F_{\rm Bolt}^{\rm cons}$ | $F_{\rm FZ}^{\rm cons}$ | $F_{\rm N3\text{-}2}^{\rm bug} / F_{\rm Bolt}^{\rm cons}$ | $F_{\rm N3\text{-}2}^{\rm bug} / F_{\rm FZ}^{\rm cons}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.2 | `1.932e+03` | `6.961e+01` | `2.228e+00` | `2.660e+00` | **31.252×** | 26.168× |
| 1.0 | `1.806e+06` | `1.565e+05` | `5.008e+03` | `8.279e+03` | **31.252×** | 18.906× |
| 5.0 | `1.688e+09` | `2.873e+08` | `9.191e+06` | `2.479e+07` | **31.252×** | 11.589× |
| 50.0 | `3.001e+13` | `9.977e+12` | `3.192e+11` | `1.844e+12` | **31.252×** | 5.411× |

Re-solving exact energy balance consistently (`c1_rad = c1_plasma = c1_Q`) across 6 environments ($M_{\rm AQN} = 16.7\,\text{g}$, $\kappa_{\rm eff} = 0.5$):

| Environment | Cl. I Unsupp $T$ (eV) | Cl. I `N3-2` Bug $T$ (eV) | Cl. I Bolt-Cons $S_{\rm pl}$ $T$ (eV) | Cl. I FZ-Cons $S_{\rm pl}$ $T$ (eV) | Cl. II Bolt-Cons $S_{\rm pl}$ $T$ (eV) | Cl. II $\log_{10} f_{\rm FUV}$ / $\log_{10} f_{\rm eROSITA}$ | Cl. III Rich-Cons $S_{\rm pl}$ $T$ (eV) | Cl. III $\log_{10} f_{\rm FUV}$ / $\log_{10} f_{\rm eROSITA}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Leo T neutral HI** | 0.1031 | 0.2221 | **0.4534** | 0.4254 | 0.4534 | `-5.31` / `-189.6` | 0.4534 | `-5.31` / `-189.6` |
| **DDO 154 neutral HI** | 0.1025 | 0.2210 | **0.4511** | 0.4233 | 0.4511 | `-5.34` / `-190.6` | 0.4511 | `-5.34` / `-190.6` |
| **DDO 154 WIM (`f_i=0.1`)** | 5.7847 | 4.4030 | **23.295** | **32.603** | **1.1092** | **`-1.73`** / `-76.8` | 0.5002 | `-4.72` / `-171.8` |
| **MW CNM neutral** | 0.2816 | 0.5388 | **1.1119** | 0.9997 | **1.1119** | **`-1.73`** / `-76.6` | 1.1119 | **`-1.73`** / `-76.6` |
| **MW WIM ionized** | 0.8685 | 0.9579 | **4.6679** | 8.0467 | **1.2696** | **`-1.45`** / `-66.9` | 0.7045 | `-3.11` / `-121.6` |
| **Fornax ICM** | 0.0733 | 0.1648 | 0.3353 | 0.3183 | 0.3561 | `-7.04` / **`-241.9`** | 0.3934 | `-6.27` / **`-218.8`** |

**Consequence:** Consistent $S_{\rm pl}$ does **NOT** resurrect eROSITA anywhere in dwarfs or ICM, keeps neutral dwarf HI Wien-suppressed in GALEX FUV (`~5e-6`), **reverses** `N3-2`'s Table 1.5 sign on Closure I WIM (raising $T$ by $4\text{–}6\times$!), AND reveals a genuinely new Wave-2 opportunity: **consistent $S_{\rm pl}$ lifts Closure II ionized WIM AND neutral MW CNM (`n = 1 cm^-3`) up to $T \approx 1.11\text{–}1.27\,\text{eV}$ (`f_FUV = 1.9%–3.5%`)!**

#### `N3-CE-2`: Floating-Potential Closure Gap (`10 T` vs `20 T` vs `50–56 T` vs Debye)
Comparing `N3-2` (`10 T`), `N3-4` (`20 T`), and `N3-3` (`Richardson 50–56 T`) under exact Keplerian Coulomb focusing:
- **DDO 154 WIM (`f_ion=1`):** Unsuppressed $T = 0.1134\,\text{eV}$ (`10 T`), `0.1138 eV` (`20 T`), `0.1249 eV` (`50.6 T` Richardson) — $< 10\%$ total variation (`log10 f_FUV <= -23.9`, `log10 f_eROSITA <= -694`). Even with consistent $S_{\rm pl}$ + Richardson (`52.8 T`), $T = 0.6981\,\text{eV}$ (`log10 f_FUV = -3.14`, `log10 f_eROSITA = -122.7`).
- **Leo T WNM (`f_ion=0.03`):** Unsuppressed `0.0854–0.0864 eV`; consistent $S_{\rm pl}$ + Richardson (`55.5 T`) gives `0.4065 eV` (`log10 f_FUV = -6.04`, `log10 f_eROSITA = -211.7`).
- **Fornax ICM (`f_ion=1`):** Dominated by Spitzer ambient floating potential ($2.504\,T_{\rm gas} = 3.15\,\text{keV}$), locking ALL three closures to identical $R_{\rm eff}/R = 1.469$, $T = 0.0879\,\text{eV}$ unsuppressed / `0.3934 eV` with consistent $S_{\rm pl}$ (`log10 f_eROSITA = -218.8`).

---

### 2. Leo T Real Calorimetry Attacks — `N3-CE-3` & `N3-CE-4` (`[REAL+MODEL]`)

Real `McConnachie (2012)` catalog row (`data/dwarfs/mcconnachie2012_localgroup.tsv`): $D = 417\,\text{kpc}$, $v_{\rm hel} = 38.1\,\text{km/s}$, $M_{\rm HI} = 2.8\times 10^5\,M_\odot$ (vs `4.1e5 M_sun` in `Adams & Oosterloo 2018`), $\sigma_{\rm HI} = 6.9\,\text{km/s}$, $\sigma_* = 7.5\,\text{km/s}$, $[\text{Fe/H}] = -1.99$ (vs `-1.7 ± 0.2` in AO18).

#### `N3-CE-3`: Direct Refutation of `N3-3`'s "$10\times$ $f_{\rm ion}$ Robustness" Claim ($B = 10^{25}$)

| Ambient $f_{\rm ion}$ in Leo T | Unsupp Cl. I $T$ (eV) | Unsupp $\log_{10} f_{\rm EUV}$ | Unsupp $f_{\rm DM}^{\max}$ (EUV only) | Unsupp $f_{\rm DM}^{\max}$ (EUV + 5% NT) | Cons. $S_{\rm pl}$ Cl. I $T$ (eV) | Cons. $S_{\rm pl}$ $f_{\rm DM}^{\max}$ (EUV only) | Cons. $S_{\rm pl}$ $f_{\rm DM}^{\max}$ (EUV + 5% NT) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $10^{-4}$ | 0.335 | -17.41 | **`1.51e+17`** | **`3.73`** | 2.138 | **`3.92`** | 0.330 |
| $3\times 10^{-4}$ | 0.625 | -9.29 | **`8.20e+07`** | 0.262 | 3.560 | 0.0391 | 0.0181 |
| $10^{-3}$ | 1.244 | -4.68 | **`105.9`** | 0.0141 | 6.291 | $7.50\times 10^{-4}$ | $5.73\times 10^{-4}$ |
| $3\times 10^{-3}$ | 2.330 | -2.51 | **`0.0505`** | $9.60\times 10^{-4}$ | 10.673 | $4.03\times 10^{-5}$ | $3.40\times 10^{-5}$ |
| $10^{-2}$ | 4.636 | -1.29 | $1.61\times 10^{-4}$ | $3.96\times 10^{-5}$ | 19.233 | $2.49\times 10^{-6}$ | $2.13\times 10^{-6}$ |
| $3\times 10^{-2}$ (`N3-3`) | 8.684 | -0.71 | $2.95\times 10^{-6}$ | $1.63\times 10^{-6}$ | 33.194 | $2.39\times 10^{-7}$ | $2.01\times 10^{-7}$ |

- **Exact refutation:** Dropping $f_{\rm ion}$ by $10\times$ (`0.03 -> 0.003`) relaxes unsuppressed EUV-only by **`1.71×10^4×`** (`f_DM^max = 0.0505`, only `12×` below `0.6` — refuting `N3-3`'s `$>10^3×$` claim!), and dropping to $f_{\rm ion} = 10^{-3}$ (natural inside a $\tau_{\rm EUV} = 1260$ self-shielded HI core!) collapses it by **`3.59×10^7×`** to `f_DM^max = 105.9`!
- **`N3-CE-4` (`Blaña+ 2024` Cored Halo + 80 pc Offset Budget):** Combining `Blaña+ 2024` ($\rho_{\rm DM} = 0.45\,\text{GeV/cm}^3$, `3.89×`), $v = 20\,\text{km/s}$ (`8.13×`), $n_{\rm H} = 0.04$, $+0.2\,\text{dex}$ metallicity (`1.58×`), and $8000\,\text{K}$ Ly$\alpha$ ceiling (`2.50×`) at $f_{\rm ion} = 3\times 10^{-3}$ yields $T = 0.870\,\text{eV}$, **`f_DM^max (EUV-only) = 4.25×10^5`** (totally destroyed!), and `f_DM^max (EUV + 5% NT) = 0.314` (barely $1.9\times$ below `0.6`). Elastic Macro $\sigma_X/M_X$ relaxes **`23.6×`** (`11.2 -> 264.3 cm^2/g`).

---

### 3. Real GALEX Multi-Wavelength Attacks — `N3-CE-5` & `N3-CE-6` (`[REAL]`)

#### `N3-CE-5`: Real `SPARC × Bouquin+ 2018` (`62` Galaxies, `2,704` Bins)
- **Outward `(FUV - NUV)` Reddening Confounder (`r > R_disk`):**
  - All `62` SPARC × Bouquin galaxies: `21.0%` (`13/62`) redden outward (`14.5%` at $> +2\sigma$).
  - Real gas-rich dwarfs (`T >= 7` or `0 < V_flat < 80 km/s`, `N = 30`): **`33.3%` (`10/30`) redden outward**, and **`23.3%` (`7/30`) exceed $+2\sigma$**, including `UGC7577` ($+0.687\,\text{mag}/R_d$, **`+12.85 sigma`**), `NGC300` (**`+11.31 sigma`**), `UGC4483` (**`+10.56 sigma`**), `DDO168` (**`+8.50 sigma`**), `UGC7690` (**`+8.27 sigma`**), `UGC7089` (**`+4.01 sigma`**).
  - Spearman correlation with DM proxy $V_{\rm flat}/R_{\rm HI}^2$ ($\rho = 0.468, p = 0.058$) is marginal and statistically indistinguishable from outer-$\mu_{\rm FUV}$ IMF-truncation correlation ($\rho = 0.335, p = 0.070$).
- **Real NKOP Mode A Failure (`27` Real Dwarfs, `741` Radial Bins):**
  - Single-galaxy 5-nuisance background fits (`[1, Sigma_*, Sigma_HI, Sigma_HI^1.4, Sigma_HI^2]`) give median $\eta_{\rm orth}^2 = 0.0425$ and **median $\chi^2_{\rm red} = 67.71$** (e.g., `DDO168: 66.9`, `IC2574: 2047.7`, `NGC300: 4860.8`, `NGC4068: 127.1`).
  - Joint Mode A (shared KS/dust/brem slopes across 27 dwarfs) explodes to **$\chi^2_{\rm red} = 2902.9$**, producing a spurious **`raw Z = -300.0`** (`-5.57` even after $\sqrt{\chi^2_{\rm red}}$ rescaling)! Idealized Gaussian NKOP fails on real resolved outer disks because patchy HII regions and metallicity-dependent dust/SFR break shared smooth templates.

#### `N3-CE-6`: Real `Murthy+ 2010` (`31,902` Bins) & `Murthy 2025` Dust Grid (`5,992` Params)
- Real `Murthy+ 2010` sky poles: NGP ($b > 70^\circ$, `N = 1,469`) median FUV `356.6` (`p10 = 258.3`), NUV `347.6` (`p10 = 277.5`); SGP ($b < -70^\circ$, `N = 1,426`) median FUV `356.5` (`p10 = 271.8`), NUV `360.4` (`p10 = 286.6`); strong Galactic-plane $\csc|b|$ correlation ($\rho_{\rm FUV} = 0.8118$, $\rho_{\rm NUV} = 0.8566$).
- **Unitarity Triangle Test on `Murthy+ (2608.22231)` (`165 ± 18` FUV, `346 ± 34` NUV CU):** $L_{\rm FUV}/L_{\rm NUV} = 0.2595 \pm 0.0381$ requires $T_{\rm AQN} = 1.948\,\text{eV}$ (unsuppressed) or $1.705\,\text{eV}$ (consistent $S_{\rm pl}$), creating **`5.37 sigma`** (vs `N3-2` `0.868 eV`, $R_{\rm FN}=0.0549$) and **`4.38 sigma`** (vs `N3-3` `1.065 eV`, $R_{\rm FN}=0.0927$) tension!
- **Real `Murthy 2025` Dust Grid Envelope (`N = 1,673` physical `a in [0.3,0.7], g in [0.4,0.8]` at $\tau_{\rm NGP} = 0.12$):** Dust-scattered FUV spans `54.8` (`p10`) to `216.4 CU` (`p90`, median `110.9`, spread **`161.6 CU`**). Combined with EBL (`60–110 CU`) + two-photon/H$_2$ (`25–65 CU`), the non-AQN astrophysical budget spans **`85.0–255.8 CU`**, fully encompassing `165 ± 18 CU`.

---

### 4. Real `eROSITA-DE DR1` Attack — `N3-CE-7` (`[REAL+MC]`)

- **`Bulbul+ 2024` Virgo Pipeline Clamp Trap:** Exactly 1 cluster (`1eRASS J123049.2+122332` = Virgo/M87, `z = 0.003`) hits the automated ceiling **`M500 = 1.00×10^16 M_sun`** (`R500 = 3272 kpc`, **`50×` above physical Virgo `~2e14 M_sun`**), and `13` clusters at `z < 0.02` have `NaN` `M500`.
- **`Merloni+ 2024` Duplicate Aliases:** `Sextans B == DDO 70` (`19/19` shared IAU sources) and `Sextans A == DDO 75` (`22/22` shared IAU sources) MUST be deduplicated before stacking.
- **Real Diffuse Soft-Band Floors (`7` Western Dwarfs):** Diffuse `0.2–2.3 keV` background SB is `1.80–3.04×10^-11 erg cm^-2 s^-1 deg^-2`, with soft-band (`0.2–0.5 keV`) LHB/SWCX contributing **`24.6%–30.6%`** of ALL diffuse counts (`3'` 95% UL flux = `5.26–10.35×10^-14 cgs`).
- **Non-Thermal `g`-Channel Real Limits ($B = 10^{25}$):**
  - **Leo T** (`F_nt = 1.02e-21 cgs` vs `95% UL = 9.52e-14 cgs`): **`f_DM^max = 9.37×10^7`**.
  - **Fornax** (`1eRASS J033829.1-352701`, real `L500 = 6.173e42 erg/s`, `M500 = 5.43e13 M_sun`, `Mgas500 = 3.16e12 M_sun`, `281` resolved cone sources summing to `2.93e-11 cgs`, MC-verified clumping+CXB fractional systematic `9.75%`): **`f_DM^max = 8.15×10^6`**.

---

### 5. Real Gaia Massive White-Dwarf Attacks — `N3-CE-8`, `N3-CE-9`, `N3-CE-10` (`[REAL+MC+EXACT]`)

#### `N3-CE-8`: Real Q-Branch Cooling Halt, `e_MassH` Eddington Bias, Malmquist Selection & 40 pc Mergers
- **Real `GF21` (`N = 8,600`) Mass-Bin Systematics:**
  - `[0.95, 1.05)` (`N = 4,639`): `TeffH med = 9,929 K`, `e_MassH med = 0.1747 M_sun`, `MassH - MassHe = +0.0619`, `26.3%` prefer He.
  - `[1.05, 1.20)` (`N = 3,001`): `TeffH med = 12,223 K`, `e_MassH med = 0.1424 M_sun`, `MassH - MassHe = +0.0549`, `22.0%` prefer He.
  - `[1.20, 1.30)` (`N = 775`): `TeffH med = 17,505 K`, `e_MassH med = 0.0945 M_sun`, `MassH - MassHe = +0.0291`, `16.3%` prefer He.
  - `[1.30, 1.35)` (`N = 150`): `TeffH med = 19,614 K`, **`e_MassH med = 0.1304 M_sun`**, `MassH - MassHe = +0.0273`, `17.3%` prefer He.
  - `[1.35, 1.50)` (`N = 35`): **`TeffH med = 27,309 K`** (severe Malmquist bias!), **`e_MassH med = 0.1437 M_sun`**, `MassH - MassHe = +0.0312`.
- **`Bédard+ 2024` Q-Branch Pileup:** **`1,076 / 2,455` (`43.83%`)** of real `GF21` `1.08–1.23 M_sun` WDs sit inside the $^{22}\mathrm{Ne}$ cooling-halt strip (`12.8 <= M_G <= 13.7`).
- **Eddington Bias (`N_MC = 500` using actual `GF21` `e_MassH`):** **`82.0%`** of `M_obs >= 1.30` WDs are `M_true < 1.25` interlopers, and **`88.7%`** of `M_obs >= 1.35` WDs are `M_true < 1.30` interlopers!
- **Real `O'Brien+ 2024` Volume-Complete 40 pc Proof:** Above `1.05 M_sun` (`N = 22`), magnetic/DQ merger signatures jump from **`14.0%`** (`[0.50,0.95)`, `N = 835`) and `14.3%` (`[0.95,1.05)`, `N = 21`) to **`50.0%`**, while median cooling age drops from **`2.63 Gyr`** $\to$ `1.98 Gyr` $\to$ **`1.03 Gyr`**!

#### `N3-CE-9`: Direct Refutation of `N3-3`'s Orbital Tomography (`Invention 4C`)
1. **Missing Kinematics:** Neither `GF21` nor `OB24` includes proper motions or radial velocities, and Gaia DR3 RVS measures zero WD radial velocities. Across real `GF21` `M >= 1.20` sky coordinates (`N = 960`), `57.8%` have $|\sin l \cos b| > 0.5$, inducing **`57.2 km/s` rms $v_\phi$ projection error** on halo stars.
2. **`Macro == 0` Double-WD Merger Clock-Reset Mimic (`N_MC = 500`, `N = 960`, `f_merger = 0.40`):** Dynamically heated older merger progenitors (high $\mathcal{D}_{\rm orb}$) whose merger resets $t_{\rm cool}$ produce **`mean Welch Z = -3.54 ± 1.20`** (`delta_age = -0.724 Gyr`, **`90.0%` FPR at $Z < -2\sigma$ and `65.6%` FPR at $Z < -3\sigma$**) — **directly falsifying `N3-3`'s claim that younger cooling ages at high $\mathcal{D}_{\rm orb}$ have an astrophysically unique sign!**

#### `N3-CE-10`: Exact GR TOV vs Salpeter Coulomb `7.52×` $\rho_c$ & `Jiang+ (2511.23263v2)` O/Ne Audit on ALL `8,600` Real `GF21` WDs

| Cut Applied to Real `8,600` `GF21` Massive WDs | `N` (`1e-3`) | `N` (`1e-6`) | $\sigma_{X,\min}(M_X = 10^{18}\,\text{g})$ [$\text{cm}^2$] | Shift vs Cut 1 | $M_{X,\max}^{95\%}(\sigma_X = 10^{-3})$ [g] | $M_{X,\max}^{95\%}(\sigma_X = 10^{-6})$ [g] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Cut 1: Naive all-C/O, TOV+Salpeter** | 8,600 | 1,604 | `3.51e-12` | `1.0×` | `3.46e+23` | `3.38e+22` |
| **Cut 2: Naive all-C/O, TOV-ideal** | 8,600 | 1,140 | `2.15e-10` | **`61.2×`** | `3.69e+23` | `2.44e+22` |
| **Cut 3: `Jiang+26` 30% C/O (`M>1.05`), Salpeter** | 8,600 | 1,604 | `3.51e-12` | `1.0×` (in $\sigma$); `3.3×` in $M$ | `2.61e+23` | `1.01e+22` |
| **Cut 5: True O/Ne (`560×` $dE/dx$ for `M>1.05`), Salp.** | 6,622 | 62 | **`1.96e-09`** | **`560×`** | `2.70e+23` | `6.57e+20` (`51.5×`) |
| **Cut 4: Strict single-star C/O (`M <= 1.05`), Salp.** | 4,639 | **0** | **`2.22e-05`** | **`6.34×10^6×`** | `2.25e+23` | **0 (eliminated)** |
| **Cut 6: Full Adversarial (`M-1σ`, He, ideal, `<=1.05`)** | 1,811 | **0** | **`5.19e-05`** | **`1.48×10^7×`** | `6.15e+22` | **0 (eliminated)** |

At $M = 1.38\,M_\odot$, Salpeter Coulomb raises $\rho_c$ by **`7.52×`** (`1.294e10` vs `1.722e9 g/cm^3`), shifting single-star $\sigma_{X,\min}$ by **`153.0×`** (`6.16e-12` vs `9.43e-10 cm^2`). The naive Cut 1 reach down to `3.5e-12 cm^2` is an artifact of `35` noisy Eddington-biased stars (`e_MassH = 0.144 M_sun`) pushed onto the TOV+Salpeter divergence cliff!

---

## Binary Gate Audit Verdict (`N3-RT-1 .. N3-RT-6`)

| Gate | Status Against Wave-1 Drafts | Exact Mandatory Wave-2 Repair Before `N3-5` / `N3-6` |
| :--- | :---: | :--- |
| **`N3-RT-1`** | **FAIL (`N3-2` $S_{\rm pl}$ bug) / REPAIR** | Fix `N3-2`'s `31.25×` `c1` mismatch (`c1_rad == c1_plasma`); report Leo T Closure I over $f_{\rm ion} \in [10^{-4}, 3\times 10^{-2}]$ + `Blaña+ 2024` systematic band. |
| **`N3-RT-2`** | **FAIL (real `SPARC × Bouquin`)** | Abandon idealized Gaussian Mode A NKOP ($\chi^2_{\rm red} = 2902.9$) and single-galaxy $\mathcal{S}_{\rm FN}$ discovery claims (`33.3%` real dwarf reddening); switch to empirical-overdispersion upper limits + fix `mu36corr` dtype in `aqn_data_loader.py`. |
| **`N3-RT-3`** | **PASS (thermal) / HYGIENE GUARD** | Exclude Virgo (`M500 = 1e16` clamp) & `z < 0.02` `NaN` rows in `Bulbul+ 2024`; deduplicate `DDO 70/75` in `Merloni+ 2024`; frame eROSITA DR1 strictly as null consistency check. |
| **`N3-RT-4`** | **PASS (UNANIMOUS)** | Unanimous across `N3-2`, `N3-3`, `N3-4`: zero WD ignition bounds for canonical anti-AQNs ($10^{-3}\text{–}10^4\,\text{g}$). |
| **`N3-RT-5`** | **PASS (with EOS/Eddington guard)** | Propagate `7.52×` GR TOV vs Salpeter Coulomb $\rho_c$ sensitivity and `e_MassH` Eddington deconvolution in Wave 2. |
| **`N3-RT-6`** | **FAIL (`N3-3` 4C & naive `M > 1.05`)** | Drop Orbital Tomography (`-3.54 sigma` `Macro=0` DWD-merger clock-reset mimic + missing Gaia WD RVs); publish strict $M \le 1.05\,M_\odot$ C/O Elastic-Macro bound (`N = 4,639` / `1,811`) as primary conservative result alongside O/Ne-corrected & `e_MassH`-deconvolved `M > 1.05` band. |

---

## Cryptographic Receipts (SHA-256)

- `wave2_redteam_attack.py`: `45d72373680461f57fa40b9ec13c806f276441ecffa1eeaaba454725306974ad`
- `wave2_redteam_results.json`: `1935ffbe4cde65727a51013fd6499702e062a874e38b846f3a0fb2e9fbff7fe6`
- `wave2_redteam_report.md`: verified via `Get-FileHash` upon completion.
- Wave-1 untouched integrity verified (`wave1_blind_redteam.py`, `wave1_redteam_results.json`, `wave1_blind_redteam.md`).
