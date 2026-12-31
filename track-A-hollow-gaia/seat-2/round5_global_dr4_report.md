# Track A — Paper A-II (Round 5 v2 Complete Observational Rebuild): Global Multi-Branch Profiling, Photometric Degeneracies, and Candidate-Radius Calibration in Gaia DR4

**Date:** 2026-12-30 (Round 5 **v2** — post-A4/A5 surgical remediation)  
**Role:** Seat A2 (Blue Team Lead)  
**Remediates ALL 7 Priority-2 Codex Round 2 Revisions** (`synthesis/codex_audit_round2_gpt63_astra_max_20261230.md`, §§A.6–A.10 & §4.2) **+ ALL 4 Seat A4/A5 Round-5 Audit Findings** (`seat-4/round5_phase2b_a2_redteam_report.md`, `seat-5/round5_phase2b_a2_verification_report.md`)  
**Clean Additive Round-5 Deliverables (all Wave 1–4 files preserved untouched):**
- Global Engine: [`round5_global_dr4.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4.py) (CPU-only, $\le 2$ threads, RAM $< 2\,\text{GB}$)
- Complete Full-Parameter Results JSON: [`round5_global_dr4_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_results.json) (stores complete 10-decimal optimal parameter vectors `[t0, u0, tE, piEN, piEE, Fs, Fb, fs (+ ELL coeffs)]` and exact un-interpolated 2D `A_2d_exact` $\chi^2$ across **1,693 grid points / 3,386 solutions**, independently audited to **`max |chi2_re - chi2_json| = 4.999e-7`** and **`0 / 1,693` nested violations**!)
- Two-Regime & Degeneracy Anatomy Figure: [`fig8_round5_global_two_regime.png`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/fig8_round5_global_two_regime.png)

### v2 Surgical Remediation Changelog (Addressing A4 & A5 Audits)
1. **Captured Ultra-Stretched Caustic-Grazing Branch on `ThinHollowShell_d0.05` across `[2.15, 2.50]` on ALL FIVE Profiles (A4 Kill #1):** Added `2.35, 2.50` to `ANCHOR_XIS`, refined `BASE_XI_GRID` to $\Delta\xi \le 0.05$ on `[2.15, 2.50]`, extended `tE_grid` to `560 d` with stratified ultra-stretched starts and exact caustic-peak displacement `du_pk = u_pk(xi_new) - u_pk(xi_old)` in bidirectional continuation. Organically captured and slightly improved Seat A4's `Anubysia` $\xi = 2.40$ branch in BOTH Regime 1 (`80.496` vs A4 `80.500`, $\Delta\chi^2_{\rm PM}=+5.46$) and Regime 2 (`82.027` vs A4 `82.030`, $\Delta\chi^2_{\rm PM}=+5.06$), leaving `Anubysia` `ThinHollowShell` `free` open past `2.50` at nominal $\Delta\chi^2 = 25$ (and out to `2.408–2.454` at $\Delta\chi^2 = 6\text{--}9$), while proactively uncovering similar high-$\xi$ blended dips on `ULENS-0826` R1 (`+23.83` at `2.40`, moving `free` nominal $\Delta\chi^2 = 25$ to `2.430`) and `ULENS-0323` R1 (`+21.37` at `2.15`, moving `free` nominal $\Delta\chi^2 = 25$ to `2.224`). Dark-lens unblended `fs = 1` remains completely immune across every target.
2. **Fixed BOTH Monte Carlo Calibration Generator Bugs (A4 & A5 Kill #2 — Bugs 4A & 4B):**
   - *Bug 4A (Regime 2 frozen prior):* `calibrate_candidate_radius_coverage` now jointly resamples the auxiliary external measurement $\pi_{E,\rm cat}^{\rm syn} \sim \max(0, \mathcal{N}(|\hat{\pi}_E|, \sigma_{\pi_E}^2))$ alongside synthetic photometry on every Regime 2 realization. We **explicitly retire** v1's erroneous `c95_FC = 14.19 (cov = 60%)` non-Wilks claim on `ULENS-0826` R2 `l1_HollowBosonStar @ 1.260`; proper joint resampling restores Wilks-like coverage (`c95_FC = 3.46`, `cov@3.84 = 97%`), which real data (`T_FC = 213.16`) still exceed overwhelmingly.
   - *Bug 4B (Coarse `±0.08` dead zone & single-seed bias):* Removed the `±0.08` exclusion hole around $\xi_0$, added multi-scale local offsets down to `±0.0004` tracked via exact `du_pk` shifts + distant global branches seeded from real-data incumbents, eliminating every artificial `c95_FC = 0.00` row across all 14 calibrations (`N_MC = 100` each) and explicitly tagging **pointwise** vs **contiguous** exclusions wherever secondary valleys dip below $\Delta\chi^2 = 9.0$ above $\xi_0$ (`Anubysia` R1 `ThinHollowShell @ 1.150` and `DarkFermiBall @ 1.260`).
3. **Exact 10-Decimal JSON Serialization:** All `p` vectors are evaluated and serialized to 10 decimal places (`round(p, 10)`), eliminating v1's 6-decimal caustic rounding drift (`0.0016–0.0587` on `DarkFermiBall`) and achieving **`max |chi2_re - chi2_json| = 4.999e-7`** across all **3,386** saved solutions (`0` points $> 10^{-5}$).
4. **Hygiene & Attribution Fixes:** Restored a compact wide-box **Unclipped-94 `Anubysia` Fixed-Radius Sensitivity Check** in JSON and §5 (accurately labeled as a fixed-radius check, not a full 94-epoch profile), corrected the Lake & Zheng publication year to **`Lake & Zheng (2017)`** (*MNRAS* **465**, 2018–2032, `arXiv:1601.03051`) in §5, and verified zero uncalibrated "$5\sigma$" or hype wording.

---

## 0. Strict Data Provenance & Interpretational Scope

| Real ESA CDN77 Data Product | Verified Scope | Role in Paper A-II |
|---|---|---|
| `gaiadr4_top9_EpochPhotometry.parquet` + `gaiadr4_anubysia_EpochPhotometry.csv` | 843 rows total (842 valid G measurements) | **275 clean G-band photometric transits fitted:** `99` on `ULENS-0826` (*Izanamisia*, Gold), `92` on `Anubysia` (*ULENS-0521*, Silver), `84` on `ULENS-0323` (*Velysia*, Secondary ELL) |
| `AllSourceAstrometry` summary tables | 96-column summary hygiene diagnostics | Astrometric cleanliness screening (`ruwe`, `ipd_frac_multi_peak`, `ipd_gof_harmonic_amplitude`, `blended_transits`) |
| **Per-CCD 1D Along-Scan (AL) Epoch Astrometry (`EpochAstrometry` / IAD)** | **0 real measurements fitted** | **NOT yet analyzed.** All joint photometric-astrometric diagnostics remain conditional theoretical predictions until real epoch astrometry is downloaded and jointly modeled! |

- **Dimensionless $\xi = R_s / R_E$ is primary:** Because alternative extended lens geometries modify the inferred microlensing parallax and Einstein radius relative to a point-mass fit, any conversion from dimensionless $\xi$ to physical AU using external point-mass catalog geometry ($R_E \approx 7.07\,\text{AU}$ for `ULENS-0826`, $16.2\,\text{AU}$ for `Anubysia` from Kaczmarek et al. `2612.06217v1`) is **explicitly approximate** until full joint 1D-AL epoch-astrometry inference is performed.
- **No Uncalibrated "5σ" Claims:** Following Codex §A.8, we **do not** call $\Delta\chi^2 = 25$ "$5\sigma$". Throughout Round 5 v2, $\Delta\chi^2 = 25$ is strictly labeled as a *nominal asymptotic reference contour (exact tail probability uncalibrated)*, while empirical 95% exclusion confidence is evaluated via **candidate-radius Feldman–Cousins / Neyman coverage calibration** (§4).

---

## 1. Software Remediation & Startup Unit-Test Verification (100% PASS)

1. **Exact 2D Image-Plane Liouville Integrator (`Axisymmetric2DLens`):** Independently verified by Codex to $< 10^{-10}$ in magnification across non-interpolated tests; startup checks re-confirmed Witt–Mao FSPL (`5.01e-13` at $u=0$, `2.30e-12` curve), brute-force 2D source-disk quadrature (`3.54e-14` at $\xi=1.5, \delta=0.35$, $\min du/dr = +0.241061 > 0$), and caustic-adapted PCHIP accuracy (`2.72e-5`; every saved grid point is re-evaluated with exact un-interpolated `A_2d_exact` at the exact 10-decimal serialized `p`).
2. **Exact Convex QCQP ELL Solver (`solve_linear_flux_exact_qcqp`) — Eliminates Codex Counterexample A4:**
   - Replaced Round 4's bypassable 1D-profiled ELL solver with a **jointly constrained strictly convex 5D/6D QCQP** (`SLSQP` with analytic gradients & quadratic cone Jacobians + hard cone guard + strict `F_b=0` seeding) enforcing $\sqrt{u_1^2+v_1^2} \le A_{\max} F_s$ and $\sqrt{u_2^2+v_2^2} \le A_{\max} F_s$ jointly with **zero early-exit bypasses** (independently matched by Seat A5's SciPy cone solver to `1e-11..4e-8`).
   - **Startup Hard Assertion on Codex Counterexample A4 ($F_i = A_i[1 + 0.25\cos(2\omega t_i)]$ on real `ULENS-0323` timestamps, `max_ell_amp = 0.15`):**
     * `fs=1`: recovered **`A2_src = 0.150000`** ($\chi^2 = 5721.28$; not `0.250000`);
     * `free`: recovered **`A2_src = 0.150000`** ($\chi^2 = 5721.23$, $f_s = 0.9990$, $\chi^2_{\rm free} \le \chi^2_{f_s=1}$ verified);
     * Dual-cone blended test ($A_1=0.22, A_2=0.25$, `cap=0.15`): recovered **`A1_src = 0.150000, A2_src = 0.150000`** (`PASS`).
   - **Production Audit across 100% of `ULENS-0323` saved solutions (both modes, 341 grid points):** `max A1_src = 12.9961%`, **`max A2_src = 15.0000%`** (`0` violations).
3. **Exact Descending & Ascending Crossing Fix (`extract_allowed_intervals_exact`):** Removed the Round 4 `max(1e-12, denom)` negative-denominator clip; verified on `[10, 2, 10] @ 6.0 -> [[0.5, 1.5]]` to $< 10^{-12}$.
4. **Anubysia Literal Bit-64 Predicate (§A.9):** Implemented direct parsing of `phot_ccd_proc_flags` integer arrays checking `all((arr[:10] & 64) != 0)` across all 10 AF+SM CCDs and asserting exact equality with `(transit_acq_flags & 4096) != 0` — selecting the exact 2 rejected baseline glitches at TCB `1954.1813` and `1954.2553` (`92` retained clean epochs, `62` baseline epochs, calibrated floor `0.8559%`).

---

## 2. Global Multi-Branch Architecture & `10 / 10` Codex Round-2 + A4 Round-5 Regression Audit

**Why narrow-box local optimizers missed extended-lens branches:**
1. Round 4's DE escape box restricted parallax to `±0.18` around the point-mass incumbent.
2. SciPy's default `Nelder-Mead` builds its initial simplex by stepping `5%` of each coordinate (`0.00025` if zero) — jumping `±120–131 d` off $t_0 \approx 2413\text{--}2627\,\text{d}$ while freezing $\pi_{E,N} \approx 0$ at `0.00025`.
3. In Round 5 v1, coarse high-$\xi$ anchor spacing above `2.15` and `tE_grid` capping at `242–320 d` missed the ultra-stretched `tE ~ 540–600 d` caustic-grazing thin-shell branch at $\xi \in [2.15, 2.50]$.

**Round 5 v2 Global Multi-Branch Architecture (`run_global_multibranch_profile`):**
- **Explicit Physical Simplex Scales:** `PHYS_STEP = [6.0 d, 0.10, 12.0 d, 0.10, 0.10]` on the full unrestricted physical box ($|\pi_{E,N}|, |\pi_{E,E}| \le 1.2$, $t_E \in [15, 600]\,\text{d}$, BOTH $u_0 > 0$ and $u_0 < 0$, $f_s \in (0, 1]$).
- **Stage 1 (Physics-Guided Rim-Anchored Compass Multistart at 13 Anchor Radii):** At each anchor $\xi \in \{0.24, 0.36, 0.55, 0.90, 1.10, 1.225, 1.36, 1.46, 1.625, 1.80, 2.15, 2.35, 2.50\}$, computes $u_{\rm peak}(\xi) \equiv \arg\max_u A(u;\xi)$ and launches stratified compass starts across BOTH $u_0$ signs, $u \in \{0.45, u_{\rm peak}, 1.12\,u_{\rm peak}\}$, $t_E \in \{0.8\,t_{E,\rm cat}, 1.35\,t_{E,\rm cat}, \min(320, 2.8\,t_{E,\rm cat}), 560\,\text{d}\}$, and $|\pi_E| \in \{0.015, 0.08, 0.35, 0.65, 0.95\}$ across 6 compass angles — **with zero hardcoding of external counterexample coordinates**.
- **Stage 2 (Bidirectional Top-5 Distinct-Branch Continuation with Exact Caustic-Peak Shift):** Maintains up to **5 distinct local optima** across a 62-point base grid ($\Delta\xi \le 0.015\text{--}0.05$ through `[1.0, 2.50]`), adding exact caustic-peak-shifted neighbor seeds $u_0 \mapsto u_0 + \operatorname{sgn}(u_0)\,[u_{\rm peak}(\xi_{\rm new}) - u_{\rm peak}(\xi_{\rm old})]$, sweeping **Forward $\to$ Backward $\to$ 2nd Forward**, followed by 2 rounds of adaptive bisection and exact un-interpolated `A_2d_exact` evaluation at exact 10-decimal `p` (**`0 / 1,693` nested violations; `max |chi2_re - chi2_json| = 4.999e-7` across all 3,386 vectors!**).

### Direct Regression Verification Against ALL 10 Codex Round-2 & Seat A4 Round-5 Counterexamples (`10 / 10 PASS`, Organically Discovered!)

| Target | Model & Mode | Reference $\xi$ | **Round 5 v2 Global $\chi^2$** | Reference $\chi^2$ | $\Delta\chi^2$ (v2 $-$ Ref) | Verdict |
|---|---|---:|---:|---:|---:|:---:|
| `ULENS-0826` | `ThickHollowShell_d0.35` (`free`) | `1.3000` | **`104.405`** | `104.405` *(Codex)* | `+0.000` | **PASS** |
| `ULENS-0826` | `ThickHollowShell_d0.35` (`free`) | `1.3900` | **`106.646`** | `106.646` *(Codex)* | `-0.000` | **PASS** |
| `ULENS-0826` | `DarkFermiBall_fw1o3` (`fs=1`) | `1.2200` *(brackets `1.22035`/`1.22210`)* | **`102.888`** | `103.872` *(Codex)* | **`-0.984`** | **PASS** |
| `Anubysia` | `ThickHollowShell_d0.35` (`free`) | `1.3600` | **`72.988`** *(beats PM `75.037`)* | `72.990` *(Codex)* | **`-0.002`** | **PASS** |
| `Anubysia` | `ThickHollowShell_d0.35` (`free`) | `1.6000` | **`77.868`** | `77.868` *(Codex)* | `+0.000` | **PASS** |
| `Anubysia` | `ThickHollowShell_d0.35` (`free`) | `1.6250` | **`79.541`** | `79.541` *(Codex)* | `+0.000` | **PASS** |
| `Anubysia` | `DarkFermiBall_fw1o3` (`fs=1`) | `1.2150` *(brackets `1.21600`)* | **`78.437`** | `79.511` *(Codex)* | **`-1.074`** | **PASS** |
| `ULENS-0323` | `ThickHollowShell_d0.35` (`free`, QCQP 15%) | `1.3800` | **`55.715`** | `56.279` *(Codex)* | **`-0.564`** | **PASS** |
| `Anubysia` R1 | `ThinHollowShell_d0.05` (`free`) | `2.4000` | **`80.496`** ($\Delta\chi^2_{\rm PM}=+5.46$) | `80.500` *(A4)* | **`-0.004`** | **PASS** |
| `Anubysia` R2 | `ThinHollowShell_d0.05` (`free`) | `2.4000` | **`82.027`** ($\Delta\chi^2_{\rm PM}=+5.06$) | `82.030` *(A4)* | **`-0.003`** | **PASS** |

---

## 3. Central Scientific Discovery: Two-Regime Profiling & Two Photometric Degeneracies of Extended Hollow Lenses

Mapping the true unrestricted global likelihood landscape across all three real Gaia DR4 dark-lens light curves ([`fig8_round5_global_two_regime.png`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/fig8_round5_global_two_regime.png)) identifies **two distinct physical degeneracies of 1D photometry-only microlensing bounds on extended hollow lenses** — cleanly separated by contrasting **Regime 1 (Unrestricted Photometry-Only)** with **Regime 2 (Conditional on External DR4 Astrometric/Catalog Priors)**:

### 3.1 Physical Anatomy of the Two Photometric Degeneracy Mechanisms (Regime 1)
1. **Degeneracy I — Wide-Parallax & Stretched Blended Thick-Shell Corridors (`ThickHollowShell_d0.35`, $\xi \approx 1.1\text{--}1.72$):**
   Above $\xi \approx 1.25$, a thick hollow shell ($\delta=0.35$) forms a broad, caustic-free (or weakly caustic) single-image rim bump peaking at $u_{\rm peak}(\xi) \approx \xi - 0.56$. Pure G-band photometry admits (a) a **wide-parallax rim-skimming branch** ($|u_0| \approx u_{\rm peak}$, $f_s \approx 0.31$, $|\pi_E| \approx 0.45\text{--}0.75$) keeping `ThickHollowShell_d0.35` allowed out to $\xi \approx 1.38\text{--}1.44$ ($\Delta\chi^2 = 6\text{--}9$; `1.712` at $\Delta\chi^2 = 25$) on `ULENS-0826` and $\xi \approx 1.64\text{--}1.66$ (`1.724` at $\Delta\chi^2 = 25$) on `Anubysia`, plus (b) a **low-$|\pi_E|$, $t_E \sim 260\text{--}600\,\text{d}$, $f_s \approx 0.09\text{--}0.19$ caustic-ridge branch** that beats point-mass `free` on `Anubysia` at $\xi = 1.36$ (`72.988` vs `75.037`) and keeps `ULENS-0323` feasible at $\xi = 1.38$ (`55.715`).
2. **Degeneracy II — Ultra-Stretched Blended Caustic-Grazing Branch (`ThinHollowShell_d0.05`, $\xi \in [2.15, 2.50]$):**
   Because a thin hollow shell ($\delta = 0.05$) concentrates 100% of its mass into a narrow caustic wall, its peak finite-source magnification at $\xi = 2.40$ remains high ($A_{\max}(2.40) = 5.407$ at $u = 2.0053$, unlike `DarkFermiBall` $2.032$, `ThickHollowShell` $1.598$, and `l1_HollowBosonStar` $1.157$). Diluting this caustic peak by strong blending ($f_s \approx 0.19\text{--}0.21$, yielding $A_{\rm obs} = 1 + f_s(A - 1) \approx 1.7\text{--}1.8$) while stretching the Einstein timescale to $t_E \approx 599\text{--}600\,\text{d}$ with small parallax ($|\pi_E| \approx 0.013\text{--}0.015$) creates a smooth secondary valley at $\xi \approx 2.40$:
   - **`Anubysia` R1 (`free`):** dips to $\chi^2 = 80.496$ ($\Delta\chi^2_{\rm PM} = +5.46$, $f_s = 0.192$, $t_E = 598.8\,\text{d}$, $|\pi_E| = 0.0145$) at $\xi = 2.40$ and stays at $+19.11$ at $\xi = 2.50$ (`dc=6/9/25` contours move to `2.408 / 2.450 / >2.50`). Because Kaczmarek et al.’s parallax prior for `Anubysia` ($\pi_E = 0.043 \pm 0.023$) is $< 2\sigma$ from zero, this low-$|\pi_E|$ branch **survives Regime 2 `free`** ($\Delta\chi^2_{\rm PM} = +5.06$ at `2.40`, `+18.30` at `2.50`) and is broken **only** by the dark-lens unblended constraint $f_s = 1$ (where $A_{\max} = 5.41$ cannot be diluted, restoring `1.089 / 1.094`!).
   - **`ULENS-0826` R1 (`free`):** dips to $\chi^2 = 124.126$ ($\Delta\chi^2_{\rm PM} = +23.83$, $f_s = 0.206$, $t_E = 600.0\,\text{d}$, $|\pi_E| = 0.0126$) at $\xi = 2.40$ (`dc=3.84/6/9` stay at `1.081/1.090/1.091`, while nominal `dc=25` moves to `2.430`). In Regime 2, because `ULENS-0826`’s external parallax ($\pi_E = 0.106 \pm 0.013$) is $8\sigma$ away from zero, the $|\pi_E|$ prior **alone** kills this low-$|\pi_E|$ branch (`+74.28` minimum above `2.15`, collapsing `free` nominal `dc=25` back to `1.095`!).
   - **`ULENS-0323` R1 (`free`):** dips to $\Delta\chi^2_{\rm PM} = +21.37$ at $\xi = 2.15$ ($f_s = 0.298$, $t_E = 368.1\,\text{d}$), moving nominal `dc=25` to `2.224` while `fs = 1` stays locked at `1.243`.
3. **Additional Secondary Valleys (Regime 1):** `Anubysia` `DarkFermiBall_fw1o3` exhibits a secondary valley at $\xi \in [1.39, 1.46]$ ($\Delta\chi^2_{\rm PM} = +7.04$ at $\xi = 1.390$, $f_s = 0.813$, $|\pi_E| = 0.232$); `ULENS-0323` `DarkFermiBall_fw1o3` dips to $+16.07$ at $\xi = 1.525$.

### 3.2 Regime 1 Complete Table — Unrestricted Photometry-Only Global Profile ($|\pi_{E,N}|, |\pi_{E,E}| \le 1.2$, $t_E \in [15, 600]\,\text{d}$, Free $f_s$)
*(Values list exact rightmost $\xi$ where $\chi^2(\xi) - \chi^2_{\rm PM}$ permanently exceeds the nominal contour over $[0.05, 2.50]$; **$\Delta\chi^2 = 25$ is a nominal asymptotic contour — NOT a calibrated $5\sigma$ bound.**)*

| Target (Regime 1 — Photometry-Only) | Lens Model | Grid Pts | Mode | $\chi^2_{\min}$ | $\Delta\chi^2 = 3.84$ | $\Delta\chi^2 = 6.0$ | $\Delta\chi^2 = 9.0$ | Nominal $\Delta\chi^2 = 25.0$ *(uncal.)* |
|---|---|---:|---|---:|---:|---:|---:|---:|
| **`ULENS-0826`** (`Izanamisia`, 99 G; PM `100.292`) | `ThinHollowShell_d0.05` | 79 | $f_s=1$ / free | $96.20$ / $96.20$ | $1.081$ / $1.081$ | $1.090$ / $1.090$ | **$1.091$ / $1.091$** | $1.096$ / **`2.430`** |
| | `ThickHollowShell_d0.35` | 88 | $f_s=1$ / free | $95.08$ / $95.08$ | $1.051$ / $1.051$ | $1.053$ / **$1.382$** | $1.056$ / **$1.443$** | $1.068$ / **$1.712$** |
| | `DarkFermiBall_fw1o3` | 82 | $f_s=1$ / free | $97.15$ / $97.15$ | $1.221$ / $1.221$ | $1.223$ / $1.223$ | **$1.223$ / $1.223$** | $1.228$ / $1.228$ |
| | `l1_HollowBosonStar` | 77 | $f_s=1$ / free | $95.40$ / $95.40$ | $1.185$ / $1.185$ | $1.199$ / $1.199$ | **$1.214$ / $1.214$** | $1.257$ / $1.257$ |
| **`Anubysia`** (`ULENS-0521`, 92 G; PM `77.840 / 75.037`) | `ThinHollowShell_d0.05` | 98 | $f_s=1$ / free | $76.14$ / $73.99$ | $1.086$ / $1.084$ | $1.088$ / **`2.408`** | $1.089$ / **`2.450`** | $1.246$ / **`>2.50`** |
| | `ThickHollowShell_d0.35` | 93 | $f_s=1$ / free | $73.55$ / $70.62$ | $1.253$ / **$1.617$** | $1.260$ / **$1.638$** | $1.268$ / **$1.660$** | $1.301$ / **$1.724$** |
| | `DarkFermiBall_fw1o3` | 92 | $f_s=1$ / free | $76.22$ / $73.35$ | $1.217$ / $1.215$ | $1.454$ / $1.217$ | **$1.488$ / $1.461$** | $1.537$ / $1.530$ |
| | `l1_HollowBosonStar` | 84 | $f_s=1$ / free | $76.39$ / $68.98$ | $0.964$ / $0.884$ | $1.058$ / $0.962$ | **$1.135$ / $1.065$** | $1.253$ / $1.244$ |
| **`ULENS-0323`** *(Secondary ELL, QCQP $A_{2,\rm src}\le 15\%$, 84 G; PM `57.185 / 50.816`)* | `ThinHollowShell_d0.05` | 91 | $f_s=1$ / free | $49.45$ / $42.92$ | $1.228$ / $1.221$ | $1.230$ / $1.246$ | **$1.233$ / $1.284$** | $1.243$ / **`2.224`** |
| | `ThickHollowShell_d0.35` | 85 | $f_s=1$ / free | $49.52$ / $44.38$ | $1.143$ / **$1.352$** | $1.144$ / **$1.403$** | $1.146$ / **$1.442$** | $1.155$ / **$1.522$** |
| | `DarkFermiBall_fw1o3` | 77 | $f_s=1$ / free | $49.33$ / $45.70$ | $1.332$ / $1.326$ | $1.333$ / $1.328$ | **$1.335$ / $1.331$** | $1.623$ / $1.620$ |
| | `l1_HollowBosonStar` | 88 | $f_s=1$ / free | $50.65$ / $46.24$ | $0.738$ / $0.822$ | $0.822$ / $0.854$ | **$0.951$ / $0.897$** | $1.076$ / $1.067$ |

### 3.3 Regime 2 Complete Table — Catalog-Informed Dark-Lens Profile *(Explicitly Conditional on Kaczmarek et al. `2612.06217v1` External Priors!)*
**Explicit Conditionality Statement:** Regime 2 adds the external Gaussian parallax-magnitude prior $\chi^2_{\rm prior} = ((|\pi_E| - \pi_{E,\rm cat})/\sigma_{\pi_E,\rm cat})^2$ derived from Kaczmarek et al.’s point-mass joint DR4 fits (`ULENS-0826`: $0.106 \pm 0.013$; `Anubysia`: $0.043 \pm 0.023$), shown BOTH with dark-lens $f_s = 1$ AND with free $f_s \in (0, 1]$ to isolate the exact physical effect of each external prior. **Regime 2 is NOT a photometry-only exclusion and does NOT replace future joint 1D-AL epoch-astrometry modeling.**

| Target (Regime 2 — Conditional on Kaczmarek+ Priors) | Lens Model | Grid Pts | Mode | $\chi^2_{\min}$ | $\Delta\chi^2 = 3.84$ | $\Delta\chi^2 = 6.0$ | $\Delta\chi^2 = 9.0$ | Nominal $\Delta\chi^2 = 25.0$ *(uncal.)* |
|---|---|---:|---|---:|---:|---:|---:|---:|
| **`ULENS-0826`** ($\pi_E = 0.106 \pm 0.013$; PM `100.386 / 100.385`) | `ThinHollowShell_d0.05` | 84 | $f_s=1$ / free | $96.32$ / $96.32$ | $0.383$ / $0.483$ | $0.386$ / $0.801$ | **$1.090$ / $1.090$** | **$1.095$ / $1.095$** |
| | `ThickHollowShell_d0.35` | 75 | $f_s=1$ / free | $95.36$ / $95.10$ | **$0.334$ / $0.396$** | **$0.335$ / $0.415$** | **$1.054$ / $1.054$** | **$1.068$ / $1.068$** |
| | `DarkFermiBall_fw1o3` | 79 | $f_s=1$ / free | $97.16$ / $97.16$ | $0.357$ / $0.455$ | $1.220$ / $1.220$ | **$1.222$ / $1.222$** | $1.228$ / $1.228$ |
| | `l1_HollowBosonStar` | 84 | $f_s=1$ / free | $97.16$ / $96.70$ | **$0.706$ / $0.935$** | **$0.758$ / $0.945$** | **$0.801$ / $0.956$** | **$0.926$ / $1.001$** |
| **`Anubysia`** ($\pi_E = 0.043 \pm 0.023$; PM `78.343 / 76.964`) | `ThinHollowShell_d0.05` | 89 | $f_s=1$ / free | $76.97$ / $75.25$ | **$1.086$** / $1.086$ | **$1.087$** / `2.425` | **$1.089$** / `2.454` | **$1.094$** / `>2.50` |
| | `ThickHollowShell_d0.35` | 90 | $f_s=1$ / free | $73.73$ / $72.62$ | **$1.084$** / $1.506$ | **$1.089$** / $1.514$ | **$1.095$** / $1.522$ | **$1.117$** / $1.552$ |
| | `DarkFermiBall_fw1o3` | 75 | $f_s=1$ / free | $76.56$ / $75.92$ | $1.217$ / $1.216$ | $1.218$ / $1.217$ | **$1.220$ / $1.219$** | $1.225$ / $1.225$ |
| | `l1_HollowBosonStar` | 83 | $f_s=1$ / free | $77.16$ / $71.67$ | **$0.756$ / $0.901$** | **$0.812$ / $0.925$** | **$0.866$ / $0.950$** | **$1.033$ / $1.042$** |

**Key Quantitative Takeaway of Regime 1 vs Regime 2:**
- On **`ULENS-0826`**, Kaczmarek et al.’s $\pi_E = 0.106 \pm 0.013$ prior **alone** (even with **free $f_s$**) collapses **BOTH** Degeneracy I (`ThickHollowShell` `1.443 / 1.712` $\to$ **`1.054 / 1.068`**) AND Degeneracy II (`ThinHollowShell` nominal `dc=25` `2.430` $\to$ **`1.095`**), and tightens `l1_HollowBosonStar` to `0.801` (`fs=1`) / `0.956` (`free`).
- On **`Anubysia`**, because $\pi_E = 0.043 \pm 0.023$ is $< 2\sigma$ from zero, the $|\pi_E|$ prior alone eliminates the wide-parallax branch (`ThickHollowShell` `1.66 -> 1.52`) but leaves BOTH low-$|\pi_E|$ ultra-stretched blended branches (`ThickHollowShell` `1.25–1.55` and `ThinHollowShell` `2.15–2.50`) open under free $f_s$; imposing the dark-lens unblended condition **$f_s = 1$** collapses BOTH cleanly to **`1.089 / 1.094`** (`ThinHollowShell`) and **`1.095 / 1.117`** (`ThickHollowShell`)!

---

## 4. True Candidate-Radius Feldman–Cousins / Neyman Coverage Calibration (`1,400` Injections, Fixed Bugs 4A & 4B!)

For all 14 candidate `(model, xi_0)` benchmarks, we generated **$N_{\rm MC} = 100$ synthetic realizations AT the candidate model $M(\xi_0, \hat{\theta}(\xi_0))$** on the exact real Gaia DR4 timestamps and uncertainties — **jointly resampling the external prior measurement $\pi_{E,\rm cat}^{\rm syn} \sim \max(0, \mathcal{N}(|\hat{\pi}_E|, \sigma_{\pi_E}^2))$ in Regime 2 (fixing Bug 4A)** and profiling over **multi-scale caustic-tracked local offsets down to `±0.0004` + incumbent-seeded distant global branches (fixing Bug 4B)** — to evaluate $T_{\rm FC}(\xi_0) = \chi^2_M(\xi_0) - \min(\chi^2_{\rm PM}, \min_\xi \chi^2_M(\xi))$ and $T_{\rm pair}(\xi_0) = \chi^2_M(\xi_0) - \chi^2_{\rm PM}$ (all raw 100-sample arrays persisted in JSON):

| Calibration Set ($N_{\rm MC}=100$ each) | Model @ $\xi_0$ | $z_0$ (`<1e-3`) | Med | $c_{95,\rm FC}$ (Boot 95% CI) | Cov @ `3.841` | $c_{95,\rm pair}$ (Med) | Real $T_{\rm FC}$ / $T_{\rm pair}$ | Calibrated 95% Verdict & Contiguity |
|---|---|---:|---:|---:|---:|---:|---:|:---|
| **`ULENS-0826` R1 (`free`)** | `ThinHollowShell_d0.05` @ `1.150` | `0%` | `0.20` | `1.16` (`[0.88, 1.53]`) | `100%` | `-38.64` (`-62.2`) | **`163.68` / `+159.59`** | **EXCLUDED (contiguous $\le 9$ to `2.50`; dip `+23.83` at `2.40`)** |
| | `ThickHollowShell_d0.35` @ `1.400` | `1%` | `0.38` | `3.28` (`[2.18, 4.91]`) | `96%` | `-2.59` (`-12.3`) | **`12.02` / `+6.81`** | **EXCLUDED (contiguous to `2.50`)** |
| | `ThickHollowShell_d0.35` @ `1.800` | `4%` | `0.29` | `4.17` (`[2.52, 5.24]`) | `93%` | `-17.99` (`-33.5`) | **`67.86` / `+62.65`** | **EXCLUDED (contiguous to `2.50`)** |
| | `DarkFermiBall_fw1o3` @ `1.260` | `12%` | `0.12` | `1.29` (`[1.05, 1.45]`) | `100%` | `-15.27` (`-32.1`) | **`79.61` / `+76.47`** | **EXCLUDED (contiguous to `2.50`)** |
| | `l1_HollowBosonStar` @ `1.260` | `4%` | `0.21` | `2.80` (`[1.93, 4.02]`) | `97%` | `-17.11` (`-38.3`) | **`31.95` / `+27.06`** | **EXCLUDED (contiguous to `2.50`)** |
| **`ULENS-0826` R2 (`fs=1+\pi_E`, prior resampled)** | `ThinHollowShell_d0.05` @ `1.150` | `4%` | `0.29` | `2.19` (`[1.47, 3.07]`) | `99%` | `-114.27` (`-147.0`) | **`260.30` / `+256.23`** | **EXCLUDED (contiguous to `2.50`)** |
| | `ThickHollowShell_d0.35` @ `1.150` | `33%` | `0.38` | `3.00` (`[2.36, 3.71]`) | `98%` | `-76.47` (`-108.3`) | **`132.55` / `+127.53`** | **EXCLUDED (contiguous to `2.50`)** |
| | `DarkFermiBall_fw1o3` @ `1.260` | `9%` | `0.10` | `1.35` (`[1.03, 2.92]`) | `99%` | `-38.44` (`-58.8`) | **`89.93` / `+86.70`** | **EXCLUDED (contiguous to `2.50`)** |
| | `l1_HollowBosonStar` @ `1.260` | `7%` | `0.30` | **`3.46`** (`[2.28, 5.68]`) | **`97%`** | `-0.14` (`-10.4`) | **`213.16` / `+209.94`** | **EXCLUDED (contiguous to `2.50`)** |
| **`Anubysia` R1 (`free`)** | `ThinHollowShell_d0.05` @ `1.150` | `8%` | `0.01` | `0.36` (`[0.09, 0.57]`) | `99%` | `-10.01` (`-23.7`) | **`16.05` / `+15.01`** | **POINTWISE EXCLUDED at `1.150`** *(valley `[2.35, 2.40]`: `dPM=+5.46`!)* |
| | `ThickHollowShell_d0.35` @ `1.625` | `6%` | `0.54` | `4.21` (`[2.31, 6.24]`) | `93%` | `+1.93` (`-4.9`) | **`8.92` / `+4.50`** | **EXCLUDED (contiguous to `2.50`)** |
| | `ThickHollowShell_d0.35` @ `1.800` | `5%` | `0.29` | `5.23` (`[2.96, 7.44]`) | `94%` | `-0.39` (`-12.3`) | **`58.38` / `+53.97`** | **EXCLUDED (contiguous to `2.50`)** |
| | `DarkFermiBall_fw1o3` @ `1.260` | `36%` | `0.01` | `0.09` (`[0.05, 0.12]`) | `100%` | `-6.17` (`-23.0`) | **`13.20` / `+11.51`** | **POINTWISE EXCLUDED at `1.260`** *(valley `[1.39, 1.46]`: `dPM=+7.04`!)* |
| | `l1_HollowBosonStar` @ `1.260` | `7%` | `0.46` | `6.11` (`[3.76, 7.87]`) | `89%` | `+3.14` (`-6.4`) | **`36.75` / `+30.70`** | **EXCLUDED (contiguous to `2.50`)** |

**Explicit Calibration Notes & Retraction of v1 Frozen-Prior Artifact:**
- **Retraction of v1 `14.19 (60%)` Claim:** With proper joint prior resampling in Regime 2 (Bug 4A fixed), `ULENS-0826` R2 `l1_HollowBosonStar @ 1.260` drops from the erroneous v1 `c95_FC = 14.19 (60%)` down to Wilks-consistent **`c95_FC = 3.46 (97%)`**; across all 4 Regime 2 calibrations, coverage at `3.841` is `97%–99%`, while observed `T_FC` values (`89.93–260.30`) exceed `c95_FC` by factors of `26–119`.
- **Discrete-Grid Caustic Caveat:** On the two razor-sharp `Anubysia` R1 caustic rows (`ThinHollowShell @ 1.150` and `DarkFermiBall @ 1.260`), discrete local steps down to `±0.0004` still yield modest `c95_FC` (`0.36` and `0.09`); continuous sub-$10^{-4}$ 1D profiling could raise `c95_FC` toward the asymptotic $\sim 3.84$ scale, which remains far below real data (`T_FC = 16.05` and `13.20`), and both rows are explicitly flagged as **pointwise exclusions at $\xi_0$** because of their higher-$\xi$ secondary valleys (`[2.35, 2.40]` and `[1.39, 1.46]`).
- **Mild Smooth-Model Super-Wilks Tail in Regime 1:** On `Anubysia` R1 `l1_HollowBosonStar @ 1.260` (`c95_FC = 6.11`, `cov@3.84 = 89%`) and `ThickHollowShell @ 1.800` (`c95_FC = 5.23`, `cov@3.84 = 94%`), genuine multi-branch nuisance flexibility mildly inflates $c_{95,\rm FC}$ above `3.841`, demonstrating why empirical candidate-radius calibration remains scientifically essential.

---

## 5. Hygiene Disclosures (§A.9), Unclipped-94 Sensitivity Check, & Accurate Literature Attribution (§A.10)

### 5.1 Anubysia Fixed-Radius Sensitivity Check on ALL 94 Unclipped Transits
*(Explicitly a **fixed-radius sensitivity check** under the unclipped baseline scatter floor `1.660%` [PM `fs=1: 69.74`, `free: 68.78`] using wide-box compass + clean-92 incumbent seeds; **NOT** a full 94-epoch profile likelihood.)*

| Model | Fixed Test $\xi$ | Unclipped-94 $\Delta\chi^2_{\rm PM}$ ($f_s=1$) | Unclipped-94 $\Delta\chi^2_{\rm PM}$ (`free`) | Best-Fit $f_s$ (`free`) | Consistency with Clean-92 |
|---|---:|---:|---:|---:|:---|
| `ThinHollowShell_d0.05` | `1.15` | **`+35.21`** | `+4.71` | `0.796` | `fs=1` strongly rejected; wider floor softens `free` |
| `ThickHollowShell_d0.35` | `1.32` | **`+12.52`** | `+0.31` | `0.072` | Confirms blended corridor at `1.32` persists on 94 pts |
| `ThickHollowShell_d0.35` | `1.80` | **`+47.73`** | **`+19.41`** | `0.476` | Both modes clearly rejected past the blended corridor |
| `DarkFermiBall_fw1o3` | `1.26` | **`+11.59`** | `+3.46` | `0.814` | `fs=1` rejected; `free` softened by 2× larger error floor |
| `DarkFermiBall_fw1o3` | `1.55` | **`+10.32`** | **`+11.28`** | `1.000` | Both modes clearly rejected past secondary valley |
| `l1_HollowBosonStar` | `1.28` | **`+14.72`** | **`+15.68`** | `1.000` | Both modes clearly rejected |

### 5.2 Secondary Target (`ULENS-0323`) & Theoretical Qualifications
- **`ULENS-0323` Baseline Honesty:** On raw Gaia DR4 errors, Magnified Source-ELL ($\chi^2 = 404.06$ at $P = 72.900\,\text{d}$; Codex refined $398.05$ at $72.9175\,\text{d}$) remains strongly preferred over Unmagnified Blend-ELL ($\chi^2 = 448.87$ at $P = 72.960\,\text{d}$; $\Delta\chi^2_{\rm raw} = +44.81$, conditional on the adopted noise model). We explicitly do **not** call the $|t - 2948| > 400\,\text{d}$ far sample ($N = 23$, `sig_stoch = 1.356%`) "wing-free", because while catalog-timescale amplification is `max A_cat = 1.0108`, the strongly blended free fit reaches **`max A_free = 1.1116`** inside the far sample. `ULENS-0323` is strictly a secondary ELL-contaminated check.
- **Exterior Plateau & Aligned Central-Image Qualifications:** While a sole exterior positive-parity image obeys $A_+ = (1 + A_{\rm PSPL})/2$ (exact photometric degeneracy with a half-blended PSPL curve), additional interior rays, finite support, and noncompact tails modify real profiles, and photometry alone does not uniquely identify a plateau's physical origin. Likewise, the central-image magnification formula for a thin spherical shell applies only to the central image itself and must not be read as total aligned magnification whenever additional Einstein rings exist.

### 5.3 Accurate Attribution to All 9 Mandatory Prior Works (§A.10)
1. **Mao & Witt (1998)** (`astro-ph/9804045`): foundational extended-source astrometric microlensing theory.
2. **Takahashi (2003)** (*ApJ* **595**, 418): opaque finite-size lenses and image occultation.
3. **Lee et al. (2010)** (`1005.3021`, Eqs. 11 & 14): finite-source, finite-lens, and luminous-lens astrometric microlensing.
4. **Lake & Zheng (2017)** (*MNRAS* **465**, 2018–2032, `arXiv:1601.03051`): planar ring lenses — accurately noting that their analysis covers **formal caustics, inclination, and smoothing** (not merely edge pseudo-caustics), distinct from Abel-projected 3D hollow spherical shells.
5. **Bhandari, Rentala, Thalapillil & Verma (2025)** (`2511.21823v1`), *"Probing Exotic Astrophysical Dark Objects through Astrometric Microlensing from Gaia"*: solid-core extended dark-object astrometric microlensing prior art.
6. **Wyrzykowski et al. (2020)** (`1901.07281`): `Gaia16aye` (`2032454944878107008`) binary-lens discovery and confounder.
7. **Gaia Collaboration / Wyrzykowski et al. (2026)** (`2612.04044v1`): official Gaia DR4 microlensing catalog release.
8. **Kaczmarek et al. (2026)** (`2612.06217v1`): definitive Gaia DR4 isolated BH parameters (`Izanamisia` Gold, `Anubysia` & `Velysia` Silver; explicitly distinguishing model-dependent dark-lens classification from `99.5%` `popclass` BH probability and noting `OGLE-BLG-ELL-010538` on `Velysia`).
9. **Qi et al. (2026)** (`2612.09854v1`): spectroscopic follow-up justifying retirement of `Gaia-BHOI-027`.

---

## 6. Three Pre-Audit Checks & Research Loop Update

- **(a) Leading terms, boundaries & smooth weights:** Exact 2D image-plane Liouville quadrature (`< 10^{-10}` independently confirmed by Codex; PCHIP `2.72e-5`); exact joint convex QCQP ELL cap (`A2_src = 0.150000` on Codex Counterexample A4; `max A2_src = 15.0000%` across 100% of `ULENS-0323`); exact ascending & descending crossing interpolation (`< 10^{-12}`); literal bit-64 CCD predicate on `Anubysia`.
- **(b) Coefficient/normalization consistency & full provenance:** **`0 / 1,693` nested violations**, **`10 / 10` Codex Round-2 + Seat A4 Round-5 counterexamples matched or beaten organically**, and **all 3,386 saved 10-decimal optimal parameter vectors** in `round5_global_dr4_results.json` verified to reproduce exact un-interpolated `A_2d_exact` $\chi^2$ to **`max |chi2_re - chi2_json| = 4.999e-7`** (`0` exceptions $> 10^{-5}$).
- **(c) Error margins, convergence & true coverage:** 1,400 fixed Bug-4A + Bug-4B candidate-radius Feldman–Cousins synthetic injections across all 4 lens families on `ULENS-0826` and `Anubysia` (joint prior resampling in Regime 2, caustic-tracked local offsets down to `±0.0004`, explicit pointwise vs contiguous classification, 10,000-trial bootstrap CIs, all raw samples persisted), zero uncalibrated "$5\sigma$" claims, and transparent Regime 1 vs conditional Regime 2 separation.
- **Prediction $\to$ Evidence $\to$ Judgment Update $\to$ Earliest Open Bottleneck:** Extending the unrestricted wide-box multi-branch profiler through `[2.15, 2.50]` with `tE = 560 d` + caustic-peak continuation organically captured `10 / 10` Codex + A4 counterexamples and established **two physical photometric degeneracies** (Wide-Parallax Blended Thick-Shell Corridors and Ultra-Stretched Blended Thin-Shell Caustic Grazing) — demonstrating quantitatively why external Gaia DR4 astrometric parallax **and** dark-lens unblended constraints ($f_s = 1$) are jointly required to close extended-lens exclusion windows cleanly back to $\xi \approx 1.05\text{--}1.10$. **Earliest open bottleneck** for Paper A-II’s ultimate observational program remains downloading and jointly modeling **real Gaia DR4 per-CCD 1D AL epoch astrometry (`EpochAstrometry`)** on `ULENS-0826` (*Izanamisia*) and `Anubysia` (*ULENS-0521*) with self-consistent extended-lens astrometric kernels.
