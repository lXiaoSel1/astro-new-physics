# Track A — Round 5 Phase 2B Red-Team Adversarial Audit of Paper A-II (`Seat A2` Observational Rebuild)

**Date:** 2026-12-30  
**Auditor:** Seat A4 (Red Team Adversary — Pre-Codex Round-3 Gatekeeper)  
**Target Audited:**
- [`seat-2/round5_global_dr4.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4.py)
- [`seat-2/round5_global_dr4_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_results.json)
- [`seat-2/round5_global_dr4_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_report.md)

**Independent Red-Team Attack Scripts & Saved Metrics (CPU-only, $\le 2$ threads, all prior Wave 1–4 & Phase 2A files untouched):**
- [`seat-4/round5_phase2b_a2_attack.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round5_phase2b_a2_attack.py)
- [`seat-4/round5_phase2b_thin_trace.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round5_phase2b_thin_trace.py)
- [`seat-4/round5_phase2b_a2_metrics.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round5_phase2b_a2_metrics.json)

---

## 0. Executive Pre-Codex Round-3 Verdict Scorecard

**OVERALL VERDICT: `HOLD — DO NOT SUBMIT TO CODEX ROUND 3 UNTIL 2 LETHAL CATCHES ARE PATCHED!`**

Seat A2's Round-5 rebuild genuinely fixed almost every Round-4 structural flaw (`0 / 1,647` nested violations, `0 / 8` QCQP ELL bypasses, `8 / 8` Codex Round-2 counterexamples organically matched/beaten, and `0 / 25` off-grid kills across `ULENS-0826` R1/R2, `ULENS-0323`, and `Anubysia` ThickShell/DFB/$\ell=1$ BS). **HOWEVER**, our merciless wide-box attacker and MC forensic audit caught **TWO Codex-lethal failures** that Codex Round 3 would destroy immediately if left unpatched:

| Attack Front | Scope Audited | Result | Pre-Codex Verdict |
|---|---|---|:---:|
| **Front 1: Provenance, Nesting & Hygiene** | All `1,647` grid points, parameter vectors, bit-64 predicate, `ULENS-0323` caps & far-sample disclosure | `0 / 1,647` nested viol., `0` missing vectors, `max A2_src = 15.0000%`, literal bit-64 match, `max A_free = 1.1116` disclosed | **PASS** *(2 minor notes)* |
| **Front 2: Exact Convex QCQP ELL Cap** | Codex Counterexample A4 + 7 adversarial waveforms (`A2=0.90`, `fs=0.02`, dual-cone, neg-$F_b$, near-singular) | **`0 / 8` bypasses**, **`0 / 8` nesting violations**, exact `15.0000%` clamp everywhere | **100% PASS** |
| **Front 3A: Wide-Box Off-Grid Hunt (`ULENS-0826` R1/R2, `ULENS-0323`, `Anubysia` Thick/DFB/$\ell=1$)** | `25` aggressive wide-box DE + ultra-stretched $t_E \in [220, 600]\,\text{d}$ probes beyond claimed `3.84/9/25` walls | **`0 / 25` kills** (all walls held; confirmed NO `tE~600 d` bypass on `ULENS-0826` R2 ThickShell!) | **100% PASS** |
| **Front 3B: Wide-Box Off-Grid Hunt (`Anubysia ThinHollowShell_d0.05 free`)** | Full trace across $\xi \in [2.15, 2.50]$ in BOTH Regime 1 (`free`) AND Regime 2 (`free`, $\pi_E=0.043\pm0.023$) | **LETHAL KILL:** Uncaptured ultra-stretched caustic-grazing branch drops to **`dPM = +5.46` (R1) / `+5.06` (R2) at $\xi=2.400$** and stays **`< 25` through $\xi=2.500$** (`+19.11` / `+18.30`, crushing A2 by `-272` to `-378` $\chi^2$)! **Breaks ALL THREE contours (`6.0`, `9.0`, `25.0`) in BOTH R1 & R2 `free`!** | **FAIL (MUST PATCH)** |
| **Front 4: Section 4 Candidate-Radius FC Calibration (`1,400` Injections)** | Forensic code audit + independent MC re-calibration across 5 headline candidate points | **2 LETHAL MC BUGS:** (4A) Frozen `piE_cat` in R2 created the fake **`c95_FC = 14.19 (cov=60%)`** headline (fixed $\to$ **`3.56, cov=95%`** Wilks!); (4B) Coarse `±0.08` hole around $\xi_0$ in `scan_xis` forced fake **`c95_FC = 0.00`** on 5/14 calibrations and downward-biased ThickShell (`3.09 -> 3.61`). *(Good news: all 5 exclusions still hold after fixing!)* | **FAIL (MUST PATCH)** |

---

## 1. Front 1 — 1,647-Point Provenance, Nesting, Bit-64 Predicate & Hygiene Audit: **PASS (2 Minor Notes)**

Direct programmatic inspection of [`round5_global_dr4_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_results.json):
- **Global Nested Monotonicity (`chi2_free <= chi2_fs1 + 1e-6`):** **`0 / 1,647` violations** across all 5 complete profiles (`318` `ULENS-0826 R1`, `314` `ULENS-0826 R2`, `362` `Anubysia R1`, `326` `Anubysia R2`, `327` `ULENS-0323 R1`).
- **Full Parameter-Vector Provenance:** `0` missing solution vectors; every single one of the `1,647` grid points in both `unblended_fs1` and `free_blend` persists exact `[t0, u0, tE, piEN, piEE]`, `Fs`, `Fb`, `fs`, and exact un-interpolated `A_2d_exact` $\chi^2$.
- **`ULENS-0323` Production QCQP Cap Audit:** Across all `327` grid points (both modes), `max A1_src = 12.9961%`, **`max A2_src = 15.0000%`** (`0` violations of the `15.0000%` physical ELL bound).
- **`Anubysia` Literal Bit-64 Predicate (§A.9):** Verified directly from `gaiadr4_anubysia_EpochPhotometry.csv` that `all((phot_ccd_proc_flags[:10] & 64) != 0)` equals `(transit_acq_flags & 4096) != 0` identically on all 94 transits, rejecting only TCB `1954.1813` and `1954.2553` (`92` retained epochs, calibrated floor `0.8559%`).
- **`ULENS-0323` Far-Sample Honesty:** Explicitly retracts the "wing-free" label and honestly reports `max_A_PSPL_in_far_cat = 1.01081`, **`max_A_PSPL_in_far_free = 1.11165`**.
- **Two Minor Cleanup Items Before Finalizing:**
  1. **Dropped Unclipped-94 `Anubysia` Sensitivity Check (`unclipped94_present_in_r5 = False`):** Round 4 verified that keeping the 2 bit-64 transits leaves the main walls unchanged; Round 5 dropped this sensitivity check from code, JSON, and report. Re-include a compact 4-line unclipped-94 sensitivity table (or explicit JSON entry) so Codex §A.9 cannot ask why it vanished.
  2. **Bibliography Year Typo (`report.md` line 150):** Still cites `Lake & Zheng (2016)` (`1601.03051`); the published MNRAS journal version is **Lake & Zheng (2017)** (*MNRAS* **465**, 2018; arXiv posted Jan 2016). Match Paper A-I's corrected bibliography (`Lee et al. 2010`, *MNRAS* **407**, 1597; `Lake & Zheng 2017`, *MNRAS* **465**, 2018).

---

## 2. Front 2 — Adversarial Attack on `solve_linear_flux_exact_qcqp` (8 Nasty Waveforms): **100% PASS**

We attacked Seat A2's new 5D/6D jointly constrained convex QCQP solver (`round5_global_dr4.py:130–248`) on real `ULENS-0323` timestamps (`N = 84`, `max_ell_amp = 0.15`) using Codex's exact Counterexample A4 plus 7 extreme edge cases:

| # | Adversarial Waveform (Cap $A_{1,\rm src}, A_{2,\rm src} \le 0.15$) | `fs=1` $(A_1, A_2)$ | `free` $(A_1, A_2, f_s)$ | Nesting ($\chi^2_{\rm free}\le\chi^2_{f_s=1}$) | Bypass? |
|---|---|---|---|---|:---:|
| 1 | **Codex Counterexample A4:** $F = A[1 + 0.25\cos(2\omega t)]$ | `(0.0549, 0.150000)` | `(0.0541, 0.150000, 0.993)` | `5393.78 <= 5396.10` | **NO** |
| 2 | Huge unblended $A_2 = 0.90\sin(2\omega t)$ | `(0.150000, 0.150000)` | `(0.150000, 0.150000, 1.000)` | `146789 <= 146789` | **NO** |
| 3 | Blended dual-cone ($A_1=0.40, A_2=0.35$, $f_s\approx 0.13$) | `(0.150000, 0.150000)` | `(0.150000, 0.150000, 0.126)` | `365.47 <= 104431` | **NO** |
| 4 | Extreme low-blend ($f_s^{\rm true}=0.02, A_2=0.50$) | `(0.150000, 0.150000)` | `(0.150000, 0.150000, 0.019)` | `11.13 <= 122.41` | **NO** |
| 5 | Negative-$F_b$ edge ($F_b^{\rm true} = -200, A_2=0.30$) | `(0.0639, 0.150000)` | `(0.0639, 0.150000, 1.000)` | `2788.78 <= 2788.78` | **NO** |
| 6 | Near-singular flat $A_i = 1 + 10^{-4} e^{-\dots}$ ($A_2=0.40$) | `(0.00002, 0.06668)` | `(0.00002, 0.06668, 1.000)` | `124.21 <= 124.21` | **NO** |
| 7 | $45^\circ$ phase-rotated dual-cone ($A_1=0.30, A_2=0.30$) | `(0.150000, 0.150000)` | `(0.150000, 0.150000, 0.288)` | `1861.07 <= 57718` | **NO** |
| 8 | Real `ULENS-0323` data with tiny bump $A_i$ | `(0.09555, 0.10014)` | `(0.09555, 0.10014, 1.000)` | `6509.32 <= 6509.32` | **NO** |

**Verdict:** **`0 / 8` bypasses, `0 / 8` nesting violations.** Codex Counterexample A4 is permanently dead.

---

## 3. Front 3 — Unrestricted Wide-Box Global Off-Grid Attack (`28` Probes + Full Branch Trace)

We attacked all 5 profiles across the full unrestricted physical box ($|\pi_{E,N}|, |\pi_{E,E}| \le 1.22$, $t_E \in [15, 600]\,\text{d}$, $u_0 \in [-2.6, 2.6]$, $t_0 \pm 120\,\text{d}$, free $f_s$) using **two independent Differential Evolution passes** (global box + dedicated ultra-stretched $t_E \in [220, 598]\,\text{d}$ box) + stratified rim-skimming seeds + physical-simplex Nelder–Mead polish + exact un-interpolated `A_2d_exact` evaluation.

### 3.1 What HELD 100% Rock Solid (`0 / 25` Kills!)
- **`ULENS-0826` Regime 1 (`0 / 9` kills):** Every claimed contour held (`ThinShell 1.115/1.65/2.10` $\to \Delta\chi^2 \ge +172.2$; `ThickShell 1.470` $\to +10.56 > 9.0$, `1.740` $\to +32.08 > 25.0$; `DFB 1.245/1.42` $\to \ge +119.3$; `l1 BS 1.235` $\to +14.86 > 9.0$, `1.320` $\to +151.1 > 25.0$).
- **`ULENS-0826` Regime 2 (`0 / 4` kills):** Explicitly hunted an Anubysia-like ultra-stretched ($t_E \sim 550\text{--}600\,\text{d}$, low-$f_s$) bypass on `ThickHollowShell_d0.35 (free)` at $\xi = 1.12, 1.32, 1.45$ — **confirmed NO bypass exists** ($\Delta\chi^2 = +60.07, +48.55, +30.55$); `l1 BS 1.02` gave $+33.54 > 25.0$.
- **`Anubysia` ThickShell / DFB / $\ell=1$ BS (`0 / 10` kills):** `R1 ThickShell 1.675` $\to +11.78 > 9.0$, `1.760` $\to +37.02 > 25.0$; `R1 l1 BS 1.120` $\to +11.08 > 9.0$; `R2 ThickShell fs=1 1.150` $\to +62.21$; `R2 ThickShell free 1.575` $\to +42.02 > 25.0$.
- **`ULENS-0323` Regime 1 (`0 / 2` kills):** `ThickShell 1.470` $\to +12.93 > 9.0$; `DFB 1.365` beat A2's nearby `1.360` (`87.07` $\to$ `67.54`, $t_E=539.7\,\text{d}$) but remained $+16.73 > 9.0$ (note: A2 already reported a secondary DFB valley out to `dc=25` at `1.620`).

### 3.2 LETHAL KILL #1 — Newly Discovered Ultra-Stretched Caustic-Grazing Branch on `Anubysia ThinHollowShell_d0.05 (free_blend)` (BOTH Regime 1 AND Regime 2!)

In [`round5_global_dr4_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_report.md) §§3.2–3.3, Seat A2 claimed that `Anubysia ThinHollowShell_d0.05 (free_blend)` permanently exceeds:
- **Regime 1:** $\Delta\chi^2 = 6.0$ beyond **`1.086`**, $\Delta\chi^2 = 9.0$ beyond **`1.088`**, and $\Delta\chi^2 = 25.0$ beyond **`2.153`** (with stored $\chi^2 = 310.1$ at $\xi=2.30$ and $366.0$ at $\xi=2.50$);
- **Regime 2 ($\pi_E=0.043\pm 0.023$):** $\Delta\chi^2 = 6.0$ beyond **`1.087`**, $\Delta\chi^2 = 9.0$ beyond **`1.088`**, and $\Delta\chi^2 = 25.0$ beyond **`2.190`** (with stored $\chi^2 = 264.3$ at $\xi=2.225$ and $473.3$ at $\xi=2.50$).

**ALL SIX OF THOSE CONTOURS ARE DIRECTLY REFUTED!** Our wide-box attacker and continuation trace (`round5_phase2b_thin_trace.py`) discovered a smooth, physical **ultra-stretched low-parallax caustic-grazing branch** ($t_E \approx 540\text{--}600\,\text{d}$, $f_s \approx 0.15\text{--}0.24$, $u_0 \approx \xi - 0.391$, $|\pi_E| \approx 0.001\text{--}0.019$) extending continuously from $\xi = 2.15$ all the way past the upper grid boundary $\xi = 2.50$:

| $\xi$ | **R1 `chi2_exact`** | **R1 $\Delta\chi^2_{\rm PM}$** (`PM=75.037`) | **R2 `chi2_exact`** | **R2 $\Delta\chi^2_{\rm PM}$** (`PM=76.964`) | $f_s$ | $t_E$ (d) | $u_0$ | $|\pi_E|$ | A2 Contours Broken |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `2.150` | `87.5835` | `+12.55` | `90.8788` | `+13.92` | `0.166` | `593.5` | `+1.727` | `0.0012` | `<25` (R1/R2) |
| `2.200` | `88.4084` | `+13.37` | `91.7625` | `+14.80` | `0.154` | `567.3` | `-1.784` | `0.0009` | **KILLS R1 `2.153` & R2 `2.190` (`<25`)!** |
| `2.250` | `88.5330` | `+13.50` | `91.4562` | `+14.49` | `0.155` | `600.0` | `-1.840` | `0.0037` | `<25` (R1/R2; crushes A2 by `-173`) |
| `2.300` | `85.8942` | `+10.86` | `88.3168` | `+11.35` | `0.159` | `575.3` | `+1.896` | `0.0072` | `<25` (crushes A2's `310.1` by `-224`) |
| `2.350` | `83.2413` | **`+8.20`** | `85.1156` | **`+8.15`** | `0.172` | `600.0` | `+1.952` | `0.0115` | **KILLS R1 & R2 `dc=9.0` (`1.088`)!** |
| `2.370` | `81.7350` | **`+6.70`** | `83.4554` | **`+6.49`** | `0.179` | `600.0` | `+1.975` | `0.0128` | `<9.0, <25` (R1/R2) |
| **`2.400`** | **`80.4959`** | **`+5.46`** | **`82.0267`** | **`+5.06`** | **`0.192`** | **`598.8`** | **`+2.009`** | **`0.0145`** | **KILLS R1 & R2 `dc=6.0` (`1.086/1.087`), `9.0`, `25.0`!!** |
| `2.430` | `81.9219` | **`+6.88`** | `83.3269` | **`+6.36`** | `0.207` | `581.4` | `+2.043` | `0.0157` | `<9.0, <25` (R1/R2) |
| `2.450` | `84.0478` | `+9.01` | `85.3680` | **`+8.40`** | `0.215` | `569.6` | `+2.065` | `0.0166` | **KILLS R2 `dc=9.0`, R1 & R2 `dc=25`!** |
| `2.480` | `89.2937` | `+14.26` | `90.4891` | `+13.53` | `0.227` | `551.9` | `+2.099` | `0.0179` | `<25` (R1/R2) |
| **`2.500`** | **`94.1469`** | **`+19.11`** | **`95.2627`** | **`+18.30`** | **`0.235`** | **`540.4`** | **`+2.121`** | **`0.0187`** | **STILL `< 25` AT GRID EDGE `2.50`! (crushes A2 by `-272` R1 / `-378` R2!)** |

- **Exact Reproduction Vector at $\xi = 2.400$ (R1):** `p = [2640.43466, +2.00885, 598.84457, +0.00554, -0.01344]`, `fs = 0.1920`, exact un-interpolated `A_2d_exact` $\chi^2 = 80.4959$ ($\Delta\chi^2_{\rm PM} = +5.4585$). Independently cross-checked with Seat A4's brute-force 2D polar source-disk quadrature from analytical $m(x)$ roots (`< 0.96%` max relative flux difference across all 92 epochs even directly on top of the $\delta=0.05$ caustic spike — confirming 100% physical validity!).
- **Why Regime 2 Fails Here Too (While `fs = 1` Survives!):** Because this branch has tiny parallax $|\pi_E| = 0.0145$, it sits just $1.2\sigma$ from Kaczmarek et al.'s prior $\pi_E = 0.043 \pm 0.023$ ($\chi^2_{\rm prior} = 1.53$), so the parallax prior barely penalizes it! By contrast, imposing dark-lens **$f_s = 1$** eliminates this $f_s \approx 0.19$ corridor completely (preserving `R2 fs=1 dc=25 = 1.094`).
- **Exact Root Cause in `round5_global_dr4.py`:**
  1. `ANCHOR_XIS` (`line 82`) stops at `2.15` — zero compass anchors at `2.35` or `2.50`.
  2. `anchor_compass_multistart` (`line 448`) caps `tE_grid = [0.8, 1.35, 2.8] * tE_cat` — on `Anubysia` (`tE_cat = 86.4 d`), that stops at **`241.9 d`**, never seeding the `tE = 500–600 d` corridor!
  3. `BASE_XI_GRID` (`line 80`) jumps from `2.15` to `2.30` to `2.50` ($\Delta\xi = 0.15\text{--}0.20$), stepping cleanly over the narrow $\delta=0.05$ caustic-grazing valley!
- **Exact Surgical Fix:** Add `2.35, 2.50` to `ANCHOR_XIS`, add `550.0` (or `min(580.0, 6.5 * tE_cat)`) to `tE_grid`, refine `BASE_XI_GRID` to $\Delta\xi \le 0.05$ on `[2.15, 2.50]` (and check if `dc=25` extends beyond `2.50`, reporting `>2.50` honestly via `outer_above_null_exact`!), and update `Anubysia` Regime 1 & Regime 2 `free` contours in Tables 3.2–3.3.

---

## 4. Front 4 — Forensic Audit of Section 4 Candidate-Radius Feldman–Cousins Calibration (`calibrate_candidate_radius_coverage`): **FAIL AS IMPLEMENTED (2 MC Generator Bugs!)**

Inspecting `round5_global_dr4.py:766–842` and re-running independent fixed MC calibrations (`N_MC = 60` per point, saved in `round5_phase2b_a2_metrics.json`) exposed **TWO severe statistical bugs** in Seat A2's Section 4 MC generator — bugs that Codex Round 3 would spot in 10 seconds from Table 4 alone (`c95_FC = 0.00` on 5/14 rows and `c95_FC = 14.19, cov = 60%` on `ULENS-0826 R2 l1 BS`)!

### 4.1 Bug 4A — Frozen External Prior `piE_cat` in Regime 2 Created the Fake `c95_FC = 14.19 (cov = 60%)` Headline!
- **Code Location:** `round5_global_dr4.py:798–816`. When generating synthetic datasets at candidate hypothesis $H_0: M(\xi_0)$ in Regime 2, A2 draws synthetic photometry $F^{\rm syn} \sim \mathcal{N}(F_{\rm true}, \sigma_F^2)$ from $p_{\rm true} = \hat{\theta}(\xi_0)$, **but keeps the external catalog prior measurement $\pi_{E,\rm cat} = 0.106$ FROZEN** instead of fluctuating the auxiliary measurement $\pi_{E,\rm cat}^{\rm syn} \sim \mathcal{N}(|\pi_{E,\rm true}|, \sigma_{\pi_E}^2)$!
- **Mathematical Consequence:** On `ULENS-0826 R2 l1_HollowBosonStar @ 1.260`, the best-fit candidate vector has $|\pi_{E,\rm true}| \neq 0.106$. Holding $\pi_{E,\rm cat} = 0.106$ fixed means EVERY synthetic realization generated under $H_0$ starts with a large deterministic prior penalty $((|\pi_{E,\rm true}| - 0.106)/0.013)^2 \sim 10$ built into `c_cand`, which the alternative profile `min_xi` immediately escapes — inflating `T_FC` artificially!
- **Direct Quantitative Proof (`round5_phase2b_a2_attack.py`):** Simply fluctuating $\pi_{E,\rm cat}^{\rm syn} \sim \mathcal{N}(|\pi_{E,\rm true}|, \sigma_{\pi_E}^2)$ (as standard Neyman/Feldman–Cousins profiling of an auxiliary Gaussian constraint strictly requires!) **collapses `ULENS-0826 R2 l1_HollowBosonStar @ 1.260` from A2's claimed `c95_FC = 14.19 (cov@3.84 = 60%)` right back to `c95_FC = 3.56 (median = 0.67, cov@3.84 = 95% — exact Wilks!)`!**
- **Impact on Paper Narrative:** Line 138 of `round5_global_dr4_report.md` uses `14.19 (60%)` as its headline proof of dramatic non-Wilks under-coverage. **That headline claim is 100% an MC-generator bug and MUST be removed and re-computed with fluctuated external priors!**

### 4.2 Bug 4B — Coarse `±0.08` Hole in `scan_xis` + Weak Single-Seed `maxiter=180` Forces Fake `c95_FC = 0.00` on 5/14 Rows and Downward-Biases `c95_FC`!
- **Code Location:** `round5_global_dr4.py:786`:
  ```python
  scan_xis = [float(x) for x in [0.30, 0.70, 1.00, 1.15, 1.30, 1.45, 1.60, 1.80] if abs(x - xi_actual) > 0.08]
  ```
- **Why This Breaks Valid Coverage:** Under $H_0: \xi = \xi_0$, the standard Wilks/FC statistic $T_{\rm FC}(\xi_0) = \chi^2(\xi_0) - \min_{\xi} \chi^2(\xi)$ derives its $\chi^2_1$ distribution from the synthetic MLE $\hat{\xi}$ fluctuating locally within $\sim \pm 1\sigma_\xi$ of $\xi_0$! Carving a **`±0.08` dead zone** around $\xi_0$ prohibits $\hat{\xi}$ from adjusting locally — so on sharp-caustic models (`ThinHollowShell`, `DarkFermiBall`), where $\sigma_\xi \ll 0.01$, ANY grid point $> 0.08$ away incurs $\Delta\chi^2 \gg 20$, forcing $\hat{\xi} \equiv \xi_0$ on 100% of seeds and producing the **non-physical artifact `c95_FC = 0.00` (`cov@3.84 = 100%`)** on **5 of 14 rows**! Furthermore, seeding distant `scan_xis` solely from `p_true` with `maxiter=180` fails to match the wide-box multi-branch optimizer used on real data!

### 4.3 Side-by-Side Forensic Re-Calibration Table (All 5 Exclusions STILL SURVIVE After Fixing!)

| Candidate Point Tested | A2 Reported $c_{95,\rm FC}$ (`cov@3.84`) | **A4 Fixed-MC $c_{95,\rm FC}$ (`cov@3.84`, med)** | Real Data `OBS T_FC` / `T_pair` | Fixed $c_{95,\rm pair}$ | Still Excluded $\ge 95\%$? |
|---|---:|---:|---:|---:|:---:|
| `ULENS-0826 R1 ThinShell @ 1.150` | `0.00` (`100%`) | `0.00`* (`100%`, sharp $\delta=0.05$ needs continuous $\xi$!) | `190.84` / `+186.75` | `-53.88` | **YES** |
| `ULENS-0826 R1 ThickShell @ 1.400` | `2.88` (`98%`) | **`1.66`** (`98%`, `0.24`) | `12.02` / `+6.81` | `-2.59` | **YES** |
| **`ULENS-0826 R2 l1 BS @ 1.260`** | **`14.19` (`60%` — BUG!)** | **`3.56` (`95%`, `0.67` — EXACT WILKS!)** | `213.16` / `+209.94` | `-2.22` | **YES** |
| `Anubysia R1 ThickShell @ 1.625` | `3.09` (`98%`) | **`3.61`** (`95%`, `0.38`) | `8.92` / `+4.50` | `+2.85` | **YES** |
| `Anubysia R1 DFB @ 1.260` | `0.00` (`100%`) | **`0.40`** (`100%`, `0.01`; needs continuous $\xi$!) | `13.20` / `+11.51` | `-4.56` | **YES** |

*\*Note on Sharp Caustic Models (`ThinShell`, `DFB`):* Even our fine discrete local offsets `±{0.005, 0.01, 0.02, 0.04}` remained coarser than the $\sigma_\xi \sim 10^{-3}$ caustic-edge scale of `ThinHollowShell_d0.05` (keeping `c95_FC = 0.00` on `ThinShell` and `0.40` on `DFB`). **Exact Fix for Seat A2:** Inside `calibrate_candidate_radius_coverage`, replace the coarse `abs(x - xi_actual) > 0.08` exclusion with **(1) a continuous 1D bounded refinement (or fine local window $\pm\{0.0005, 0.0015, 0.004, 0.01, 0.025, 0.05\}$ around $\xi_0$)**, **(2) dual seeding (both `p_true` and the real-data incumbent branch at each distant `scan_xi` plus PM)**, and **(3) fluctuated external prior $\pi_{E,\rm cat}^{\rm syn} \sim \mathcal{N}(|\pi_{E,\rm true}|, \sigma_{\pi_E}^2)$ in Regime 2!** That eliminates BOTH the fake `0.00` entries AND the fake `14.19 (60%)` bug cleanly!

- **Additional Scope Qualification for Section 4:** Because `Anubysia R1 (free)` has real secondary valleys at $\xi \approx 1.39$ (`DarkFermiBall`) and $\xi \in [2.15, 2.50]$ (`ThinHollowShell`), single-radius FC tests at $\xi_0 = 1.150$ (`ThinShell`) or `1.260` (`DFB`) establish **pointwise** exclusion at $\xi_0$, NOT contiguous exclusion for all $\xi \ge \xi_0$. Seat A2 must state pointwise vs contiguous boundaries explicitly for both models!

---

## 5. Exact 3-Point Surgical Patch Checklist Before Codex Round 3

Seat A2 is **one clean, fast surgical patch (~2–3 minutes compute)** away from being genuinely Codex-Round-3 bulletproof:
1. **Fix `Anubysia ThinHollowShell_d0.05` High-$\xi$ Multi-Branch Seeding:** Add `2.35, 2.50` to `ANCHOR_XIS`, include `tE = 550 d` in `anchor_compass_multistart`, refine `BASE_XI_GRID` to $\Delta\xi \le 0.05$ on `[2.15, 2.50]`, re-run `Anubysia` R1 & R2 `ThinHollowShell`, and update Tables 3.2–3.3 honestly (`dc=6.0/9.0` extend past `2.41/2.45`, `dc=25` extends `>2.50` in `free_blend`, while dark-lens `fs=1` remains cleanly bounded at `1.094` in R2 and `1.246` in R1!).
2. **Fix Section 4 Candidate-Radius FC Generator (Bugs 4A & 4B):** Fluctuate $\pi_{E,\rm cat}^{\rm syn} \sim \mathcal{N}(|\pi_{E,\rm true}|, \sigma_{\pi_E}^2)$ in Regime 2; include fine local $\xi$ refinement down to $\pm 5\times 10^{-4}$ around $\xi_0$ (or 1D Brent minimization) + incumbent seeding at distant `scan_xis` to eliminate all fake `c95_FC = 0.00` entries and the fake `14.19 (60%)` artifact; re-run calibration and update Section 4 narrative.
3. **2 Minor Hygiene Polish Items:** Restore a compact unclipped-94 `Anubysia` sensitivity summary in JSON/report, and fix `Lake & Zheng (2016)` $\to$ `Lake & Zheng (2017)` (*MNRAS* **465**, 2018) in §5.
