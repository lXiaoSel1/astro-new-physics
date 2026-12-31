# Seat A5 Round 5 Phase 2B — Independent Verification Report on Paper A-II (`Seat A2`)

- **Seat**: A5 (Independent Verifier), Track A (`track-A-hollow-gaia`)
- **Date**: 2026-12-30
- **Audited Paper A-II Artifacts**:
  - [`round5_global_dr4.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4.py)
  - [`round5_global_dr4_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_results.json)
  - [`round5_global_dr4_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_report.md)
- **Independent Verification Script & Data**:
  - [`round5_phase2b_a2_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/round5_phase2b_a2_verify.py)
  - [`round5_phase2b_a2_verification.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/round5_phase2b_a2_verification.json)
- **Compute Policy**: CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), RAM < 2 GB. All Wave 1–4 and Round 5 Phase 2A Seat-5 files preserved untouched.

---

## Executive Verdict Summary

| Audit Item | Paper A-II Claim / Requirement | Verdict | Independent Verification Metric & Forensic Notes |
| :--- | :--- | :---: | :--- |
| **1a** | `0 / 1,647` nested violations + complete parameter vectors (`3,294` sols) + `ULENS-0323` `A2_src <= 15.0%` | **PASS** | **`0 / 1,647`** violations; `0` schema errors across `3,294` vectors; `ULENS-0323` `max A1=12.9961%`, **`max A2=15.0000%`** |
| **1b** | Independent Green's-theorem 2D FS re-evaluation of 24 saved parameter vectors (`< 1e-3`) | **PASS (with 6-dec note)** | **`22 / 24` <= `3.38e-5`** directly; 2 caustic `DarkFermiBall` pts match A2's `A_2d_exact` at rounded `p` to **`<= 1.64e-4`** (`0.0016`/`0.0023` vs JSON `chi2` is `round(p, 6)` sensitivity on `delta_w=0.015` wall) |
| **2a** | Exact Convex QCQP (`solve_linear_flux_exact_qcqp`) vs independent cone solver | **PASS** | Codex A4 `dchi2=1.18e-11`/`4.04e-8`, DualCone `4.66e-10`/`5.88e-9`; 30 random tests `max rel |dchi2| = 3.72e-10` (`max abs = 1.58e-6`, `max |dA| = 1.11e-6`), `0` cap/nesting violations |
| **2b** | Exact crossing extraction & 160 `outer_vs_PM_nominal` table entries | **PASS** | `0` synthetic diffs; **`159 / 160`** exact (`1 / 160` differs by `1e-5` from 5-dec JSON rounding: `0.73801` vs `0.738`) |
| **2c** | `Anubysia` bit-64 CCD predicate + epoch counts + parallax projection | **PASS** | Exact equality `all(phot_ccd_proc_flags[:10] & 64) == (acq & 4096)` (`94 -> 92` clean, `[1954.1813, 1954.2553]`, floor `0.8559%`); epochs `(99, 92, 84)`; parallax diff `0.00` |
| **3** | 1,400-seed Candidate-Radius FC Calibration (`§A.8`) & forensic optimizer/prior parity | **PASS w/ Caveats** | All `14` raw MC arrays (`1,400` samples) match reported quantiles (`<= 5e-4`) & coverages (`0.0`); all 95% exclusion verdicts hold under fine-grid + multi-seed parity, **with 2 important methodological caveats** documented below! |
| **4** | Report-to-JSON transcription check across all tables in `round5_global_dr4_report.md` | **PASS** | **`365 / 365`** checked table entries match (`0` mismatches) |

---

## 1. Direct Raw-Array Audit (`1,647` Points) & Independent Green's-Theorem 2D Re-Evaluation (`PASS`)

- **Exhaustive Array & Schema Verification**:
  - Verified exact total `318 + 314 + 362 + 326 + 327 = 1,647` grid points (`3,294` saved solution dictionaries across `unblended_fs1` and `free_blend`).
  - **`0 / 1,647`** nested violations (`chi2_free <= chi2_fs1 + 1e-6`), all 5 Point-Mass baselines satisfy `chi2_pm_free <= chi2_pm_fs1`, `max_delta_chi2_consistency_err = 1.0e-5`, and `max_fs_consistency_err = 5.0e-6`.
  - All `654` saved `ULENS-0323` solutions carry `ell_rel`, `A1_src_pct`, `A2_src_pct` with **`max A1_src_pct = 12.9961%`** and **`max A2_src_pct = 15.0000%`** (`0` cap violations).
- **Independent Green's-Theorem 2D FS Re-Evaluation (`24` Vectors: 8 Codex Round-2 Points + 16 Regime 1/2 Edges & Baselines)**:
  - Independent Gould (2004) Gaia TCB parallax matches A2's `earth_parallax_proj` to **`0.00` (`< 1e-15`)**.
  - **22 / 24** vectors (all `PointMass`, `ThinHollowShell`, `ThickHollowShell`, `l1_HollowBosonStar`, plus `DarkFermiBall` at `1.39` & `1.525`) match our independent `fs_green_theorem(..., n_gl=96)` $\chi^2$ to **`<= 3.38e-5`**, and `ULENS-0323` `A2_src_pct` matches to `0.00026%`.
  - **Rounding diagnostic on the 2 caustic-grazing `DarkFermiBall_fw1o3` vectors**:
    - `ULENS-0826` (`xi=1.22, fs=1`): JSON `102.88831` vs Green's theorem at 6-dec JSON `p`: `102.889940` (`0.00163`). Re-evaluating A2's own `A_2d_exact` at the same 6-dec JSON `p` gives **`102.889940`** (difference vs Green's theorem = **`0.000000`**!).
    - `Anubysia` (`xi=1.215, fs=1`): JSON `78.43593` vs Green's theorem at 6-dec JSON `p`: `78.438271` (`0.00234`). Re-evaluating A2's `A_2d_exact` at the same 6-dec JSON `p` gives **`78.438435`** (difference vs Green's theorem = **`1.64e-4 < 1e-3`**!).
    - *Minor recommendation*: Serialize `p` in `round5_global_dr4_results.json` to `8–10` decimals (`round(v, 9)`) rather than `6` decimals so razor-sharp domain-wall caustic vectors reproduce to `< 1e-5` directly from JSON.

---

## 2. Exact Convex QCQP Solver, Crossing Extractor & Data Hygiene (`PASS`)

- **QCQP Solver (`solve_linear_flux_exact_qcqp`) vs Independent SciPy Cone Solver (`SLSQP` + `COBYLA`)**:
  - **Codex Counterexample A4** ($F_i = A_i[1 + 0.25\cos(2\omega t_i)]$, `cap = 0.15`): `fs=1` gives $A_{2,\rm src} = 0.1500000$ ($|\Delta\chi^2| = \mathbf{1.18\times 10^{-11}}$); `free` gives $A_{2,\rm src} = 0.1500000$ ($|\Delta\chi^2| = \mathbf{4.04\times 10^{-8}}$).
  - **Dual-Cone Blended Test** ($A_1 = 0.22, A_2 = 0.25$, `cap = 0.15`): both modes cap $A_{1,\rm src} = A_{2,\rm src} = 0.1500000$ ($|\Delta\chi^2| \le \mathbf{5.88\times 10^{-9}}$).
  - **30 Random Synthetic Constrained Tests** (`cap` $\in \{0.05, 0.15, 0.25\}$, both modes): **`max rel |dchi2| = 3.72e-10`** (`max abs |dchi2| = 1.58e-6` at $\chi^2 \sim 7.68\times 10^5$), `max |dA_src| = 1.11e-6`, `max cap violation = 5.55e-17`, `0` nesting violations.
- **Interval Crossing & `160` Table Crossings**: `0` discrepancies on synthetic V-shape/descending/multi-valley tests; **`159 / 160`** exact match on `outer_vs_PM_nominal`, with the single `1e-5` rounding edge on `ULENS-0323 l1_HollowBosonStar fs1_dc3p84` (`0.73801` unrounded vs `0.73800` from 5-dec JSON arrays).
- **`Anubysia` Literal Bit-64 Predicate & Epoch Provenance**: Directly verified from `gaiadr4_anubysia_EpochPhotometry.csv` (`94` raw rows): `all((phot_ccd_proc_flags[:10] & 64) != 0)` equals `(transit_acq_flags & 4096) != 0` row-by-row, rejecting exactly `2` transits at TCB `[1954.1813, 1954.2553]` (`92` clean, `62` far epochs, calibrated floor `0.8559%`). Verified `99` clean G epochs on `ULENS-0826`, `84` on `ULENS-0323` (`23` far epochs, `sig_stoch = 1.3556%`, `max A_cat = 1.01081`).

---

## 3. Forensic Audit of the 1,400-Seed Candidate-Radius FC Calibration (`PASS w/ Two Caveats`)

1. **Raw Array Integrity (`14 × 100 = 1,400` MC Samples)**:
   - Recomputed all `T_FC_q95` (`max diff = 4.5e-4` from 3-dec sample serialization), `T_FC_cov_at_3p841` (`max diff = 0.0`), `T_pair` quantiles, and `real_data_T_FC` / `T_pair` values (`max diff = 5.0e-5`) directly from JSON.
2. **Forensic Caveat A — Coarse Discrete `scan_xis` ($\Delta\xi = 0.08$) & Zero-Spike Cases (`5` sets with `c95_FC = 0.00`)**:
   - In `round5_global_dr4.py` (`calibrate_candidate_radius_coverage`, lines 786–816), MC profiling uses only a coarse `scan_xis` grid (`xi_0 ± 0.08` plus 7 fixed coarse nodes) and single-seed `polish_candidate(..., p_true, maxiter=180)` instead of A2's full multi-branch engine.
   - This artificially inflates the $T_{\rm FC} = 0$ point mass on smooth thick shells: in A2's JSON, `70/100` samples on `ULENS-0826 ThickShell @ 1.400` and `68/100` on `Anubysia ThickShell @ 1.625` are `0.0`.
   - **Independent 50-MC Fine-Grid + Multi-Seed Re-Check (`d_xi` down to `±0.005`, seeded with both `p_true` and real-data branch vectors `sol_xs`)**:
     - `ULENS-0826 R1 ThickShell @ 1.400`: zero-fraction drops from `70%` to **`0 / 50 (0%)`**, median rises from `0.00` to `0.6821`, **`q95 = 3.1324`** (vs A2 `2.88`, `max = 3.94`, `cov@3.84 = 96%`). Real data $T_{\rm FC} = \mathbf{12.0239} > 3.1324$ (`frac >= obs = 0/50`) -> **exclusion at 95% CONFIRMED**.
     - `Anubysia R1 ThickShell @ 1.625`: zero-fraction drops from `68%` to **`4 / 50 (8%)`**, median `0.6738`, **`q95 = 4.6575`** (vs A2 `3.09`, `max = 12.9981`, `cov@3.84 = 90%`). Real data $T_{\rm FC} = \mathbf{8.9195} > 4.6575$ (`1 / 50 = 2% >= obs`) -> **exclusion at 95% CONFIRMED** (closer to boundary than A2's `3.09` suggests, though still significant!).
     - `ULENS-0826 R1 ThinShell @ 1.150` (20 MC, `d_xi` down to `±0.001`): remains `20 / 20` zeros (`q95 = 0.0`) because the $\delta=0.05$ shell edge is narrower than $0.001$ and strongly separated from all other branches ($T_{\rm pair} \ll 0$).
3. **Forensic Caveat B — Regime 2 Fixed vs Resampled External Prior on `ULENS-0826 R2 l1_HollowBosonStar @ 1.260`**:
   - At `l1_HollowBosonStar @ 1.260` (Regime 2), the injected vector has $|\pi_E| = 0.1775$, which is $5.5\sigma$ from $\pi_{E,\rm cat} = 0.106 \pm 0.013$ (`chi2_prior = +30.25`). Because A2's MC held $\pi_{E,\rm cat} = 0.106$ **fixed** instead of resampling $\pi_{E,\rm cat}^{\rm syn} \sim \mathcal{N}(|\pi_{E,\rm true}|, 0.013^2)$, neighboring $\xi$ models trade photometric fit against prior penalty, inflating `c95_FC` to **`14.19`** (`cov@3.84 = 60%`) — our 25-MC re-check confirms **`q95 = 9.67`** (`cov@3.84 = 44%`) when fixed vs **`q95 = 1.87`** (`cov@3.84 = 96%`, `16/25` zeros) when $\pi_{E,\rm cat}^{\rm syn}$ is resampled!
   - Thus, the claimed `"cov@3.84 = 60% (non-Wilks!)"` in `round5_global_dr4_report.md` §4 is largely driven by holding the prior-mismatched auxiliary measurement $\pi_{E,\rm cat}$ fixed during photometric injection (rather than intrinsic non-Wilks behavior of $\ell=1$ BS alone). Regardless, real data $T_{\rm FC} = 213.16$ overwhelmingly clears both `1.87` and `14.19`.

---

## 4. Report-to-JSON Transcription Check (`PASS`)

- Programmatically audited **`365`** numerical table values across Section 2 (8 Codex regression rows), Section 3.2 (12 Regime 1 rows), Section 3.3 (8 Regime 2 rows), and Section 4 (14 FC calibration rows) of `round5_global_dr4_report.md` against `round5_global_dr4_results.json`: **`0 / 365` mismatches**.
