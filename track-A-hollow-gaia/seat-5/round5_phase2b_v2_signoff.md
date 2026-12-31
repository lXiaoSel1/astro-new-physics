# Seat A5 Round 5 Phase 2B v2 — Independent Sign-Off on Paper A-II (`Seat A2`)

- **Verdict**: **PASS (Cleared for Seat A6 Final Pre-Codex-3 Audit)**
- **Seat**: A5 (Independent Verifier), Track A (`track-A-hollow-gaia`)
- **Date**: 2026-12-30
- **Compute Policy**: CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), RAM < 2 GB. All Wave 1–4 and earlier Round 5 Seat-5 files preserved untouched.
- **Independent Verification Script**: [`round5_phase2b_v2_signoff.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/round5_phase2b_v2_signoff.py)

---

## 1. Artifact Integrity, Raw Arrays & 10-Decimal Green's-Theorem Re-Evaluation (`PASS`)

- **SHA-256 Checksums**:
  - [`round5_global_dr4_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_report.md): `e11b3321cc7a298c489489679ebaded6ecc6dcef54783db35a6ec9cd2b130fa3` (`e11b3321...` verified)
  - [`round5_global_dr4_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_results.json): `886745d3aac5da7ad871acad1dfe567866016d69a584eae8ad3f01d9d7b8bef0` (`886745d3...` verified)
- **Exhaustive Array Audit (`1,693` grid points / `3,386` full 10-dec vectors)**:
  - **`0 / 1,693`** nested violations (`chi2_free <= chi2_fs1 + 1e-6`), `0` schema errors, `0` `outer_vs_PM_nominal` mismatches (`160 / 160` checked).
  - `ULENS-0323`: `max A1_src_pct = 12.9961%`, **`max A2_src_pct = 15.0000%`** (`0` cap violations).
- **Independent Green's-Theorem 2D FS Re-Evaluation (`n_gl=96`, `n_scan=80000` on `DarkFermiBall`)**:
  - **2 previously `round(p,6)`-sensitive `DarkFermiBall` caustic points (now 10-decimal JSON `p`)**:
    - `ULENS-0826 DarkFermiBall_fw1o3 @ 1.22` (`fs=1`): JSON `102.88850` vs Green's theorem **`102.888504`** (`|dchi2| = 1.00e-7`).
    - `Anubysia DarkFermiBall_fw1o3 @ 1.215` (`fs=1`): JSON `78.43735` vs Green's theorem **`78.437184`** (`|dchi2| = 1.62e-4`, previously `0.00234`).
  - **Newly added `ThinHollowShell_d0.05` `[2.15, 2.50]` solutions across all 5 regimes**:
    - `ULENS-0826` R1 (`2.40`, `2.50`) & R2 (`2.40`): `|dchi2| <= 6.00e-7` (`124.125705`, `140.018535`, `175.743518`).
    - `Anubysia` R1 (`2.40`, `2.50`) & R2 (`2.40`, `2.50`): `|dchi2| <= 4.00e-7` (`80.495841`, `94.146851`, `82.026665`, `95.262647` — confirming the v2 organic discovery of Seat A4's `Anubysia` $\xi = 2.40$ branch!).
    - `ULENS-0323` R1 (`2.15`, `2.40`): `max|A_a2 - A_green| = 4.47e-10` on `2.40` (analytic-Jacobian QCQP $\chi^2 = 103.9990965$ vs JSON `103.999136`, diff `4e-5`).

---

## 2. Repaired `14 × 100` FC Calibration & Exhaustive Transcription Audit (`PASS`)

- **All `14` FC Calibration Sets (`1,400` samples)**:
  - **`0 / 14` artificial `0.00` `c95_FC` rows** (`min c95_FC = 0.09` on `Anubysia DarkFermiBall @ 1.260`, explicitly tagged as pointwise exclusion).
  - `ULENS-0826` R2 (`prior_resampled_per_mc = True` verified on all 4 R2 rows): `l1_HollowBosonStar @ 1.260` now yields **`c95_FC = 3.4558`** (`3.46`), **`cov@3.841 = 97%`**, and v1's `14.19 (60%)` artifact is explicitly retracted in §4.
  - Raw array recomputation matches JSON across all 14 rows: `max |dq95| = 5.0e-4`, `max |dcov| = 0.0`, and `T_FC_zero_frac` bracketed identically by 3-decimal sample bounds.
- **Exhaustive Report-to-JSON Transcription Check**: **`414 / 414`** checked table values across §2 (10 rows), §3.2 (12 rows), §3.3 (8 rows), §4 (14 rows), and §5.1 (6 rows) match with **`0` mismatches**.

---

## 3. Unclipped-94 `Anubysia`, Literature Attribution & Hype Audit (`PASS`)

- **`anubysia_unclipped94_sensitivity`**: Independently verified `94`-epoch baseline floor `1.6596%` (exact match to JSON) and Green's-theorem $\chi^2$ on checked fixed-radius probes (`<= 2.87e-3`), cleanly labeled in both JSON and §5.1 as a fixed-radius sensitivity check (not a full 94-epoch profile).
- **`Lake & Zheng (2017)`**: Verified corrected citation `Lake & Zheng (2017) (MNRAS 465, 2018-2032, arXiv:1601.03051)` in v2 changelog item 4 and §5.3.
- **Hype / Uncalibrated-"5σ" Scan**: `0` instances of `bulletproof`, `ironclad`, `irrefutable`, `game-over`, `checkmate`, `proven beyond doubt`, `slam dunk`, or uncalibrated `"5σ"` exclusion claims. (The regex flagged 3 literal occurrences of `Kill`/`kills` — two quoting Seat A4's labels `A4 Kill #1`, `A4 & A5 Kill #2` in the changelog, and one informal verb `kills this low-|pi_E| branch` in §3.3 line 125; none make exaggerated statistical claims.)
