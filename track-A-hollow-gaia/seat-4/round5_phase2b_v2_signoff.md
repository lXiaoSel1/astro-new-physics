# Track A — Round 5 Phase 2B v2 Sign-Off Audit on Paper A-II (`Seat A2`)

**Date:** 2026-12-30  
**Auditor:** Seat A4 (Red Team Adversary)  
**Audited Artifacts (SHA-256 Verified):**
- [`seat-2/round5_global_dr4_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_report.md) (`sha256: e11b3321cc7a298c...`)
- [`seat-2/round5_global_dr4_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_results.json) (`sha256: 886745d3aac5da7a...`)

**Independent Verification Script & Saved Metrics (CPU-only, $\le 2$ threads, `2.87 s`, all prior Seat-4 files preserved untouched):**
- [`seat-4/round5_phase2b_v2_signoff.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round5_phase2b_v2_signoff.py)
- [`seat-4/round5_phase2b_v2_signoff_metrics.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round5_phase2b_v2_signoff_metrics.json)

---

## Final Verdict: **`PASS — SIGNED OFF FOR SEAT A6 FINAL AUDIT & CODEX ROUND 3`**

Every single Round-5 Phase 2B kill, statistical MC generator bug, and hygiene item has been cleanly remediated and independently verified with **zero remaining counterexamples (`0 / 9` new high-$\xi$ probes, `0 / 1,693` nested violations, `0 / 14` zero-`c95` FC rows, `0` banned hype words)**.

---

## 1. High-$\xi$ `ThinHollowShell_d0.05` Adversarial Re-Attack (`0 / 9` Kills!)

Using dedicated ultra-stretched ($t_E \in [250, 600]\,\text{d}$) caustic-ridge Differential Evolution + exact `A_2d_exact` evaluation across `ULENS-0826` (R1/R2), `ULENS-0323` (R1), and `Anubysia` (R1/R2) right at and past Seat A2's updated v2 contours:

| Target & Regime | Probe $\xi$ | Test Against A2 v2 Contour | A4 Exact $\chi^2$ | A4 $\Delta\chi^2_{\rm PM}$ | $f_s$ | $t_E$ (d) | $|\pi_E|$ | A2 Nearest Stored $\chi^2$ | Status |
|---|---:|---|---:|---:|---:|---:|---:|---:|:---:|
| `ULENS-0826` R1 (`free`) | `2.400` | Proactive dip vs `dc=9` (`1.091`) | `124.126` | `+23.83` | `0.21` | `600.0` | `0.013` | `124.126` (`@2.400`) | **HELD** |
| `ULENS-0826` R1 (`free`) | `2.445` | Past `dc=25` (`2.430`) | `126.771` | `+26.48` | `0.22` | `600.0` | `0.016` | `127.317` (`@2.450`) | **HELD** |
| `ULENS-0826` R1 (`free`) | `2.500` | Grid boundary (`2.50`) | `140.019` | `+39.73` | `0.24` | `579.3` | `0.020` | `140.019` (`@2.500`) | **HELD** |
| `ULENS-0826` R2 (`free`) | `2.400` | $\pi_E$ prior kills dip (`1.095`) | `175.744` | `+75.36` | `0.21` | `600.0` | `0.013` | `175.744` (`@2.400`) | **HELD** |
| `ULENS-0323` R1 (`free`) | `2.250` | Past `dc=25` (`2.224`) | `78.455` | `+27.64` | `0.30` | `293.4` | `0.092` | `78.455` (`@2.250`) | **HELD** |
| `ULENS-0323` R1 (`free`) | `2.400` | Hunt for `2.40` dip | `103.999` | `+53.18` | `0.35` | `229.0` | `0.127` | `103.999` (`@2.400`) | **HELD** |
| `Anubysia` R1 (`free`) | `2.420` | Past `dc=6.0` (`2.408`) | `81.237` | `+6.20` | `0.20` | `587.2` | `0.015` | `80.496` (`@2.400`) | **HELD** |
| `Anubysia` R1 (`free`) | `2.465` | Past `dc=9.0` (`2.450`) | `86.359` | `+11.32` | `0.22` | `560.7` | `0.017` | `84.048` (`@2.450`) | **HELD** |
| `Anubysia` R2 (`free`) | `2.465` | Past `dc=9.0` (`2.454`) | `87.616` | `+10.65` | `0.22` | `560.8` | `0.017` | `87.197` (`@2.462`) | **HELD** |

Every on-grid probe (`2.400`, `2.500`, `2.250`) matched Seat A2's stored v2 exact $\chi^2$ to `0.000`, and every off-grid probe past A2's v2 `dc=6/9/25` boundaries stayed cleanly above threshold.

---

## 2. Candidate-Radius Feldman–Cousins v2 Audit (Bugs 4A & 4B): **100% CLOSED**

- **Bug 4A (Regime 2 Joint Prior Resampling):** Verified `prior_resampled_per_mc = True` on all `4 / 4` Regime-2 calibrations (`ULENS_0826_Regime2_Cond`). `l1_HollowBosonStar @ 1.260` is cleanly restored to **`T_FC_q95 = 3.46` (`cov@3.841 = 97%`)**, and v1's erroneous `14.19 (60%)` narrative is explicitly retracted in both the changelog and §4.
- **Bug 4B (Local Caustic Refinement & Pointwise Contiguity Flags):** Verified **`0 / 14`** rows have `T_FC_q95 == 0.0` (all 14 strictly positive); `0 / 14` discrepancies between `real_data_T_FC` in JSON and the v2 profiles (`max |dt| = 0.0001`); exact `exclusion_type = "pointwise_only_secondary_valley_above_xi0"` flags set on BOTH `Anubysia R1 ThinHollowShell @ 1.150` (valley `[2.35, 2.40]`) and `Anubysia R1 DarkFermiBall @ 1.260` (valley `[1.39, 1.46]`), with transparent discrete-grid caustic caveats in §4.

---

## 3. Provenance, Nesting, QCQP Cap, Hygiene & Wording Audit: **100% PASS**

- **Global Nesting & Provenance:** **`0 / 1,693`** nested monotonicity violations across all 5 profiles (`326`, `322`, `367`, `337`, `341`), `0` missing parameter vectors; 7 sharp caustic 10-decimal solutions re-evaluated through exact `A_2d_exact` agreed to `max |dchi2| = 6.68e-5` (traceable entirely to 4-decimal `sig_floor_pct` rounding when reconstructed from JSON summary rather than raw baseline scatter).
- **`ULENS-0323` Production QCQP Caps:** `max A1_src = 12.9961%`, **`max A2_src = 15.0000%`** (`0` violations across all 341 grid points).
- **Hygiene & Attribution:** `anubysia_unclipped94_sensitivity` restored in JSON and framed accurately in §5.1 as a fixed-radius sensitivity check; `Lake & Zheng (2017)` (*MNRAS* **465**, 2018–2032) fixed with zero remaining `2016` instances; **`0`** banned hype-word hits; all 4 mentions of `5σ`/`5\sigma` explicitly negate uncalibrated `5σ` claims.

**Sign-off granted:** Paper A-II (`Seat A2` Round 5 v2) is cleared for Seat A6's final Track A Pre-Codex-3 audit!
