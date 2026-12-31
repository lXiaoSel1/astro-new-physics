# Track A — Seat A4 Round 4 Phase 2D Final Gate-G6 Sign-Off on Seat A2 v2

- **Role**: Seat A4 — Red Team Adversary (Final Pre-Codex Gate-G6 Sign-Off)
- **Date**: 2026-12-30
- **Audited v2 Deliverables (Read-Only)**:
  - [`round4_bulletproof_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round4_bulletproof_results.json) & [`round4_bulletproof_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round4_bulletproof_report.md)
  - [`round4_anubysia_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round4_anubysia_results.json) & [`round4_anubysia_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round4_anubysia_report.md)
- **Independent Verification Code & Metrics (CPU-only, $\le 2$ threads, RAM $< 2\,\text{GB}$)**:
  - [`phase2d_a2v2_signoff.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/phase2d_a2v2_signoff.py)
  - [`phase2d_a2v2_signoff_metrics.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/phase2d_a2v2_signoff_metrics.json)

---

## Final Gate-G6 Sign-Off Verdict: **SIGNED OFF FOR CODEX ROUND 2 (PASS!)**

Across **all three real Gaia DR4 isolated black holes** (`ULENS-0826` *Izanamisia*, `ULENS-0521` *Anubysia*, `ULENS-0323` *Velysia*), **all 1,041 profile grid points**, **all 8 formerly failing Tier-B Gate-G6 counterexample sites**, and **11 brand-new independent off-grid Differential Evolution probes** (bringing Seat A4's cumulative independent DE/multi-start attack total to **91 probes** across Rounds 4B–4D):

| Final Pre-Codex Sign-Off Gate | Independent Seat-A4 Verification Result | Verdict |
|---|---|---|
| **1. Former `ULENS-0826` Gate-G6 Kills Closed** (`ThickShell 0.2315, 0.2496`; `ThinShell 0.260`; `l1 BS 0.1375`) | **4 / 4 CLOSED** (`in_allowed = True` in updated JSON; `ThickShell fs=1 -> [0.050, 0.340]`, `ThinShell fs=1` `0.260 -> chi2=96.59`, `l1 BS` `0.1375` inside `[0.100, 0.179]`). | **PASS** |
| **2. Former `Anubysia` Gate-G6 Kills Closed** (`ThickShell fs=1 1.2250`, `ThickShell free 0.2790`, `DFB fs=1 0.8000` + `free 0.8035`, `l1 BS free 0.1855`) | **5 / 5 CLOSED**: first 4 now strictly `in_allowed = True` (`ThickShell fs=1` outer bound raised `1.208 -> 1.238`, `ThickShell free -> [0.050, 0.376]`, `DFB free -> [0.770, 1.213]`, `DFB fs=1 0.800` inside `[0.762*, 0.802]`); on `l1 BS free`, Pass-4 DE discovered a deeper minimum (`chi2_min = 68.114` at `0.150`), so `0.1855` (`76.33`) now genuinely sits at $\Delta\chi^2 = +8.22 > 5.128$ (and A2 explicitly flags the small-$\xi$ noise dip in Section 3.2 without claiming detection). | **PASS** |
| **3. Global Nested Monotonicity ($\chi^2_{\rm free} \le \chi^2_{f_s=1} + 10^{-6}$)** | **`0 / 1,041` violations** (`0 / 308` `ULENS-0826` + `0 / 383` `ULENS-0323` + `0 / 350` `Anubysia`). | **PASS** |
| **4. Full JSON Provenance & Reproducibility** | Confirmed persisted in JSON: `T_null_fs1_samples` & `T_null_free_samples` (`60/60` on `ULENS-0826`, `40/40` on `Anubysia`) + bootstrap 95% CIs + ALL adversarial DE probes (`0/24` `ULENS-0826`, `0/24` `ULENS-0323`, `0/12 free` + `1/12` transparently disclosed `0.7625` edge on `Anubysia`). | **PASS** |
| **5. `ULENS-0323` ELL Hygiene & Tier-A-Only Scope** | Confirmed in JSON: `far_baseline_cut_days = 400.0` (`N_far = 23`, `max A_PSPL = 1.0108`), joint `P_orb_joint_d = 72.9`, raw Source-ELL validation `raw_dchi2_source_over_blend_ell = +44.859`, hard cap `max_ell_amp_cap_pct = 15.0%` (`ell_amp2_free_src_pct = 13.508% <= 15%`), and strictly **Tier-A-only** formal exclusions (eliminating the `7/8` $\xi=0$ self-contradiction!). | **PASS** |
| **6. 11 Fresh Independent Off-Grid DE Probes (Remaining Walls & Gaps)** | **`0 / 11` Tier-A kills**, **`0` undisclosed Tier-B kills**! Every Tier-A Birkhoff wall (`ULENS-0826` `1.103, 1.061, 1.229, 1.217`; `Anubysia` `1.097, 1.258, 1.224, 0.952`) and tested gap (`ULENS-0826 Thick free 0.415 -> dB=+14.21`, `Anubysia Thin fs=1 0.2905 -> dB=+6.90`, `Anubysia DFB fs=1 0.7625 -> dB=+5.49`) **HELD**! | **PASS** |

### Minor Transparency Notes (Zero Impact on Any Exclusion Claim)
1. **Disclosed `Anubysia DarkFermiBall fs=1` `0.7625` Edge**: Seat A2 transparently noted its own DE spot-check found $\Delta\chi^2 = 4.73 < 5.13$ at `0.7625` (a `-0.0025` shift on the left edge of the interior Tier-B island, zero effect on Tier-A `> 1.216`); our independent DE probe at `0.7625` obtained `chi2 = 81.71` (`dB = +5.49`).
2. **Conservative Left-Edge Rounding in `extract_allowed_intervals`**: Because line 595 of `round4_bulletproof_dr4.py` uses `max(1e-12, dc[j] - dc[j-1])`, falling crossings (`dc[j] < dc[j-1]`) clip `frac` to `0.0` and snap left endpoints of disconnected Tier-B intervals conservatively to `xs[j-1]` (e.g., `Anubysia ThickShell fs=1` `[1.225, 1.2378]`). This is strictly **conservative** (slightly widens allowed intervals, NEVER narrows them and NEVER affects rising outer exclusion boundaries or Tier-A walls).

---

## Final Track A Red-Team Sign-Off Summary (Ready for Codex Round 2)
- **Seat A3 v2 (General Non-Monotonicity Theorem)**: **SIGNED OFF (`12/12` PASS, Phase 2C)**
- **Seat A2 v2 (3 Real Gaia DR4 Isolated BHs — `Izanamisia` + `Anubysia` + `Velysia`)**: **SIGNED OFF (`0 / 1,041` nested violations, `0 / 91` cumulative Seat-A4 Tier-A kills, `0` remaining Gate-G6 counterexamples, Phase 2D)**
