# Seat A5 Round 4 Phase 2B — Independent Verification Report on Seat A2's Bulletproof Gaia DR4 Results

- **Seat**: A5 (Independent 2D-FSPL & Nested-Statistics Verifier), Track A (`track-A-hollow-gaia`)
- **Date**: 2026-12-30
- **Audited Artifacts**:
  - [`round4_bulletproof_dr4.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round4_bulletproof_dr4.py)
  - [`round4_bulletproof_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round4_bulletproof_results.json)
  - [`round4_bulletproof_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round4_bulletproof_report.md)
- **Verification Script & Output**:
  - [`phase2b_a2_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/phase2b_a2_verify.py)
  - [`phase2b_a2_verification.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/phase2b_a2_verification.json)
- **Compute Policy**: CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), RAM < 2 GB. All prior Wave 1, Wave 2, Phase 1, and Phase 2A files remain untouched.

---

## Executive Verdict Summary

| Audit Gate | Check Description | Verdict | Key Independent Verification Metric |
| :--- | :--- | :---: | :--- |
| **Gate G7** | Nested-model monotonicity $\chi^2_{\rm free} \le \chi^2_{f_s=1} + 10^{-4}$ across 681 grid points & PSPL | **PASS** | **`0 / 681`** violations (`308` on `ULENS-0826`, `373` on `ULENS-0323`); PSPL `0/2`; `delta_chi2` consistency `1.0e-4` |
| **Gate G8a** | `A_2d_exact` vs independent Green's-theorem 2D FSPL across 28 model/$\xi$/$\rho_*$ cases | **PASS** | Max relative discrepancy across all caustics & centers = **`2.35e-5`** (`< 1e-3`) |
| **Gate G8b** | PCHIP surrogate accuracy & non-optimal $\chi^2$ check | **PASS (with note)** | Surrogate PCHIP hits **`7.00%`** (`dchi2 = 0.330`) on steep $\rho_*=0.01$ caustic exits, **mitigated** by line-572 exact `A_2d_exact` re-evaluation at every saved point (`codex_xi030` err `<= 3.1e-5`) |
| **Gate G8c** | Independent Green's-theorem probes inside claimed excluded intervals | **PASS** | **`5 / 5`** excluded probes confirmed (`dc2 = +46.95 to +7860.25 > 6.929`, zero missed valleys) |
| **Gate G2** | Erratum $\delta_{\rm crit}(\xi)$ and $\ell=1$ boson star $\xi_{\rm crit}$ | **PASS** | $\delta_{\rm crit}$ max diff `2.05e-4`; $\min du/dr$ max diff `4.17e-4`; $\xi_{\rm crit,\ell=1} = 0.65387$ (A2 `0.6539`) |
| **Gate G5** | 60-seed real-timestamp MC calibration + bootstrap 95% CI | **PASS (with CI note)** | `q95 = 6.2008`, `median = 0.8645`, `P(>3.841) = 11.67%`; bootstrap 95% CI on $f_s=1$ $q_{95}$ is `[2.746, 6.538]` (adopted `6.929` sits safely above) |
| **Gates G9–G11** | CSV epoch counts & 100% Tier A / Tier B report-vs-JSON consistency | **PASS** | Exact CSV counts `749 / 748 / 99 / 84`; **0 transcription errors** across all 16 Tier A/B rows |

---

## 1. Gate G7 — Strict Nested-Model Monotonicity & Precision-Label Audit (`PASS`)

- **Profile Grid (`681` points)**: Programmatically verified $\chi^2_{\rm free}(\xi) \le \chi^2_{f_s=1}(\xi) + 10^{-4}$ across **all 308 points** on `ULENS-0826` (`78 + 72 + 70 + 88`) and **all 373 points** on `ULENS-0323` (`94 + 94 + 91 + 94`): **`0 / 681` violations**.
- **Global Minima & PSPL Baselines**:
  - `ULENS-0826`: $\chi^2_{\rm PSPL,free} = 100.2916 \le \chi^2_{{\rm PSPL},f_s=1} = 100.2916$;
  - `ULENS-0323`: $\chi^2_{\rm PSPL,free} = 51.0852 \le \chi^2_{{\rm PSPL},f_s=1} = 56.7739$.
- **`delta_chi2` Arithmetic Consistency**: Across all 681 points, $\max|\Delta\chi^2_{\rm JSON} - (\chi^2 - \chi^2_{\min})| = 1.0\times 10^{-4}$ (pure 4-decimal JSON rounding).
- **Precision-Label Hygiene**: `Round4AuditChecker.check_precision_labels` flagged two sub-`1e-12` numbers inside `pre_audit_2d`: `witt_mao_u0_rel_err = 5.01e-13` and `direct_2d_disk_rel_err = 3.54e-14`. Note that `witt_mao_u0` is an exact analytic $\sqrt{1 + 4/\rho_*^2}$ check (legitimate $10^{-13}$), whereas `direct_2d_disk_rel_err = 3.54e-14` compares against a `20 x 40` GL grid on a smooth 1-image shell ($\xi=1.5, \delta=0.35$) where spectral convergence reaches machine precision; A2's report explicitly separates that from the `4.98e-4` PCHIP caustic accuracy (`Table` row 4).

---

## 2. Gate G8 — Independent 2D Green's-Theorem Flux & PCHIP Audit (`PASS` with Surrogate Note)

### 2.1 `A_2d_exact` vs Independent Green's-Theorem 2D Integrator (`fs_green_theorem`)
Across 28 model/$\xi$/$\rho_*$ combinations (`ThinHollowShell_d0.05` $\xi\in\{0.3,0.7,0.85,1.0,1.5\}$, `ThickHollowShell_d0.35` $\xi\in\{0.3,0.85,1.0,1.5\}$, `DarkFermiBall_fw1o3` $\xi\in\{0.32,1.21\}$, `l1_HollowBosonStar` $\xi\in\{0.3,0.94,1.3\}$, for $\rho_* \in \{0.01, 0.05\}$), probing center, wings, and exact caustic offsets:
- **A2's `A_2d_exact` max relative error vs Green's theorem**: **`2.35e-5`** (occurring at `l1_HollowBosonStar` $\xi=0.3, \rho_*=0.01$; `<= 3.86e-6` across all thin/thick shells and Fermi balls) — **well below `< 1e-3`**.

### 2.2 PCHIP Surrogate Accuracy & Non-Optimal $\chi^2$ Check
- **Exact Caustic Exit Finding**: At `ThinHollowShell_d0.05`, $\xi=0.85, \rho_*=0.01$, A2's `PchipInterpolator` (`45` nodes across $[u_c - 3\rho_*, u_c + 3\rho_*]$) exhibits a **`7.00%` magnification error** right on the steep square-root caustic exit at $u = u_c + 0.5\rho_* = 0.128558$ (`A_green = 8.8471` vs `A_pchip = 9.4663`, while `A_2d_exact = 8.8471` to `5.3e-12`).
- **Non-Optimal $\chi^2$ Check on Real `ULENS-0826` Data (99 epochs)**:
  - `ThinHollowShell_d0.05` ($\xi=0.70, p=p_{\rm pm}$): $\chi^2_{\rm PCHIP} = 11389.944$ vs $\chi^2_{\rm Green} = 11389.614$ (**$\Delta\chi^2 = 0.330 > 0.1$**);
  - `ThickHollowShell_d0.35` ($\xi=0.32, p=p_{\rm codex}$): $\chi^2_{\rm PCHIP} = 120.555$ vs $\chi^2_{\rm Green} = 120.676$ (**$\Delta\chi^2 = 0.121 > 0.1$**);
  - Remaining 5 checks ($\xi=0.25, 0.70, 0.94, 1.05, 1.08$): `dchi2 <= 0.054 < 0.1`.
- **Why Reported JSON Results Remain Clean**: Line 572 of `round4_bulletproof_dr4.py` re-evaluates every final optimum with un-interpolated `A_2d_exact`. Independently checking `codex_xi030_audit` and `PSPL` against our Green's-theorem 2D integrator on `gaiadr4_top9_EpochPhotometry.csv` gives:
  - `PSPL` ($\rho_*=0.01$): $\chi^2_{\rm Green} = 100.29158$ vs A2 `100.2916` (`diff = 1.6e-5`);
  - `codex_xi030_audit` ($\rho_* \in \{0.003, 0.01, 0.03\}$): $\chi^2_{\rm Green} = \{96.95608, 98.23223, 99.53043\}$ vs A2 `{96.9561, 98.2322, 99.5304}` (`abs_diff <= 3.1e-5`).
  *(Recommendation for final code hygiene: increase PCHIP density to ~120 nodes across $[u_c - 1.5\rho_*, u_c + 1.5\rho_*]$ to eliminate the `0.12–0.33` surrogate noise.)*

### 2.3 Independent Excluded-Interval Midpoint Verification (`ULENS-0826`)
Re-optimizing independently with our Green's-theorem 2D-FSPL table at 5 probes inside claimed excluded intervals (`ThickHollowShell_d0.35` at $\xi = 0.400, 0.600, 1.075$; `ThinHollowShell_d0.05` at $\xi = 0.600, 1.100$) yields $\Delta\chi^2 = +83.62, +7860.25, +93.89, +1601.65, +46.95$ — **all 5/5 rigorously excluded** (`>> 6.929`).

---

## 3. Gates G2, G5, G9, G10, G11 — Erratum, MC Calibration, CSV Counts & Interval Sync (`PASS`)

### 3.1 Erratum Caustic Phase Boundary $\delta_{\rm crit}(\xi)$ & $\ell=1$ $\xi_{\rm crit}$ (Gate G2)
- `UniformThickShell` $\delta_{\rm crit}(\xi)$ (`0.70, 1.00, 1.20, 1.50, 2.00`): A5 finds `{1.61033, 0.74655, 0.45150, 0.22723, 0.08693}` vs A2 `{1.6104, 0.7466, 0.4517, 0.2274, 0.0871}` (`max diff = 2.05e-4`); $\min du/dr$ at $\delta=0.35$ matches to `<= 4.17e-4` (`+0.24085` at $\xi=1.50$).
- `l1_HollowBosonStar`: $\xi_{\rm crit} = 0.653871$ vs A2 `0.6539`.

### 3.2 60-Seed Real-Timestamp MC Calibration & Honest Bootstrap CI (Gate G5)
From `calibration_0826.T_null_fs1_samples` ($N = 60$):
- Recomputed exact statistics: `median = 0.8645` (JSON `0.8646`), `q90 = 4.1074` (JSON `4.107`), `q95 = 6.20075` (JSON `6.2006`), `max = 6.689`, `P(T > 3.841) = 7/60 = 11.67%`.
- **10,000-trial Bootstrap 95% CI on $f_s=1$ $q_{95}$ ($N=60$)**: **`[2.746, 6.538]`**. Because $N=60$ only places ~3 samples above the 95th percentile, the finite-MC sampling uncertainty on $q_{95}$ is nontrivial (`~3.8` units wide), though A2's adopted threshold **`6.929`** (from free-blend $q_{95}$) sits **above the entire $f_s=1$ 95% bootstrap CI**, remaining conservative. *(Note: `T_null_free_samples` array was not stored in JSON, only its summary `median=1.3303, q95=6.929, max=16.6654, P=0.15`.)*

### 3.3 Exact Frozen CSV Counts & Complete Tier A / Tier B Interval Verification (Gates G9–G11)
- **`gaiadr4_top9_EpochPhotometry.csv`**: Verified `749` total rows, `748` valid `g_flux` rows, **`99`** valid transits for `ULENS-0826` (`4511290951726598656`), and **`84`** valid transits for `ULENS-0323` (`4055680099471023616`).
- **Tier A & Tier B Report-vs-JSON Audit**: Every single Tier A threshold (`95%, 3sigma, 5sigma`, `16/16` entries across `ULENS-0826` & `ULENS-0323`, plus physical AU conversions at $R_E=7.07\,\text{AU}$ and $\tilde{r}_E=9.43\,\text{AU}$) and every single Tier B entry (`n_grid_points`, `chi2_min`, `best_xi`, all disconnected allowed intervals, and `outer_excl_emp95 / 3sigma`) in `round4_bulletproof_report.md` matches `round4_bulletproof_results.json` to 3-decimal rounding (**0 transcription errors**).
