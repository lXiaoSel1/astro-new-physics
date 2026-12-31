# Phase 2 Independent Cross-Check of Seat B3 Round-4 Rebuild (Track B-Wild)

**Independent Verifier:** Seat A1 (cross-assigned)  
**Date:** 2026-12-30  
**Target Audited:** [`round4_selfconsistent_fdtd.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round4_selfconsistent_fdtd.py), [`round4_fdtd_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round4_fdtd_results.json), [`round4_rebuild_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round4_rebuild_report.md), benchmarked against [`round4_priority_remediation.md`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-6/round4_priority_remediation.md) (`BW-G1..BW-G7`).  
**Verifier Artifacts:** [`phase2_crosscheck_b3.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/phase2_crosscheck_b3.py), [`phase2_crosscheck.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/phase2_crosscheck.json). (Phase 1 files preserved untouched; CPU-only $\le 4$ threads.)

---

## 1. Executive PASS / FAIL Scorecard

| Audit Item | Target Claim / Gate | Independent Seat A1 Verification Result | Verdict |
|---|---|---|---|
| **(a) Self-Consistent MKG–Fluid Energy & $\eta_{a\to\gamma}$** | `rel_E_err = 7.56e-7` (`ppw=64, cfl=0.04`); bounded $\eta_{a\to\gamma}$ across $\alpha_{\max}=27$ (`BW-G1` upgrade) | Reproduced `rel_E_err = 7.560e-07`, `eta = 0.02837` (exact match). Across $\rho_{\mathcal{D}} \in [0.001, 6.0]$, `eta_vac` matches to **`0.000%`** (`0.03793 -> 0.07406 -> 0.00975`). | **PASS** |
| **(b) Compact-Support Barrier Tunneling ($\alpha_{\rm bar}=16, 36$)** | Zero drive leakage (`max |D| = 0`); sub-cutoff $[0.5, 1.5]\,m_a$ tunneling dominates (`BW-G3`) | Confirmed `max |D|_bar = 0.0` & `max |kappa|_bar = 0.0`. Driven + SC-KG fluxes match to 4 digits; **Hann-windowed** FFT confirms `[0.5, 1.5] m_a` share (`48.9%–55.3%` driven, `29.1%–52.9%` SC-KG) is NOT rectangular-FFT leakage. Filled missing SC-KG $\gamma_{\rm bar,mid} = 73.9\text{--}311.9$. | **STRONG PASS** |
| **(c) 4-Grid Convergence (`ppw=32..128`, $\gamma_d=0.01$, 200 cyc)** | `1.2–2.1 pp` spread across `ppw=64,96,128` (`BW-G4`) | Reproduced B3's **OPEN** inner-BC 200-cyc averages (`alpha125`: `fund` 1.99 pp, `cont` 2.10 pp; `alpha27`: `fund` 2.39 pp, `cont` 2.94 pp). **HOWEVER:** `alpha125` flux spread is **`6.14%`** ($>3\%$); 3 disjoint 67-cyc sub-windows fluctuate **`31%–71%`** relative in `f_fund`; `ppw=256` was not run; and under a **REFLECTING** inner BC ($E[0]=0$), `cont` fails convergence (`25.7% -> 19.6% -> 13.4%`, `12.3 pp` drift). | **CONDITIONAL / PARTIAL PASS (BW-G4 vulnerable)** |
| **(d) Gradient Scale-Similarity Decay ($L_p/\lambda_a = 5, 15, 45$)** | $\mathcal{E}_{\rm NL} \propto L_p^{-0.805}$ ($\gamma_d=0$) and $\propto L_p^{-1.0}$ ($\gamma_d=0.01$) (`BW-G5`) | Independently reproduced all 6 runs to **`0.000%`**: `E_NL = 20.07x -> 8.16x -> 3.00x` ($\gamma_d=0$, 3-pt slope `-0.866`, B3 4-pt `-0.805`) and `18.12x -> 5.78x -> 1.96x` ($\gamma_d=0.01$, 3-pt slope `-1.012`). | **PASS** |
| **BW-G2 ($4/\pi$ fine sweep + hysteresis)** | $\ge 30$-point sweep $\mathcal{D}/\alpha \in [0.1,3.0]$ + up/down hysteresis test | Not executed in Round 4 (B3 retracted the $4/\pi$ claim in §0.4, but `BW-G2` required mapping whether a fold/hysteresis exists). | **OPEN / UNTESTED** |
| **BW-G6 (Mobile $n_e$, $\partial_x E_\parallel$ validity bound)** | 1D two-fluid check or explicit quantitative validity bound ($\delta n/n_0 \ll 1$) | Omitted from `round4_rebuild_report.md` (mentions 2D/3D & $e^+e^-$ in passing at §5 line 148, but gives **no** quantitative $\omega_c/(\gamma m_a)\gg 1$ guiding-center bound). | **FAIL / MISSING** |
| **BW-G7 (Retract FRB / $1.8\alpha_{\max}^2$ / telescope claims)** | Clean §0 retractions and PoP/PRE scoping | All 4 mandatory retractions cleanly stated in §0; §6 correctly scopes to *PoP/PRE/PRD theory note*. | **PASS** |

---

## 2. Detailed Cross-Check Results

### 2.1 Check (a) — Self-Consistent MKG–Fluid Energy Conservation & $\eta_{a\to\gamma}$ ($\alpha_{\max}=27, L_p=6.25\lambda_a$)
- **Strict energy conservation (`ppw=64, cfl=0.04, 60 cycles, rho_D=1.5`):**
  - Seat A1: `rel_total_energy_error = 7.560e-07`, $\eta_{a\to\gamma} = 0.02837$.
  - Seat B3: `rel_total_energy_error = 7.560e-07`, $\eta_{a\to\gamma} = 0.02837$. (**Exact match.**)
- **$\eta_{a\to\gamma}(\rho_{\mathcal{D}})$ scan ($\kappa_{\rm res}=0.01, \text{ppw}=32, 120\text{ cycles}$):**

| $\rho_{\mathcal{D}}$ | A1 $\eta_{a\to\gamma}$ | B3 $\eta_{a\to\gamma}$ | Rel. Diff | A1 `rel_E_err` |
|---:|---:|---:|---:|---:|
| `0.001` | `0.03793` | `0.03793` | `0.000%` | `1.72e-04` |
| `0.200` | `0.01797` | `0.01797` | `0.000%` | `1.52e-04` |
| `0.800` | `0.07406` | `0.07406` | `0.000%` | `4.09e-04` |
| `1.300` | `0.05635` | `0.05635` | `0.000%` | `4.08e-04` |
| `3.500` | `0.01573` | `0.01573` | `0.000%` | `3.25e-04` |
| `6.000` | `0.00975` | `0.00975` | `0.000%` | `2.90e-04` |

### 2.2 Check (b) — Compact-Support Barrier Tunneling ($\alpha_{\rm bar} \in \{16, 36\}$, $\text{ppw}=48$)
Zero source leakage verified identically: `max |D|_bar == 0.0` and `max |kappa|_bar == 0.0` across $[20\lambda_a, 25\lambda_a]$. Comparing unwindowed (rect, matching B3) and Hann-windowed spectra confirms fundamental $[0.5, 1.5]\,m_a$ tunneling is genuine:

| Case ($\omega_{p,\rm bar}$) | Model & $\rho_{\mathcal{D}}$ | A1 Flux / $\eta$ (vs B3) | A1 $\gamma_{\rm bar,mid}$ (B3) | Sub-Fund $[0.5,1.5]$: A1 Rect / **Hann** (B3) | Sub-Cutoff $< \omega_p$: A1 Rect (B3 Report*) | Over-Barrier $\ge \omega_p$ |
|---|---|---:|---:|---|---|---|
| $\alpha_{\rm bar}=16$ ($4 m_a$) | Driven `0.001` | $2.936\times 10^{-19}$ ($2.936\times 10^{-19}$) | 1.00 (1.00) | 0.0% / **0.0%** (0.0%) | 1.9% (1.9%) | 98.1% |
| | Driven `1.5` | $478.6$ ($478.6$) | 135.76 (135.76) | **49.0% / 48.9%** (49.0%) | **83.7%** (82.8%\*) | 16.3% |
| | Driven `3.0` | $723.3$ ($723.3$) | 191.49 (191.49) | **55.9% / 55.3%** (55.9%) | **88.6%** (86.9%\*) | 11.4% |
| | SC-KG `0.001` | $\eta=3.432\times 10^{-6}$ ($3.432\times 10^{-6}$) | **1.00** (—) | 0.0% / **0.0%** (0.0%) | 5.1% (5.1%) | 94.9% |
| | SC-KG `1.5` | $\eta=17.85\%$ ($17.85\%$) | **73.85** (—) | **41.7% / 39.9%** (41.7%) | **78.8%** (77.7%\*) | 21.3% |
| | SC-KG `3.5` | $\eta=10.11\%$ ($10.11\%$) | **170.76** (—) | **50.2% / 52.9%** (50.2%) | **86.4%** (83.8%\*) | 13.6% |
| $\alpha_{\rm bar}=36$ ($6 m_a$) | Driven `0.001` | $2.181\times 10^{-21}$ ($2.181\times 10^{-21}$) | 1.00 (1.00) | 0.0% / **0.0%** (0.0%) | 1.7% (1.7%) | 98.3% |
| | Driven `1.5` | $2010$ ($2010$) | 264.15 (264.15) | **37.3% / 38.2%** (37.3%) | **85.9%** (85.1%\*) | 14.1% |
| | Driven `3.0` | $3890$ ($3890$) | 334.03 (334.03) | **54.8% / 53.3%** (54.8%) | **92.5%** (90.4%\*) | 7.5% |
| | SC-KG `0.001` | $\eta=7.027\times 10^{-7}$ ($7.027\times 10^{-7}$) | **1.00** (—) | 0.0% / **0.0%** (0.0%) | 2.2% (2.2%) | 97.8% |
| | SC-KG `1.5` | $\eta=20.66\%$ ($20.66\%$) | **136.12** (—) | **29.8% / 29.1%** (29.8%) | **75.2%** (74.5%\*) | 24.8% |
| | SC-KG `3.5` | $\eta=14.14\%$ ($14.14\%$) | **311.88** (—) | **40.6% / 42.3%** (40.6%) | **84.5%** (82.0%\*) | 15.5% |

*\*Minor reporting discrepancy noted: B3's report table column "Total Sub-Cutoff" sums `frac_sub_fund + frac_sub_mid` (`[0.5, omega_p)`), omitting the `[0.05, 0.5)` subharmonic bin (`1%–2.6%`) that IS included in B3's JSON field `frac_sub_cutoff` (`83.7%`, `88.6%`, `92.5%`).*

### 2.3 Check (c) — 4-Grid Convergence ($\gamma_d = 0.01$, 200 cycles): Open vs. Reflecting Inner BC + 3-Window Check

| Case & Inner BC | `ppw` | A1 $S_{\rm vac}$ (B3) | A1 `f_fund` (B3) | A1 3-Window `f_fund` (`[W_A, W_B, W_C]`) | A1 `f_cont` (B3) |
|---|---:|---:|---:|---|---:|
| **OPEN `alpha27_rho1.2`** | 32 | 944.2 (947.5) | 8.55% (7.3%) | `[10.5, 12.8, 9.7]%` | 88.04% (89.5%) |
| *(Note: Lyapunov chaos sensitivity to $(E,B,p)\to(-E,-B,-p)$ rounding gives ~1–5% single-run shifts)* | 64 | 928.6 (937.9) | 6.03% (6.3%) | `[9.1, 5.3, 9.0]%` | 90.45% (89.8%) |
| | 96 | 960.0 (915.4) | 8.30% (7.4%) | `[8.9, 6.8, 8.7]%` | 87.57% (88.5%) |
| | 128 | 937.0 (934.2) | 5.91% (7.9%) | `[8.0, 5.5, 4.8]%` | 90.51% (89.5%) |
| *`ppw=64,96,128` spread:* | — | **3.34%** (B3: 2.43%) | **2.39 pp** (B3: 1.57 pp) | *Up to 50% rel. drift* | **2.94 pp** (B3: 1.21 pp) |
| **OPEN `alpha125_rho1.0_codex`** | 32 | 19951.3 (19951.3) | 12.39% (12.4%) | `[12.5, 14.7, 15.5]%` | 84.31% (84.3%) |
| | 64 | 22756.0 (22756.0) | 16.86% (16.9%) | `[15.8, 12.8, 19.2]%` | 80.16% (80.2%) |
| | 96 | 22166.7 (22166.7) | 14.87% (14.9%) | **`[8.8, 12.8, 18.2]%`** | 82.26% (82.3%) |
| | 128 | 23569.6 (23569.6) | 16.30% (16.3%) | `[16.8, 17.5, 12.9]%` | 81.40% (81.4%) |
| *`ppw=64,96,128` spread:* | — | **6.14%** (6.14%) | **1.99 pp** (1.99 pp) | **`8.8 -> 18.2%` (71% rel.!)** | **2.10 pp** (2.10 pp) |
| **REFL `alpha125_rho1.0_codex`** | 32 | 16612.4 | 70.20% | — | 25.16% |
| *(E[0]=0 stellar surface BC)* | 64 | 16591.7 | 67.69% | — | 25.69% |
| | 96 | 16514.7 | 71.82% | — | 19.61% |
| | 128 | 16438.0 | **76.32%** | — | **13.38%** (**12.3 pp drift!**) |

### 2.4 Check (d) — Gradient Scale-Similarity Decay ($L_p/\lambda_a \in \{5, 15, 45\}$, $\alpha_{\max}=27, \rho_{\mathcal{D}}=1.0, \text{ppw}=32$)

| $\gamma_d$ | $L_p/\lambda_a$ | A1 $S_{\rm vac}$ (B3) | A1 $\mathcal{E}_{\rm NL}$ (B3) | Rel. Diff | 3-pt Power Law (A1 = B3) |
|---:|---:|---:|---:|---:|---|
| `0.00` | `5.0` | `990.19` (`990.19`) | `20.07x` (`20.07x`) | `0.000%` | |
| `0.00` | `15.0` | `1207.61` (`1207.61`) | `8.16x` (`8.16x`) | `0.000%` | $S_{\rm vac}\propto L_p^{+0.134}$, $\mathcal{E}_{\rm NL}\propto L_p^{-0.866}$ *(B3 4-pt w/ $L_p=100$: $-0.805$)* |
| `0.00` | `45.0` | `1330.44` (`1330.44`) | `3.00x` (`3.00x`) | `0.000%` | |
| `0.01` | `5.0` | `894.04` (`894.04`) | `18.12x` (`18.12x`) | `0.000%` | |
| `0.01` | `15.0` | `855.84` (`855.84`) | `5.78x` (`5.78x`) | `0.000%` | $S_{\rm vac}\propto L_p^{-0.012}$, $\mathcal{E}_{\rm NL}\propto L_p^{-1.012}$ *(B3 4-pt w/ $L_p=100$: $-0.999$)* |
| `0.01` | `45.0` | `870.10` (`870.10`) | `1.96x` (`1.96x`) | `0.000%` | |

---

## 3. Remaining Bugs, Inconsistencies & Codex-Vulnerable Wording (`BW-G1..BW-G7`)

1. **BW-G4 Vulnerability — `alpha125_rho1.0_codex` Flux Spread (`6.14%`), 3-Window `f_fund` Drift (`31%–71%` rel.), Missing `ppw=256`, and Open vs. Reflecting Inner BC:**
   - B3's `round4_rebuild_report.md` claims `< 2.1 pp` convergence on `alpha125_rho1.0_codex`, but:
     - Total flux $S_{\rm vac}$ still spreads **`6.14%`** across `ppw=64, 96, 128` (`> 3%` `BW-G4` gate and `> 5%`),
     - Over 3 disjoint 67-cycle windows (`W_A, W_B, W_C`), `f_fund` drifts from `8.8%` to `18.2%` at `ppw=96` and `16.8% -> 12.9%` at `ppw=128` (only looking tight when averaged over 200 cycles),
     - `ppw=256` required by `BW-G4` was never run, and
     - B3 switched `alpha125_rho1.0_codex` to an **open** absorbing inner sponge (`[0, 8 lam]`), whereas a **reflecting** inner boundary ($E[0]=0$) reverses the spectrum (`f_fund = 68–76%`) and exhibits a `12.3 pp` continuum drift (`25.7% -> 13.4%`). **Fix:** State the open inner BC explicitly, report the `6.14%` flux spread and sub-window variance honestly (do not claim `< 3%` strict `BW-G4` pass at `alpha125`), or run `ppw=256` / longer steady averaging if needed.
2. **BW-G6 Missing — Frozen-Density Validity Bound:**
   - `round4_rebuild_report.md` never computes or states the quantitative validity bound for freezing $n_e(x)$ and dropping $\partial_x E_\parallel = n_0(n-1)$ (Tushentsov/Siminos). **Fix:** Explicitly add the guiding-center pinning condition ($\omega_{c,e} / (\gamma m_a) \gg 1$ suppresses $\mathbf{v}\times\mathbf{B}_{\rm EM}$ drift across $\mathbf{B}_0$ for exact $\mathbf{k} \perp \mathbf{B}_0$ O-mode, while warning that oblique $\mathbf{k}\cdot\mathbf{B}_0 \ne 0$ restores longitudinal ponderomotive $\delta n/n_0$ pile-up and Bragg reflection).
3. **BW-G2 Untested — Hysteresis / Fold Bifurcation Around $4/\pi$:**
   - Retracting the $4/\pi$ jump claim in §0.4 is honest, but `BW-G2` also asked for a fine $\mathcal{D}/\alpha \in [0.1, 3.0]$ ramp/hysteresis check. Either perform a fast 30-point ramp or explicitly note in the report that the $4/\pi$ fold-bifurcation claim is **permanently retired** (not merely unverified).
4. **Minor Reporting / Code Hygiene Notes:**
   - In Upgrade 2 (`round4_rebuild_report.md` Table §3), "Total Sub-Cutoff" sums `frac_sub_fund + frac_sub_mid` (`90.4%`) while omitting `[0.05, 0.5)` (`92.5%` in JSON); clarify column definition (`[0.5, omega_p)` vs `(0.05, omega_p)`). Also fill in SC-KG `gamma_bar_mid` (`73.9–311.9` verified above) rather than leaving `—`.
   - In Upgrade 1 (`round4_selfconsistent_fdtd.py` line 638), `xi_vac_u1 = 39.5 lam` is unused while `alpha_u1` tapers at `[40, 47] lam` (harmless dead variable). Also Upgrade 1 and Upgrade 2 SC-KG run `decompose_spectrum` from `t=0` (including the initial turn-on transient), though Hann-windowed check in Check (b) confirms the sub-cutoff fundamental share holds within `1–2 pp`.
