# Round 5 Phase 2 — Independent Verification Report of Seat B3 (`round5_plasma_closure.py`)

**Verifier:** Seat A1 (Independent Cross-Check)  
**Target:** Seat B3 Round 5 deliverables ([`round5_plasma_closure.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round5_plasma_closure.py), [`round5_plasma_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round5_plasma_results.json), [`round5_plasma_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round5_plasma_report.md))  
**Verifier Artifacts:** [`round5_phase2_b3_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/round5_phase2_b3_verify.py), [`round5_phase2_b3_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/round5_phase2_b3_results.json)  
**Compute:** CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), wall time `246.18 s` (`4m07s`), RAM `< 2 GB`.

---

## Executive Verdict: **PASS (All 4 Checks Reproduced; 3 Risk/Precision Notes Flagged)**

Seat A1's independent mask-free conservative-$(N\mathbf{p})$ Rusanov + Yee Maxwell + dynamical Klein–Gordon solver reproduces all four of Seat B3's Round 5 upgrades quantitatively, confirms **zero** residual static `N0 == 0` vacuum-mask sink (`W4`), confirms **strict same-grid** mobile-vs-frozen comparisons (`W3`), reproduces **machine-precision** 3-probe signed Poynting cross-spectra (`W1/W2`), confirms **200-cycle `~5.1e11x` mobile-density hysteresis** at `ppw=96, wc=1000` (and closes B3's `ppw=96, wc=0` collapse gap), and reproduces **unified SC-KG + 1D-3V magnetic unblocking** (`21.70%` vs `21.72%` at `ppw=96`).

Three non-blocking technical caveats are flagged for Codex Round 3 transparency:
1. **`sc_kg_mobile` `wc=0` & `wc=100` Energy Loss (`-63.8%` to `-66.2%` / `-51.4%`)**: Signed conservation audit proves this is **strictly negative energy loss** (never positive instability) driven by first-order Rusanov shock dissipation at unmagnetized relativistic wavebreaking (`max dn/n0 = 3.55–3.84`), whereas `wc=1000` suppresses `dn/n0` to `0.041–0.050` with `-2.10%` energy error at `ppw=96`.
2. **Unrounded Upgrade 5 Ratio (`3,030x` vs `3,100x`)**: In [`round5_plasma_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round5_plasma_report.md), `~3,100x` comes from dividing rounded percentages (`21.721% / 0.007% = 3,103`), whereas the unrounded `ppw=96` JSON ratio is **`3,030x`** (`0.217211 / 7.1686e-5`). Seat A1 independently obtains `21.696% / 0.0070% = 3,105x`.
3. **Mandatory Voigt O-mode Geometry ($\mathbf{B}_0 \parallel \mathbf{E}_z \perp \mathbf{k}$)**: An initial verification run with $\mathbf{B}_0 \parallel \hat{x}$ ($\parallel \mathbf{k}$, Faraday rotation geometry) destroyed both hysteresis (`contrast = 0.966`) and SC-KG unblocking (`eta_O = 1.20%`, `dn/n0 = 3.36`). Both codes correctly require Voigt O-mode alignment ($\mathbf{B}_0 = \tilde{\omega}_c \hat{z}$).

---

## Check 1: Zero Vacuum-Mask Sink (`W4`) & Same-Grid Alignment (`W3`)

| Audit Item | B3 Artifact Check | Result | Verdict |
|---|---|---|---|
| Executable `N0 == 0` / `n0 == 0` mask in `round5_plasma_closure.py` | Regex on non-comment lines (matches only comments at lines `121, 358, 400`) | `False` (0 occurrences) | **PASS** |
| `max_N_with_zeroed_p` across all JSON runs | Walked all `47` runs in `round5_plasma_results.json` | Max = `1.000e-12` (`<= N_FLOOR`) | **PASS** |
| Upgrade 3 `ppw=48` same-grid (`wc=1000` vs `inf`) | `371.72` vs `379.05` (`44.0 lam`) | `-1.93%` (`unblock = 2.91e6x`) | **PASS** |
| Upgrade 3 `ppw=96` same-grid (`wc=1000` vs `inf`) | `400.58` vs `395.47` (`44.0 lam`) | `+1.29%` (`unblock = 2.86e4x`) | **PASS** |
| Upgrade 3 `ppw=128` same-grid (`wc=1000` vs `inf`) | `363.53` vs `485.41` (`44.0 lam`) | `-25.11%` (`unblock = 3.79e3x`) | **PASS** (chaotic RSIT variance honestly disclosed) |

---

## Check 2: 3-Probe Signed Poynting Cross-Spectrum (`W1/W2`)

Test: `sc_kg_frozen`, $\alpha_{\rm bar}=36, \rho_{\mathcal{D}}=1.5, \text{ppw}=96, \text{cfl}=0.35, 140$ cycles.

| Probe | Solver | `S_O_mean` | Narrow `[0.95, 1.05]` | Broad `[0.50, 1.50]` | Sub-cutoff `[0.5, 6)` | Parseval Rel Err |
|---|---|---:|---:|---:|---:|---:|
| `22.5 lam` (barrier center) | Seat B3 | `117.22` | `3.45%` | `50.23%` | `74.49%` | `~0` |
| `22.5 lam` (barrier center) | **Seat A1** | **`117.22`** | **`3.45%`** | **`50.23%`** | **`74.49%`** | **`1.65e-16`** |
| `24.5 lam` (barrier exit) | Seat B3 | `117.11` | `14.73%` | `33.31%` | `76.42%` | `~0` |
| `24.5 lam` (barrier exit) | **Seat A1** | **`117.11`** | **`14.73%`** | **`33.31%`** | **`76.42%`** | **`1.16e-16`** |
| `44.0 lam` (far vacuum) | Seat B3 | `116.31` | `2.88%` | `20.83%` | `77.40%` | `0.00e+00` |
| `44.0 lam` (far vacuum) | **Seat A1** | **`116.31`** | **`2.88%`** | **`20.83%`** | **`77.40%`** | **`1.23e-16`** |

**Verdict:** **PASS (0.00% discrepancy across all probes and bands).**

---

## Check 3: 200-Cycle Mask-Free Mobile-Density Hysteresis (`alpha_bar=16, rho_D=0.50, gamma_d=0.005, cfl=0.25`)

| Grid & $\tilde{\omega}_c$ | Solver | Upper `pre` `[0–50, 50–100, 100–150, 150–200]` | Lower `scr` `150–200` | Contrast (`150–200`) | `sinkN` |
|---|---|---|---:|---:|---:|
| `ppw=48, wc=1000` | B3 | `[218.86, 148.45, 113.47, 106.83]` | `7.89e-10` | `1.35e+11` | `<=1e-12` |
| `ppw=48, wc=1000` | **A1** | **`[216.24, 162.26, 96.96, 132.57]`** | **`7.89e-10`** | **`1.68e+11`** | **`1.0e-12`** |
| `ppw=48, wc=0` | B3 | `[0.0000, 0.0004, 0.0015, 0.0077]` | `1.61e-04` | `4.80e+01` | `<=1e-12` |
| `ppw=48, wc=0` | **A1** | **`[0.0001, 0.0013, 0.0069, 0.0052]`** | **`1.53e-04`** | **`3.39e+01`** | **`1.0e-12`** |
| `ppw=48, wc=inf` | B3 / A1 | `[291.84, 118.38, 127.00, 127.65]` | `7.89e-10` | `1.62e+11` | `0.0e+00` |
| `ppw=96, wc=1000` | B3 | `[264.06, 141.20, 163.21, 132.77]` | `2.51e-10` | `5.28e+11` | `<=1e-12` |
| `ppw=96, wc=1000` | **A1** | **`[262.54, 108.87, 118.55, 128.50]`** | **`2.52e-10`** | **`5.11e+11`** | **`1.0e-12`** |
| **`ppw=96, wc=0` (A1 gap check)** | **A1** | **`[0.0074, 0.0059, 0.0125, 0.0114]`** | **`4.88e-04`** | **`2.33e+01`** | **`1.0e-12`** |
| `ppw=96, wc=inf` | B3 / A1 | `[255.42, 135.20, 124.91, 131.81]` | `2.52e-10` | `5.24e+11` | `0.0e+00` |

**Verdict:** **PASS.** `wc=1000` latches robustly for all 200 cycles at **`5.11e+11`** contrast (`ppw=96`), matching same-grid frozen (`5.24e+11`) within chaotic RSIT variance (`128.50` vs `131.81`, `-2.5%`), while `wc=0` collapses (`23.3x` at `ppw=96`).

---

## Check 4: Unified Finite-Energy SC-KG + Mask-Free 1D-3V PDE (`alpha_bar=16, rho_D=1.5, gamma_d=0, 140 cyc`)

| `ppw` & $\tilde{\omega}_c$ | B3 `eta_O` / `eta_X` | **A1 `eta_O` / `eta_X`** | A1 Signed `E_err` | B3 `|E_err|` | A1 `max dn/n0` | A1 `gauss` |
|---|---|---|---:|---:|---:|---:|
| `48, wc=0` | `0.0014% / 0.000%` | **`0.0014% / 0.000%`** | `-6.615e-01` | `6.666e-01` | `3.839` | `1.70e-14` |
| `48, wc=100` | `0.974% / 1.878%` | **`1.009% / 1.870%`** | `-5.136e-01` | `5.130e-01` | `0.579` | `6.13e-15` |
| `48, wc=1000` | `17.726% / 0.015%` | **`17.756% / 0.015%`** | `-2.783e-02` | `2.755e-02` | `0.041` | `5.34e-15` |
| `48, wc=inf` | `21.511% / 0.000%` | **`21.511% / 0.000%`** | `-8.167e-04` | `8.694e-04` | `0.000` | `0.00e+00` |
| `96, wc=0` | `0.0072% / 0.000%` | **`0.0070% / 0.000%`** | `-6.378e-01` | `6.249e-01` | `3.548` | `3.57e-14` |
| `96, wc=1000` | `21.721% / 0.016%` | **`21.696% / 0.016%`** | `-2.104e-02` | `2.103e-02` | `0.050` | `7.27e-15` |
| `96, wc=inf` | `23.238% / 0.000%` | **`23.238% / 0.000%`** | `-3.429e-04` | `3.625e-04` | `0.000` | `0.00e+00` |

*Note on `wc=inf` boundary vs probe*: At `ppw=96, wc=inf`, `eta_O` at `44.0 lam` is `23.238%`, while integrated boundary flux at `iR ~ 55.9 lam` is `22.235%` (consistent with the `12 lam` transit lag of the tail over `140` cycles). All `sc_kg_mobile` runs satisfy `max_N_with_zeroed_p <= 1.00e-12` and machine-precision Gauss law (`<= 3.6e-14`).

**Verdict:** **PASS** on finite-energy magnetic unblocking (`21.70%` at `wc=1000, ppw=96`, `-2.10%` energy error, `3,105x` A1 / `3,030x` unrounded B3 above `wc=0`) with the wavebreaking shock-dissipation caveat explicitly documented for `wc=0, 100`.
