# Seat B5 — Round 5 Phase 2 Independent Full-FP64 GPU Verification Report

**Track:** Track B-Main (`track-B-tidal-bosenova`)  
**Role:** Seat B5 (Independent Re-Computation & Verification)  
**Hardware:** NVIDIA GeForce RTX 5080 (**EXCLUSIVE GPU LOCK — RELEASED** upon completion; peak VRAM = `2,504.0 MB` $\ll 6\text{ GB}$ cap; `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=4`, `torch.set_num_threads(4)`)  
**Preservation:** All Wave 1–4 and Round 5 Phase 1 Seat-5 files preserved **100% untouched**.  
**Independent Solver:** `IndependentVGF3DGPP_R5` (built strictly from Seat B5's 1D shooting ground-state solver [variational_benchmark.py](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/variational_benchmark.py), independent `2x` zero-padded VGF free-space Poisson kernel in Full FP64, and distinct time steps; zero imports from `seat-2/`).  
**Deliverables:**
- [round5_phase2_gpu_verify.py](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/round5_phase2_gpu_verify.py)
- [round5_phase2_gpu_results.json](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/round5_phase2_gpu_results.json)
- `round5_phase2_gpu_report.md` (this report)

---

## Executive Verdict: **4 / 4 FLAGSHIP ROUND-5 DISCOVERIES INDEPENDENTLY VERIFIED**

| Check | Target Under Audit | Seat B2 Reference | Seat B5 Independent FP64 | Status |
| :--- | :--- | :---: | :---: | :---: |
| **1A** | `160^3` FP64 `nu=4.5*wQ ZI_3cyc` (`FWHM>=6dx`, `eta<0.2%`, `5x` tide-off) | `t5=1.96139`, `6.628 dx`, `0.1429%`, `28.4x` | **`t5=1.96100`**, **`6.612 dx`**, **`0.1437%`**, **`27.84x`** (`2,504 MB`) | **PASS** |
| **1B** | `160^3` FP64 `nu=2.2*wQ phi=0` + Phase sensitivity (`2.2*wQ` vs `4.5*wQ`) | `t5=7.36526`, `6.285 dx`, `phi=pi` fails at `2.2` | **`t5=7.36534`**, **`6.333 dx`**, `phi=pi` `BOUND` (`3.11x`) at `2.2`; **all $\phi$ collapse** at `4.5` | **PASS** |
| **2** | Matched-$\Delta x$ (`10/96=0.104167`) `L=10 (96^3)` vs `L=13.33 (128^3)` | `t5: 1.96140 vs 1.96140`, `M_tap=8e-6` | **`t5: 1.96099 vs 1.96101` (`0.00102%`)**, `M_tap=8.0e-6`, `lap<=5.24e-12` | **PASS** |
| **3** | $O(1/\nu^2)$ convergence to static $V_{\rm pond}$ + `nu=6*wQ` onset bracket | `t5(10wQ)=1.57431` (`+0.94%`), `0.32/0.36` | **`t5(10wQ)=1.57413` (`+0.95%`)**, `M_mov=0.9998`, `0.32` `BOUND` / `0.36` `COLLAPSE` | **PASS** |
| **4** | 27-run Keplerian recount (`0/27, 22, 5, 4 neg, 1 +0.05999`) + `chi=4.500000` | `0/27, 22 disr, 5 bnd (4 neg, 1 +0.05999)` | **Exact match `0/27, 22, 5 (4 neg, 1 +0.05999)`**; unrounded `chi=4.500000` collapses (`t5=3.92176`) | **PASS** |

---

## 1. Independent `160^3` Full-FP64 Resolution & Direct `5x` Tide-Off + Phase Controls

### 1.1 `160^3` Full FP64 (`dx = 0.0625`, `L = 10.0`, `M/M_c = 0.99`, Peak VRAM = `2,504 MB`)
- **Zero-Integral Quadrature Audit (`ZI_3cyc`, $\nu = 4.5\,\omega_Q$, $t_r = 3 T_\nu$):** Independent `scipy.integrate.quad` verifies $\int_0^{t_r} h_{\rm ZI}(t)\,dt = \mathbf{+2.082\times 10^{-16}}$.
- **Kernel & Operator Audit (`160^3` FP64):** Free-space VGF Poisson error on $\exp(-R^2)$ is **`2.30e-12`**; interior 7-point Laplacian $\max_{\rm int}|\nabla^2 Q_{\rm vac}| = \mathbf{0.0}$.

| Case (`160^3` FP64, $L=10.0$) | B5 `dt_base` | $t(5\times)$ (B5 vs B2) | $\eta_{\rm cell}(5\times)$ | $\text{FWHM}_{\min}(5\times)$ | $M_{\rm mov}(5\times)$ | $t(15\times)$ | Direct `160^3` `5x` Tide-Off ($V_{\rm ext}\equiv 0$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`nu=4.5*wQ ZI_3cyc`** ($\kappa_{\rm pond}=1.008220$) | `0.00105` | **`1.96100`** (`1.96139`) | **`0.1437%`** | **`6.612 dx`** | `0.9943` | `2.13000` | `5.064x -> 27.84x` in $\Delta t=0.2016$ (`M_mov=0.9862`) |
| **`nu=2.2*wQ phi=0`** ($\Omega_0 = 3.2\,\Omega_s$) | `0.00200` | **`7.36534`** (`7.36526`) | **`0.1444%`** | **`6.333 dx`** | `0.8944` | `7.49910` | `5.090x -> 25.45x` in $\Delta t=0.1638$ (`M_mov=0.9787`) |

Both runs satisfy **$\text{FWHM}_{\min}(5\times) \ge 6.0\,\Delta x$** (`6.612 dx` and `6.333 dx`) and **$\eta_{\rm cell}(5\times) < 0.2\%$** (`0.1437%` and `0.1444%`) at **`160^3` Full FP64**, with direct self-sustained runaway from the resolved $5\times$ state upon setting $V_{\rm ext} \equiv 0$.

### 1.2 Phase Sensitivity Spot-Checks (`96^3` Full FP64, Fixed $\kappa_{\rm pond} = 1.008220$)

| Run (`96^3` Full FP64) | Outcome | $\max \rho/\rho_0$ | $t(5\times)$ | $t(15\times)$ | $M_{\rm mov, final}$ |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `nu = 2.2*wQ, phi = 0` | `COLLAPSE_ONSET` | `20.77x` | `7.36537` | `7.49832` | `0.9016` |
| `nu = 2.2*wQ, phi = pi` | **`BOUND_OSCILLATION`** | **`3.11x`** | — | — | `0.7584` |
| `nu = 4.5*wQ, phi = 0` | `COLLAPSE_ONSET` | `22.23x` | `1.74019` | `1.90466` | `0.9899` |
| `nu = 4.5*wQ, phi = pi/2` | `COLLAPSE_ONSET` | `20.28x` | `1.76032` | `1.92490` | `0.9861` |
| `nu = 4.5*wQ, phi = pi` | `COLLAPSE_ONSET` | `20.16x` | `1.76883` | `1.94178` | `0.9870` |

This independently confirms B2's honest phase-sensitivity finding: $\nu = 2.2\,\omega_Q$ fails to collapse at $\phi = \pi$ (`3.11x` bound), whereas at $\nu = 4.5\,\omega_Q$ all tested phases collapse cleanly within `~1%` of $t_5 = 1.756$ (`1.74019`–`1.76883`) with `M_mov ~ 0.99`.

---

## 2. Independent Matched-$\Delta x$ ($\Delta x = 10/96 = 0.1041667$) Box & Taper Control

On `nu = 4.5*wQ, kappa_pond = 1.008220, ZI_3cyc` (`dt_base = 0.00105`, Full FP64):

| Configuration ($\Delta x = 0.1041667$ identical) | Taper $[r_0, r_1]$ | $\max_{\rm int}|\nabla^2_{\rm 7pt} Q|$ | $M_{\rm taper}(5\times)$ | $t(5\times)$ | $t(15\times)$ | $M_{\rm mov}(5\times)$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `L = 10.0` ($96^3$, `515.6 MB`) | `[4.20, 4.95]` | `2.62e-12` | `8.30e-05` | **`1.96099`** | `2.12948` | `0.9943` |
| `L = 13.333333` ($128^3$, `1,214.8 MB`) | `[5.60, 6.60]` | `5.24e-12` | **`8.00e-06`** | **`1.96101`** | `2.12950` | `0.9943` |

- Relative difference in $t(5\times)$ between `L = 10.0` and `L = 13.333333` at matched $\Delta x$: **`0.00102%`** (`<< 0.05%`), with interior 7-pt Laplacian $\le 5.24\times 10^{-12} \le 10^{-11}$ and $M_{\rm taper}(5\times) = 8.00\times 10^{-6} < 10^{-4}$.

---

## 3. Direct Mechanism Proof — $O(1/\nu^2)$ Convergence to Static $V_{\rm pond}(\mathbf{r})$ (`96^3` FP64)

Holding $\kappa_{\rm pond} = 1.008220$ fixed (`M/Mc = 0.99, L = 10.0`):

| Drive ($\kappa_{\rm pond} = 1.008220$) | $q_z = 4\kappa_{\rm pond}/\nu$ | `dt_base` | Outcome | $t(5\times)$ | Rel. Diff vs Static $V_{\rm pond}$ | $t(15\times)$ | $M_{\rm mov, final}$ |
| :--- | :---: | :---: | :--- | :---: | :---: | :---: | :---: |
| **Static $V_{\rm pond}$ (tapered)** | `0` | `0.00150` | `COLLAPSE_ONSET` | **`1.55928`** | `0.00%` | `1.68051` | `1.0000` |
| Static $V_{\rm pond}$ (untapered) | `0` | `0.00150` | `COLLAPSE_ONSET` | `1.55928` | `0.00%` | `1.68051` | `1.0000` |
| `AC nu = 4.5*wQ` | `0.2973` | `0.00140` | `COLLAPSE_ONSET` | `1.74030` | `+11.61%` | `1.90492` | `0.9900` |
| `AC nu = 6.0*wQ` | `0.2230` | `0.00140` | `COLLAPSE_ONSET` | `1.62683` | `+4.33%` | `1.76050` | `0.9977` |
| `AC nu = 8.0*wQ` | `0.1672` | `0.00140` | `COLLAPSE_ONSET` | `1.58586` | `+1.70%` | `1.71337` | `0.9994` |
| **`AC nu = 10.0*wQ`** | **`0.1338`** | **`0.00140`** | **`COLLAPSE_ONSET`** | **`1.57413`** | **`+0.95% (< 1.5%)`** | **`1.69802`** | **`0.9998 (> 0.999)`** |

- **Onset Bracket Cross-Check (`t_win = 18.0, rho_stop = 15.0`, `96^3` FP64):**
  - **Static $V_{\rm pond}$:** $\kappa_{\rm pond} = 0.2787 \to \text{BOUND (1.741x)}$ vs $\kappa_{\rm pond} = 0.3134 \to \text{COLLAPSE\_ONSET (15.844x, } t_5 = 4.89380\text{)}$, straddling $\approx 0.296$.
  - **Full 3D AC at $\nu = 6.0\,\omega_Q$:** $\kappa_{\rm pond} = 0.32 \to \text{BOUND (2.037x, } M_{\rm mov}=0.9944\text{)}$ vs $\kappa_{\rm pond} = 0.36 \to \text{COLLAPSE\_ONSET (15.401x, } t_5 = 4.19097, M_{\rm mov}=0.9975\text{)}$.

---

## 4. Independent 27-Run Keplerian Recount & Unrounded $\chi = 4.500000$ Check

- **Programmatic Recount of [round4_gpu_results.json](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round4_gpu_results.json):**
  - Total = **`27`** (`18` circular + `6` eccentric + `3` tuned `2n=2.2*wQ`): **`0` collapse, `22` disrupted, `5` bound (`23` $E_{\rm rem} > 0$, `4` $E_{\rm rem} < 0$)**.
  - Exact `4` negative-$E_{\rm rem}$ bound remnants: `(0.92, 0.90, -2.03266, Mmov=0.9586)`, `(0.92, 0.99, -2.10072, Mmov=0.9675)`, `(0.92, 0.99 ecc, -1.55292, Mmov=0.8934)`, `(0.98, 0.99 ecc, -1.26881, Mmov=0.7621)`.
  - Exact `1` positive-$E_{\rm rem}$ bound-labeled run: `(0.92, q_m=0.50 circ, E_rem=+0.05999, M_box=0.1859)`.
  - Tuned Kapitza cross-test separations: $a = 0.7891\ (1.018\,R_{\rm rms})$, $0.9379\ (1.210\,R_{\rm rms})$, $1.3146\ (1.696\,R_{\rm rms})$.
- **Unrounded $\chi = 4.500000$ (`96^3` FP64, $M/M_c=0.98$):** With $\Omega_z = 0.883$ and unrounded $\Omega_K = 0.883/\sqrt{4.5} = 0.4162501918584810$ ($\chi = 4.499999999999999$), the run cleanly triggers `COLLAPSE_ONSET` ($\max\rho/\rho_0 = 20.1782\times$, $t_5 = 3.92176$, $M_{\rm mov} = 0.9987$).

---
**RTX 5080 GPU LOCK RELEASED.**
