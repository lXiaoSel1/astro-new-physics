# Seat B5 Wave 2 Independent Verification Report (Track B)

**Seat**: B5 (Independent Re-Computation & Verification)  
**Date**: 2026-12-30  
**Hardware & Safety**: RTX 5080 GPU (`torch 2.11.0+cu128`, peak VRAM `1425.5 MB < 4000 MB`), CPU threads strictly capped (`OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=4`, `torch.set_num_threads(4)`). Wave 1 files preserved untouched.  
**Artifacts**:
- [wave2_verification.py](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/wave2_verification.py)
- [wave2_verification.json](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/wave2_verification.json)
- [wave2_verification.md](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/wave2_verification.md)

---

## Executive Summary of Verdicts

| Verification Module | Overall Verdict | Exact Discrepancies / Findings |
|---|---|---|
| **1. B2 1D Shooting & Analytical Thresholds** | **PASS** | $M_{\rm crit}^{\rm exact}$ matches to `1.58e-5` (`3.5892055` vs `3.589149`). $E_{\rm saddle}=0$ threshold matches to `7e-5` (`0.86243` vs `0.8625`). Exact 1D BdG 2:1 Fermi resonance crossing is at `0.9043` vs B2's $64^3$ 3D FFT `0.92` (~1.7% finite-grid shift). |
| **2. Independent 3D GPU Verification ($96^3$, FP64 $3\times$-VGF)** | **PASS (with 2 B2 artifact findings)** | **Run 0 (Control)** stable to `T=40` (`max_rho=1.027x`, `|dM/M|=1.26e-11`, `|dE/E|=8.25e-7`, RF4 PASS). **Run 1 (Peak Vacuum)** strips (`max_rho=1.937x`, `Mcore=0.067`), confirming vacuum No-Go. **Run 2 (Disk Collapse)** collapses to `256.83x` at `t=3.414` (`Mcore=0.9998`), confirming positive-Laplacian collapse. **Run 3 (Quintic)** confirms physical collapse (`t_c=3.798` at `1.2 Om_s`, `3.001` at `1.4 Om_s`), ~17.8% mass ejection, and coherent pulsations at **`dt_dense = 0.1144`**, while uncovering two B2 implementation flaws (unrelaxed $\rho_0 = 1.675$ vs true `3.2875`, and `0.20` peak-finder debounce aliasing `0.228 = 2 * 0.114` in `summary.json`). |
| **3. B3 RCSB ODE (`DOP853` Independent Check)** | **PASS (with minor caveats)** | Analytical fold $\mathcal{D}_{\rm crit}(\alpha)/\alpha \to 4/\pi$ verified. Hysteresis at $(\alpha=5, \gamma_d=0.05)$ verified (`D_on in [3.225, 3.250]` vs analytic `3.2073`, `D_off in [0.300, 0.325]`, `10.4x` hysteresis). Odd-harmonic ratios of plasma current $J_z$ match B3 to 4 digits (`P3/P1=0.0901, 0.1031`, `P2/P3 ~ 1e-21..1e-19`); however, at $(\alpha=5, \gamma_d=0.02, \mathcal{D}=20)$ `DOP853` over 400 cycles already enters period-doubling (`u_max=60.25`, `P_half/P1=1.80e-2`, `P2/P3=5.47e-4`). |

---

## 1. Independent Verification of B2's 1D Shooting & BdG Milestones

Using B5's independent `DOP853` (`rtol=1e-12, atol=1e-14`) 1D radial shooting solver and $N_{\rm cheb}=151$ even-parity Chebyshev BdG collocation:

1. **Exact Critical Mass**:
   - B5: $M_{\rm crit}^{\rm exact} = 3.58920554$ ($\phi_0 = 2.552926$)
   - B2: $M_{\rm crit}^{\rm exact} = 3.58914900$
   - Discrepancy: `rel_diff = 1.575e-5` (**PASS**).
2. **Positive-Energy Collapse Saddle Threshold ($E_{\rm saddle} = 0$)**:
   - B5: $M_0 / M_{\rm crit} = \mathbf{0.862432}$ ($M = 3.095446$, $\phi_0^{\rm saddle} = 5.717072$, virial residual $1.9 \times 10^{-11}$)
   - B2: $0.8625$
   - Discrepancy: `abs_diff = 0.00007` (**PASS**).
3. **2:1 Internal Fermi Resonance Crossing ($\omega_Q / \omega_B = 2.00$)**:
   - B5 (exact 1D Chebyshev BdG): $M/M_{\rm crit} = \mathbf{0.90429}$
   - B2 (3D $64^3$ FFT measurement): $0.92$
   - Discrepancy: $\Delta(M/M_{\rm crit}) = 0.0157$ (~1.7%), attributable to slight quadrupole softening on B2's $64^3$ spatial grid ($\Delta x = 0.1875$).

**Cross-Check of B2 Table 1 (`0.60 .. 0.99`):**

| $M/M_{\rm crit}$ | $E_0$ (B5 / B2) | $E_{\rm saddle}$ (B5 / B2) | Barrier $\Delta E/|E_0|$ (B5 / B2) | $\omega_B$ (B5 BdG / B2 3D) | $\omega_Q$ (B5 BdG / B2 3D) | $\Omega_{\rm strip}$ (B5 / B2) |
|---:|---:|---:|---:|---:|---:|---:|
| 0.60 | `-0.5784 / -0.5784` | `+10.0995 / +10.096` | `1846.1% / 1845.5%` | `0.350 / 0.352` | `0.577 / 0.565` | `0.139 / 0.139` |
| 0.75 | `-1.1827 / -1.1827` | `+3.6599 / +3.662` | `409.5% / 409.6%` | `0.584 / 0.585` | `1.019 / 0.998` | `0.247 / 0.247` |
| 0.85 | `-1.7993 / -1.7994` | `+0.3639 / +0.365` | `120.2% / 120.3%` | `0.795 / 0.798` | `1.486 / 1.450` | `0.365 / 0.365` |
| 0.92 | `-2.3807 / -2.3808` | `-1.5563 / -1.556` | `34.63% / 34.7%` | `0.971 / 0.962` | `1.997 / 1.924` | `0.499 / 0.499` |
| 0.96 | `-2.7937 / -2.7938` | `-2.5054 / -2.505` | `10.32% / 10.3%` | `1.062 / 1.060` | `2.460 / 2.381` | `0.625 / 0.625` |
| 0.98 | `-3.0330 / -3.0331` | `-2.9315 / -2.931` | `3.35% / 3.36%` | `1.068 / 1.076` | `2.818 / 2.740` | `0.728 / 0.728` |
| 0.99 | `-3.1647 / -3.1648` | `-3.1289 / -3.129` | `1.13% / 1.14%` | `1.017 / 1.026` | `3.088 / 3.014` | `0.808 / 0.808` |

---

## 2. Independent 3D GPU Verification on RTX 5080 ($96^3$, Full FP64 $3\times$-VGF Poisson)

We implemented `IndependentGPP3D` from scratch using full-FP64 `complex128` Strang splitting and a **$3\times$ zero-padded ($288^3$) Vico–Greengard–Ferrando free-space Poisson kernel** with $R_{\rm trunc} = \sqrt{3}L$ (mathematically zero corner aliasing anywhere in $[-L/2, L/2]^3$; analytical Gaussian $\rho = e^{-r^2}$ $E_{\rm grav}$ test error = **`1.739e-13`**; peak GPU VRAM = **`1425.5 MB`**). Every initial state was warm-started from B5's 1D shooting profile and polished in 3D imaginary time to virial residual $|\text{vir}| \le 1.65 \times 10^{-3}$.

| Run | Configuration ($N=96^3$) | B5 Independent Outcome | B2 Reported Value | Verdict & Discrepancy Analysis |
|---|---|---|---|---|
| **Run 0 (Control, RF4)** | $M/M_c=0.98$, $L=10.5$, $V_{\rm ext}=0$, no sponge, $T=40.0$ ($\ge 11\,t_{\rm coll}$) | `COMPLETED`: `max_rho = 1.0268x`, `|dM/M| = 1.26e-11`, `|dE/E| = 8.25e-7`, `M_core = 0.9996` | Isolated check only (not full $T=40$ at $96^3$) | **PASS (RF4 Clean)** — Soliton is completely stable for $>11\,t_{\rm coll}$ with machine-level norm conservation. |
| **Run 1 (Peak Vacuum Tide)** | $M/M_c=0.99$, $L=10.0$, $\omega_d=\omega_B^{\rm BdG}=1.0171$, $\Omega/\Omega_{\rm strip}=0.65$ | `TIDAL_STRIPPED` at $t=34.92$, `max_rho = 1.937x`, `M_core = 0.067` | `TIDAL_STRIPPED` at $t=33.75$, `max_rho = 1.833x`, `M_core = 0.184` | **PASS** — Confirms NO vacuum tidal collapse even at $0.99\,M_{\rm crit}$ right on $\omega_B$; difference (`1.94x` vs `1.83x`) reflects slightly higher B5 $\rho_0$ resolution (`4.04` vs `4.13`) and B5 stopping at `M_core < 0.25`. |
| **Run 2 (Disk-Crossing Collapse)** | $M/M_c=0.98$, $L=10.5$, $V_{\rm disk}=\frac{1}{2}\Omega_z^2 z^2$, $\Omega_z = 1.2\,\Omega_{\rm strip}$ | `COLLAPSE_BOSENOVA` at **$t=3.414$**, **`max_rho = 256.83x`**, **`M_core = 0.9998`** | `COLLAPSE_BOSENOVA` at $t=3.564$, `max_rho = 251.56x`, `M_core = 0.9992` | **PASS** — Confirms genuine $>250\times$ sub-critical positive-Laplacian collapse with 99.98% bound core retention (4.2% timing difference from ramp `T_Q` convention). |
| **Run 3a (Quintic, $\Omega_z=1.2\Omega_s$)** | $M/M_c=0.98$, $\kappa_6=0.001$, $L=10.5$, $\Omega_z=1.2\,\Omega_{\rm strip}$ (relaxed GS + $T=10$ ctrl) | Ctrl `max_rho=1.029x`; Collapse at **$t_c = 3.798$**, `max_rho = 219.35x` ($\rho_{\rm peak}=721.1$), **17.8% ejected** (`M_core=0.8216`), **33 peaks**, **$\Delta t_{\rm dense} = 0.1144$** (FFT `0.1144`) | `blue_report.md`: $t_c=3.252$, $426.1\times$ (at $\Omega_z=1.4\Omega_s$, unrelaxed $\rho_0=1.675$), `18%` ejected, `dt_dense=0.120` | **PASS WITH AUDIT FINDINGS** — Confirms physical quintic bounce, ~18% mass burst, and dense pulsation period (~4.7% from `0.120`). See B2 defects below! |
| **Run 3b (Quintic, $\Omega_z=1.4\Omega_s$)** | Same properly relaxed $\kappa_6=0.001$ GS ($\rho_0=3.2875$), $\Omega_z=1.4\,\Omega_{\rm strip}$ | Collapse at **$t_c = 3.001$**, `max_rho = 219.20x` ($\rho_{\rm peak}=720.6$), **17.7% ejected** (`M_core=0.8229`), **40 peaks**, **$\Delta t_{\rm dense} = 0.1148$** (FFT `0.1143`) | `summary.json` ($96^3, \Omega_z=1.4\Omega_s$): `rho0=1.675`, $t_c=3.252$, `426.1x` ($\rho_{\rm peak}=713.8$), `dt_peaks=0.228` | **PASS WITH AUDIT FINDINGS** — Physical dense core (`rho_peak=721` vs `714`, `17.7%` vs `17.6%` box loss) is robust! |

### Critical Audit Findings on B2 Run 3 (`quintic_burst_test.py`)
1. **Unrelaxed Initial Data in B2 (`rho0 = 1.675` vs true `3.2875`)**: In `gpp_3d_gpu.py` line 223, `warm_start_1d` was skipped whenever `kappa6 != 0.0`, and `quintic_burst_test.py` ran only `120` steps at `dtau = 0.0005` ($\Delta\tau_{\rm tot} = 0.06$), leaving the star as an unrelaxed wide Gaussian with half the true central density (`1.675` instead of `3.2875`). This inflated `max_rho / rho0` to `426.1x` (whereas physical $\rho_{\rm peak} = 426.1 \times 1.675 = 713.8$ agrees within 1% with B5's properly relaxed $\rho_{\rm peak} = 219.2 \times 3.2875 = 720.6$!). Crucially, B5 verified that **starting from the properly relaxed $\kappa_6=0.001$ ground state (plus a stable $T=10$ zero-tide control!) still yields the exact same dense-core collapse, 17.7–17.8% mass ejection, and $\Delta t_{\rm dense} = 0.1144$ pulsation train**.
2. **Peak-Finder Debounce Aliasing in B2 `summary.json`**: `quintic_burst_test.py` line 70 used `(ts[i] - peaks[-1][0]) > 0.20`, skipping every second dense-core oscillation (`dt_peaks = 0.228 = 2 * 0.114` in `summary.json`), whereas `blue_report.md` quoted `0.120`. B5's un-aliased per-step tracer and FFT both measure the true fundamental dense-core period **$\Delta t_{\rm dense} = 0.1144$** ($\sim 4.7\%$ below `0.120`).

---

## 3. Independent Verification of B3's RCSB ODE (`scipy.integrate.solve_ivp`, `DOP853`)

Integrating $\ddot{u} + \gamma_d \dot{u} + \alpha u / \sqrt{1+u^2} = -\mathcal{D}\sin\tau$ independently with 8th-order `DOP853` (`rtol=1e-9..1e-10`):

1. **Analytical Fold Asymptote $\mathcal{D}_{\rm crit}(\alpha)/\alpha \to 4/\pi = 1.273240$**:
   - $\alpha = 2$: $\mathcal{D}_{\rm crit} = 0.5296$ (`0.2648 * alpha`)
   - $\alpha = 5$: $\mathcal{D}_{\rm crit} = 3.2073$ (`0.6415 * alpha`)
   - $\alpha = 10$: $\mathcal{D}_{\rm crit} = 8.4650$ (`0.8465 * alpha`)
   - $\alpha = 50$: $\mathcal{D}_{\rm crit} = 55.5201$ (`1.1104 * alpha`)
   - $\alpha = 200$: $\mathcal{D}_{\rm crit} = 240.8392$ (`1.2042 * alpha`)
   - $\alpha = 1000$: $\mathcal{D}_{\rm crit} = 1248.1531$ (`1.2482 * alpha` $\to 4/\pi$) — **PASS**.
2. **Hysteresis Loop ($\alpha = 5.0, \gamma_d = 0.05$)**:
   - Forward sweep: $\mathcal{D}_{\rm on} \in [3.225, 3.250]$ ($u_{\max}: 1.41 \to 9.29$, matching analytic $3.2073$ + small dynamic delay and B3's $3.15 \to 3.25$).
   - Backward sweep: $\mathcal{D}_{\rm off} \in [0.300, 0.325]$ ($u_{\max}: 6.07 \to 0.08$), giving hysteresis ratio $\mathcal{D}_{\rm on}/\mathcal{D}_{\rm off} \approx \mathbf{10.4\times}$ (note: B3 reported $\mathcal{D}_{\rm off} = 0.23$ with shorter 600-cycle sweep vs analytic estimate $0.32$ — `DOP853` matches the analytic $\frac{4}{\pi}\gamma_d\alpha = 0.318$ to $< 2\%$!).
3. **Odd-Harmonic Spectrum of Plasma Current $J_z(\tau) = u/\sqrt{1+u^2}$**:
   - Note: B3's `P3/P1, P5/P3` ratios refer to the relativistic plasma current $J_z$ (not $u$, where $P_3/P_1 \sim 10^{-4}$).
   - At $(\alpha=2, \gamma_d=0.05, \mathcal{D}=5)$: $u_{\max}=7.40$, $P_3/P_1 = \mathbf{0.0901}$, $P_5/P_3 = \mathbf{0.2711}$, $P_2/P_3 = \mathbf{5.14 \times 10^{-21}}$ (**exact 4-digit match** to B3).
   - At $(\alpha=5, \gamma_d=0.05, \mathcal{D}=8)$: $u_{\max}=14.09$, $P_3/P_1 = \mathbf{0.1031}$, $P_5/P_3 = \mathbf{0.3231}$, $P_2/P_3 = \mathbf{3.25 \times 10^{-19}}$ (**exact 4-digit match** to B3).
   - At $(\alpha=5, \gamma_d=0.02, \mathcal{D}=20)$: Over 400 cycles, `DOP853` finds $u_{\max}=60.25$ and period-doubling subharmonic $P_{1/2}/P_1 = 1.80 \times 10^{-2}$ ($P_2/P_3 = 5.47 \times 10^{-4}$), whereas B3 reported the un-doubled $u_{\max}=26.1$ branch (`P2/P3 = 5e-23`).
   - At $(\alpha=10, \gamma_d=0.05, \mathcal{D}=50)$: $u_{\max}=138.50$, $P_3/P_1 = 0.1056$, $P_5/P_3 = 0.3328$, $P_2/P_3 = 2.71 \times 10^{-3}$, $P_{1/2}/P_1 = 1.98 \times 10^{-2}$ (confirms B3's period-doubling onset at strong overdrive).

---

## 4. Red-Flag & Rubric Compliance Check (Seat B6 RF1–RF4)

- **RF1 (Laplace Violation)**: **CLEAR** on B2's vacuum No-Go; B2 explicitly separates $\nabla^2 V_{\rm tidal} = 0$ (no-go) from $\nabla^2 V_{\rm disk} = 4\pi G \rho_{\rm ext} > 0$ (physical baryonic disk crossing).
- **RF2 (Grid-Bounce Artifact)**: **CLEAR** on B2's $\kappa_6 > 0$ collapse arrest (B5 independently confirms resolved smooth oscillations at $\Delta t_{\rm dense} = 0.1144$ at $96^3$), though B2's `summary.json` had `0.20` peak-debounce aliasing (`0.228`).
- **RF3 (Box-Wrap Energy Injection)**: **CLEAR** — B5's $3\times$-VGF + smooth sponge reproduces B2's $2\times$-VGF + sponge results cleanly.
- **RF4 (Supercritical Masquerade / Unrelaxed IC)**: **PASSED BY B5 CONTROL, BUT MINOR DEFECT FOUND IN B2 RUN 3** — B5 verified $T=40$ zero-tide stability for $\kappa_6=0$ (`max_rho=1.027x`) and $T=10$ stability for relaxed $\kappa_6=0.001$ (`max_rho=1.029x`), proving the disk-crossing collapse is genuinely sub-critical. B2's `quintic_burst_test.py` skipped `warm_start_1d` and under-relaxed its $\kappa_6=0.001$ IC (`rho0=1.675` vs `3.2875`), which inflated the normalized ratio `426x` vs true `219x` but did **not** change the underlying physical dense-core state (`rho_peak ~ 714` vs `721`, `~18%` mass ejection).
