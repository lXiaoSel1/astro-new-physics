# Track B-Main Round-7 Final GPU Closeout Report (Codex Round-4 Packages 1–3)

**Closeout Owner:** Seat L2 (Blue Team Lead — Exclusive RTX 5080 GPU Lock)  
**Audit Reference:** Codex (`gpt-6.3-astra max`) Round-4 Referee Report (`codex_audit_round4_ai_bmain_gpt63_astra_max_20261230.md`, §2.2, §3.2, §4)  
**Hardware & Precision:** `NVIDIA GeForce RTX 5080`, Full FP64 (`complex128` wavefunction + `float64` Poisson), host CPU threads capped at `2`, Peak VRAM **`2500.9 MB`** (`2.44 GB < 5.5 GB`), exit VRAM verified **`0.00 MB`**, total runtime **`1610.93 s`**.  
**Provenance & SHA-256 Receipts (programmatically rendered directly from JSON — zero hand-transcribed metrics):**
- Script: `round7_bmain_gpu_closeout.py` (`sha256: 218ef85366b0d5cd96add1aac165eb171d4b47fa618b47755c3846a15473a3c6`)
- Machine Archive (strict RFC-8259): `round7_bmain_results.json` (`sha256: 7c127fe8595ba1d261089fc6ee8127d580d659a39e2bcc91cdad268c69ed6682`)
- Prior `seat-1..seat-6` and `round6_closeout/` artifacts remain strictly unmodified.

---

## Executive Closure Summary (Codex Round-4 Packages 1–3)

| Package / Finding | Quantitative Verification Outcome | Gate |
|---|---|:---:|
| **Package 1 (`B13` GS Convergence & Finite-Window Thresholds)** | Reproduced Round-6 legacy gate failure (`96^3`: `FAIL`, `160^3`: `FAIL`). Upgraded even-Chebyshev + PBB solver passes all 3 gates on `HE(alpha_sc)` and `VGF` (`160^3 HE(alpha_sc)`: `res_eig=9.28e-12`, `dE_rel=4.21e-16`, `virial=+8.04e-06`). `160^3` `t5` sensitivity to perturbed reconvergence (`r_eig=7.89e-10`): `+0.000000%` (static), `+0.000000%` (`4.5 w_ref`). All `t_win=18.0` brackets qualified as finite-window numerical thresholds with identical `dt=0.0022`. | **PASS** |
| **Package 2 (`B11, B14, B15, B16` + `B8` Provenance)** | Upgraded HE origin weight to exact Ewald Madelung `G(0) = -alpha_sc/dx` (`alpha_sc=2.837297479480620`, 3-eta spread `4.44e-16`). Retracted false cube-wide `10^-13` claim (`B14`): `64^3 sigma=0.25` opposite-corner error `2.86e-13` vs on-support center `0.04011` (`HE_icube`) -> `0.00525` (`HE_mad`). Repaired `B15` origin interpolation (`rho(0)=4.13282526`, `Phi(0)=-6.98423863`): `160^3` cube-wide max error `8.20e-05` (`HE_mad`) vs `7.30e-03` (`HE_icube`) and `1.47e-03` (`VGF`, corner). Matched `96^3` & `160^3` 3-kernel controls directly measure Madelung vs higher-order/truncation decomposition; exclusive causal attribution withdrawn; `nu4p5_*` JSON keys and Round-5 `64^3` provenance corrected. | **PASS** |
| **Package 3 (Scoped Conclusions & Keplerian Spot-Checks)** | `B6` constrained Hessian re-verified at `M=80,120` within local formal-perturbative scope. `6.0 w_ref` `5x` tide-off (`5.043x -> 25.37x` in `dt=0.156`, final `FWHM=3.606 dx`) strictly described as continued self-concentration over the recorded interval. All 27 archived Keplerian runs qualified as legacy truncated VGF; 3 matched `96^3` Madelung-HE vs VGF spot-checks preserve every outcome (`3/3`). | **PASS** |

---

## 1. Package 1 (`B13`): Ground-State Equilibrium Convergence & Relaxation Sensitivity

### 1.1 Diagnosis of Round-6 Legacy Convergence Failure & Exact PBB Repair
Two first-principles numerical effects caused Round 6's `find_ground_state` (`1D shooting + 100 steps @ dtau=0.0004`) to fail its own convergence gate (`|dE/E| < 1e-9` and `|virial| < 1e-3`):
1. **Premature imaginary-time cutoff and nonlinear split-step bias:** `100` steps at `dtau = 0.0004` span only `tau = 0.04 << 1/lambda_1`, and evaluating the nonlinear potential `V[psi_mid]` after the half-step kinetic diffusion `exp(-K dtau/2)` introduces an $O(\Delta\tau)$ fixed-point drift away from the exact discrete Euler-Lagrange state.
2. **Intrinsic $O(\Delta x^2)$ equilibrium shift in `HE(I_cube)`:** Because `HE(I_cube)` carries a positive contact shift $+(\alpha_{\rm sc}-I_{\rm cube})\Delta x^2 \rho = +0.4572201\,\Delta x^2\rho$, its true discrete equilibrium at `96^3` shifts downward in central density to `rho0 = 3.954148` (`virial = -2.693e-03`), breaking continuum virial scaling by $O(\Delta x^2)$ even at exact discrete stationarity. Replacing $G(\mathbf{0}) = -I_{\rm cube}/\Delta x$ with the exact 3D simple-cubic Madelung constant $G(\mathbf{0}) = -\alpha_{\rm sc}/\Delta x$ removes this $O(\Delta x^2)$ contact bias completely.

Replacing split-step imaginary time with **exact even rational-Chebyshev warm-start + Sobolev-preconditioned Barzilai-Borwein (PBB)** minimization directly on the $L^2$ sphere $\|\psi\|_{L^2}^2 = M$ eliminates $O(\Delta\tau)$ splitting bias and drives the discrete Euler-Lagrange residual $r_{\rm eig} = \|(H_{\rm disc} - \mu)\psi\|_2 / \|\psi\|_2$ below `1e-10` on all production `HE(alpha_sc)` and `VGF` runs (and `160^3` `HE(I_cube)`):

| Grid & Method | Kernel | Iters | Pre `r_eig` | Post `r_eig` | Final `dE/E` | Post `rho0` | Post `mu` | Post `virial` | Gates (`eig/dE/vir/all`) |
|---|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| `96^3` Legacy R6 | `he_icube` | `100` | `4.28e-02` | `4.53e-03` | `8.60e-07` *(30-step)* | `4.125031` | `-3.8118058` | `+1.355e-03` | Legacy R6: **`FAIL`** |
| `160^3` Legacy R6 | `he_icube` | `100` | `1.16e-01` | `1.69e-03` | `1.69e-07` *(30-step)* | `4.127579` | `-3.8159066` | `+4.916e-04` | Legacy R6: **`FAIL`** |
| `96^3` PBB | `he_madelung` | `65` | `3.11e-04` | `9.29e-12` | `4.21e-16` | `4.135171` | `-3.8197743` | `+6.249e-05` | `PASS/PASS/PASS/PASS` |
| `96^3` PBB | `vgf` | `30` | `2.84e-04` | `9.79e-12` | `5.61e-16` | `4.131316` | `-3.8185611` | `-3.918e-08` | `PASS/PASS/PASS/PASS` |
| `96^3` PBB | `he_icube` | `900` | `4.98e-03` | `2.01e-10` | `2.82e-16` | `3.954148` | `-3.7583772` | `-2.693e-03` | `FAIL/PASS/FAIL/FAIL` |
| `160^3` PBB | `he_madelung` | `40` | `3.66e-04` | `9.28e-12` | `4.21e-16` | `4.131813` | `-3.8187178` | `+8.045e-06` | `PASS/PASS/PASS/PASS` |
| `160^3` PBB | `vgf` | `33` | `3.65e-04` | `6.36e-12` | `2.81e-16` | `4.131316` | `-3.8185611` | `-3.919e-08` | `PASS/PASS/PASS/PASS` |
| `160^3` PBB | `he_icube` | `54` | `1.85e-03` | `6.50e-12` | `2.81e-16` | `4.063319` | `-3.7956641` | `-9.920e-04` | `PASS/PASS/PASS/PASS` |

*Note:* `6/6` PBB runs pass `dE/E < 1e-12` and `5/6` pass `r_eig < 1e-10` (all passing runs reach `r_eig <= 9.79e-12` in `30–65` iterations, including every `HE(alpha_sc)` and `VGF` configuration on both `96^3` and `160^3`). `HE(alpha_sc)` and `VGF` pass all three gates including continuum virial `< 1e-3` on both `96^3` and `160^3` (`HE(alpha_sc)` virial scales cleanly as $O(\Delta x^4)$: `+6.249e-05 -> +8.045e-06`, ratio `7.77` vs `(160/96)^4 = 7.72`). At `96^3`, `HE(I_cube)` reaches `r_eig = 2.01e-10` and `dE/E = 2.82e-16` at the `900`-iteration cap while retaining its intrinsic $O(\Delta x^2)$ Madelung virial offset `-2.693e-03`.

### 1.2 `160^3` Full-FP64 Initial-State Relaxation Sensitivity
Starting from three distinct initialization levels on `160^3` Full FP64 `HE(alpha_sc)` — (i) unrelaxed even-Chebyshev (`0` PBB steps, `r_eig=3.66e-04`), (ii) converged PBB (`r_eig=9.28e-12`), and (iii) `+2%` radially stretched perturbation reconverged to `r_eig=7.89e-10` — plus comparing Round-6 legacy unrelaxed `HE(I_cube)` vs converged `HE(I_cube)`:

| Protocol (`160^3` Full FP64) | `HE(alpha_sc)` Unrelaxed `t5` | `HE(alpha_sc)` Converged `t5` | `HE(alpha_sc)` Perturbed+Reconv `t5` | Reconv vs Conv Shift | `FWHM(5x)` Conv / Reconv | Legacy `HE(I_cube)` Unrel vs Conv (`t_unrel - t_conv`) |
|---|---:|---:|---:|---:|---:|---:|
| Static $r(t)^2 V_{\rm pond}$ | `1.55948` | `1.55952` | `1.55952` | `+0.000000%` | `7.049` / `7.049 dx` | `1.56904` vs `1.56491` (`+0.00413`) |
| AC $\nu = 4.5\,\omega_{\rm ref}$ | `1.74060` | `1.74068` | `1.74068` | `+0.000000%` | `6.288` / `6.288 dx` | `1.75369` vs `1.74313` (`+0.01056`) |

Under `HE(alpha_sc)`, further ground-state relaxation from converged PBB (`r_eig = 9.28e-12`) to the `+2%` perturbed-and-reconverged equilibrium (`r_eig = 7.89e-10`) shifts `t5` by at most `0.000000%` and `FWHM(5x)` by at most `0.0000 dx`. By contrast, Round 6's incomplete 100-step relaxation of `HE(I_cube)` (`rho0 = 4.12758` unrelaxed vs `4.06332` converged) delayed `160^3` `t5` by `+0.00413` (static) and `+0.01056` (`4.5 w_ref`) relative to `HE(I_cube)`'s converged discrete equilibrium.

---

## 2. Package 2 (`B11, B14, B15, B16` & `B8`): Madelung Poisson Upgrade & Matched Dynamical Controls

### 2.1 Retraction of False Cube-Wide `10^-13` Claim (`B14`) & Exact Ewald Madelung Kernel
Independent 3D Ewald summation at $\eta \in \{1.6, 2.0, 2.4\}$ yields $\alpha_{\rm sc} = \mathbf{2.837297479480620}$ (max spread `4.44e-16`), compared with $I_{\rm cube} = 3\ln(2+\sqrt{3}) - \pi/2 = \mathbf{2.380077363979553}$ ($\alpha_{\rm sc} - I_{\rm cube} = \mathbf{0.457220115501066}$). We explicitly retract Round 6's cube-wide `10^-13` accuracy statement and separate **far-field isolated accuracy** (controlled by `2x` zero-padding without distance truncation) from **on-support local Coulomb discretization accuracy** (controlled by the discrete singular quadrature at $\mathbf{r} = \mathbf{0}$):

| Kernel (`64^3`, $L=10$, $\sigma = 0.25$ Gaussian) | Opposite-Corner Err ($r=11.908 > L$) | On-Support Center Err $|\Delta\Phi(0)|$ | Smooth $\sigma=0.50$ `160^3` $|\Delta E_{\rm grav}|$ |
|---|---:|---:|---:|
| `HE(I_cube)` (Round 6) | `2.855e-13` | `0.04011316` | `1.600e-04` |
| **`HE(alpha_sc)` (Round 7)** | `2.855e-13` | `0.00524710` | `3.654e-07` |
| `VGF(R_trunc = L)` (Legacy) | `8.398e-02` | `0.00000002` | `0.000e+00` |

Smooth $\sigma = 0.50$ Gaussian gravitational-energy convergence across `64^3 -> 160^3`:

| Grid ($L=10$) | `HE(I_cube)` $|\Delta E_{\rm grav}|$ | Inferred Contact Coeff | `HE(alpha_sc)` $|\Delta E_{\rm grav}|$ | `VGF` $|\Delta E_{\rm grav}|$ |
|---|---:|---:|---:|---:|
| `64^3` (`dx=0.15625`) | `9.880e-04` | `0.450699` | `1.430e-05` | `1.110e-16` |
| `96^3` (`dx=0.10417`) | `4.427e-04` | `0.454325` | `2.821e-06` | `1.110e-16` |
| `128^3` (`dx=0.07812`) | `2.497e-04` | `0.455592` | `8.922e-07` | `1.110e-16` |
| `160^3` (`dx=0.06250`) | `1.600e-04` | `0.456178` | `3.654e-07` | `0.000e+00` |

### 2.2 Repaired `B15` Even-Chebyshev Origin Interpolation & Spherical `0.99 M_c` Spatial Error Audit
Evaluating the rational-Chebyshev radial equilibrium via exact even Chebyshev-Lobatto interpolation to $\xi(0) = 0$ removes the Round-6 A5 assignment bias (which assigned the first positive node $r_{\min}$ to $r = 0$). Both `M_pts = 80` and `M_pts = 120` agree to `1.46e-12` (`rho`) and `6.43e-13` (`Phi`), giving exact central values **$\rho(0) = 4.13282526$**, **$\Phi(0) = -6.98423863$** (at spectral $0.99\,M_c = 3.5533134876$; note GPU flagship mass $M_{\rm FLAG} = 0.99\times 3.589149 = 3.55325751 = 0.9899844\,M_c$).

| Grid ($0.99\,M_c$, $L=10$) | Kernel | Center Err $|\Delta\Phi(0)|$ | Outer-Corner Err ($r=8.660$) | Cube-Wide Max Err (Location $r$) | $|\Delta E_{\rm grav}|$ |
|---|---|---:|---:|---:|---:|
| `64^3` | `VGF(R=L)` | `4.702e-07` | `1.470e-03` | `1.470e-03` (`r=8.6602`) | `3.776e-09` |
| `64^3` | `HE(I_cube)` | `4.290e-02` | `1.318e-11` | `4.290e-02` (`r=0.0000`) | `2.218e-02` |
| `64^3` | **`HE(alpha_sc)`** | `3.234e-03` | `1.318e-11` | `3.234e-03` (`r=0.0000`) | `5.735e-04` |
| `96^3` | `VGF(R=L)` | `1.575e-09` | `1.470e-03` | `1.470e-03` (`r=8.6602`) | `3.290e-09` |
| `96^3` | `HE(I_cube)` | `1.987e-02` | `9.790e-12` | `1.987e-02` (`r=0.0000`) | `9.999e-03` |
| `96^3` | **`HE(alpha_sc)`** | `6.345e-04` | `9.790e-12` | `6.345e-04` (`r=0.0000`) | `1.130e-04` |
| `128^3` | `VGF(R=L)` | `1.431e-09` | `1.470e-03` | `1.470e-03` (`r=8.6602`) | `3.256e-09` |
| `128^3` | `HE(I_cube)` | `1.133e-02` | `8.103e-12` | `1.133e-02` (`r=0.0000`) | `5.652e-03` |
| `128^3` | **`HE(alpha_sc)`** | `2.003e-04` | `8.103e-12` | `2.003e-04` (`r=0.0000`) | `3.574e-05` |
| `160^3` | `VGF(R=L)` | `1.424e-09` | `1.470e-03` | `1.470e-03` (`r=8.6602`) | `3.240e-09` |
| `160^3` | `HE(I_cube)` | `7.299e-03` | `7.095e-12` | `7.299e-03` (`r=0.0000`) | `3.626e-03` |
| `160^3` | **`HE(alpha_sc)`** | `8.195e-05` | `7.095e-12` | `8.195e-05` (`r=0.0000`) | `1.464e-05` |

At `160^3`, `VGF` has spectral central accuracy (`1.42e-09`) but its maximum error (`1.470e-03`) sits at the **outer corner** (`r=8.6602`); `HE(I_cube)` repairs the outer corner (`7.09e-12`) but carries a `7.299e-03` central error; **`HE(alpha_sc)`** achieves **both** `7.09e-12` outer-corner accuracy and `8.195e-05` cube-wide max error (`89.1x` below `HE(I_cube)` and `17.9x` below `VGF`).

### 2.3 Primary `160^3` Full-FP64 Madelung-HE 5-Run Standard-Ramp Convergence Ladder (`B7`)
All five runs start from the genuinely converged `160^3` `HE(alpha_sc)` discrete ground state (`r_eig = 9.28e-12`, `virial = +8.04e-06`, `L = 10.0, dx = 0.0625, dt = 0.0015`, $\kappa_{\rm pond} = 1.008223$, $\omega_{\rm ref} = 3.014$):

| Run (`160^3` Full FP64 `HE(alpha_sc)`) | $t_5$ | Excess vs Static | $C(\nu)$ | $t_{15}$ | `FWHM_min(5x)` [`dx`] (at $\rho/\rho_0$) | `eta_cell(5x)` | `M_box / M_mov` (`5x`) | Six-Cell |
|---|---:|---:|---:|---:|---:|---:|---|:---:|
| $\nu = 4.5\,\omega_{\rm ref}$ (`13.563`) | `1.74068` | `+11.62%` | `2.3523` | `1.90574` | **`6.288`** (`5.044x`) | `0.1432%` | `0.9999 / 0.9931` | **PASS** |
| $\nu = 6.0\,\omega_{\rm ref}$ (`18.084`) | `1.62716` | `+4.34%` | `1.5614` | `1.76123` | **`6.813`** (`5.043x`) | `0.1432%` | `1.0000 / 0.9985` | **PASS** |
| $\nu = 8.0\,\omega_{\rm ref}$ (`24.112`) | `1.58610` | `+1.70%` | `1.0908` | `1.71388` | **`6.900`** (`5.021x`) | `0.1426%` | `1.0000 / 0.9997` | **PASS** |
| $\nu = 10.0\,\omega_{\rm ref}$ (`30.140`) | `1.57441` | `+0.95%` | `0.9548` | `1.69863` | **`6.878`** (`5.014x`) | `0.1424%` | `1.0000 / 0.9999` | **PASS** |
| **Static $r(t)^2 V_{\rm pond}$** | **`1.55952`** | `—` | `—` | `1.68100` | **`7.049`** (`5.012x`) | `0.1423%` | `1.0000 / 1.0000` | **PASS** |

Local effective power-law exponents of the empirical nonlinear `160^3` `t5` excess: `4.5 -> 6.0`: `-3.4246`, `6.0 -> 8.0`: `-3.2467`, `8.0 -> 10.0`: `-2.5968` (overall `4.5 -> 10.0`: `-3.1292`). This empirical nonlinear sequence remains strictly separated from the linear $a=0$ Mathieu Floquet series ($c_2(q=0.01) = 0.1953232$ vs exact $25/128 = 0.1953125$; $\delta\omega_{\rm Fl,z}/\omega_{\rm Kap,z} = \{+1.817\%, +0.999\%, +0.555\%, +0.353\%\}$).

### 2.4 Matched `160^3` & `96^3` 3-Kernel Dynamical Control Experiments (`B16` & `B8` — ZERO Mixed Grids)
We withdraw Round 6's unsupported exclusive causal attribution and present **direct matched-grid dynamical controls** decomposing `HE(I_cube) - VGF` into (i) the **Madelung contact term** `HE(I_cube) - HE(alpha_sc)` and (ii) the **residual higher-order $O(\Delta x^4)$ + outer-box truncation term** `HE(alpha_sc) - VGF` (plus legacy incomplete-relaxation shift where applicable).

#### A. Matched `160^3` Full-FP64 Dynamical Control Matrix (`dt = 0.0015`, converged discrete ground states)

| Protocol (`160^3`) | `t5` `HE(I_cube)` | `t5` `HE(alpha_sc)` | `t5` `VGF` | Total `dt5` (`I_cube - VGF`) | Madelung (`I_cube - alpha_sc`) | Residual (`alpha_sc - VGF`) | Madelung / Residual Share |
|---|---:|---:|---:|---:|---:|---:|---:|
| Static $V_{\rm pond}$ | `1.56491` | `1.55952` | `1.55958` | `+0.00533` | `+0.00539` | `-0.00006` | `101.1% / -1.1%` |
| AC $4.5\,\omega_{\rm ref}$ | `1.74313` | `1.74068` | `1.74074` | `+0.00239` | `+0.00245` | `-0.00006` | `102.5% / -2.5%` |
| AC $6.0\,\omega_{\rm ref}$ | `1.63188` | `1.62716` | `1.62722` | `+0.00466` | `+0.00472` | `-0.00006` | `101.3% / -1.3%` |
| AC $10.0\,\omega_{\rm ref}$ | `1.57979` | `1.57441` | `1.57447` | `+0.00532` | `+0.00538` | `-0.00006` | `101.1% / -1.1%` |

All `14` matched `160^3` control runs pass `FWHM_min(5x) >= 6.0 dx` (`all_160_controls_fwhm_ge_6dx = PASS`).

#### B. Matched `96^3` Full-FP64 Finite-Window Onset Brackets (`t_win = 18.0`, IDENTICAL `dt = 0.0022` for Static & AC `6.0 w_ref`)

| `96^3` Configuration (`dt = 0.0022`, `t_win = 18.0`) | GS `rho0` | Static Bracket (Mid) | AC `6.0 w_ref` Bracket (Mid) | Ratio `AC / Static` [Interval] |
|---|---:|---:|---:|---:|
| **`HE(alpha_sc)` (Converged PBB)** | `4.13517` | `[0.29500, 0.29600]` (`0.29550`) | `[0.32600, 0.32700]` (`0.32650`) | **`1.1049x`** `[1.1014, 1.1085]` |
| `VGF(R=L)` (Converged PBB) | `4.13132` | `[0.29600, 0.29700]` (`0.29650`) | `[0.32700, 0.32800]` (`0.32750`) | **`1.1046x`** `[1.1010, 1.1081]` |
| `HE(I_cube)` (Converged PBB) | `3.95415` | `[0.33000, 0.33100]` (`0.33050`) | `[0.36500, 0.36600]` (`0.36550`) | **`1.1059x`** `[1.1027, 1.1091]` |
| `HE(I_cube)` (Legacy R6 Unrelaxed) | `4.12503` | `[0.33800, 0.33900]` (`0.33850`) | `[0.37500, 0.37600]` (`0.37550`) | **`1.1093x`** `[1.1062, 1.1124]` |

Measured matched-grid `96^3` onset-threshold decomposition (`HE(I_cube)_conv - VGF_conv`) and 3-way decomposition of Round-6's legacy total shift (`HE(I_cube)_leg_r6 - VGF_conv`):

| Protocol (`96^3`, `t_win=18.0`) | Converged `dk` (`I_cube - VGF`) | Madelung (`I_cube - alpha_sc`) | Residual (`alpha_sc - VGF`) | Legacy R6 GS Init (`leg - conv`) | Legacy Total `dk` (`leg - VGF`) | 3-Way Share (Mad / GS-Init / Resid) |
|---|---:|---:|---:|---:|---:|---:|
| Static $V_{\rm pond}$ | `+0.03400` (`1.1147x`) | `+0.03500` | `-0.00100` | `+0.00800` | `+0.04200` (`1.1417x`) | `83.3% / 19.1% / -2.4%` |
| AC $6.0\,\omega_{\rm ref}$ | `+0.03800` (`1.1160x`) | `+0.03900` | `-0.00100` | `+0.01000` | `+0.04800` (`1.1466x`) | `81.2% / 20.8% / -2.1%` |

**Resolution of Codex `B16` Discrepancy & `96^3` Bracket Resolution Diagnostics:** On converged discrete ground states, `HE(I_cube)/VGF` on `96^3` is `1.11467` (matching the analytic $\sqrt{1.245} = 1.11580$ stability-margin scaling closely), while the additional shift to Round 6's `1.14165` (`+0.00800`, `19.1%` of Round 6's static shift; and `81.5%` of Round 6's `160^3` `4.5 w_ref` `dt5` shift) arose from Round 6's incomplete ground-state relaxation (`B13`). Upgrading to converged `HE(alpha_sc)` reduces the matched-grid `HE - VGF` discrepancy to `-0.00100` on `96^3` (`0.9966x`) and `-0.00006` (`-0.0038%` to `-0.0034%`) across all four `160^3` controls. All `96^3` collapse bracket evaluations retain resolution diagnostics in JSON (`FWHM_min(5x) = 4.058–4.327 dx`, `eta_cell(5x) = 0.629%–0.665%`); these `96^3` runs provide finite-window (`t_win = 18.0`) onset classifications, whereas the `160^3` ladder in §2.3 establishes the `FWHM_min(5x) >= 6.0 dx` six-cell spatial-resolution gate.

**`B8` Provenance & Key Corrections:** (1) Round-5 tight VGF static bracket `[0.2938, 0.2984]` (mid `0.2961`) was computed at **`64^3`**, while Round-5 `96^3` verified only the wider bracket `[0.2787, 0.3134]`; the table above supplies the direct matched `96^3` tight VGF bracket (`mid = 0.29650`). (2) The Round-6 JSON key typo (`nu6_4phase_t5`/`nu6_zi_t5`) is corrected to `nu4p5_4phase_t5` (`[1.74054, 1.76069, 1.76925, 1.75704]`, full spread `1.636%`, half-range `±0.818%`) and `nu4p5_zi_t5` (`{'ZI_3cyc_tr1.390': 1.9614, 'ZI_6cyc_tr2.780': 2.786}`). (3) All GPU labels use $\omega_{\rm ref} = 3.014$ (`4.5 w_ref = 4.3969 w_Q(0.99 M_c)`).

---

## 3. Package 3: Strictly Scoped Physical Conclusions & Legacy Keplerian Spot-Checks

### 3.1 `B6` Local Perturbative Constrained Radial Hessian (`M_pts = 80, 120`)
Within local formal perturbation theory around the turning point ($\mu_c = -4.5364622488$, $M_c = 3.5892055430$, $M''(\mu_c) = -0.12897417$), the unconstrained operator $\mathcal{L}_{+,0}$ is invertible ($\min|\lambda(\mathcal{L}_{+,0})| = 1.87399702$ at `M=80` and `1.87399702` at `M=120`), $\mathcal{L}_{+,0}(\partial_\mu\psi_0) = \psi_0$ (`rel_err = 1.35e-13`), and the mass-constrained projected operator $\mathcal{P}\mathcal{L}_{+,0}\mathcal{P}$ on $\{\psi_0\}^\perp$ has a 1D kernel spanned by $\partial_\mu\psi_0$ (`lam_0 = -3.34e-12`, `lam_1 = 3.63317489` at `M=80`; `lam_0 = -1.62e-12`, `lam_1 = 3.63317489` at `M=120`; bordered $\sigma_0 = 3.31e-14$, $\sigma_1 = 2.29802942$; $\lambda_{\min}(\mathcal{L}_{+,2}) = 3.75483846$, $M_2/M_c = 0.0216673634$). An unconditional continuum spectral theorem remains outside the scope of these finite-dimensional collocation calculations.

### 3.2 Post-Tide Concentration Scope (`160^3` `6.0 w_ref` `5x` Tide-Off Continuation)
Turning off $V_{\rm ext} \to 0$ directly from the resolved `160^3` `HE(alpha_sc)` `5x` state at $\nu = 6.0\,\omega_{\rm ref}$ (`5.043x rho0`, `FWHM_min = 6.813 dx`) produces **continued self-concentration over the recorded post-tide interval** to **`25.37x rho0`** in `dt_iso = 0.156` (`M_core_mov = 0.998`, final `FWHM_min = 3.606 dx`). Because spatial widths narrow below `6 dx` above `10x`, this continuation demonstrates continued self-concentration over the recorded interval rather than finite-time singular blowup or unconditional physical irreversibility.

### 3.3 `B9–B10` Hill Bound, Legacy Keplerian Qualification & Matched `96^3` Madelung-HE Spot-Checks
- **Mass-ratio-explicit Hill bound (`B9`):** At $q_m = 0.99$, $R_H = 2R_{\rm rms}$ gives $a/R_{\rm rms} = 13.34388$ and $2n/\omega_{\rm ref} = 0.376118$. Enforcing $a \ge 5 R_{\rm rms}$ at $2n = 2.2\,\omega_{\rm ref}$ requires $q_m \ge 0.99444$, where $R_H/R_{\rm rms} \le 0.61523 < 1$ (exact radial $R_{\rm rms}$) / `0.61515` (GPU convention).
- **Archived 27 Keplerian Runs (`B10`, Legacy Truncated VGF Qualification):** All 27 archived Round-4 runs (`3` tuned `a/R = 1.018–1.696`, `18` circular `a/R = 1.749–13.846`, `6` eccentric `a/R = 16.697–27.289`; `0` collapse, `22` disrupted, `5` bound-labelled [`4` with `E_rem < 0`, `1` solver-labelled `BOUND_OSCILLATION` with `E_rem = +0.05999` and `18.59%` box mass]) were evolved using the **legacy truncated `VGF(R_trunc = L)` kernel**.
- **Direct `96^3` Full-FP64 Madelung-HE vs Legacy-VGF Spot-Checks (testing dispersed-mass outer-box truncation directly):**

| Representative Keplerian Case (`96^3` Full FP64) | `HE(alpha_sc)` Outcome (`M_box`, `E_rem`) | Matched `VGF(R=L)` Outcome (`M_box`, `E_rem`) | `|dM_box|` | `|dE_rem|` | Same Outcome |
|---|---|---|---:|---:|:---:|
| `kepler_kapitza_disrupted_f099` (`f=0.99, L=10.0`) | `CONFIRMED_UNBOUND_DISRUPTION` (`0.0028`, `+0.00228`) | `CONFIRMED_UNBOUND_DISRUPTION` (`0.0028`, `+0.00228`) | `0.0000` | `0.00000` | **PASS** |
| `circular_bound_f092_qm090` (`f=0.92, L=12.0`) | `BOUND_OSCILLATION` (`0.9619`, `-2.03357`) | `BOUND_OSCILLATION` (`0.9617`, `-2.03256`) | `0.0002` | `0.00101` | **PASS** |
| `circular_mass_depleted_Epos_f092_qm050` (`f=0.92, L=12.0`) | `BOUND_OSCILLATION` (`0.1864`, `+0.05996`) | `BOUND_OSCILLATION` (`0.1859`, `+0.05999`) | `0.0005` | `0.00003` | **PASS** |

`3/3` matched spot-checks — including the strongly disrupted Kapitza-frequency Keplerian case (`99.72%` dispersed mass) and the mass-depleted `E_rem > 0` circular edge case — yield identical outcomes under untruncated `HE(alpha_sc)` and matched `VGF(R=L)` (max `|dM_box| = 0.0005`, max `|dE_rem| = 0.00101`). We retain the explicit qualification that the remaining `24` archived Keplerian runs were not re-evolved under `HE(alpha_sc)`.
