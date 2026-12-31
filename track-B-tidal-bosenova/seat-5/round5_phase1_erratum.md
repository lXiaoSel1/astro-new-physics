# Seat B5 — Round 5 Phase 1 Erratum, Bifurcation Topology & Phase 2 CPU Pre-Flight

**Track:** Track B-Main (`track-B-tidal-bosenova`)  
**Role:** Seat B5 (Independent Re-Computation & Verification)  
**Hardware Mode:** **CPU ONLY** (`OMP_NUM_THREADS=2`, `MKL_NUM_THREADS=2`, `OPENBLAS_NUM_THREADS=2`, `NUMEXPR_NUM_THREADS=2`; zero GPU calls; Wave 1–4 Seat-5 files preserved 100% untouched)  
**Deliverables:**
- [round5_phase1_erratum.py](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/round5_phase1_erratum.py)
- [round5_phase1_erratum.json](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/round5_phase1_erratum.json)
- `round5_phase1_erratum.md` (this erratum & pre-flight report)

---

## 1. Formal Retraction & Resolution of Codex Counterexample B3

Following Codex Round 2 ([codex_audit_round2_gpt63_astra_max_20261230.md](file:///d:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_round2_gpt63_astra_max_20261230.md), Sec. B.5), Seat B5 **formally retracts** the continuous volume-zero wording at [round4_phase1_report.md:51](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/round4_phase1_report.md#L51) (`Volume crossover (dlnV/ds = 0)` at $\eta = 1.9319$).

### 1.1 Exact Diagnosis of the Round 4 Error
At $\eta = 1.9319011$ ($\mu = M/M_{c,G} = 0.98$, strictly below $\eta_{\rm pinch}$), only the outer `DISRUPT_X` fold (Branch C) exists as the primary fold:
$$\Omega_z^*(\eta = 1.9319011) = 1.45609709, \qquad \frac{d\ln V}{ds} = +3.166606 > 0 \quad (\text{`DISRUPT\_X`}).$$
Above $\eta_{\rm pinch}$, the primary fold switches discontinuously to the lower `COLLAPSE` fold (Branch A), which at $\eta = 1.9320$ has $\Omega_z^* = 1.43810474$ and $d\ln V/ds = -3.407180 < 0$. The `brentq` root-finder at `round4_exact_static_and_bifurcation.py:436` stepped across this **discontinuous branch exchange**, not a continuous zero of $d\ln V/ds$.

### 1.2 Independent Multi-Branch Fold Topology ($\mu = 0.98$, 64-pt & 96-pt Gauss–Legendre)
Solving the full 4-equation fold system $(\nabla E = \mathbf{0},\; \lambda_1(H) = 0)$ across $\eta \in [1.90, 2.00]$ and tracing the smooth 1D fold manifold parameterized by $r_x \in [0.512, 0.562]$ reproduces all three coexisting fold branches at $\eta = 1.9320$ (`64-pt` vs `96-pt` Gauss–Legendre $\max|\Delta\Omega_z^*| = 1.433\times 10^{-12}$):

| Fold Branch ($\eta = 1.9320$) | $\Omega_z^*$ (B5) | Codex Ref | $\mathbf{r}_{\rm fold} = [r_x, r_y, r_z]$ | $\rho_c / \rho_0$ | Cubic $c_3$ | $d\ln V/ds$ | Drive Proj. | 3-DOF ODE | Max Res. |
| :--- | :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Fold 1 (Branch A — Primary Collapse)** | **`1.43810474`** | `1.438105` | `[0.52076, 0.47828, 0.45996]` | `1.8647` | `-6.7082` | `-3.407180` | `-0.007` | `COLLAPSE` | `1.4e-14` |
| **Fold 2 (Branch B — Isola Birth)** | **`1.44498591`** | `1.444986` | `[0.52415, 0.48014, 0.46135]` | `1.8398` | `-5.5292` | `-3.382833` | `+0.008` | `BOUND` | `5.9e-15` |
| **Fold 3 (Branch C — Isola Top / Disrupt)** | **`1.45623460`** | `1.456235` | `[0.55545, 0.49872, 0.47637]` | `1.6188` | `-2.5450` | `+3.167527` | `-0.126` | `DISRUPT_X` | `1.9e-15` |

*(Direct stationary-point verification of the detached isola at $\eta = 1.9335, \Omega_z = 1.458$ confirms `SADDLE_1` at $r_x = 0.526050$ ($E = -3.23565799$), `MIN` at $r_x = 0.546700$ ($E = -3.23566378$, $\lambda_1 = +0.0258$), and outer `SADDLE_1` at $r_x = 0.559333$ ($E = -3.23566241$)).*

### 1.3 Exact Neck-Pinch Exchange & Codimension-2 $A_3^-$ Dual Cusp
1. **Exact Neck-Pinch Exchange ($\mu = 0.98$)** computed via smooth 1D minimization $\min_{r_x} \eta_{\rm fold}(r_x)$:
   - $\eta_{\rm pinch} = \mathbf{1.9319040860}$ (identical to 10 decimals on both 64-pt and 96-pt GL; Codex: `1.93190409`)
   - $\Omega_{z,\rm pinch} = \mathbf{1.4415621296}$ at $r_{x,\rm pinch} = 0.52239246$, residual `7.2e-15` (Codex: `1.44156213`)
2. **Exact 5-Equation $A_3^-$ Dual Cusp ($\nabla E = \mathbf{0},\; \lambda_1(H) = 0,\; c_3 = 0$)** and exact nonlinear center-manifold Lyapunov–Schmidt quartic across $\mu \in \{0.90, 0.95, 0.98, 0.99\}$:

| $M / M_{c,G}$ | $\eta_{\rm cusp}$ (B5, 64-pt GL) | 64 vs 96-pt Diff | $\Omega_{z,\rm cusp}$ | $c_4 = \frac{1}{6}g_{\rm red}'''(0)$ | $c_4^{\rm Taylor} = \frac{1}{24}E_{\rm red}''''(0)$ | Newton Res. |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.90` | `8.21258075` | `1.2e-09` | `3.95288184` | `-168.7272 < 0` | `-42.1818` | `1.9e-08` |
| `0.95` | `4.06349931` | `0.0e+00` | `2.39330980` | `-99.9790 < 0` | `-24.9947` | `5.1e-08` |
| **`0.98`** | **`1.93590588`** | `9.5e-10` | **`1.46221160`** | **`-62.6935 < 0`** | `-15.6734` | `2.5e-08` |
| `0.99` | `1.24579388` | `0.0e+00` | `1.11397226` | `-50.9598 < 0` | `-12.7400` | `7.5e-09` |

*(At $\mu = 0.98$, $\eta_{\rm cusp} = 1.93590588$, $\Omega_{z,\rm cusp} = 1.46221160$, and $c_4 = -62.6935 < 0$ match Codex `1.93590588, 1.46221160, -62.69` to all reported digits, and Branches B & C coalesce cleanly as $\eta \to \eta_{\rm cusp}^-$.)*

---

## 2. Phase 2 `160^3` Full-FP64 GPU Pre-Flight & Exact Zero-Integral AC Helper (CPU Only)

### 2.1 High-Precision 1D Ground States & Chebyshev ($N=151$) BdG Calibration ($M_{\rm crit}^{\rm exact} = 3.5892055427$)

| $M / M_{\rm crit}$ | $\phi_0$ | $\mu_{\rm chem}$ | $R_{\rm rms}$ | $\omega_B$ | $\omega_Q$ | WKB Tail $\psi(L=10.0)$ | WKB Tail $\psi(L=13.0)$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.98` | `1.84254221` | `-3.53729391` | `0.819603` | `1.067969` | `2.818481` | `1.838e-11` | `4.841e-15` |
| `0.99` | `2.03293513` | `-3.81909980` | `0.774908` | `1.017138` | `3.088813` | `6.150e-12` | `1.186e-15` |
| `1.00` | `2.55284560` | `-4.53637935` | `0.678785` | `3.705679` | `3.802853` | `4.239e-13` | `3.881e-17` |

### 2.2 Grid Spacing, `FWHM >= 6 dx` Margin & Full-FP64 `2x`-VGF VRAM Budget (Arithmetic Check Only)

| Grid $(N^3, L)$ | $\Delta x = 2L/N$ | Est. `FWHM(5x)` | Est. `FWHM(15x)` | Est. FP64 VRAM (`2x`-VGF) | `< 6 GB` Cap |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `96^3, L=10.0` | `0.208333` | `3.69 dx` | `2.62 dx` | `0.38 GB` | SAFE |
| `128^3, L=10.0` | `0.156250` | `4.92 dx` | `3.50 dx` | `0.91 GB` | SAFE |
| **`160^3, L=10.0`** | **`0.125000`** | **`6.15 dx` ($\ge 6$)** | `4.37 dx` | **`1.77 GB`** | **SAFE** |
| `160^3, L=12.5` (matched `dx` to `128^3 L=10`) | `0.156250` | `4.92 dx` | `3.50 dx` | `1.77 GB` | SAFE |
| `192^3, L=12.0` (matched `dx` to `160^3 L=10`) | `0.125000` | `6.15 dx` | `4.37 dx` | `3.06 GB` | SAFE |
| `208^3, L=13.0` (matched `dx` to `160^3 L=10`) | `0.125000` | `6.15 dx` | `4.37 dx` | `3.89 GB` | SAFE |

### 2.3 Exact Zero-Time-Integral AC Envelope Helper (Codex Qualification B2)
We implemented `zero_integral_ramp_envelope(t, t_r, nu)` and `symmetric_zero_integral_pulse(t, t_on, t_plat, t_off, nu)` with $t_r = N_r T_\nu$ ($N_r = 2$, $\nu = 2.2\,\omega_Q = 6.795388$):
$$g_{\rm zero}(u) = \frac{1}{2}(1 - \cos\pi u) + c_{\rm odd}\,\sin^2(\pi u)\sin(2\pi N_r u), \qquad c_{\rm odd} = 0.33953054526271, \quad g_{\rm zero}(u)\in[0.0, 1.0].$$
Adaptive quadrature across all 5 test phases $\phi_0 \in \{0, \pi/4, \pi/2, 3\pi/4, \pi\}$ confirms exact zero DC bias:

| Drive Phase $\phi_0$ [rad] | $|\int_0^{t_r} h\,dt|$ (`g_zero`) | $|\int_0^{t_r + 10 T_\nu} h\,dt|$ (`g_zero`) | Old R4 Uncalibrated Ramp Integral |
| :---: | :---: | :---: | :---: |
| `0.000` | `5.90e-17` | `7.64e-16` | `+0.12545` |
| `0.785` ($\pi/4$) | `1.11e-16` | `8.94e-16` | `+0.03325` |
| `1.571` ($\pi/2$) | `5.55e-17` | `2.81e-14` | `-0.07842` |
| `2.356` ($3\pi/4$) | `1.67e-16` | `4.69e-16` | `-0.14416` |
| `3.142` ($\pi$) | `2.08e-17` | `2.40e-15` | `-0.12545` |

Across the full symmetric finite pulse $[0, 12 T_\nu]$ (`2` on + `8` plateau + `2` off), $\max_{\phi_0} |\int_0^{12 T_\nu} h(t)\,dt| = \mathbf{1.98\times 10^{-14}}$.

---

## 3. Exact $\chi = (\Omega_z/\Omega_K)^2$ Precision Audit (Codex Sec. B.5 Line 1248)

Codex correctly noted that rounding $\Omega_K = 0.883/\sqrt{4.5} = 0.4162501918584810$ to `0.416` in Round 4 gave `(0.883 / 0.416)^2 = 4.5054144323` (`+0.1203%` drift). Round 5 Phase 2 enforces exact unrounded IEEE-754 FP64 storage:

| Label | $\chi_{\rm target}$ | $\Omega_z$ (exact FP64) | $\Omega_K = \Omega_z/\sqrt{\chi}$ (exact FP64) | Recomputed $\chi$ | $|\Delta\chi|$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `chi_4.00_shear_disrupt` | `4.00` | `0.8480000000000000` | `0.4240000000000000` | `4.0000000000000000` | `0.00e+00` |
| `chi_4.25_mid` | `4.25` | `0.8660000000000000` | `0.4200717025629287` | `4.2500000000000000` | `0.00e+00` |
| `chi_4.50_R4_omz_exact` | `4.50` | `0.8830000000000000` | `0.4162501918584810` | `4.4999999999999991` | `8.88e-16` |
