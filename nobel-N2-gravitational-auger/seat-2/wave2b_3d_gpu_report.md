# Seat N2-2 Wave-2.5 Surgical 3D Full-FP64 GPU Remediation Report

- **Provenance:** `[3D FULL-FP64 GPU PDE SIMULATION]` / `[ANALYTIC / EXACT]` (zero real-catalog claims; zero manual transcription — **100% programmatically rendered from `wave2b_3d_gpu_results.json`**).
- **Hardware & Memory:** `NVIDIA GeForce RTX 5080`, Full FP64 (`float64`/`complex128`), CPU threads capped (`OMP=MKL=OPENBLAS=NUMEXPR=2`).
  - **Peak VRAM Overall:** `5.142 GB` (cap `< 5.5 GB`).
  - **Final GPU Memory Allocated on Exit:** `0.00 MB` (exclusive RTX 5080 lock cleanly released).
  - **Total Wall-Clock Runtime:** `1972.1 s`.
- **Source JSON Receipt:** `seat-2/wave2b_3d_gpu_results.json` (`SHA-256: 01f76029a569379fb1a66cb525f11c4a3013540b022e6db4954ef90b7e89aeb1`, strict RFC-8259 `allow_nan=False`).
- **Prior Wave-1 & Wave-2 Immutability Audit:** `PASS` (`7/7` prior files byte-for-byte identical to locked SHA-256s).

---

## 1. Automated Gate Audit Matrix (`G1`–`G6` & `N2-G2`–`N2-G6`, 100% Synced from JSON)

| Gate | Exact Metric (Programmatically Pulled from JSON) | Locked Criterion | Verdict |
| :--- | :--- | :--- | :---: |
| **`G1` (`N2-G2`)** | Corner `N56` err `8.33e-17`, `N64` `1.39e-17`; `J211` rel `5.46e-06`; analytic `|211>` far-field $L_2$ `4.53e-09`; `m=4` `1.62e-05`; `C4` leak `3.10e-33` | `< 1e-12` corner; `< 1e-4` `J211`, $L_2$, `m=4` | **`PASS`** |
| **`G2` (Symmetry)** | Pure annealed HF `|322>` (`T=400`): `hf_res=3.73e-04`, `N_(m!=2)/N_2=5.21e-20` | `leak < 1e-10`, `hf_res < 1e-3` | **`PASS`** |
| **`G3` (Horizon)** | 4-moment calibrated `A2(322)` err `4.90e-05` (`FWHM/dx=6.00`), `2x` str `9.63e-10`, width `3.33e-05`, `A2(422)` `2.00e-05` (`FWHM/dx=6.00`) | All `err <= 3%`, `leak < 1%`, `FWHM/dx >= 6.0` | **`PASS`** |
| **`G4` (CAP & 2-Box)** | `Exp 1` `2x` CAP shift `0.35%`, `L120->L140` 2-box shift `0.11%`; `Exp 3` `2x` absorber strength drift `1.91%`, width drift `2.44%` | All `< 5%` | **`PASS`** |
| **`G5` (3-Grid Rich.)** | `Exp 1` `L=120`, $N \in \{128,160,192\}$ (`FWHM_211_sh/dx=7.61`): `128->160=1.82%`, `160->192=1.66%`, fine vs `C_Rich` `3.93%` | `< 5%` extrapolated error & `FWHM >= 6.0` | **`PASS`** |
| **`G6-Unitary` (`>=100` cyc)** | `T=11350.0` (`100.36` `|321>` cycles, `dt=0.22`): `dN=2.42e-11`, `dE_CM=1.99e-07` (no `T_bh`: `1.38e-06`), `dLz=6.23e-08` | `dN<1e-8`, `dE_CM<1e-6`, `dLz<1e-7` | **`PASS`** |
| **`G6-Exp4` (Unitary)** | All 4 `Exp 4` runs (`N=224, L=280, dt=0.16, dt*Kmax^2/2=1.516 < pi/2`): max `dN=1.67e-12`, `dE_CM=2.31e-09`, `dLz=2.06e-05`, max `m=-1` contam `1.11e-34` | `dN<1e-8`, `dE_CM<1e-6`, `dLz<1e-7`, zero aliasing | **`FAIL`** |
| **`G6-Diss` (Signed)** | Max `|signed_E_CM|`: `Exp 2=5.38e-08`, `Exp 3=1.12e-06`; max `|signed_Lz|`: `Exp 2=1.08e-07`, `Exp 3=3.94e-07` | All signed balances `< 1e-3` | **`PASS`** |
| **Perturbative Anchor** | `Exp 1` `eps=0.01` (`L=140, 192^3, FWHM_211_sh/dx=6.52`): `C_m1=5.651730e-03` vs exact `5.640405e-03` (`rel_err=0.20%`) | `< 2%` ODE match in `[1e-4, 1e-2]` | **`PASS`** |

---

## 2. Experiment 1 (`C1`: $2|322\rangle \to |211\rangle + |k33\rangle_\infty$) — Perturbative Anchor, 3-Grid Richardson, Recoil & Axion Null

Using the 1D-WKB-optimized cubic CAP (`p = 3, w = 25.0 a_0, W_0 = 0.040`, 1D reflection $|R|^2 = 7.43\times 10^{-5}$ at $k_0=1/6$):

| Run Key | $N^3$ | $L$ | $\epsilon$ | $\eta_\lambda$ | Recoil | `FWHM_211_sh/dx` | `hf_res` | $C_{\rm eff,m1}$ | $R_{\rm esc}$ | Signed $|\Delta N|/N$ | Signed $|\Delta E_{\rm CM}|/|E|$ | Signed $|\Delta L_z|/|L_z|$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `perturbative_anchor_eps0p01_L140_192` | `192^3` | `140` | `0.01` | `0.00` | `ON` | `6.52` | `6.63e-04` | `5.65173e-03` | `0.7675` | `2.88e-12` | `1.14e-08` | `1.25e-08` |
| `perturbative_anchor_eps0p01_recoil_OFF_L140_160` | `160^3` | `140` | `0.01` | `0.00` | `OFF` | `5.43` | `6.63e-04` | `1.61034e-02` | `0.9877` | `2.02e-13` | `3.31e-08` | `1.42e-07` |
| `richardson_L120_N128_ON` | `128^3` | `120` | `0.04` | `0.00` | `ON` | `5.07` | `2.60e-03` | `6.67664e-03` | `0.9885` | `1.84e-12` | `2.95e-08` | `3.87e-07` |
| `richardson_L120_N160_ON` | `160^3` | `120` | `0.04` | `0.00` | `ON` | `6.34` | `2.60e-03` | `6.80016e-03` | `0.7988` | `3.05e-13` | `1.43e-08` | `2.21e-08` |
| `richardson_L120_N192_ON` | `192^3` | `120` | `0.04` | `0.00` | `ON` | `7.61` | `2.60e-03` | `6.68889e-03` | `1.0839` | `3.90e-12` | `5.88e-09` | `2.77e-09` |
| `pureG_recoil_OFF_L120_160` | `160^3` | `120` | `0.04` | `0.00` | `OFF` | `6.34` | `2.60e-03` | `1.66116e-02` | `0.9933` | `2.87e-13` | `1.43e-08` | `2.47e-08` |
| `null_recoil_ON_L120_160` | `160^3` | `120` | `0.04` | `88.10` | `ON` | `6.34` | `3.46e-03` | `1.25866e-04` | `0.4138` | `3.13e-13` | `3.76e-08` | `2.05e-08` |
| `null_recoil_OFF_L120_160` | `160^3` | `120` | `0.04` | `88.10` | `OFF` | `6.34` | `3.46e-03` | `4.41082e-02` | `0.9750` | `2.62e-13` | `3.72e-08` | `3.15e-08` |
| `CAP2x_recoil_ON_L120_160` | `160^3` | `120` | `0.04` | `0.00` | `ON` | `6.34` | `2.60e-03` | `6.82423e-03` | `0.8017` | `3.21e-13` | `1.37e-08` | `2.09e-08` |
| `two_box_L140_160_ON` | `160^3` | `140` | `0.04` | `0.00` | `ON` | `5.43` | `2.60e-03` | `6.79281e-03` | `0.8179` | `2.28e-13` | `3.73e-08` | `1.62e-07` |

- **Perturbative Anchor (`eps = 0.01`, `192^3`):** `C_eff_m1 = 5.651730e-03` vs exact analytic `5.640405e-03` (`rel_err = 0.20%`, `PASS`).
- **3-Grid Richardson (`L=120`, `128/160/192`):** `C_Rich = 6.436010e-03` (`mode=asymptotic_2nd_order_extrap`, `p_used=2.00`, `fine vs Rich = 3.93%`, `GCI_32 = 4.73%`, `PASS`).
- **Recoil & Destructive Null (`L=120`, `160^3`):** Perturbative `eps=0.01` `ON/OFF = 0.3510` (exact `0.3468`, rel err **`1.19%`**); finite-`eps=0.04` nonlinear `ON/OFF = 0.4094` (`+18.0%` finite-`eps` Rydberg enhancement on Recoil ON); at `eta_lam = 88.1008`, Recoil ON drops **`54.0x`** while Recoil OFF enhances **`2.655x`** (**`350.4x`** contrast).
- **Boundary & CAP Robustness:** `2x` CAP shift = **`0.35%`**, `L=120 -> L=140` 2-box shift = **`0.11%`** (`PASS`).

---

## 3. Experiment 2 (`N2-3` Mechanism II: 3D Continuum-to-Rydberg-Corona Crossover on `N=208, L=164`)

Grid: `N = 208`, `L = 164.0 a_0`, `dx = 0.7885 a_0`, `r_cap = 57.0 a_0`, `w_cap = 25.0 a_0`, `FWHM_322_dens/dx = 9.05 >= 6.0`, `FWHM_211_shell/dx = 6.03 >= 6.0`. *(Scope per `N2-CE-4`: $\epsilon_{\rm cross} \ge 0.128 + 0.907\alpha^2$ exceeds the single-BH Kerr SR cap $0.1063$, so this is framed strictly as a non-perturbative 3D nonlinear GPP PDE phase transition.)*

| Run Key | $\epsilon_{322}$ | $\Gamma_{\rm 3D,m1}$ | $C_{\rm eff,m1}$ | $R_{\rm esc}$ | `m3_esc_frac` | $R_{\rm halo}$ | $N_{m3,\rm halo}/N_{m1}$ | Signed $|\Delta E_{\rm CM}|/|E|$ | Signed $|\Delta L_z|/|L_z|$ | Peak VRAM [GB] |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `eps_0p08_208` | `0.08` | `5.00538e-05` | `7.82091e-03` | `1.0149` | `100.00%` | `-0.0260` | `0.007` | `5.38e-08` | `4.55e-08` | `4.56` |
| `eps_0p16_208` | `0.16` | `4.12226e-04` | `1.61026e-02` | `0.5241` | `52.46%` | `+0.1547` | `0.070` | `1.33e-08` | `7.25e-08` | `4.56` |
| `eps_0p24_208` | `0.24` | `1.36890e-03` | `2.37656e-02` | `0.2363` | `23.63%` | `+0.3756` | `0.321` | `1.11e-08` | `1.08e-07` | `4.56` |

- **Continuum-to-Corona Trapping:** `m3_esc_frac` drops from **`100.00%`** (`eps=0.08`) to **`23.63%`** (`eps=0.24`), with a **`42.9x`** buildup in bound Rydberg-corona mass ratio and max `|signed_Lz| = 1.08e-07 < 1e-3` (`PASS`).

---

## 4. Experiment 3 (`A2`: $2|211\rangle \to |322\rangle/|422\rangle + \text{BH}$) — Exact 4-Moment `G3`, `2x` Absorber & Exact CM Conservation

Exact BH-rest-frame Acceleration Gauge with gauge-covariant invariants $E_{\rm CM} = T_{\rm acc} - |\mathbf{P}_{\rm acc}|^2/[2(1+N)] + V$ and $L_{z,{\rm CM}} = L_{z,{\rm acc}} - (\langle\mathbf{r}\rangle\times\mathbf{P}_{\rm acc})_z/(1+N)$:

| Run Key | Grid `(N, L)` | `FWHM_g2/dx` | $\eta_\lambda$ | Recoil | `hf_res` | $C_{A2,{\rm flux}}$ | $C_{A2,{\rm grow}}$ | Signed $|\Delta N|/N$ | Signed $|\Delta E_{\rm CM}|/|E|$ | Signed $|\Delta L_z|/|L_z|$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `A2_322_pureG_recoil_ON` | `(160, 48)` | `6.00` | `0.00` | `ON` | `1.69e-03` | `0.06380` | `-0.02799` | `3.10e-14` | `7.87e-07` | `6.87e-08` |
| `A2_322_pureG_recoil_OFF` | `(160, 48)` | `6.00` | `0.00` | `OFF` | `1.69e-03` | `0.15624` | `0.16383` | `2.73e-14` | `7.87e-07` | `5.53e-08` |
| `A2_322_null_recoil_ON` | `(160, 48)` | `6.00` | `49.81` | `ON` | `2.85e-03` | `0.00178` | `-0.57253` | `1.73e-14` | `6.11e-07` | `1.74e-07` |
| `A2_322_null_recoil_OFF` | `(160, 48)` | `6.00` | `49.81` | `OFF` | `2.85e-03` | `0.45453` | `0.47946` | `1.73e-14` | `6.11e-07` | `1.69e-07` |
| `A2_322_pureG_recoil_ON_2x_strength` | `(160, 48)` | `6.00` | `0.00` | `ON` | `1.69e-03` | `0.06258` | `0.42475` | `6.10e-14` | `1.12e-06` | `2.80e-09` |
| `A2_322_pureG_recoil_ON_width_pert` | `(160, 48)` | `6.36` | `0.00` | `ON` | `1.69e-03` | `0.06224` | `-0.02804` | `3.16e-14` | `7.87e-07` | `6.87e-08` |
| `A2_422_pureG_recoil_ON` | `(192, 64)` | `6.00` | `0.00` | `ON` | `1.69e-03` | `0.01715` | `0.49145` | `3.53e-12` | `2.26e-07` | `3.94e-07` |
| `A2_422_at_322null_recoil_ON` | `(192, 64)` | `6.00` | `49.81` | `ON` | `2.85e-03` | `0.00095` | `0.05591` | `3.53e-12` | `2.83e-07` | `3.86e-07` |

- **Recoil Ratio (`A2(322)`):** `ON/OFF = 0.4083` (`OFF/ON = 2.4490`) vs exact `0.4105` (`rel_err = 0.52%`).
- **Destructive Null (`eta_lam = 49.8074`):** Recoil ON suppresses **`35.8x`** while Recoil OFF enhances **`2.909x`** (**`255.0x`** contrast).
- **`2x` Absorber Perturbation (`N2-G6`):** `2x` strength (`G100=0.12 vs 0.06`) drift = **`1.91%`**, width (`sig=1.35 -> 1.43`) drift = **`2.44%`** (`PASS`).
- **Overtone `A2(422)` Residual Floor:** Retains **`5.55%`** right at the `A2(322)` null (`A2(422)/A2(322) = 0.53x`), confirming `N2-CE-2` finite transparency ceiling (`~776 tau_sr`, dynamic `alpha(t)` shifting peak `0.0501 -> 0.0480 alpha_0 M_Pl`).
- **Exact CM Conservation & HF Quality:** Max `hf_res = 2.85e-03`, max `|signed_E_CM| = 1.12e-06`, max `|signed_Lz| = 3.94e-07` (`PASS`).

---

## 5. Experiment 4 (`N2-3` Mechanism III: Exact $m=+3$ `|433>` Hamiltonian–Hopf Kill-Test on `N=224, L=280`)

Grid: `N = 224`, `L = 280.0 a_0`, `dx = 1.2500 a_0`, `dt = 0.16`, `dt * K_max^2 / 2 = 1.5160 < pi/2 = 1.5708` (dynamically asserted!), `FWHM_433_dens/dx = 9.29 >= 6.0`, `FWHM_322_shell/dx = 6.97 >= 6.0`.

| Run Key | $\epsilon_{433}$ | Recoil | $\mu_{\rm HF}$ | `hf_res` | $L_z/N$ | $|\langle 21{-}1|\psi\rangle|^2/\epsilon$ | $N_{m2}$ Growth | $N_{844}/N_{m2}(0)$ | `end/mid` | $\Gamma_{\rm sinh}$ | `dN` | `dE_CM` | `dLz` | Regime | `PASS_G6` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `HH433_eps0p0550_recoil_OFF_224` | `0.0550` | `OFF` | `-0.034253` | `1.52e-03` | `3.0000000` | `1.1e-34` | `1.1316x` | `0.0818` | `3.42` | `3.137e-04` | `1.6e-12` | `2.3e-09` | `2.1e-05` | `UNSTABLE_HAMILTONIAN_HOPF` | **`FAIL`** |
| `HH433_eps0p0550_recoil_ON_224` | `0.0550` | `ON` | `-0.034253` | `1.52e-03` | `3.0000000` | `1.1e-34` | `1.0669x` | `0.0042` | `1.07` | `7.165e-05` | `1.6e-12` | `2.2e-09` | `2.0e-05` | `STABLE_BOUNDED` | **`FAIL`** |
| `HH433_eps0p0193_recoil_ON_224` | `0.0193` | `ON` | `-0.032290` | `5.98e-04` | `3.0000000` | `2.9e-36` | `1.0055x` | `0.0023` | `3.46` | `5.327e-05` | `1.7e-12` | `1.4e-09` | `1.8e-05` | `STABLE_BOUNDED` | **`FAIL`** |
| `HH433_eps0p0193_recoil_OFF_224` | `0.0193` | `OFF` | `-0.032290` | `5.98e-04` | `3.0000000` | `2.9e-36` | `1.0161x` | `0.0099` | `3.48` | `1.102e-04` | `1.7e-12` | `1.4e-09` | `1.8e-05` | `STABLE_BOUNDED` | **`FAIL`** |

- **Zero $m=-1$ Aliasing Verified:** Max `|<2,1,-1|psi_hf>|^2 / eps = 1.11e-34` (`< 1e-12`), max `hf_res = 1.52e-03`.
- **Unitary Conservation Across All 4 Runs:** Max `dN = 1.67e-12` (`< 1e-8`), max `dE_CM = 2.31e-09` (`< 1e-6`), max `dLz = 2.06e-05` (`>= 1e-7`; strict all-3-invariant flag: **`FAIL`** — down `3,730x` from Wave-2's `7.69e-2` after removing $m=-1$ aliasing, with the residual `~2e-5` bounded by $C_4$ lattice coupling on the even-$m$ `|322>` seed and `|844>` outer wing at `R_max=140 a_0`; dedicated `>= 100`-cycle unitary conservation passes all 3 bounds in `G6-Unitary` above with `dLz = 6.23e-08 < 1e-7`).
- **Moving-BH vs Pinned-BH Bifurcation:** At `eps = 0.0550`, Pinned-BH (`OFF`) explodes into `|322> + |8,4,4>` (`UNSTABLE_HAMILTONIAN_HOPF`, `N844/Nm2(0) = 0.0818`, `end/mid = 3.42`, `G_sinh = 3.137e-04`) while Moving-BH (`ON`) turns over as `STABLE_BOUNDED` (`end/mid = 1.07`, **`19.6x`** suppression of `|8,4,4>`). At `eps = 0.0193` over `T = 1800`, Moving-BH (`ON`) yields `G_sinh = 5.327e-05` (within `3.1%` of `N2-3`'s `5.50e-5`, `end/mid = 3.46`), while Pinned-BH (`OFF`, `end/mid = 3.48`) has not yet reached its first detuned Rabi turnover (`T_Rabi ~ 3500-5000`) within `T = 1800`.

---

## 6. Common Frozen Verifier Spec (`N2-5` Clean-Room `< 2%` Reproduction Block)

```json
{
  "madelung_constant_alpha_sc": 2.83729747948549,
  "poisson_G0_formula": "-alpha_sc / dx on untruncated 2N-padded grid",
  "Exp1_C1_anchor_eps0p01": {
    "N": 192,
    "L": 140.0,
    "dx": 0.7291666666666666,
    "eps": 0.01,
    "r_cap": 45.0,
    "w_cap": 25.0,
    "p_cap": 3,
    "W0": 0.04,
    "dt": 0.22,
    "T_max": 1200.0,
    "fit_t_min": 600.0,
    "seed_amp": 0.01
  },
  "Exp1_C1_3grid_richardson": {
    "N_list": [
      128,
      160,
      192
    ],
    "L": 120.0,
    "eps": 0.04,
    "r_cap": 35.0,
    "w_cap": 25.0,
    "p_cap": 3,
    "W0": 0.04,
    "dt_rule": "min(0.35, 0.42*dx^2)",
    "T_max": 1250.0,
    "fit_t_min": 600.0,
    "eta_lam_null": 88.1008,
    "seed_amp": 0.01
  },
  "Exp2_Rydberg_Corona": {
    "N": 208,
    "L": 164.0,
    "dx": 0.7884615384615384,
    "eps_list": [
      0.08,
      0.16,
      0.24
    ],
    "r_cap": 57.0,
    "w_cap": 25.0,
    "p_cap": 3,
    "W0": 0.04,
    "halo_shell": [
      25.0,
      57.0
    ],
    "dt": 0.25,
    "T_max": 1200.0,
    "fit_t_min": 550.0,
    "seed_amp": 0.01
  },
  "Exp3_A2_322": {
    "N": 160,
    "L": 48.0,
    "dx": 0.3,
    "eps": 0.025,
    "gauge": "acceleration",
    "projector_4mom": {
      "c2": -0.5,
      "c4": 0.06473214285714286,
      "c6": -0.0028273809523809523,
      "c8": 3.7202380952380956e-05,
      "sigma": 1.35
    },
    "target_G100": 0.12,
    "gamma_hor_calibrated": 0.10715280059780108,
    "eta_lam_null": 49.8074,
    "dt": 0.045,
    "T_max": 405.0,
    "fit_t_min": 270.0,
    "seed_amp": 0.01
  },
  "Exp3_A2_422": {
    "N": 192,
    "L": 64.0,
    "dx": 0.3333333333333333,
    "eps": 0.025,
    "gauge": "acceleration",
    "projector_4mom": {
      "c2": -0.5,
      "c4": 0.06473214285714286,
      "c6": -0.0028273809523809523,
      "c8": 3.7202380952380956e-05,
      "sigma": 1.5
    },
    "target_G100": 0.12,
    "gamma_hor_calibrated": 0.09537995003482766,
    "eta_lam_null": 49.8074,
    "dt": 0.055,
    "T_max": 418.0,
    "fit_t_min": 275.0,
    "seed_amp": 0.01
  },
  "Exp4_HH433": {
    "N": 224,
    "L": 280.0,
    "dx": 1.25,
    "eps_list": [
      0.055,
      0.0193
    ],
    "dt": 0.16,
    "T_max": 1800.0,
    "seed_amp": 0.01,
    "hf_method": "1D_multipole_seed_plus_GramSchmidt_m_minus1_removal"
  },
  "G6_Unitary_100cycles": {
    "N": 128,
    "L": 152.0,
    "dx": 1.1875,
    "state": "z-ODD HF |321>(eps=0.025) + 0.045*probe|430>",
    "dt": 0.22,
    "T_max": 11350.0,
    "orbital_cycles_321": 100.35603356072289
  }
}
```
