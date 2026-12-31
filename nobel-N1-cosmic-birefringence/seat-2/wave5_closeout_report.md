# Wave 5 Final Surgical Closeout Report — Topic N1 (Seat N1-2, Blue Team Main Lead)
## Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra

- **Seat / Role:** N1-2 (Blue Team Main Lead)
- **Date:** 2026-12-31
- **Audit Target:** Resolution of Codex Round-3 (`gpt-6.3-astra max`, `77/100` Major Revision) Priorities **1** (`Blocker #2` unified optimization policy) and **2** (`Blocker #4` complete two-part Theorem 3.2 repair), plus ACT self-referenced block-covariance disclosure (`Blocker #3`) and raw-array negative-control-verified zero-drift rendering.
- **Dynamic Overall Gate Verdict (Computed Purely from Raw Arrays):** **`PASS`** (`PSD=PASS`, `Noiseless18=PASS`, `Theorem3.2=PASS`, `MC_Integrity=PASS`, `246` Clopper–Pearson intervals checked with max endpoint discrepancy `0.00e+00`).
- **Archive Integrity:** All `14` existing `wave1..wave4` files inside `seat-2/` verified 100% untouched (`all_preserved=True`).
- **Execution Provenance:** `seat-2/wave5_closeout.py` (CPU-only, `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`, runtime `1168.67 s`, strict RFC-8259 JSON `allow_nan=False`).
- **Verified JSON Receipt (`seat-2/wave5_closeout_results.json`):** `SHA-256 = 0ea6930afc75fa19e41a58f8370fc96590de9e082c4b27a78b4af23615c4e778`

---

## 1. Priority 1 (`Blocker #2`) — Unified Production & Certification Optimization Policy (`PASS`)

Wave 4 enabled `multistart=True` (`+4°, -4°`) during noiseless certification while disabling `multistart=False` during Monte Carlo production, where single-start `H3` failed both `5.0°` noiseless recoveries (`0.005305°` nonconverged and `0.000173°` falsely flagged converged due to trusting SciPy `res.success` and a loose `1e-4` KKT fallback). In Wave 5, we eliminate that branch entirely: **`UnifiedBoundedProfileEngine.fit_production(obs_override=...)`** (`policy_id = UNIFIED_ZERO_INIT_LM60_PRECOND_LBFGSB_ACTIVESET_NEWTON_KKT1E-8`) has **no** `multistart` or initialization toggle. Every noiseless certification and every Monte Carlo realization executes the exact same deterministic zero-initialized (`theta_0 = 0`) optimization inside `[-22.0°, +22.0°]`: (i) stagnation-aware bounded damped Levenberg–Marquardt (`<= 60` iterations), followed by (ii) up to two rounds of diagonal-preconditioned bounded `L-BFGS-B` (`ftol=0.0, gtol=1e-12, maxcor=20, maxiter=300`) plus active-set exact central-difference Newton polish on free KKT coordinates. Convergence requires strictly `kkt_grad_scaled < 1.0e-08` with finite parameters (never trusting SciPy `res.success`).

### 1.1 Wave-4 Single-Start Failure vs Wave-5 Unified Production Solver (`H3`, `5.0°`)

| `H3` `5.0°` Sky Variant | Wave-4 Single-Start $\hat{\beta}$ (`|err|`, KKT, Flag) | Wave-5 KKT Gate Rejects W4 Point? | Wave-5 Unified $\hat{\beta}$ (`|err|`, KKT, Flag) |
| :--- | :---: | :---: | :---: |
| `zero_dust_EB` | `5.005304962°` (`5.305e-03°`, `kkt=2.76e-03`, `conv=False`) | `True` | `5.000000000027°` (`2.72e-11°`, `kkt=1.72e-13`, `conv=True`) |
| `physical_PSD_dust_EB` | `5.000173049°` (`1.730e-04°`, `kkt=7.85e-05`, `conv=True`) | `True` | `5.000000000029°` (`2.89e-11°`, `kkt=1.78e-13`, `conv=True`) |

### 1.2 Full `18/18` Noiseless Injection-Recovery Certification Under Exact Production Solvers (`max |err| = 2.890e-11 deg`)

| Estimator | Sky Variant | $\beta_{\rm inj}$ [deg] | $\hat{\beta}$ [deg] | $|\hat{\beta}-\beta_{\rm inj}|$ [deg] | Max $|\hat{\alpha}-\alpha_{\rm inj}|$ [deg] | KKT Scaled Grad | Converged / Branch Flip |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| HiLLiPoP prior-free `H1` | zero dust EB | `0.3` | `0.300000000000` | `3.58e-14` | `3.18e-14` | `1.69e-13` | `True / False` |
| HiLLiPoP prior-free `H1` | physical PSD dust EB | `0.3` | `0.300000000000` | `3.58e-14` | `3.18e-14` | `1.69e-13` | `True / False` |
| HiLLiPoP prior-free `H1` | zero dust EB | `5.0` | `5.000000000000` | `1.60e-14` | `1.64e-14` | `4.06e-15` | `True / False` |
| HiLLiPoP prior-free `H1` | physical PSD dust EB | `5.0` | `5.000000000000` | `1.60e-14` | `1.64e-14` | `4.06e-15` | `True / False` |
| HiLLiPoP prior-free `H2` | zero dust EB | `0.3` | `0.300000000000` | `6.11e-16` | `6.66e-16` | `1.05e-15` | `True / False` |
| HiLLiPoP prior-free `H2` | physical PSD dust EB | `0.3` | `0.300000000000` | `1.61e-15` | `1.61e-15` | `1.04e-15` | `True / False` |
| HiLLiPoP prior-free `H2` | zero dust EB | `5.0` | `5.000000000000` | `1.33e-13` | `1.35e-13` | `9.60e-15` | `True / False` |
| HiLLiPoP prior-free `H2` | physical PSD dust EB | `5.0` | `5.000000000000` | `1.37e-13` | `1.38e-13` | `9.13e-15` | `True / False` |
| HiLLiPoP prior-free `H3` | zero dust EB | `0.3` | `0.300000000000` | `5.00e-16` | `5.55e-16` | `6.52e-16` | `True / False` |
| HiLLiPoP prior-free `H3` | physical PSD dust EB | `0.3` | `0.300000000000` | `1.50e-15` | `1.51e-15` | `6.52e-16` | `True / False` |
| HiLLiPoP prior-free `H3` | zero dust EB | `5.0` | `5.000000000027` | `2.72e-11` | `2.74e-11` | `1.72e-13` | `True / False` |
| HiLLiPoP prior-free `H3` | physical PSD dust EB | `5.0` | `5.000000000029` | `2.89e-11` | `2.91e-11` | `1.78e-13` | `True / False` |
| LoLLiPoP `[2, 30]` | noiseless CMB | `0.3` | `0.300000000000` | `0.00e+00` | — | `0.00e+00` | `True / False` |
| LoLLiPoP `[2, 30]` | noiseless CMB | `5.0` | `5.000000000000` | `0.00e+00` | — | `0.00e+00` | `True / False` |
| `act_eb_795` | noiseless CMB | `0.3` | `0.300000000000` | `5.55e-17` | — | `1.21e-15` | `True / False` |
| `act_eb_795` | noiseless CMB | `5.0` | `5.000000000000` | `0.00e+00` | — | `0.00e+00` | `True / False` |
| `act_joint_1590` | noiseless CMB | `0.3` | `0.300000000000` | `5.55e-17` | — | `1.42e-15` | `True / False` |
| `act_joint_1590` | noiseless CMB | `5.0` | `5.000000000000` | `0.00e+00` | — | `0.00e+00` | `True / False` |

---

## 2. Priority 2 (`Blocker #4`) — Complete Two-Part Repair of Theorem 3.2 (`PASS`)

- **Part A (Exact First-Order Local Estimability): Let F: U -> R^m be a C^1 map (either the full multi-frequency generative map Phi(theta, eta) or, equivalently at any interior physical PSD foreground point where ker A(alpha) = im U(alpha), the stacked profiled residual map v(theta; y_0)) with Jacobian J(theta_0) = DF(theta_0) and positive-definite residual covariance M(theta_0) > 0 (so ker F_obs(theta_0) = ker J(theta_0)). A linear functional c^T theta is first-order locally estimable at theta_0 — meaning c^T w = 0 for every tangent vector w in ker J(theta_0) — IF AND ONLY IF c in row(J(theta_0)) = row(F_obs(theta_0)).**
- **Part B (Sufficient Conditions for Nonlinear Local Identifiability via the Constant-Rank Theorem): (B.1) If rank J(theta) == r is CONSTANT on an open neighborhood U of theta_0 AND c in row(J(theta)) holds IDENTICALLY for every theta in U, then by the Constant-Rank Theorem there exists an open neighborhood W subset U of theta_0 such that F(theta_1) = F(theta_2) implies c^T theta_1 = c^T theta_2 for all theta_1, theta_2 in W; hence c^T theta is nonlinearly locally identifiable on W. (B.2 Full-Column-Rank Corollary / Immersion Theorem) In particular, if J(theta_0) has FULL COLUMN RANK (rank J(theta_0) = p), then lower semicontinuity of rank ensures rank J(theta) == p and row(J(theta)) == R^p on an open neighborhood U of theta_0, so ALL coordinates and linear functionals are nonlinearly locally identifiable on a neighborhood W of theta_0.**
- **Proof Sketch of Part B.1 (Constant-Rank Theorem):** Since $\operatorname{rank} J(\theta) \equiv r$ on $U$, the Constant-Rank Theorem provides $C^1$ diffeomorphisms $\phi: W \to (-\varepsilon, \varepsilon)^p$ and $\psi: V \to \tilde{V}$ such that $(\psi \circ F \circ \phi^{-1})(u_1,\dots,u_p) = (u_1,\dots,u_r,0,\dots,0)$. If $\theta_1, \theta_2 \in W$ satisfy $F(\theta_1) = F(\theta_2)$, then $\phi(\theta_1)$ and $\phi(\theta_2)$ share identical first $r$ coordinates; the straight coordinate segment $u(t) = (1-t)\phi(\theta_1) + t\phi(\theta_2) \subset (-\varepsilon,\varepsilon)^p$ defines a $C^1$ fiber curve $\gamma(t) = \phi^{-1}(u(t)) \subset W$ with $F(\gamma(t)) \equiv F(\theta_1)$, hence $\gamma'(t) \in \ker J(\gamma(t))$ for all $t \in [0,1]$. Because $c \in \operatorname{row}(J(\theta)) = (\ker J(\theta))^\perp$ identically on $U \supset W$, $\frac{d}{dt}(c^\top \gamma(t)) = c^\top \gamma'(t) \equiv 0$, so $c^\top \theta_2 - c^\top \theta_1 = \int_0^1 c^\top \gamma'(t)\,dt = 0$. $\square$
- **Why Pointwise Row-Space Fails When $\operatorname{rank} J(\theta_0) < p$:** When rank J(theta_0) < p, pointwise c in row(J(theta_0)) guarantees ONLY first-order estimability (Part A: c^T gamma'(0) = 0), NOT nonlinear local identifiability: (i) in Codex's 4-channel H1 counterexample, rank J(theta) == 4/5 is constant along the exact zero-chi^2 curve while the 1D kernel rotates smoothly away from e_beta^perp for all a != 0 (beta'(0) = 0, beta''(0) = -4 tan 20 deg != 0), violating 'c in row(J(theta)) identically on U'; and (ii) at a singular rank-drop point such as G(x,y) = (x - y^2, (x - y^2) y), rank DG fails to remain constant on U and x = y^2 varies at second order.
- **Relative-Angle Criterion:** For relative instrumental angles (alpha_j - alpha_i), symmetric foregrounds preserve first-order local estimability whenever the cross-pair graph is connected, cos^2(2(alpha_j - alpha_i))(EE + BB)^2 is non-degenerate on a spanning tree, and no antisymmetric multi-component foreground mode aligns with the relative-angle Jacobian across (i, j, b); nonlinear local identifiability follows on a neighborhood W under Part B.1 (constant rank + neighborhood row-space inclusion) or Part B.2 (full column rank).
- **Logical Wording Repair (3-Bin Achromatic Example):** Retracts Wave 4's inverted phrase '1 in span(F) is not necessary for beta non-identifiability'. Exact logical statement: under unrestricted per-bin foreground EB, 1 in span(F) implies beta non-identifiability; under restricted low-rank multipole templates (K << N_bin), the 3-bin achromatic full-rank (6/6) example proves that 1 in span(F) is INSUFFICIENT for beta non-identifiability (equivalently, 1 not in span(F) is not necessary for beta identifiability).

### 2.1 Numerical Verification of Codex's Exact 4-Channel Prior-Free `H1` Nonlinear Counterexample

Setup: 4 identical frequency channels, 6 cross-pairs, 1 multipole bin, prior-free `H1`, $S_{\rm CMB} = \operatorname{diag}(2, 1)$, $S_{\rm fg}(0) = \operatorname{diag}(1, 1 + \cos 20^\circ)$, $\alpha_i = 0, \beta_0 = 5^\circ$. Along the smooth curve $\alpha_i = a$, $\beta(a) = \frac{1}{4}\arcsin[\sin 20^\circ \cos(4a)]$ with $S_{\rm fg}(a) = R(a)^\top Y R(a) - R(\beta(a)) S_{\rm CMB} R(\beta(a))^\top$, $\beta'(0) = 0.0$ while $\beta''(0) = -4\tan 20^\circ = -1.455881\,\mathrm{rad}^{-1} \neq 0$. Notice that $\operatorname{rank} J = 4/5$ everywhere along the curve, $e_\beta \in \operatorname{row}(J)$ holds **only** at $a = 0$ (analytic `0`, Fisher `eigh` proj. res. `4.313e-16`, direct Jacobian SVD proj. res. `3.105e-15`), and fails at every $a \neq 0$ (`proj_res = |\beta'(a)|/\sqrt{4+\beta'(a)^2} > 0`):

| Common $\alpha = a$ [deg] | $\beta(a)$ [deg] | $S_{\rm fg}(a)$ Diagonal (`EE`, `BB`) | Off-Diag $|S_{\rm fg, EB}|$ | Profile $\chi^2$ | `rank J` | $e_\beta$ Proj. Res. (SVD / Analytic) | Inside $\mathcal{D}_{\rm fund}$? |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.000°` | `5.000000000°` | `(1.000000, 1.939693)` | `0.00e+00` | `9.24e-33` | `4/5` | `3.105e-15` / `0.000e+00` | `True` |
| `0.001°` | `4.999999987°` | `(1.000012, 1.939681)` | `2.78e-17` | `9.24e-33` | `4/5` | `1.270e-05` / `1.270e-05` | `True` |
| `0.100°` | `4.999872951°` | `(1.001192, 1.938500)` | `0.00e+00` | `9.24e-33` | `4/5` | `1.270e-03` / `1.270e-03` | `True` |
| `1.000°` | `4.987302248°` | `(1.011778, 1.927915)` | `2.78e-17` | `9.24e-33` | `4/5` | `1.269e-02` / `1.269e-02` | `True` |
| `2.000°` | `4.949295236°` | `(1.023198, 1.916495)` | `5.55e-17` | `0.00e+00` | `4/5` | `2.529e-02` / `2.529e-02` | `True` |

### 2.2 Complementary Regularity Checks (Rank-Drop Map, 3-Bin Achromatic Example, & Real HiLLiPoP Part B.2 Full Column Rank)

- **Singular Rank-Drop Toy Map (`G(x, y) = (x - y^2, (x - y^2) * y)`):** `rank DG(0,0) = 1` (with $e_1 \in \operatorname{row}(DG(0,0))$), `rank DG(0.1,0.1) = 2`, yet $\max \|G(y^2, y)\| = 0.00e+00$, confirming that constant rank on $U$ is also required in Part B.1.
- **Codex 3-Bin Achromatic Example (`F = 1`, $C=(1,2,1), G=(1,1,2), t=(1,1,1)$):** $\det[2(C+G), 2C, t] = -4.0 \neq 0$, Fisher rank = **`6/6`** ($\lambda_{\min} = 0.958204$). By Part B.2 (Immersion Theorem), all 6 parameters are nonlinearly locally identifiable despite $\mathbf{1} \in \operatorname{span}(\mathbf{F})$, proving **$\mathbf{1} \in \operatorname{span}(\mathbf{F})$ is insufficient for $\beta$ non-identifiability** under restricted multipole templates.
- **Real Prior-Free HiLLiPoP Full Column Rank (Part B.2 Immersion Theorem Applies):** `H1` rank `7/7` ($\lambda_{\min}=8.874e+02$, $\kappa=2.93e+03$), `H2` rank `8/8` ($\lambda_{\min}=1.038e+02$, $\kappa=2.51e+04$), `H3` rank `11/11` ($\lambda_{\min}=6.409e+01$, $\kappa=4.06e+04$).

---

## 3. Unified Conditional Parametric Coverage Recalibration (`13,000` Nonlinear Fits; `PASS`)

**Scope Statement (`Blocker #3`):** Every Monte Carlo ensemble below measures **conditional parametric coverage under a frozen estimated covariance model** (bandpower covariance $\widehat{\mathbf{\Sigma}}$, HiLLiPoP $c_{\rm mc}$, and ACT $p_{\rm eff}$ fixed). All `16` HiLLiPoP ensembles (`8,000` fits) and `10` ACT ensembles (`5,000` fits) were executed with the **exact same unified production solvers** certified in §1.2, using identical Wave-4 RNG seeds for exact draw-by-draw comparison, exact Clopper–Pearson 95% CIs (`scipy.stats.beta.ppf`), and verified non-overlapping integer accounting.

### 3.1 Physical PSD Sky Audit (`48/48` Bins; `PASS`)

| Model & Truth | Non-PSD `3-freq 6×6` | Non-PSD `6-map 12×12` | Min Eig `C_sky` (`6×6`, 48 bins) | Min Eig `C_sky` (`12×12`, 48 bins) |
| :--- | :---: | :---: | :---: | :---: |
| `H1` (`beta_0.00deg`) | `0/48` | `0/48` | `-3.084e-14` | `-1.039e-13` |
| `H1` (`beta_0.28deg`) | `0/48` | `0/48` | `-1.580e-14` | `-4.714e-14` |
| `H2` (`beta_0.00deg`) | `0/48` | `0/48` | `-2.155e-14` | `-4.044e-14` |
| `H2` (`beta_0.28deg`) | `0/48` | `0/48` | `-2.530e-14` | `-4.433e-14` |
| `H3` (`beta_0.00deg`) | `0/48` | `0/48` | `+8.590e-06` | `-5.942e-14` |
| `H3` (`beta_0.28deg`) | `0/48` | `0/48` | `+8.590e-06` | `-4.721e-14` |

### 3.2 Planck PR4 HiLLiPoP v4.2 Unified Production Coverage (`16 × 500 = 8,000` Fits)

| Configuration (`N_MC=500`) | $\beta_{\rm true}$ | `nonConv / bndHit / nonPD` (`ovlp`, `elig`) | Bias [deg] | Naive $\mathbf{F}_{\rm obs}^{-1}$ 95% (`k/500`) | Godambe Rand Cond-PD 68% / 95% (`k/n_pd`, CP 95%) | Godambe Rand Uncond Strict 68% / 95% (`k/500`, CP 95%) | Pull `std` (`MAD`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `prior_H1_wellspec` | `0.00°` | `0 / 0 / 0` (`0`, `500`) | `+0.0030` | `94.0%` (`470/500`) | `71.2%` / `96.0%` (`480/500`, `[93.89, 97.54]%`) | `71.2%` / `96.0%` (`480/500`, `[93.89, 97.54]%`) | `0.941` (`0.943`) |
| `prior_H1_wellspec` | `0.28°` | `0 / 0 / 0` (`0`, `500`) | `+0.0053` | `90.0%` (`450/500`) | `68.2%` / `95.4%` (`477/500`, `[93.18, 97.06]%`) | `68.2%` / `95.4%` (`477/500`, `[93.18, 97.06]%`) | `1.001` (`0.988`) |
| `prior_H2_wellspec` | `0.00°` | `0 / 0 / 0` (`0`, `500`) | `-0.0112` | `92.0%` (`460/500`) | `68.4%` / `94.8%` (`474/500`, `[92.47, 96.58]%`) | `68.4%` / `94.8%` (`474/500`, `[92.47, 96.58]%`) | `0.994` (`0.975`) |
| `prior_H2_wellspec` | `0.28°` | `0 / 0 / 0` (`0`, `500`) | `+0.0075` | `87.6%` (`438/500`) | `66.6%` / `93.4%` (`467/500`, `[90.86, 95.41]%`) | `66.6%` / `93.4%` (`467/500`, `[90.86, 95.41]%`) | `1.052` (`1.019`) |
| `prior_H3_wellspec` | `0.00°` | `0 / 0 / 0` (`0`, `500`) | `+0.0179` | `90.0%` (`450/500`) | `72.6%` / `94.2%` (`471/500`, `[91.78, 96.08]%`) | `72.6%` / `94.2%` (`471/500`, `[91.78, 96.08]%`) | `0.992` (`0.875`) |
| `prior_H3_wellspec` | `0.28°` | `0 / 0 / 0` (`0`, `500`) | `-0.0179` | `90.0%` (`450/500`) | `64.6%` / `95.0%` (`475/500`, `[92.71, 96.74]%`) | `64.6%` / `95.0%` (`475/500`, `[92.71, 96.74]%`) | `1.025` (`1.061`) |
| `prior_H1_misspec_with_PSD_H2_dustEB` | `0.00°` | `0 / 0 / 0` (`0`, `500`) | `-0.1055` | `87.8%` (`439/500`) | `61.6%` / `91.8%` (`459/500`, `[89.04, 94.05]%`) | `61.6%` / `91.8%` (`459/500`, `[89.04, 94.05]%`) | `0.999` (`1.017`) |
| `prior_H1_misspec_with_PSD_H2_dustEB` | `0.28°` | `0 / 0 / 0` (`0`, `500`) | `-0.1075` | `87.8%` (`439/500`) | `63.0%` / `92.4%` (`462/500`, `[89.72, 94.57]%`) | `63.0%` / `92.4%` (`462/500`, `[89.72, 94.57]%`) | `1.004` (`0.925`) |
| `prior_H2_fixed_alpha_ensemble` | `0.00°` | `0 / 0 / 0` (`0`, `500`) | `+0.2620` | `89.2%` (`446/500`) | `31.0%` / `96.2%` (`481/500`, `[94.13, 97.70]%`) | `31.0%` / `96.2%` (`481/500`, `[94.13, 97.70]%`) | `0.443` (`0.416`) |
| `prior_H2_fixed_alpha_ensemble` | `0.28°` | `0 / 0 / 0` (`0`, `500`) | `+0.2670` | `90.2%` (`451/500`) | `27.8%` / `96.0%` (`480/500`, `[93.89, 97.54]%`) | `27.8%` / `96.0%` (`480/500`, `[93.89, 97.54]%`) | `0.382` (`0.378`) |
| `prior_free_H1_wellspec` | `0.00°` | `0 / 0 / 0` (`0`, `500`) | `+0.0478` | `51.8%` (`259/500`) | `72.0%` / `95.2%` (`476/500`, `[92.94, 96.90]%`) | `72.0%` / `95.2%` (`476/500`, `[92.94, 96.90]%`) | `0.983` (`0.934`) |
| `prior_free_H1_wellspec` | `0.28°` | `0 / 0 / 0` (`0`, `500`) | `+0.0194` | `49.2%` (`246/500`) | `71.6%` / `95.8%` (`479/500`, `[93.65, 97.38]%`) | `71.6%` / `95.8%` (`479/500`, `[93.65, 97.38]%`) | `0.966` (`0.969`) |
| `prior_free_H2_wellspec` | `0.00°` | `0 / 6 / 28` (`3`, `469`) | `+0.3759` | `12.0%` (`60/500`) | `66.1%` / `87.6%` (`411/469`, `[84.31, 90.47]%`) | `62.0%` / `82.2%` (`411/500`, `[78.56, 85.45]%`) | `1.389` (`0.979`) |
| `prior_free_H2_wellspec` | `0.28°` | `0 / 9 / 23` (`1`, `469`) | `-0.1324` | `11.6%` (`58/500`) | `66.7%` / `84.6%` (`397/469`, `[81.06, 87.79]%`) | `62.6%` / `79.4%` (`397/500`, `[75.59, 82.86]%`) | `1.383` (`0.936`) |
| `prior_free_H3_wellspec` | `0.00°` | `0 / 7 / 26` (`0`, `467`) | `+0.6179` | `9.6%` (`48/500`) | `61.5%` / `86.7%` (`405/467`, `[83.31, 89.67]%`) | `57.4%` / `81.0%` (`405/500`, `[77.28, 84.35]%`) | `1.344` (`1.043`) |
| `prior_free_H3_wellspec` | `0.28°` | `0 / 6 / 31` (`1`, `464`) | `-0.0873` | `9.6%` (`48/500`) | `64.9%` / `86.2%` (`400/464`, `[82.73, 89.21]%`) | `60.2%` / `80.0%` (`400/500`, `[76.22, 83.42]%`) | `1.343` (`0.914`) |

### 3.3 Wave-4 vs Wave-5 Recalibration Delta (Weak-Identification `prior_free_H2` & `prior_free_H3`)

| Configuration & Truth | W4 → W5 `nonConv` | W4 → W5 `bndHit` | W4 → W5 `nonPD` | W4 → W5 Eligible PD Interior | W4 → W5 Godambe Cond-PD 95% | W4 → W5 Godambe Uncond 95% |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `prior_H2_wellspec` (`beta_0.00deg`) | `0 → 0` | `0 → 0` | `0 → 0` | `500 → 500` | `94.8% → 94.8%` | `94.8% → 94.8%` |
| `prior_H2_wellspec` (`beta_0.28deg`) | `0 → 0` | `0 → 0` | `0 → 0` | `500 → 500` | `93.4% → 93.4%` | `93.4% → 93.4%` |
| `prior_H3_wellspec` (`beta_0.00deg`) | `0 → 0` | `0 → 0` | `0 → 0` | `500 → 500` | `94.2% → 94.2%` | `94.2% → 94.2%` |
| `prior_H3_wellspec` (`beta_0.28deg`) | `0 → 0` | `0 → 0` | `0 → 0` | `500 → 500` | `95.0% → 95.0%` | `95.0% → 95.0%` |
| `prior_free_H2_wellspec` (`beta_0.00deg`) | `0 → 0` | `6 → 6` | `28 → 28` | `469 → 469` | `87.6% → 87.6%` | `82.2% → 82.2%` |
| `prior_free_H2_wellspec` (`beta_0.28deg`) | `0 → 0` | `9 → 9` | `23 → 23` | `469 → 469` | `84.6% → 84.6%` | `79.4% → 79.4%` |
| `prior_free_H3_wellspec` (`beta_0.00deg`) | `39 → 0` | `6 → 7` | `26 → 26` | `435 → 467` | `87.6% → 86.7%` | `76.2% → 81.0%` |
| `prior_free_H3_wellspec` (`beta_0.28deg`) | `50 → 0` | `5 → 6` | `31 → 31` | `424 → 464` | `88.9% → 86.2%` | `75.4% → 80.0%` |

### 3.4 Fixed-Calibration vs Random-Calibration Sandwich Contrast (`prior_H2_fixed_alpha_ensemble`)

| Fixed-$\alpha$ `H2` Truth & Sandwich | Bias [deg] | Emp. $\sigma$ vs Med. $\hat{\sigma}$ [deg] | 68% Coverage (`k/500`, CP 95%) | 95% Coverage (`k/500`, CP 95%) | Pull `std` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `beta_0.00deg` — Random-cal sandwich | `+0.2620` | `0.0971` vs `0.2189` | `31.0%` (`155/500`, `[26.97, 35.26]%`) | `96.2%` (`481/500`, `[94.13, 97.70]%`) | `0.4430` |
| `beta_0.00deg` — Fixed-cal sandwich | `+0.2620` | `0.0971` vs `0.0906` | `5.0%` (`25/500`, `[3.26, 7.29]%`) | `16.2%` (`81/500`, `[13.08, 19.73]%`) | `1.0743` |
| `beta_0.28deg` — Random-cal sandwich | `+0.2670` | `0.0837` vs `0.2191` | `27.8%` (`139/500`, `[23.91, 31.95]%`) | `96.0%` (`480/500`, `[93.89, 97.54]%`) | `0.3816` |
| `beta_0.28deg` — Fixed-cal sandwich | `+0.2670` | `0.0837` vs `0.0905` | `1.0%` (`5/500`, `[0.33, 2.32]%`) | `14.0%` (`70/500`, `[11.08, 17.35]%`) | `0.9267` |

### 3.5 ACT DR6.02 Unified Conditional Coverage (`5,000` Fits) & Explicit Self-Referenced Block-Covariance Disclosure

**Explicit ACT Self-Referenced Qualification (`Blocker #3`):** The ACT self-referenced [1000.5, 3500.5] experiment models 30 independent 55x55 per-bin covariance blocks with fixed instrumental angle offsets (no calibration-prior resampling). In the corresponding full 1650x1650 SACC covariance matrix, the maximum omitted inter-bin correlation magnitude is 0.04720. (99th percentile omitted inter-bin `|corr| = 0.00185`, median `= 0.00000`.)

| ACT DR6 Estimator (`N_MC=500`) | $\beta_{\rm true}$ | `nonConv / bndHit / nonPD` | Bias [deg] | Emp. vs Med. $\sigma$ [deg] | 68% Cov (`k/500`, CP 95%) | 95% Cov (`k/500`, CP 95%) | Pull `std` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| ACT EB+BE `n=795` ($\rho_{\rm cross}=$0.0) | `0.00°` | `0 / 0 / 0` | `-0.0008` | `0.0678` vs `0.0727` | `72.2%` (`361/500`, `[68.05, 76.09]%`) | `96.2%` (`481/500`, `[94.13, 97.70]%`) | `0.932` |
| ACT EB+BE `n=795` ($\rho_{\rm cross}=$0.0) | `0.28°` | `0 / 0 / 0` | `-0.0012` | `0.0742` vs `0.0727` | `67.2%` (`336/500`, `[62.89, 71.30]%`) | `95.4%` (`477/500`, `[93.18, 97.06]%`) | `1.020` |
| ACT EB+BE `n=795` ($\rho_{\rm cross}=$0.7) | `0.00°` | `0 / 0 / 0` | `+0.0032` | `0.0906` vs `0.0935` | `70.2%` (`351/500`, `[65.98, 74.18]%`) | `95.4%` (`477/500`, `[93.18, 97.06]%`) | `0.968` |
| ACT EB+BE `n=795` ($\rho_{\rm cross}=$0.7) | `0.28°` | `0 / 0 / 0` | `+0.0054` | `0.0940` vs `0.0935` | `68.6%` (`343/500`, `[64.33, 72.65]%`) | `95.6%` (`478/500`, `[93.41, 97.22]%`) | `1.004` |
| ACT Joint Headline `n=1590` ($\rho_{\rm cross}=$0.0) | `0.00°` | `0 / 0 / 0` | `+0.0004` | `0.0724` vs `0.0724` | `67.8%` (`339/500`, `[63.51, 71.88]%`) | `95.2%` (`476/500`, `[92.94, 96.90]%`) | `1.000` |
| ACT Joint Headline `n=1590` ($\rho_{\rm cross}=$0.0) | `0.28°` | `0 / 0 / 0` | `-0.0001` | `0.0703` vs `0.0724` | `70.6%` (`353/500`, `[66.39, 74.56]%`) | `95.2%` (`476/500`, `[92.94, 96.90]%`) | `0.971` |
| ACT Joint Headline `n=1590` ($\rho_{\rm cross}=$0.7) | `0.00°` | `0 / 0 / 0` | `-0.0024` | `0.0931` vs `0.0933` | `67.8%` (`339/500`, `[63.51, 71.88]%`) | `94.4%` (`472/500`, `[92.01, 96.25]%`) | `0.998` |
| ACT Joint Headline `n=1590` ($\rho_{\rm cross}=$0.7) | `0.28°` | `0 / 0 / 0` | `+0.0020` | `0.0912` vs `0.0933` | `71.8%` (`359/500`, `[67.63, 75.71]%`) | `94.4%` (`472/500`, `[92.01, 96.25]%`) | `0.977` |
| ACT Self-Ref `[1000.5, 3500.5]` (`30×55×55` blocks, fixed $\alpha$) | `0.00°` | `0 / 0 / 0` | `+0.0015` | `0.0352` vs `0.0367` | `68.4%` (`342/500`, `[64.12, 72.46]%`) | `96.8%` (`484/500`, `[94.86, 98.16]%`) | `0.960` |
| ACT Self-Ref `[1000.5, 3500.5]` (`30×55×55` blocks, fixed $\alpha$) | `0.28°` | `0 / 0 / 0` | `-0.0000` | `0.0358` vs `0.0367` | `66.4%` (`332/500`, `[62.07, 70.53]%`) | `97.2%` (`486/500`, `[95.35, 98.46]%`) | `0.974` |

### 3.6 ACT Calibration Conventions & LoLLiPoP Controlled Wishart Diagnostic (Exact Percival Eq. 18 Included)

- **ACT Joint `n=1590`:** $p_{\rm eff}$ (`[1000.5, 3000.5]`): $\hat{\beta}(\rho=0) = 0.210117^\circ \pm 0.072424^\circ$, $\Delta\mathrm{BIC}=0$ crossing `0.138740`, $B_{10}(0.30^\circ, 0.50) = 3.814646$; Raw ($p_{\rm eff}\equiv 1$): `0.211953° ± 0.072664°`, crossing `0.152593`, $B_{10} = 3.966539$.
- **LoLLiPoP Controlled Wishart Diagnostic:** `[2, 300]` Wishart pivot $T = 2.847058$ (`df=101`, $p=0.005346$); `[2, 30]` diagnostic-only finite-angle raw `-2.455822° ± 1.839878°`, HDS `± 1.984280°`, exact Percival (2014) Eq. 18 (with denominator) `± 1.979275°`; `1000-MC` pivot coverage `68% = 68.0%`, `95% = 94.2%`.

---

## 4. Priority 3 — Automated In-Memory Raw-Array Negative Controls (Zero-Drift & Anti-False-Positive Audit)

All `6` adversarial in-memory mutations were applied to deep copies of the raw JSON dictionary (leaving disk files untouched) and passed through BOTH `evaluate_wave5_verdicts()` AND `render_wave5_report()`: **`6/6`** flipped both the programmatic verdict AND the rendered Markdown report from `PASS` to `FAIL`:

| Negative Control ID | Raw-Array Mutation Injected | Mutated Verdict | Rendered Markdown Flipped to `FAIL`? | Triggered Reason |
| :--- | :--- | :---: | :---: | :--- |
| `NC1_h3_noiseless_error_0p5deg` | Set H3 5 deg physical-PSD beta_rec=5.5, abs_err=0.5 deg | `FAIL` | `True` | `Recovery gate failed at hillipop_H3_beta_5.0deg_physical_PSD_dust_EB: recomp_err=5.000e-01, stored_err=5.000e-01, conv=True, kkt=1.781e-13` |
| `NC2_h3_sneaky_40deg_stale_err` | Set H3 5 deg physical-PSD beta_rec=40.0 deg while keeping stored abs_err unchanged | `FAIL` | `True` | `Recovery gate failed at hillipop_H3_beta_5.0deg_physical_PSD_dust_EB: recomp_err=3.500e+01, stored_err=2.890e-11, conv=True, kkt=1.781e-13` |
| `NC3_act_400_nonconv_476_covered` | Set ACT n=1590 (rho=0, b=0) num_non_converged=400 while keeping k_cov95=476/500 | `FAIL` | `True` | `Impossible count invariant violated at act/act_joint_1590_headline_murphy/murphy_rho_cross_0.0/beta_0.00deg: k68=339, k95=476, n_val=500, n_denom=500, max_possible=100` |
| `NC4_thm32_counterexample_broken_chi2` | Set Codex 4ch H1 counterexample profile_chi2=1.5 at a=1.0 deg | `FAIL` | `True` | `Theorem 3.2 4ch H1 CE failed at a=1.0: chi2=1.500e+00, rk=4` |
| `NC5_cp_endpoint_plus_0p001` | Perturb ACT n=1590 95% Clopper-Pearson upper endpoint by +0.001 | `FAIL` | `True` | `Clopper-Pearson endpoint mismatch at act/act_joint_1590_headline_murphy/murphy_rho_cross_0.0/beta_0.00deg: err=1.000e-03` |
| `NC6_k95_below_k68_self_consistent_cp` | Set ACT k_cov95 = k_cov68 - 10 with recomputed self-consistent CP interval | `FAIL` | `True` | `Impossible count invariant violated at act/act_joint_1590_headline_murphy/murphy_rho_cross_0.0/beta_0.00deg: k68=339, k95=329, n_val=500, n_denom=500, max_possible=500` |

---

## 5. Prediction → Evidence → Judgment Update → Next Action

- **Prediction:** Replacing Wave 4's split `multistart` policy with a single deterministic zero-initialized solver (`LM60 + preconditioned L-BFGS-B + active-set exact FD Newton`, strict `kkt_grad_scaled < 1e-8`) will certify all `18/18` noiseless injections `< 1e-8 deg`, eliminate Wave 4's artificial `39/500` and `50/500` `prior_free_H3` non-convergences, and never falsely flag convergence; splitting Theorem 3.2 into exact first-order estimability (Part A) and Constant-Rank neighborhood sufficiency (Part B) will resolve Codex's exact 4-channel H1 counterexample cleanly.
- **Evidence:** Verified in `wave5_closeout.py` (CPU-only, `1168.7 s`): ALL `18/18` noiseless injections pass under exact production calls with `max |err| = 2.89e-11 deg` (`H3 5°`: `2.72e-11°` and `2.89e-11°`, both `kkt < 1e-12`); `prior_free_H3` non-convergence drops from `39/500` & `50/500` (Wave 4) to `0/500` & `0/500` (Wave 5); Codex's 4-channel H1 counterexample verified at `a in {0, 0.001, 0.1, 1.0, 2.0} deg` (`chi2 < 1e-30`, `rank = 4/5`, `e_beta` projection residual analytic `0` / `eigh 4.313e-16` / `SVD 3.105e-15` at `a=0`, rising to `1.270e-05` at `0.001°` and `1.269e-02` at `1.0°`); ACT self-referenced `30` independent `55×55` blocks disclosed (`max omitted inter-bin |corr| = 0.04720` in full `1650×1650` SACC); `6/6` in-memory raw-array negative controls flip rendered verdicts from `PASS` to `FAIL`; all `14/14` `wave1..wave4` files verified untouched by SHA-256.
- **Judgment Update:** Both Round-3 publication-critical Seat N1-2 blockers (`Blocker #2` unified optimization policy and `Blocker #4` Theorem 3.2 repair) plus the `Blocker #3` ACT self-referenced block-covariance disclosure are quantitatively closed with `PASS` across all dynamic gates.
- **Earliest Open Bottleneck / Next Action:** Deliver locked Wave-5 JSON + Markdown + 64-hex SHA-256 receipts to Seat N1-5 (hardened independent cross-seat verifier) and Seat N1-6 (strict final gate & governance audit) for Round-4 Codex review.
