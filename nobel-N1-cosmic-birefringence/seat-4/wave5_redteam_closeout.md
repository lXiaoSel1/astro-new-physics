# Seat N1-4 (Red Team Adversary) — Wave 5 CE-1B Harmonization & Pre-Arm Adversarial Audit

**Topic N1:** *Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra*  
**Target Audit:** Codex Round 3 (`gpt-6.3-astra max`, `77/100` Major Revision — `§4.7 Blocker #7`, `§5 ACT Harmonization`, `§7 Priorities 1, 2, 5, 6, 7`, `Polish #9`).  
**Overall Dynamic Gate Verdict:** **`PASS`** (`8/8` gates; rendered 100% programmatically from `wave5_redteam_closeout.json`, runtime `7.713 s`).  
**Hardware & Safety:** `CPU-only, OMP=MKL=OPENBLAS=NUMEXPR=2`; `seat-6/` strictly unread; ALL `12/12` Wave 1–Wave 4 files in `seat-4/` untouched.

---

## 1. Dynamic Gate Verdict Summary & Automated Negative-Control Audit

| Gate ID | Dynamic Verdict |
| :--- | :---: |
| `CE1B_single_spec_match` | **`PASS`** |
| `ACT_raw_harmonization` | **`PASS`** |
| `PreArm_Thm32_H1_CE` | **`PASS`** |
| `PreArm_H3_multistart_vs_single` | **`PASS`** |
| `PreArm_Thm1_circular_RMS` | **`PASS`** |
| `PreArm_HiLLiPoP_1deg_and_ACT_peaks` | **`PASS`** |
| `PreArm_Percival_Eq8_18` | **`PASS`** |
| `Wave1_to_Wave4_immutability` | **`PASS`** |

**In-Memory Negative Controls:** `6/6` adversarial mutations dynamically flipped both the programmatic gate verdict and the re-rendered Markdown report from `PASS` to `FAIL`.

| Negative Control | Target Gate | Mutated Gate | Mutated Overall | Re-Rendered MD Flipped |
| :--- | :--- | :---: | :---: | :---: |
| `NC1_CE1B_powerlaw_twist_drift` | `CE1B_single_spec_match` | `FAIL` | `FAIL` | `True` |
| `NC2_ACT_unharmonized_0p152598` | `ACT_raw_harmonization` | `FAIL` | `FAIL` | `True` |
| `NC3_Thm32_corrupted_chi2` | `PreArm_Thm32_H1_CE` | `FAIL` | `FAIL` | `True` |
| `NC4_H3_multistart_failure` | `PreArm_H3_multistart_vs_single` | `FAIL` | `FAIL` | `True` |
| `NC5_Percival_omitted_denominator` | `PreArm_Percival_Eq8_18` | `FAIL` | `FAIL` | `True` |
| `NC6_Wave4_hash_tamper` | `Wave1_to_Wave4_immutability` | `FAIL` | `FAIL` | `True` |

---

## 2. Priority 5 & Polish #9 — Authoritative Single-Spec `CE-1B` Specification (for `N1-4` & `N1-5` `< 1e-12` Match)

**Blocker #7 Classification:** `SYNTHETIC EXISTENCE CONSTRUCTION satisfying selected physical diagnostics`.  
**Observational Compatibility:** `OPEN — neither certified nor ruled out against full multi-observable Planck 2018 XI / Clark et al. (2021) mask- and scale-dependent constraints.`

### 2.1 Shared Canonical Constants & Exact MBB SEDs

- Physical constants: $h/k_B = 0.04799243073\,\text{K/GHz}$, $T_{\rm CMB} = 2.7255\,\text{K}$, $\nu_0 = 353.0\,\text{GHz}$, $\nu = [100.0, 143.0, 217.0, 353.0]\,\text{GHz}$.
- Exact MBB formula: `f(nu; beta_d, T_d) = (nu/nu0)^(beta_d - 1) * [expm1(x_d0)/expm1(x_d)] * [(expm1(x_c)^2/exp(x_c)) / (expm1(x_c0)^2/exp(x_c0))]`
- Cloud 1 ($\beta_d = 1.65$, $T_d = 21.0\,\text{K}$): $f_a = [0.017028291066186, 0.037509093128554, 0.123362718003772, 1.000000000000000]$.
- Cloud 2 ($\beta_d = 1.25$, $T_d = 13.5\,\text{K}$): $f_b = [0.034285582539796, 0.063488024772750, 0.167243360115188, 1.000000000000000]$.
- Mixing parameters: $w = 0.25$, $r_{12} = 0.85$, $\Delta\theta_0 = -1.15^\circ$, $E/B_{\rm int} = 2.0$, $T/E_{\rm int} = 25.0$, $r_{TE,0} = 0.36$.
- Standardized cross-seat orientation: `H_ij = E[P_i^* P_j] = (EE_ij + BB_ij) + i*(EB_ij - EB_ji); Phi_143_217_353 = arg(H_12 * H_23 * H_31)`.

### 2.2 Part A — Principal 23-Bin Real 8-Field $(E,B)$ Wishart & Analytic Stacked SNR

- **Scope:** CMB (Planck PR3 theory) + 2-cloud constant-twist (-1.15 deg) dust (D_E1=3200*(ell/80)^(-0.42), D_B1=0.5*D_E1) + Planck HFI polarization white noise with Gaussian beams.
- **DOF Convention (Locked):** `df_b = int(round((2*ell_b + 1) * 20.0 * 0.93)) used identically in BOTH analytic 2/df_b and Wishart(df_b, S8_tot/df_b).`
- **Dust Normalization:** `norm_1b = 2.099169782077569`.
- **Latent vs Explicit $8\times 8$ Covariance Max Diff:** `4.441e-16` (strictly PSD across all 23 bins, `min_eig = -5.962e-16`).

| Principal `CE-1B` Stacked SNR Metric (`23` bins × `4,000` draws) | Exact Value |
| :--- | :---: |
| Analytic first-order stacked SNR (`df_int` authoritative) | **`0.178793844`** (`0.178794`) |
| Analytic first-order stacked SNR (`df_float` sensitivity note) | `0.178791606` (`0.178792`) |
| Real 8-field Wishart stacked SNR (primary seed `20261233`) | **`0.178682`** |
| Real 8-field Wishart stacked SNR (independent seed `20261255`) | **`0.178445`** |
| Median $\sigma_\Phi$ analytic / Wishart (primary) | `0.418704°` / `0.424147°` |

### 2.3 Part B — Authoritative Auxiliary $\ell=81$ Dust-Only $12\times 12$ $(T,E,B)$ Twist Diagnostic

- **Scope:** Dust-only unit-normalized (e1=1.0, b1=0.5, t1=25.0, te1=0.36*sqrt(25)=1.8) single-multipole ell=81 12x12 (T,E,B) x 4-freq diagnostic — explicitly distinct from Part A CMB+noise Wishart SNR.
- **Authoritative Twist Multiplier Formula:** `g_twist(ell) = 1.0 + 0.40 * cos(pi * ell / 450.0) * exp(-ell / 900.0)` → at $\ell=81$, **`g_twist(81) = 1.308663048684662`**.
- **Authoritative Latent 6-Field Model:** $Z_{\rm lat} = (T_1, E_1, B_1, T_\perp, E_\perp, B_\perp)^\top \sim \mathcal{N}(0, \mathrm{diag}(\Sigma_3, \Sigma_3))$ with $t_1=25, e_1=1, b_1=0.5, te_1=1.8$,
  - `T2 = sqrt(w) * (r12 * T1 + sqrt(1 - r12^2) * T_perp)`
  - `E2 = sqrt(w) * (r12 * (cos(2*dth)*E1 - sin(2*dth)*B1) + sqrt(1 - r12^2) * E_perp)`
  - `B2 = sqrt(w) * (r12 * (sin(2*dth)*E1 + cos(2*dth)*B1) + sqrt(1 - r12^2) * B_perp)`
- **Explicit Closed-Form $T$-$P$ & Polarization Covariance Blocks** (verified against $A_{\rm TEB} \Sigma_6 A_{\rm TEB}^\top$ to max diff `1.776e-15`):
  - `TT = (f_a f_a^T + w f_b f_b^T + sqrt(w) r12 (f_a f_b^T + f_b f_a^T)) * t1`
  - `TE = (f_a f_a^T + w (r12^2 cos(2*dth) + 1 - r12^2) f_b f_b^T + sqrt(w) r12 cos(2*dth) f_a f_b^T + sqrt(w) r12 f_b f_a^T) * te1`
  - `TB = (w r12^2 sin(2*dth) f_b f_b^T + sqrt(w) r12 sin(2*dth) f_a f_b^T) * te1`
  - `EE = f_a f_a^T e1 + f_b f_b^T e2 + (f_a f_b^T + f_b f_a^T) sqrt(w) r12 cos(2*dth) e1`
  - `BB = f_a f_a^T b1 + f_b f_b^T b2 + (f_a f_b^T + f_b f_a^T) sqrt(w) r12 cos(2*dth) b1`
  - `EB = f_b f_b^T w r12^2 cos(2*dth) sin(2*dth) (e1 - b1) + f_a f_b^T sqrt(w) r12 sin(2*dth) e1 - f_b f_a^T sqrt(w) r12 sin(2*dth) b1`

| $\Delta\theta_0$ [deg] | $\Delta\theta_{\rm eff}(81)$ [deg] | $E/B$ (353) | $r_{TE}$ (353) | $r_{TB}$ (353) | $\psi_{TB}$ (353) [deg] | $\psi_{EB}$ (353) [deg] | $1-\mathcal{R}^{BB}_{217,353}$ [%] | `min_eig(12x12)` |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `+0.000` | `+0.000000000` | `2.000000000` | `0.360000000` | `+0.000000000` | `+0.000000000` | `+0.000000000` | `0.080049827` | `-2.365e-15` |
| `-0.575` | `-0.752481253` | `1.999822000` | `0.359994659` | `-0.003856315` | `-0.217002703` | `-0.217002391` | `0.080349105` | `-3.426e-15` |
| `-1.150` | `-1.504962506` | `1.999288318` | `0.359978640` | `-0.007710899` | `-0.433960304` | `-0.433957806` | `0.081246680` | `-7.252e-17` |

- **Exact 353 GHz `(T,E,B)` Covariance Entries at $\Delta\theta_0 = -1.15^\circ$:** `TT=52.500000000000`, `TE=3.778496122331`, `TB=-0.057241310612`, `EE=2.098578377200`, `EB=-0.015893821956`, `BB=1.049662701549`.
- **Twist-Induced Decorrelation Increment:** `0.001196853 pp` (`0.001197 pp`; quadratic full/half ratio `3.999142`).

#### Wave-4 Discrepancy Post-Mortem (Authoritative Single-Spec vs Retired Seat-5 Wave-4 Variant)

| Auxiliary $\ell=81$ Diagnostic | Authoritative Single-Spec (Damped Cosine + Full $T_1+T_2$) | Retired Seat-5 Wave-4 Variant (Power Law + $T_1$-Only) |
| :--- | :---: | :---: |
| Twist multiplier at $\ell=81$ | **`1.308663`** | `1.311485` |
| $\psi_{TB}$ (353 GHz) | **`-0.433960°`** | `-0.449758°` |
| $E/B$ (353 GHz) | **`1.999288`** | `1.999285` |
| Twist decorrelation increment | **`0.001197 pp`** | `0.001202 pp` |

---

## 3. Codex §5 — Raw ACT DR6.02 ($p_{\rm eff}=1$) BIC Crossing Harmonization (`0.152598 -> 0.152593`)

- **Root Cause Identified:** Wave 3 seat-4/wave3_redteam_closeout.py line 696 passed eval_act_rho(...)['naive_delta_BIC_free_minus_null'] = round(dbic, 4) into scipy.optimize.brentq, shifting the zero crossing by +5.37e-6 from 0.152592817 (0.152593) to 0.152598184 (0.152598).
- **Exact Harmonization:** inherited `0.152598` (reproduced as `0.152598184`) → harmonized exact **`0.152592817`** (`0.152593`).

| ACT DR6.02 Joint `n=1590` Convention | $\hat{\beta}(\rho=0) \pm \sigma$ [deg] | Exact Naive $\Delta\text{BIC}=0$ Crossing $\rho_{\rm inter}$ | $B_{10}(\tau=0.30^\circ, \rho=0.50)$ |
| :--- | :---: | :---: | :---: |
| Seat 2 $p_{\rm eff}$-calibrated (`[1000.5, 3000.5]`) | `0.210117° ± 0.072424°` | **`0.138740`** | `3.814646` |
| **Raw uncalibrated ($p_{\rm eff} \equiv 1$, harmonized)** | `0.211953° ± 0.072664°` | **`0.152593`** | `3.966539` |
| Seat 5 Table-1 sensitivity (`[lmin, 4000.5]`) | `0.210104° ± 0.072437°` | **`0.138368`** | `3.816455` |

---

## 4. Independent Adversarial Pre-Arm Targets for `N1-2`, `N1-3`, and `N1-5` Wave 5

### 4.1 Target 3A (`Priority 2`, for `N1-2`) — Codex 4-Channel `H1` Theorem 3.2 Counterexample

- **Exact Curve:** $\alpha_i = a$, $\beta(a) = \frac{1}{4}\arcsin[\sin(20^\circ)\cos(4a)]$ with $S_{\rm CMB} = \mathrm{diag}(2,1)$, $S_{\rm fg}(0) = \mathrm{diag}(1, 1+\cos 20^\circ)$, $Y_{11}=Y_{22}=2.5+\frac{1}{2}\cos 20^\circ$ (`Y` identity diff `4.44e-16`).
- **Exact Derivatives at $a=0$:** $\beta'(0) = 0.0$, $\beta''(0) = -4\tan(20^\circ) = -1.455881$.

| Common $\alpha = a$ | $\beta(a)$ [deg] | Diagonal $S_{\rm fg}(a)$ | Profile $\chi^2$ (Batched / W1) | Fisher Rank | $e_\beta$ Proj. Residual (`eigh` / `svd` / Analytic) | $\|F\,\hat t(a)\|$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.000°` | `5.000000000°` | `(1.000000, 1.939693)` | `0.00e+00` / `0.00e+00` | `4/5` | `0.00e+00` / `0.00e+00` / `0.000e+00` | `0.00e+00` |
| `0.001°` | `4.999999987°` | `(1.000012, 1.939681)` | `0.00e+00` / `0.00e+00` | `4/5` | `1.27e-05` / `1.27e-05` / `1.270e-05` | `3.86e-14` |
| `1.000°` | `4.987302248°` | `(1.011778, 1.927915)` | `9.24e-33` / `9.24e-33` | `4/5` | `1.27e-02` / `1.27e-02` / `1.269e-02` | `7.61e-15` |

- **Refutation:** Refutes Wave-4 Theorem 3.2 claim that c in row(J(theta_0)) is equivalent to nonlinear local identifiability of c^T theta. At a=0, rank(F)=4/5 and e_beta lies in row(F) to machine precision (<=3.2e-16), yet beta(a) varies at second order (d2beta/da2 = -4*tan(20 deg) = -1.45588) along an exact zero-chi2 PSD diagonal-foreground curve inside the fundamental domain.
- **Survival Conditions for `N1-2`:**
  - Separate pointwise first-order estimability (c in row(J(theta_0))) from nonlinear local identifiability.
  - Sufficient full-rank criterion (Immersion Theorem): rank(J(theta_0)) = p implies strict local identifiability of the full vector theta and every c^T theta.
  - Sufficient rank-deficient criterion (Constant-Rank / Rothenberg 1971): constant rank(J(theta)) = r AND c in row(J(theta)) throughout an open neighborhood U of theta_0 implies local identifiability of c^T theta (explicitly violated here since proj_res grows as 2*tan(20 deg)*|a| for a != 0).
  - Fix 3-bin logical phrasing: the 3-bin F=1 rank-6/6 example disproves SUFFICIENCY of 1 in span(F) for non-identifiability under restricted templates (not 'necessity for non-identifiability').

### 4.2 Target 3B (`Priority 1`, for `N1-2`) — Single-Start vs Unified-Multistart `H3` `5°` Noiseless Recovery

| Prior-Free Fit | Sky | Single-Start $\hat\beta$ [deg] | Single-Start $|\text{err}|$ [deg] | Single Conv. | Multistart $\hat\beta$ [deg] | Multistart $|\text{err}|$ [deg] | Multistart Conv. |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `H1` | `H1` | `5.000000000346` | `3.456e-10` | `True` | `5.000000000346` | `3.456e-10` | `True` |
| `H2` | `H1` | `4.999999999107` | `8.934e-10` | `True` | `4.999999999107` | `8.934e-10` | `True` |
| `H2` | `H2` | `4.999999999706` | `2.943e-10` | `True` | `4.999999999706` | `2.943e-10` | `True` |
| `H3` | `H1` | `5.005304962301` | `5.305e-03` | `False` | `5.000000000000` | `3.553e-15` | `True` |
| `H3` | `H3` | `5.000173048802` | `1.730e-04` | `True` | `5.000000000000` | `2.665e-15` | `True` |

- **Silent False Convergence Confirmed:** `True` (`H3 / H3` single-start returns `5.000173048802°`, error `1.730e-4° > 1e-6°`, while reporting `converged=True`). Unified multistart recovers both `H3` cases to `max |err| = 3.553e-15° < 1e-10°`.
- **Survival Condition for `N1-2`:** Unify production and certification optimization into ONE policy (e.g., unified multistart or tightened zero-start polish passing ALL 18 noiseless cases to < 1e-10 deg) and re-run every MC coverage ensemble affected by the solver change.

### 4.3 Target 3C (`Priority 7`, for `N1-3`) — Exact Theorem 1 Circular-Complex Gaussian Low-Band RMS

| Band | $N_{\rm eff}$ | Exact Circular ($\frac{1}{2}S_C S_D/N$) $\mathrm{RMS}(\Delta\Phi)$ | Analytic First-Order Circular $\mathrm{RMS}(\Delta\Phi)$ | Wave-4 Doubled ($S_C S_D/N$) $\mathrm{RMS}(\Delta\Phi)$ | Ratio (Doubled / Exact) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `dust_band_30_150` | `14040.0` | **`0.0002937°`** | `0.0002929°` | `0.0004155°` | `1.41473` ($\approx\sqrt{2}$) |
| `mid_band_850_1150` | `390000.0` | **`0.0000001°`** | `0.0000001°` | `0.0000002°` | `1.41421` ($\approx\sqrt{2}$) |

### 4.4 Target 3D (`Priority 6`, for `N1-3`) — HiLLiPoP `100A×100B` Uniform `1°` Injection Contrast & Raw SACC ACT Peaks

- **Wave-4 Restricted 2-Window Shared 5-Mode Filter (`1°` uniform injection):** $\hat\gamma_{\rm even} =$ **`0.714192°`**, $\hat\gamma_{\rm odd} =$ **`0.658636°`**, spurious contrast **`+0.055556°`**.
- **Constructive 3-Window Complement-Template Repair:** adding $t_{\rm out} = 2(D^{EE}-D^{BB})\mathbf{1}_{\rm out}$ recovers $\hat\gamma_{\rm even} =$ `1.000000°`, $\hat\gamma_{\rm odd} =$ `1.000000°`, contrast **`-1.44e-15°`**.

| ACT DR6 Array (Raw SACC `[lmin, 3000.5]`) | $\ell$-Range | Peak Index Range $k_{\rm phys}$ | Even Peaks | Odd Peaks |
| :--- | :---: | :---: | :---: | :---: |
| `pa4_f220` | `[1000.5, 2825.5]` | `[4, 10]` | `[4, 6, 8, 10]` | `[5, 7, 9]` |
| `pa5_f090` | `[1000.5, 2825.5]` | `[4, 10]` | `[4, 6, 8, 10]` | `[5, 7, 9]` |
| `pa5_f150` | `[800.5, 2825.5]` | `[3, 10]` | `[4, 6, 8, 10]` | `[3, 5, 7, 9]` |
| `pa6_f090` | `[1000.5, 2825.5]` | `[4, 10]` | `[4, 6, 8, 10]` | `[5, 7, 9]` |
| `pa6_f150` | `[600.5, 2825.5]` | `[3, 10]` | `[4, 6, 8, 10]` | `[3, 5, 7, 9]` |

### 4.5 Target 3E (`Priority 7`, for `N1-5`) — Exact Percival et al. (2014) Eqs. 8 & 18 LoLLiPoP `[2, 30]` Benchmark

- **LoLLiPoP `[2, 30]` Finite-Angle Fit ($N_s=400, n_b=29, n_p=1$):** $\hat\gamma_{\rm fa} =$ `-2.455822375°`, $\sigma_{\rm raw} =$ `1.839878261°`.
- **Exact Factors:** $h =$ `0.924812030075`, $A =$ `1.472862508285e-05`, $B =$ `2.717431327786e-03`, numerator `1 + B(n_b - n_p) = 1.076088077178`, denominator `1 + A + B(n_p + 1) = 1.005449591281`, $m_{1,\rm full} =$ `1.070255621475`.
- **Exact Percival (2014) $\sigma$ (Full Denominator):** **`1.979274875°`** (vs Wave-4 omitted-denominator `1.984660667°`, difference `-0.005385792°`).

---

## 5. Immutability & SHA-256 Cryptographic Receipts

- `wave5_redteam_closeout.py` SHA-256: `6f96e000e662433e9f772b2332194b0d1e2231b5eeaaa907c9a3ffd5498d82a4`
- `wave5_redteam_closeout.json` SHA-256: `d7668ebfef7ca7a80f1002eac02239ae1f313fc5c7578c7c1a9ff66ca28284f2`

| Frozen Seat-4 File (`wave1..wave4`, 12/12 Untouched) | Bytes | Full 64-Hex SHA-256 | Matches Frozen Receipt |
| :--- | ---: | :--- | :---: |
| `wave1_blind_redteam.md` | `40894` | `1343b235f4acc73276a50af9b3b75ade1ecd6c98dc759d110068b50f1ba0ebca` | `True` |
| `wave1_redteam_counterexamples.py` | `79267` | `b9d7c1df8e91b7436214eee3d2f3a162c5c710cd57a9800713109597aa189356` | `True` |
| `wave1_redteam_results.json` | `90236` | `db47086399a4fcfb5746f4aca7d0ef60beb09d52c9d9241cff6f9a93b4fe16a1` | `True` |
| `wave2_redteam_real_attack.py` | `99618` | `d8ac93226e5f5ecb0c0e04f9aa3d8591e42a25172936bfab11a88c557bb50538` | `True` |
| `wave2_redteam_report.md` | `36195` | `f869b571ab50c912c9658530409cceef059101babd1b77427b2aee9d4f6696ff` | `True` |
| `wave2_redteam_results.json` | `41272` | `77325d65d154c1a494d76ac0dfadbb2dab0ed68b96b21c933ace5815f22abbf3` | `True` |
| `wave3_redteam_closeout.py` | `67046` | `dc696e6f6c61f95db60cd2718a3125c68f9ebf788c72e8e3894f7d365e9c19aa` | `True` |
| `wave3_redteam_report.md` | `28885` | `78ce48d18c497524b4f1ddb7f2a6f5cac13f7af870482120e7ba6f0decd82477` | `True` |
| `wave3_redteam_results.json` | `29901` | `e11ca7ac6bbe4d02acc804234c2b0cc503fca3aadca684537d2bb65eccca7c50` | `True` |
| `wave4_redteam_closeout.py` | `54238` | `ca2507111d5748669895c3fb1f847a728291d9e926d670e4f79733c8769012f0` | `True` |
| `wave4_redteam_report.md` | `12540` | `6e8b349028df2e1bf9cea81de63a217dd2b9936fab18bb847bf06bb706c18718` | `True` |
| `wave4_redteam_results.json` | `14330` | `e14dda15257d871ab6a0f4dc0759da6d6672d2a14d2b37867f64b04efcfac304` | `True` |
