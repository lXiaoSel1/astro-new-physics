# Wave 4 Surgical Closeout Report — Topic N1 (Seat N1-2, Blue Team Main Lead)
## Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra

- **Seat / Role:** N1-2 (Blue Team Main Lead)
- **Date:** 2026-12-30
- **Audit Target:** Resolution of Codex (`gpt-6.3-astra max`) Round-2 Major-Revision Blockers **#1, #2, #3, #4a, #5, #9** + localized polish items.
- **Archive Integrity:** All `wave1_*`, `wave2_*`, and `wave3_*` files remain 100% untouched. All Wave 4 outputs are strictly additive in `seat-2/`.
- **Execution Provenance:** `seat-2/wave4_closeout.py` (CPU-only, `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`, runtime `939.11 s`, exit code `0`, strict RFC-8259 JSON `allow_nan=False`).
- **Verified JSON Receipt (`seat-2/wave4_closeout_results.json`):** `SHA-256 = 14dcf55e1abcd4aaf8e7e82c7bd5e5a8fe2fc85d2564e30a3a3642dfd6c2f788`
- **Zero-Drift Generation:** Every table cell in this report is formatted programmatically directly from `wave4_closeout_results.json`.

---

## 1. Blocker #1 — Strictly Physical Positive-Semidefinite Noiseless Sky Covariance (48/48 Bins)

Wave 3's generator independently clipped empirical dust $D_\ell^{EE}$ and $D_\ell^{BB}$ to zero before injecting nonzero $D_\ell^{EB}$, creating non-PSD $6\times 6$ noiseless sky matrices in `26/48` (`H2`) and `48/48` (`H3`) bins. In Wave 4, every noiseless foreground sky is constructed per bin from an explicit strictly PSD $4\times 4$ latent two-component $(E_1, E_2, B_1, B_2)$ dust covariance matrix $\mathbf{M}_{\rm dust}(b) \succeq 0$ using empirical HiLLiPoP 217 GHz dust `EE/BB` floored at Planck 2018 XI physical slopes ($E_{11}(b) = \max(D_{217,\mathrm{emp}}^{EE}(b),\, 0.30\,T_b)$, $B_{11}(b) = \max(D_{217,\mathrm{emp}}^{BB}(b),\, 0.165\,T_b(\ell_b/80)^{-0.12})$, avoiding artificial collinearity with the rigid $T_b \propto \ell^{-0.42}$ dust-$EB$ template; `H2`: $S_{11}=0.02785\,T_b$; `H3`: $E_{22}=0.10\,E_{11}, B_{22}=0.10\,B_{11}, S_{11}=0.02785\,T_b, S_{22}=0.002\,T_b, S_{12}=0.005\,T_b, A_{12}=0.003\,T_b$) mapped by $\mathbf{F}=[f_1, f_2]$. Hard assertion `non_psd_bins == 0` passed across all 48 bins:

| Model & Truth | Non-PSD `3-freq 6×6` Bins | Non-PSD `6-map 12×12` Bins | Min Eig Latent `4×4` (48 bins) | Min Eig `C_fg` (`6×6`, 48 bins) | Min Eig `C_sky` (`6×6`, 48 bins) | Min Eig `C_sky` (`12×12`, 48 bins) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `H1` (`beta_0.00deg`) | `0/48` | `0/48` | `+0.000e+00` | `-1.962e-15` | `-3.084e-14` | `-1.039e-13` |
| `H1` (`beta_0.28deg`) | `0/48` | `0/48` | `+0.000e+00` | `-1.962e-15` | `-1.580e-14` | `-4.714e-14` |
| `H2` (`beta_0.00deg`) | `0/48` | `0/48` | `-4.856e-17` | `-1.515e-15` | `-2.155e-14` | `-4.044e-14` |
| `H2` (`beta_0.28deg`) | `0/48` | `0/48` | `-4.856e-17` | `-1.515e-15` | `-2.530e-14` | `-4.433e-14` |
| `H3` (`beta_0.00deg`) | `0/48` | `0/48` | `+9.327e-03` | `-1.680e-16` | `+8.590e-06` | `-5.942e-14` |
| `H3` (`beta_0.28deg`) | `0/48` | `0/48` | `+9.327e-03` | `-1.680e-16` | `+8.590e-06` | `-4.721e-14` |

---

## 2. Blocker #2 — Fundamental Parameter Domain & Exact Noiseless Recovery (`0.3°` and `5.0°`)

Because the profiled cosmic-rotation term $\frac{1}{2}\sin(4\beta)(D_\ell^{EE}-D_\ell^{BB})$ is invariant under $\beta \mapsto 45^\circ - \beta$ and $\alpha_i \mapsto \alpha_i \pm 45^\circ$ flips the symmetric sign, unconstrained optimization from zero can jump onto reflected branches (`40°` or `-5°`). We explicitly define the injective fundamental domain $\mathcal{D}_{\rm fund} = \{|\alpha_i| < 22.5^\circ,\;|\beta| < 22.5^\circ\}$, enforce bounded trust-region LM + bounded `L-BFGS-B` inside `[-22.0°, +22.0°]` with multi-start verification, and polish the LoLLiPoP bounded scalar minimizer (`xatol=1e-13`) with exact Gauss–Newton steps. Across all 18 noiseless injection tests initialized from zero, **`max |beta_hat - beta_inj| = 8.934e-10 deg`** (`0` branch flips):

| Estimator | Sky Variant | $\beta_{\rm inj}$ [deg] | $\hat{\beta}$ [deg] | $|\hat{\beta}-\beta_{\rm inj}|$ [deg] | Max $|\hat{\alpha}-\alpha_{\rm inj}|$ [deg] | Branch Flips |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| HiLLiPoP prior-free `H1` | zero dust EB | `0.3` | `0.300000000` | `3.58e-14` | `3.18e-14` | `0` |
| HiLLiPoP prior-free `H1` | physical PSD dust EB | `0.3` | `0.300000000` | `3.58e-14` | `3.18e-14` | `0` |
| HiLLiPoP prior-free `H1` | zero dust EB | `5.0` | `5.000000000` | `3.46e-10` | `8.45e-10` | `0` |
| HiLLiPoP prior-free `H1` | physical PSD dust EB | `5.0` | `5.000000000` | `3.46e-10` | `8.45e-10` | `0` |
| HiLLiPoP prior-free `H2` | zero dust EB | `0.3` | `0.300000000` | `6.11e-16` | `6.66e-16` | `0` |
| HiLLiPoP prior-free `H2` | physical PSD dust EB | `0.3` | `0.300000000` | `1.61e-15` | `1.61e-15` | `0` |
| HiLLiPoP prior-free `H2` | zero dust EB | `5.0` | `4.999999999` | `8.93e-10` | `9.63e-10` | `0` |
| HiLLiPoP prior-free `H2` | physical PSD dust EB | `5.0` | `5.000000000` | `2.94e-10` | `4.92e-10` | `0` |
| HiLLiPoP prior-free `H3` | zero dust EB | `0.3` | `0.300000000` | `5.00e-16` | `5.55e-16` | `0` |
| HiLLiPoP prior-free `H3` | physical PSD dust EB | `0.3` | `0.300000000` | `1.50e-15` | `1.51e-15` | `0` |
| HiLLiPoP prior-free `H3` | zero dust EB | `5.0` | `5.000000000` | `3.55e-15` | `3.89e-15` | `0` |
| HiLLiPoP prior-free `H3` | physical PSD dust EB | `5.0` | `5.000000000` | `2.66e-15` | `2.66e-15` | `0` |
| LoLLiPoP `[2, 30]` | noiseless CMB | `0.3` | `0.300000000000` | `0.00e+00` | — | `0` |
| LoLLiPoP `[2, 30]` | noiseless CMB | `5.0` | `5.000000000000` | `0.00e+00` | — | `0` |
| `act_eb_795` | noiseless CMB | `0.3` | `0.300000000000` | `5.55e-17` | — | `0` |
| `act_eb_795` | noiseless CMB | `5.0` | `5.000000000000` | `0.00e+00` | — | `0` |
| `act_joint_1590` | noiseless CMB | `0.3` | `0.300000000000` | `5.55e-17` | — | `0` |
| `act_joint_1590` | noiseless CMB | `5.0` | `5.000000000000` | `0.00e+00` | — | `0` |

---

## 3. Blocker #4a — Repaired Theorem 3.2 & Codex 3-Bin Counterexample

We retract the false necessity statement that absolute $\beta$ is locally identifiable *only if* $\mathbf{1}\notin\operatorname{span}(\mathbf{F})$. Verifying Codex §4.2's explicit 4-channel, 3-bin restricted-template counterexample with $\mathbf{F}=\mathbf{1}$, $C=(1,2,1)$, $G=(1,1,2)$, $t=(1,1,1)$:

- Analytic $3\times 3$ determinant $\det[2(C+G),\, 2C,\, t] = -4.0 \neq 0$.
- Numerical full $6\times 6$ Fisher rank = **`6/6`** (nullity = `0`, $\lambda_{\min} = 0.958204$), proving absolute $\beta$ is locally identifiable despite $\mathbf{F}=\mathbf{1}$ when foreground $EB$ is restricted to low-rank multipole templates.
- **Repaired Theorem 3.2:** Local identifiability of any linear functional c^T theta holds iff c lies in the row space of the FULL stacked frequency-pair x multipole-bin Jacobian J(theta_0). When foreground EB is unrestricted per bin, 1 in span(F) breaks absolute beta identifiability; when foreground EB is restricted to K << N_bin templates, 1 in span(F) is NOT necessary for beta non-identifiability (rank 6/6 above). For relative angles (alpha_j - alpha_i), symmetric foregrounds preserve identifiability whenever the cross-pair graph is connected, cos^2(2(alpha_j-alpha_i))(EE+BB)^2 is non-degenerate on a spanning tree, and no antisymmetric multi-component foreground mode aligns with the relative-angle Jacobian across (i,j,b).

---

## 4. Blockers #1, #3, #5 — Conditional Parametric Coverage Under a Frozen Estimated Covariance Model (`13,000` Nonlinear Fits)

**Explicit Scope Statement (Blocker #3):** All HiLLiPoP and ACT DR6 Monte Carlo tables below measure **conditional parametric coverage under a frozen estimated covariance model** (noisy correlated bandpowers and correlated calibration priors are resampled from strictly PSD skies, while the estimated bandpower covariance $\widehat{\mathbf{\Sigma}}$, HiLLiPoP $c_{\rm mc}$, and ACT $p_{\rm eff}$ are held fixed at their empirical values). Every binomial 95% confidence interval is computed directly via exact Clopper–Pearson (`scipy.stats.beta.ppf`) using the exact denominator (`n_denom = 500` unconditional; `n_denom = num_pd_converged_interior` conditional). True optimizer non-convergence (`nonConv`), fundamental-domain boundary hits (`bndHit`), and non-PD $\mathbf{F}_{\rm deb}$ (`nonPD`) are strictly separated.

### 4.1 Planck PR4 HiLLiPoP v4.2 Repaired-PSD Conditional Coverage (`16 × 500 = 8,000` Fits)

| Configuration (`N_MC=500`) | $\beta_{\rm true}$ | `nonConv` / `bndHit` / `nonPD` | Bias [deg] | Naive $\mathbf{F}_{\rm obs}^{-1}$ 95% (`k/500`) | Godambe Rand Cond-PD 68% / 95% (`k/n_pd`, CP 95%) | Godambe Rand Uncond Strict 68% / 95% (`k/500`, CP 95%) | Pull `std` (`MAD`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `prior_H1_wellspec` | `0.00°` | `0 / 0 / 0` | `+0.0030` | `94.0%` (`470/500`) | `71.2%` / `96.0%` (`480/500`, `[93.89, 97.54]%`) | `71.2%` / `96.0%` (`480/500`, `[93.89, 97.54]%`) | `0.941` (`0.943`) |
| `prior_H1_wellspec` | `0.28°` | `0 / 0 / 0` | `+0.0053` | `90.0%` (`450/500`) | `68.2%` / `95.4%` (`477/500`, `[93.18, 97.06]%`) | `68.2%` / `95.4%` (`477/500`, `[93.18, 97.06]%`) | `1.001` (`0.988`) |
| `prior_H2_wellspec` | `0.00°` | `0 / 0 / 0` | `-0.0112` | `92.0%` (`460/500`) | `68.4%` / `94.8%` (`474/500`, `[92.47, 96.58]%`) | `68.4%` / `94.8%` (`474/500`, `[92.47, 96.58]%`) | `0.994` (`0.975`) |
| `prior_H2_wellspec` | `0.28°` | `0 / 0 / 0` | `+0.0075` | `87.6%` (`438/500`) | `66.6%` / `93.4%` (`467/500`, `[90.86, 95.41]%`) | `66.6%` / `93.4%` (`467/500`, `[90.86, 95.41]%`) | `1.052` (`1.019`) |
| `prior_H3_wellspec` | `0.00°` | `0 / 0 / 0` | `+0.0179` | `90.0%` (`450/500`) | `72.6%` / `94.2%` (`471/500`, `[91.78, 96.08]%`) | `72.6%` / `94.2%` (`471/500`, `[91.78, 96.08]%`) | `0.992` (`0.875`) |
| `prior_H3_wellspec` | `0.28°` | `0 / 0 / 0` | `-0.0179` | `90.0%` (`450/500`) | `64.6%` / `95.0%` (`475/500`, `[92.71, 96.74]%`) | `64.6%` / `95.0%` (`475/500`, `[92.71, 96.74]%`) | `1.025` (`1.061`) |
| `prior_H1_misspec_with_PSD_H2_dustEB` | `0.00°` | `0 / 0 / 0` | `-0.1055` | `87.8%` (`439/500`) | `61.6%` / `91.8%` (`459/500`, `[89.04, 94.05]%`) | `61.6%` / `91.8%` (`459/500`, `[89.04, 94.05]%`) | `0.999` (`1.017`) |
| `prior_H1_misspec_with_PSD_H2_dustEB` | `0.28°` | `0 / 0 / 0` | `-0.1075` | `87.8%` (`439/500`) | `63.0%` / `92.4%` (`462/500`, `[89.72, 94.57]%`) | `63.0%` / `92.4%` (`462/500`, `[89.72, 94.57]%`) | `1.004` (`0.925`) |
| `prior_H2_fixed_alpha_ensemble` | `0.00°` | `0 / 0 / 0` | `+0.2620` | `89.2%` (`446/500`) | `31.0%` / `96.2%` (`481/500`, `[94.13, 97.70]%`) | `31.0%` / `96.2%` (`481/500`, `[94.13, 97.70]%`) | `0.443` (`0.416`) |
| `prior_H2_fixed_alpha_ensemble` | `0.28°` | `0 / 0 / 0` | `+0.2670` | `90.2%` (`451/500`) | `27.8%` / `96.0%` (`480/500`, `[93.89, 97.54]%`) | `27.8%` / `96.0%` (`480/500`, `[93.89, 97.54]%`) | `0.382` (`0.378`) |
| `prior_free_H1_wellspec` | `0.00°` | `0 / 0 / 0` | `+0.0478` | `51.8%` (`259/500`) | `72.0%` / `95.2%` (`476/500`, `[92.94, 96.90]%`) | `72.0%` / `95.2%` (`476/500`, `[92.94, 96.90]%`) | `0.983` (`0.934`) |
| `prior_free_H1_wellspec` | `0.28°` | `0 / 0 / 0` | `+0.0194` | `49.2%` (`246/500`) | `71.6%` / `95.8%` (`479/500`, `[93.65, 97.38]%`) | `71.6%` / `95.8%` (`479/500`, `[93.65, 97.38]%`) | `0.966` (`0.969`) |
| `prior_free_H2_wellspec` | `0.00°` | `0 / 6 / 28` | `+0.3759` | `12.0%` (`60/500`) | `66.1%` / `87.6%` (`411/469`, `[84.31, 90.47]%`) | `62.0%` / `82.2%` (`411/500`, `[78.56, 85.45]%`) | `1.389` (`0.979`) |
| `prior_free_H2_wellspec` | `0.28°` | `0 / 9 / 23` | `-0.1324` | `11.6%` (`58/500`) | `66.7%` / `84.6%` (`397/469`, `[81.06, 87.79]%`) | `62.6%` / `79.4%` (`397/500`, `[75.59, 82.86]%`) | `1.383` (`0.936`) |
| `prior_free_H3_wellspec` | `0.00°` | `39 / 6 / 26` | `+0.4454` | `9.6%` (`48/500`) | `63.4%` / `87.6%` (`381/435`, `[84.11, 90.54]%`) | `55.2%` / `76.2%` (`381/500`, `[72.22, 79.87]%`) | `1.324` (`0.974`) |
| `prior_free_H3_wellspec` | `0.28°` | `50 / 5 / 31` | `+0.0116` | `9.4%` (`47/500`) | `67.9%` / `88.9%` (`377/424`, `[85.53, 91.74]%`) | `57.6%` / `75.4%` (`377/500`, `[71.38, 79.12]%`) | `1.213` (`0.832`) |

### 4.2 Prominent Fixed-Calibration vs Random-Calibration Sandwich Contrast (`prior_H2_fixed_alpha_ensemble`, Blocker #5)

When true instrumental angles are fixed at nonzero Planck values (`[0.11, -0.04, 0.44, 0.42, 0.33, 0.33] deg`) under a zero-centered HFI prior, shrinkage induces a deterministic bias of `~+0.27°`. Separating both sandwiches side-by-side demonstrates that the fixed-calibration sandwich accurately measures sampling dispersion (`pull_std ~ 1.00`) around the biased mean, yet its nominal 95% coverage of the true $\beta$ collapses to **`16.2%` (`b=0°`) and `14.0%` (`b=0.28°`)** (whereas the wider random-calibration sandwich masks the bias at 95% while showing `pull_std ~ 0.42`):

| Fixed-$\alpha$ `H2` Truth & Sandwich | Bias [deg] | Emp. $\sigma$ vs Med. $\hat{\sigma}$ [deg] | 68% Coverage (`k/500`, Exact CP 95%) | 95% Coverage (`k/500`, Exact CP 95%) | Pull `std` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `beta_0.00deg` — **Random-cal sandwich** | `+0.2620` | `0.0971` vs `0.2189` | `31.0%` (`155/500`, `[26.97, 35.26]%`) | `96.2%` (`481/500`, `[94.13, 97.70]%`) | `0.4430` |
| `beta_0.00deg` — **Fixed-cal sandwich** | `+0.2620` | `0.0971` vs `0.0906` | `5.0%` (`25/500`, `[3.26, 7.29]%`) | **`16.2%`** (`81/500`, **`[13.08, 19.73]%`**) | **`1.0743`** |
| `beta_0.28deg` — **Random-cal sandwich** | `+0.2670` | `0.0837` vs `0.2191` | `27.8%` (`139/500`, `[23.91, 31.95]%`) | `96.0%` (`480/500`, `[93.89, 97.54]%`) | `0.3816` |
| `beta_0.28deg` — **Fixed-cal sandwich** | `+0.2670` | `0.0837` vs `0.0905` | `1.0%` (`5/500`, `[0.33, 2.32]%`) | **`14.0%`** (`70/500`, **`[11.08, 17.35]%`**) | **`0.9267`** |

### 4.3 ACT DR6.02 Conditional Coverage (`n=795` EB+BE, Headline `n=1590` Joint, Self-Ref `[1000.5, 3500.5]`; `5,000` Fits)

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
| ACT Self-Ref `[1000.5, 3500.5]` | `0.00°` | `0 / 0 / 0` | `+0.0015` | `0.0352` vs `0.0367` | `68.4%` (`342/500`, `[64.12, 72.46]%`) | `96.8%` (`484/500`, `[94.86, 98.16]%`) | `0.960` |
| ACT Self-Ref `[1000.5, 3500.5]` | `0.28°` | `0 / 0 / 0` | `-0.0000` | `0.0358` vs `0.0367` | `66.4%` (`332/500`, `[62.07, 70.53]%`) | `97.2%` (`486/500`, `[95.35, 98.46]%`) | `0.974` |

---

## 5. Blocker #9 & Localized Polish — LoLLiPoP Restricted Scope & Exact ACT Calibration Ranges

### 5.1 LoLLiPoP Controlled High-Dimensional Covariance-Instability Diagnostic (Withdrawn as Primary Reionization Estimate)

- **Scope Statement:** Restricted strictly to a controlled high-dimensional Wishart covariance-instability diagnostic. We explicitly withdraw any claim that the linear or HDS [2, 30] quadratic fit is a primary cosmological reionization estimate in place of Tristram et al.'s (arXiv:2309.10034) official modified Hamimeche-Lewis cross-spectrum likelihood. Numerical rank 399 of the 897x897 matrix is consistent with (but does not by itself prove) a 400-simulation Wishart covariance.
- **Matrix Ranks:** Full `897×897` numerical rank = `399` (`498` null directions); invertible `299×299` `EB` subblock rank = `299` ($\lambda_{\min} = 5.282385e-11$).
- **`[2, 300]` Full `299×299` `EB` Diagnostic:** $\hat{\gamma} = +1.279045^\circ \pm 0.113560^\circ$ ($Z_{\rm naive}=11.263$, $Z_{\rm Hartlap}=5.610$, $Q_{\min}=1181.7013$, idealized Wishart pivot $T=2.847058$, $\mathrm{df}=101$, $p=0.005346$).
- **`[2, 30]` Diagnostic Only (not primary cosmological likelihood):** linear `-2.443809° ± 1.812903°` ($T=-1.250529, p=0.211895$); tightened finite-angle raw `-2.455822° ± 1.839878°`; tightened finite-angle HDS `-2.455822° ± 1.984280°`.
- **Controlled `1000-MC` Wishart Experiment ($\nu=399, p=299, \gamma_{\rm true}=0$):** naive $\operatorname{std}(Z)=4.044$, $|Z|>5$ rate = `21.1%` ($\max|Z|=14.31$); Hartlap-only $|Z|>3$ rate = `14.1%`; exact Wishart pivot $T$ coverage = `68.0%` (`[65.01, 70.88]%`) at 68% and `94.2%` (`[92.57, 95.57]%`) at 95%.

### 5.2 ACT DR6.02 Exact EE Calibration Ranges & Exact $\rho=0$ Values (Codex §7 Polish)

| ACT Joint `n=1590` Convention | EE Calibration $\ell$-Range | $\hat{\beta}(\rho=0) \pm \sigma$ [deg] | Naive $\Delta\text{BIC}=0$ Crossing $\rho_{\rm inter}$ | $B_{10}(\tau=0.30^\circ, \rho=0.50)$ |
| :--- | :---: | :---: | :---: | :---: |
| Seat 2 $p_{\rm eff}$-calibrated | `[1000.5, 3000.5]` | `0.210117 ± 0.072424` | `0.138740` | `3.814646` |
| Raw uncalibrated ($p_{\rm eff}\equiv 1$) | none | `0.211953 ± 0.072664` | `0.152593` | `3.966539` |

*(Note: Seat 5 uses array-specific Table-1 EE cuts through `4000.5`, yielding `0.210104° ± 0.072437°` and crossing `0.138368`; the `3.7e-4` difference reflects this documented calibration range choice rather than a numerical discrepancy.)*

---

## 6. Prediction → Evidence → Judgment Update → Next Action

- **Prediction:** Replacing clipped foreground powers with a strictly PD latent 2-component dust covariance removes all non-PSD sky bins (`0/48`), bounding angles strictly inside $(-22.5^\circ, +22.5^\circ)$ eliminates all $\beta \mapsto 45^\circ - \beta$ branch flips (`< 1e-8 deg` recovery), and separating fixed/random sandwiches + exact Clopper–Pearson denominators resolves all Round-2 statistical and reporting blockers.
- **Evidence:** Verified in `wave4_closeout.py` (`exit 0`, `939.1 s`): `0/48` non-PSD bins across all models & truths; `max |err| = 8.93e-10 deg` across all `0.3°` & `5.0°` noiseless injections (`0` branch flips); Codex 3-bin `F=1` counterexample confirmed at exact rank `6/6`; `13,000` conditional parametric coverage fits (including `n=1590` ACT headline) completed with exact `k/n_denom` Clopper–Pearson intervals and explicit fixed-calibration `14.0%–16.2%` 95% coverage exposure.
- **Judgment Update:** All six Round-2 Codex blockers assigned to Seat N1-2 (`#1, #2, #3, #4a, #5, #9`) and localized polish items are closed quantitatively with programmatic zero-drift report generation.
- **Earliest Open Bottleneck / Next Action:** Hand locked Wave 4 JSON + SHA-256 receipts to Seat N1-5 for row-specific negative-control-hardened independent verification (`Blocker #8`) and Seat N1-6 for strict final gate audit.
