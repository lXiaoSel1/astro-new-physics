# Topic N1 — Seat N1-5 Independent Wave 1 Verification Report

- **Seat / Role:** Seat N1-5 (Independent Numerical Verifier)
- **Topic:** Cosmic Birefringence ($4.8\sigma$ Macroscopic Parity Violation in Public CMB Sky Maps)
- **Isolation & Independence:** Built 100% from first principles strictly inside `d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-5\`; ZERO code, mocks, or outputs read from Seat 2 or any other seat.
- **Data Provenance Disclosure (Anti-Overclaim Compliance):** ALL numerical results in Wave 1 are **exact symbolic/analytical proofs and synthetic multi-frequency CMB + Galactic dust + noise mocks**. ZERO real public Planck, ACT, WMAP, or HI4PI sky maps were analyzed in Wave 1.
- **Hardware & Runtime Compliance:** CPU-only, `OMP_NUM_THREADS=2`, `MKL_NUM_THREADS=2`, `OPENBLAS_NUM_THREADS=2`, `NUMEXPR_NUM_THREADS=2`; Peak RSS = **173.5 MB** (well under the 2,048 MB cap); runtime = **805.83 s**; Python 3.12.10, NumPy 2.4.4, SymPy 1.14.0, mpmath 1.3.0.
- **Exact Reproducible Command:**
  ```powershell
  $env:OMP_NUM_THREADS="2"; $env:MKL_NUM_THREADS="2"; $env:OPENBLAS_NUM_THREADS="2"; $env:NUMEXPR_NUM_THREADS="2"; & "C:\Users\Administrator\AppData\Local\Programs\Python\Python312\python.exe" -u "d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-5\wave1_verifier_harness.py"
  ```
- **Frozen Deliverable Checksums (SHA-256):**
  - `wave1_verifier_harness.py`: `1AAD1088CFC82C2E71887D4CB19F18913CBCED6E14AAE4F169E2BE65C9DA6B77`
  - `wave1_verifier_results.json` (79,210 bytes, strict RFC-8259 JSON verified with `allow_nan=False`): `FCD7C0D7E85EDB7BC0EA48C61B25E940945650CFDFD97B8EE90AB5140810C151`

---

## Executive Audit Gate Summary

| Gate | Description | Result | Observed Quantitative Metric |
| :--- | :--- | :---: | :--- |
| **Gate 1** | SymPy exact symbolic proof of all 19 spin-2 rotation, invariant, & Minami–Komatsu identities | **PASS** | All 19 symbolic residuals simplify identically to `0` |
| **Gate 2** | 50-digit `mpmath` finite-angle & Minami–Komatsu elimination check | **PASS** | Form 1: $1.34\times 10^{-51}$; Form 2: $1.20\times 10^{-50}$; Invariant: $0.0$ |
| **Gate 3** | Float64 exact rotation battery (1,000 random angle pairs + direct complex $a_{\ell m}$) | **PASS** | Overall max error = **$9.454\times 10^{-16}$** ($< 10^{-15}$ across all checks) |
| **Gate 4** | Exact full covariance positive-definiteness & symmetry ($78\times 78$, $36\times 36$, $12\times 12$) | **PASS** | Sym err = $0.0$; $\lambda_{\min} = 1.41\times 10^{-11}, 3.73\times 10^{-11}, 1.12\times 10^{-10} > 0$ |
| **Gate 5** | 10,000 direct complex $a_{\ell m}$ spherical-harmonic draws ($\ell=50$, $78\times 78$ cov) | **PASS** | Whitened $\operatorname{Tr}(\mathbf{W})/78 = 0.99811$; $\lambda \in [0.821, 1.182]$ vs MP $[0.831, 1.184]$ |
| **Gate 6** | Form-1 vs Form-2 $\chi^2$ equivalence across 10,000 binned draws | **DIAGNOSTIC NOTE** | Algebraic: $\|\mathbf{L}_1 - \mathbf{A}\mathbf{L}_2\|_\infty = 6.94\times 10^{-18}$, $\|\mathbf{V}_1 - \mathbf{A}\mathbf{V}_2\mathbf{A}^T\|/\|\mathbf{V}_1\| = 3.79\times 10^{-16}$; $\max|\chi^2_1 - \chi^2_2| = 1.019\times 10^{-10}$ (strictly at float64 rounding floor $\epsilon_{\rm mach}\kappa(\mathbf{V}_{\rm eq})\chi^2 \sim 10^{-9}$ for $\kappa(\mathbf{V}_{\rm eq}) = 1.99\times 10^5$, above the unscaled $10^{-12}$ static cut) |
| **Gate 7** | Independent solver cross-check (batched Chord-Newton vs single-mock BFGS from $\alpha=0$) | **PASS** | 25 mocks: $\max|\Delta\chi^2| = 6.00\times 10^{-12}$, $\max|\Delta\hat\beta| = 8.72\times 10^{-9}\,\text{deg}$ |
| **Gate 8** | Nested-model DAG monotonicity ($\chi^2_{\rm sup} \le \chi^2_{\rm sub} + 10^{-6}$) + negative violation unit test | **PASS** | 0 violations on clean DAG (6 edges), 0 on adversarial DAG (6 edges), 0 across all 45,000+ mock fits; injected $+10^{-3}$ violation caught |
| **Gate 9** | Frequentist coverage at `95%` & `99.7%` (5,000 mocks each for $\beta_{\rm true} \in \{0^\circ, 0.28^\circ\}$) | **PASS** | $\beta=0^\circ$: `94.78%` / `99.74%`; $\beta=0.28^\circ$: `94.88%` / `99.70%` (all within $0.8\sigma$ of nominal) |
| **Gate 10** | Anti-confusion guard catching misuse of $T_{\rm det}$ as exclusion/coverage at $\beta_{\rm true}=0.28^\circ$ | **PASS** | Misused $P(T_{\rm det} \le 3.84) = 0.0008$ vs $0.95$ flagged `AUDIT_FAIL_STAT_CONFUSION_CAUGHT` |
| **Gate 11** | Exact flat-angle degeneracy theorem $(\alpha_i+\delta, \beta-\delta, \psi_d-\delta)$ | **PASS** | Relative invariance residual across all 78 observed cross-spectra = $7.48\times 10^{-18}$ |
| **Gate 12** | Hardware safety RAM cap ($< 2,048$ MB) | **PASS** | Peak RSS = **173.5 MB** |

---

## 1. Exact Analytic Spin-2 Polarization Rotation Engine (`Spin2RotationEngine`)

### 1.1 Exact Finite-Angle Formulas (Sign Convention & Cross-Channel Asymmetry)
Adopting the standard CMB birefringence convention (HEALPix/COSMO; Minami et al. 2019; Minami & Komatsu 2020; Eskilt 2022/2026):
$$(E_{\ell m} \pm i B_{\ell m})' = e^{\pm 2i\theta}(E_{\ell m} \pm i B_{\ell m}), \qquad T'_{\ell m} = T_{\ell m},$$
so that $\mathbf{a}_{\ell m}^{(i)'} = \mathbf{U}(\theta_i)\mathbf{a}_{\ell m}^{(i)}$ with $\mathbf{U}(\theta) = \mathrm{diag}(1, \mathbf{O}(2\theta)) \in \mathrm{SO}(3)$ and $\mathbf{O}(2\theta) = \begin{pmatrix} \cos 2\theta & -\sin 2\theta \\ \sin 2\theta & \cos 2\theta \end{pmatrix}$.

For **arbitrary channel pairs** $(i, j)$ with angles $(\theta_i, \theta_j)$, statistical isotropy and reality guarantee $C_\ell^{X_i Y_j} = C_\ell^{Y_j X_i} \in \mathbb{R}$, **but for $i \neq j$ the $3\times 3$ matrix $\mathbf{C}_\ell^{(ij)}$ is NOT symmetric** ($C_\ell^{E_i B_j} \neq C_\ell^{B_i E_j}$, $C_\ell^{T_i E_j} \neq C_\ell^{E_i T_j}$, $C_\ell^{T_i B_j} \neq C_\ell^{B_i T_j}$). The exact finite-angle transformation $\mathbf{C}_\ell^{(ij)'} = \mathbf{U}(\theta_i)\mathbf{C}_\ell^{(ij)}\mathbf{U}(\theta_j)^T$ expands to all 9 ordered pairs (collapsing to 6 symmetric pairs for $i=j$), with $c_k = \cos 2\theta_k, s_k = \sin 2\theta_k$:
- $C^{T_i' T_j'} = C^{T_i T_j}$
- $C^{T_i' E_j'} = c_j C^{T_i E_j} - s_j C^{T_i B_j}$, $\quad C^{T_i' B_j'} = s_j C^{T_i E_j} + c_j C^{T_i B_j}$
- $C^{E_i' T_j'} = c_i C^{E_i T_j} - s_i C^{B_i T_j}$, $\quad C^{B_i' T_j'} = s_i C^{E_i T_j} + c_i C^{B_i T_j}$
- $C^{E_i' E_j'} = c_i c_j C^{E_i E_j} - c_i s_j C^{E_i B_j} - s_i c_j C^{B_i E_j} + s_i s_j C^{B_i B_j}$
- $C^{B_i' B_j'} = s_i s_j C^{E_i E_j} + s_i c_j C^{E_i B_j} + c_i s_j C^{B_i E_j} + c_i c_j C^{B_i B_j}$
- $C^{E_i' B_j'} = c_i s_j C^{E_i E_j} + c_i c_j C^{E_i B_j} - s_i s_j C^{B_i E_j} - s_i c_j C^{B_i B_j}$
- $C^{B_i' E_j'} = s_i c_j C^{E_i E_j} - s_i s_j C^{E_i B_j} + c_i c_j C^{B_i E_j} - c_i s_j C^{B_i B_j}$

#### Block-Diagonal $\mathrm{SO}(2)_{2\Delta_{ij}} \oplus \mathrm{SO}(2)_{2\Sigma_{ij}}$ Decomposition (Physical Separation Key)
Setting $\Delta_{ij} = \theta_i - \theta_j$ and $\Sigma_{ij} = \theta_i + \theta_j$:
- **Antisymmetric / Trace sector ($\beta$-independent for CMB since $\Delta_{ij}^{\rm CMB} = \alpha_i - \alpha_j$):**
  $$C^{E_i' E_j'} + C^{B_i' B_j'} = \cos(2\Delta_{ij})(C^{E_i E_j} + C^{B_i B_j}) + \sin(2\Delta_{ij})(C^{E_i B_j} - C^{B_i E_j})$$
  $$C^{E_i' B_j'} - C^{B_i' E_j'} = -\sin(2\Delta_{ij})(C^{E_i E_j} + C^{B_i B_j}) + \cos(2\Delta_{ij})(C^{E_i B_j} - C^{B_i E_j})$$
- **Symmetric / Difference sector (rotates by $2\Sigma_{ij}^{\rm CMB} = 2(\alpha_i + \alpha_j + 2\beta)$):**
  $$C^{E_i' E_j'} - C^{B_i' B_j'} = \cos(2\Sigma_{ij})(C^{E_i E_j} - C^{B_i B_j}) - \sin(2\Sigma_{ij})(C^{E_i B_j} + C^{B_i E_j})$$
  $$C^{E_i' B_j'} + C^{B_i' E_j'} = \sin(2\Sigma_{ij})(C^{E_i E_j} - C^{B_i B_j}) + \cos(2\Sigma_{ij})(C^{E_i B_j} + C^{B_i E_j})$$

Thus $C^{E_i' B_j'} - C^{B_i' E_j'}$ is **strictly independent of isotropic cosmic birefringence $\beta$** and isolates relative miscalibration $\alpha_i - \alpha_j$ plus asymmetric 3D line-of-sight frequency-decorrelated dust $EB$ ($C^{E_i B_j,\rm dust} \neq C^{B_i E_j,\rm dust}$).

### 1.2 Exact Multi-Frequency Minami–Komatsu Elimination (Form 1 & Form 2)
For $\mathbf{M}_\ell^{(ij)} = \mathbf{C}_\ell^{(ij),\rm obs} - \mathbf{N}_\ell^{(ij)} = \mathbf{O}(2\alpha_i+2\beta)\mathbf{C}_\ell^{\rm CMB}\mathbf{O}(2\alpha_j+2\beta)^T + \mathbf{O}(2\alpha_i)\mathbf{C}_\ell^{(ij),\rm fg}\mathbf{O}(2\alpha_j)^T$ with $C_\ell^{EB,\rm CMB}=0$:
- **Form 1 (Un-rotated, singularity-free, constant CMB template):**
  $$\cos 2\alpha_i \cos 2\alpha_j M_\ell^{E_i B_j} - \sin 2\alpha_i \sin 2\alpha_j M_\ell^{E_j B_i} - \cos 2\alpha_i \sin 2\alpha_j M_\ell^{E_i E_j} + \sin 2\alpha_i \cos 2\alpha_j M_\ell^{B_i B_j} = \frac{1}{2}\sin(4\beta)(C_\ell^{EE,\rm CMB} - C_\ell^{BB,\rm CMB}) + C_\ell^{E_i B_j,\rm fg}.$$
- **Form 2 (Minami & Komatsu 2020 explicit multi-frequency form, valid for $|\alpha_i \pm \alpha_j| < 45^\circ$):**
  $$M_\ell^{E_i B_j} = \frac{\sin(4\alpha_j)}{\cos(4\alpha_i)+\cos(4\alpha_j)} M_\ell^{E_i E_j} - \frac{\sin(4\alpha_i)}{\cos(4\alpha_i)+\cos(4\alpha_j)} M_\ell^{B_i B_j} + \frac{\sin(4\beta)}{2\cos(2\alpha_i + 2\alpha_j)}(C_\ell^{EE,\rm CMB} - C_\ell^{BB,\rm CMB}) + \frac{\cos 2\alpha_i \cos 2\alpha_j C_\ell^{E_i B_j,\rm fg} + \sin 2\alpha_i \sin 2\alpha_j C_\ell^{B_i E_j,\rm fg}}{\cos 2(\alpha_i+\alpha_j)\cos 2(\alpha_i-\alpha_j)}.$$
Because $\mathbf{r}_\ell^{\rm Form1} = \mathbf{A}_{\rm blk}(\boldsymbol{\alpha})\mathbf{r}_\ell^{\rm Form2}$ with invertible $2\times 2$ blocks $\mathbf{A}_{ij}$, their exact quadratic forms $\chi^2(\boldsymbol{\alpha},\beta) = \mathbf{r}^T \mathbf{V}(\boldsymbol{\alpha})^{-1}\mathbf{r}$ are **mathematically identical**!

### 1.3 Precision Verification Results
- **SymPy exact symbolic check:** All 19 residuals (8 non-trivial spectrum formulas, 4 sum/diff identities, 5 rotation invariants, Form 1 & Form 2 elimination) simplify identically to `"0"`.
- **50-digit `mpmath` check ($\alpha_i = 0.85^\circ, \alpha_j = -1.37^\circ, \beta = 0.28^\circ$):** Form 1 residual = $1.34\times 10^{-51}$, Form 2 residual = $1.20\times 10^{-50}$, invariant residual = $0.0$.
- **Float64 battery (1,000 random trials, $|\theta| \le 28.6^\circ$, plus direct complex $a_{\ell m}$ at $\ell=100$):**
  - Explicit vs matrix transform: $6.66\times 10^{-16}$
  - Sum/diff vs matrix transform: $8.88\times 10^{-16}$
  - Orthogonality / inverse recovery: $8.88\times 10^{-16}$
  - Group composition $\mathbf{U}(\theta_2)\mathbf{U}(\theta_1) = \mathbf{U}(\theta_1+\theta_2)$: $8.88\times 10^{-16}$
  - Relative invariants (sector norms, $TE^2+TB^2$, $\det$): $9.45\times 10^{-16}$
  - Minami–Komatsu Form 1 / Form 2 elimination: $4.00\times 10^{-16}$ / $6.38\times 10^{-16}$
  - Direct complex harmonic $(E_{\ell m}\pm i B_{\ell m})' = e^{\pm 2i\theta}(E_{\ell m}\pm i B_{\ell m})$: $8.33\times 10^{-17}$

### 1.4 Small-Angle Linearization Error Audit (CMB Reference $C^{EE}=30, C^{BB}=0.08, C^{TE}=80\,\mu\mathrm{K}^2, \beta=0.28^\circ$)

| $\alpha$ [deg] | $\theta=\alpha+\beta$ [deg] | $C^{BB}_{\rm exact}$ [$\mu\mathrm{K}^2$] | $C^{BB}_{\rm lin}$ [$\mu\mathrm{K}^2$] | **$BB$ Rel. Err [%]** | $EE$ Rel. Err [%] | $EB$ Rel. Err [%] | $TB$ Rel. Err [%] | MK $a_{ij}$ Rel. Err [%] | MK $c_\beta$ Rel. Err [%] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.1 | 0.38 | 0.08526 | 0.08000 | **6.17%** | 0.0175% | 0.0117% | 0.0029% | 0.0016% | 0.0039% |
| 0.3 | 0.58 | 0.09226 | 0.08000 | **13.29%** | 0.0409% | 0.0273% | 0.0068% | 0.0146% | 0.0156% |
| 0.5 | 0.78 | 0.10217 | 0.08000 | **21.70%** | 0.0740% | 0.0494% | 0.0124% | 0.0406% | 0.0546% |
| 0.8 | 1.08 | 0.12250 | 0.08000 | **34.70%** | 0.1419% | 0.0948% | 0.0237% | 0.1040% | 0.1496% |
| 1.0 | 1.28 | 0.13969 | 0.08000 | **42.73%** | 0.1994% | 0.1332% | 0.0333% | 0.1625% | 0.2372% |
| 1.5 | 1.78 | 0.19536 | 0.08000 | **59.05%** | 0.3860% | 0.2578% | 0.0644% | 0.3658% | 0.5415% |
| 2.0 | 2.28 | 0.26912 | 0.08000 | **70.27%** | 0.6344% | 0.4235% | 0.1056% | 0.6507% | 0.9669% |

**Key Wave 2 Audit Takeaway:** Because $C_\ell^{EE}/C_\ell^{BB} \sim 375$ at acoustic peaks, dropping the $O(\theta^2)$ $E\to B$ rotation leakage in a first-order linearized forward model induces a **21.7%–42.7% error in $C_\ell^{BB}$ at $\alpha = 0.5^\circ\text{–}1.0^\circ$** (and **59%–70%** at $1.5^\circ\text{–}2.0^\circ$), directly corrupting both forward $BB$ likelihoods and analytic $EB$ variance calculations.

---

## 2. Exact Full Multi-Frequency Covariance & Direct $a_{\ell m}$ Monte Carlo Verification

### 2.1 Positive-Definiteness & Off-Diagonal Structure (4 Channels: 100, 143, 217, 353 GHz)
For $N_{\rm ch} = 4$ channels with $(T, E, B)$ ($d = 12$ modes), there are $M = 12\times 13/2 = 78$ unique spectra ($M_{\rm pol} = 36$ polarization-only, $P = 12$ ordered cross-frequency $E_i B_j$ pairs). All covariance matrices are strictly symmetric and positive definite (Cholesky verified):
- Full $78\times 78$ $(T, E, B)$ covariance at $\ell=50$: $\lambda_{\min} = 1.413\times 10^{-11} > 0$, $\lambda_{\max} = 150.36$, $\|\mathbf{\Sigma} - \mathbf{\Sigma}^T\|_\infty = 0.0$.
- Polarization $36\times 36$ $(E, B)$ covariance: $\lambda_{\min} = 3.727\times 10^{-11} > 0$.
- Propagated $12\times 12$ Minami–Komatsu covariance $\mathbf{V}(\boldsymbol{\alpha}) = \mathbf{L}(\boldsymbol{\alpha})\mathbf{\Sigma}\mathbf{L}(\boldsymbol{\alpha})^T$: $\lambda_{\min} = 1.119\times 10^{-10} > 0$.
- **Off-diagonal correlation magnitudes (why diagonal approximations fail catastrophically):**
  - $\max |\rho(EE, EB)| = 0.0506$
  - $\max |\rho(BB, EB)| = 0.0334$
  - **$\max |\rho(E_i B_j, E_p B_q)|$ (inter-frequency cross-covariance) = $0.9923$!**

### 2.2 Direct Complex Spherical-Harmonic Realization Verification ($N_{\rm MC} = 10,000$ at $\ell = 50$)
We independently drew 10,000 realizations of unrotated complex $(T_{\ell m}, E_{\ell m}, B_{\ell m})$ for CMB, partially decorrelated Galactic dust ($\kappa_d = 0.02$), and instrumental noise obeying exact conjugate symmetry $a_{\ell,-m} = (-1)^m a_{\ell m}^*$, explicitly applied $(E_{\ell m}\pm i B_{\ell m})' = e^{\pm 2i\theta_i}(E_{\ell m}\pm i B_{\ell m})$ mode-by-mode, and formed $\hat C_\ell^{X_i Y_j} = \frac{1}{2\ell+1}\sum_{m=-\ell}^{\ell} a_{\ell m}^{X_i}(a_{\ell m}^{Y_j})^*$:
- **Mean recovery across all 78 spectra:** $\text{RMS } z = 0.971$, $\max |z| = 2.72$ (consistent with 78 correlated draws).
- **Whitened sample covariance $\mathbf{W} = \mathbf{\Sigma}^{-1/2}\hat{\mathbf{\Sigma}}_{\rm MC}\mathbf{\Sigma}^{-1/2}$:**
  - $\operatorname{Tr}(\mathbf{W}) / 78 = \mathbf{0.99811}$ (exact expectation: $1.0000$)
  - Eigenvalue support: $[\lambda_{\min}, \lambda_{\max}] = \mathbf{[0.8206, 1.1816]}$ vs Marchenko–Pastur edges $[0.8312, 1.1844]$.
  - All 3,081 unique covariance entries: $\text{RMS } z = 0.858$, fraction within $2\sigma = 97.86\%$.
- **Explicit off-diagonal block verification ($N_{\rm MC}=10,000$):**

| Off-Diagonal Covariance Pair | Analytic Exact | Direct $a_{\ell m}$ MC (10k) | $z$-score |
| :--- | :---: | :---: | :---: |
| $\operatorname{Cov}(E_0 E_1, E_0 B_1)$ | $-8.738\times 10^{-9}$ | $-4.846\times 10^{-9}$ | $+1.09$ |
| $\operatorname{Cov}(B_0 B_1, E_0 B_1)$ | $+6.270\times 10^{-10}$ | $+2.235\times 10^{-11}$ | $-0.55$ |
| $\operatorname{Cov}(E_2 E_3, E_2 B_3)$ | $-1.796\times 10^{-4}$ | $-1.938\times 10^{-4}$ | $-0.40$ |
| $\operatorname{Cov}(T_1 E_2, T_1 B_2)$ | $+3.303\times 10^{-5}$ | $+3.989\times 10^{-5}$ | $+0.30$ |
| $\operatorname{Cov}(E_0 B_1, E_1 B_2)$ (inter-freq) | $+7.341\times 10^{-7}$ | $+7.575\times 10^{-7}$ | $+2.15$ |
| $\operatorname{Cov}(E_0 B_1, E_2 B_3)$ (inter-freq) | $+1.290\times 10^{-5}$ | $+1.344\times 10^{-5}$ | $+2.51$ |

- **Exact $O(N_{\rm MC}^{-1/2})$ convergence scaling:**

| $N_{\rm MC}$ | Whitened RMS Error | $\text{RMS Error} \times \sqrt{N_{\rm MC}}$ |
| :---: | :---: | :---: |
| 500 | $0.04420$ | $0.9883$ |
| 2,000 | $0.02227$ | $0.9960$ |
| 10,000 | $0.01003$ | $1.0029$ |

### 2.3 Binned Bandpower ($\ell \in [50, 69]$), Form-1 vs Form-2 Equivalence, & Score-Cancellation Theorem
- Exact mode-weighted multi-$\ell$ bin covariance verified across 10,000 multi-$\ell$ draws: whitened $\operatorname{Tr}(\mathbf{W}_{\rm bin})/36 = 0.99809$, $\lambda \in [0.8923, 1.0988]$, mean $\chi^2_{\rm truth} = \mathbf{11.9988}$ (exact expectation: $12.000$).
- Constant-$C_\ell$ Knox bin approximation differs from exact bin-summed covariance by **5.34%** (Frobenius relative error) across $\ell \in [50, 69]$ due to steeply falling dust $C_\ell \propto \ell^{-2.42}$ — a key audit item for low-$\ell$ wide bins in Wave 2.
- **Form-1 vs Form-2 $\chi^2$ Equivalence:** Algebraically $\|\mathbf{L}_1 - \mathbf{A}_{\rm blk}\mathbf{L}_2\|_\infty = 6.94\times 10^{-18}$ and $\|\mathbf{V}_1 - \mathbf{A}_{\rm blk}\mathbf{V}_2\mathbf{A}_{\rm blk}^T\|/\|\mathbf{V}_1\| = 3.79\times 10^{-16}$. Across 10,000 draws in the dust-dominated $\ell \in [50, 69]$ bin ($\kappa(\mathbf{V}_{\rm eq}) = 1.99\times 10^5$), $\max|\chi^2_{\rm Form1} - \chi^2_{\rm Form2}| = 1.019\times 10^{-10}$ (relative error $\sim 3\times 10^{-12}$, right at the IEEE-754 floor $\epsilon_{\rm mach}\kappa(\mathbf{V}_{\rm eq})\chi^2$).
- **Exact Unbiased Score-Cancellation Theorem:** For $\chi^2(\boldsymbol{\alpha},\beta) = \mathbf{r}(\boldsymbol{\alpha},\beta)^T \mathbf{V}(\boldsymbol{\alpha})^{-1}\mathbf{r}(\boldsymbol{\alpha},\beta)$ **without** $+\ln\det\mathbf{V}(\boldsymbol{\alpha})$, the errors-in-variables derivative $2\mathbb{E}[(\partial\mathbf{r}/\partial\alpha_k)^T\mathbf{V}^{-1}\mathbf{r}]$ and covariance derivative $-\mathbb{E}[\mathbf{r}^T\mathbf{V}^{-1}(\partial\mathbf{V}/\partial\alpha_k)\mathbf{V}^{-1}\mathbf{r}]$ cancel identically, verified empirically on 10,000 draws ($\max|z_{\rm score}| = 0.53$).

---

## 3. Frequentist Coverage, $T_{\rm det}$ vs $T_{\rm excl}$, & Estimator Stress Tests (`RoundN1AuditChecker`)

### 3.1 Planck PR4 + ACT DR6-Grade Sensitivity Benchmark (5,000 Mocks Each; $\sigma(\hat\beta) \approx 0.056^\circ$)
Using a 10-bin ($\ell \in [51, 1490]$, $f_{\rm sky}=0.90$) 4-channel synthetic sky calibrated to Planck PR4 + ACT DR6 sensitivity ($\sigma(\hat\beta) = 0.0556^\circ$, matching Eskilt 2026 $\sigma = 0.057^\circ$) with $\boldsymbol{\alpha}_{\rm true} = [0.35^\circ, -0.45^\circ, 0.55^\circ, -0.80^\circ]$:

| True $\beta$ | Estimator | $\text{Bias}(\hat\beta)$ [deg] | $\sigma(\hat\beta)$ [deg] | **Two-Sided $T_{\rm FC}$ Cov 95%** [CP 95% CI] | **Cov 99.7%** (nom 0.9970) | **Cov $3\sigma$** (nom 0.9973) | One-Sided $T_{\rm excl}$ Cov 95% | Phys. Belt $q_{95}^{\rm FC}$ | Median $T_{\rm det}$ | $P(T_{\rm det} > 3.84)$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **$0.00^\circ$** | `exact_full` | $+0.0012 \pm 0.0008$ | $0.0558$ | **0.9478** [0.9413, 0.9538] | **0.9974** | **0.9976** | **0.9526** | **2.750** | $0.45$ | $0.0522$ (FPR) |
| **$0.00^\circ$** | `linearized_full` | $+0.0011 \pm 0.0008$ | $0.0558$ | 0.9484 [0.9419, 0.9544] | 0.9974 | 0.9976 | 0.9526 | 2.726 | $0.45$ | $0.0516$ (FPR) |
| **$0.00^\circ$** | **`exact_diag` (FAIL)** | $+0.0023 \pm 0.0011$ | $0.0788$ | **0.7440** [0.7317, 0.7561] | **0.9186** | **0.9218** | **0.8320** | 8.352 | $1.36$ | **0.2560** (5.1$\times$ FPR!) |
| **$0.28^\circ$** | `exact_full` | $+0.0005 \pm 0.0008$ | $0.0556$ | **0.9488** [0.9423, 0.9547] | **0.9970** | **0.9970** | **0.9502** | **3.868** | **25.32** | **0.9992** (Power) |
| **$0.28^\circ$** | `linearized_full` | $+0.0003 \pm 0.0008$ | $0.0556$ | 0.9484 [0.9419, 0.9544] | 0.9970 | 0.9970 | 0.9500 | 3.889 | 25.29 | 0.9992 (Power) |
| **$0.28^\circ$** | **`exact_diag` (FAIL)** | $-0.0010 \pm 0.0011$ | $0.0776$ | **0.7532** [0.7410, 0.7651] | **0.9266** | **0.9288** | **0.8320** | 10.644 | **36.96** | 0.9912 (Inflated!) |

**Three Critical Verification Findings from Table 3.1:**
1. **Strict Separation of $T_{\rm det}$ vs $T_{\rm FC}/T_{\rm excl}$:** At $\beta_{\rm true}=0.28^\circ$, the detection statistic $T_{\rm det} = \chi^2(0) - \chi^2_{\min}$ has median **$25.32$** ($99.92\%$ power at 95% CL, $97.96\%$ power at $3\sigma$), so $P(T_{\rm det} \le 3.84) = 0.0008$ — immediately caught by `detect_stat_confusion_guard` (`AUDIT_FAIL_STAT_CONFUSION_CAUGHT`). Meanwhile, the confidence-belt statistic at truth $T_{\rm FC}(0.28^\circ) = \chi^2(0.28^\circ) - \chi^2_{\min}$ maintains **exact `94.88%` and `99.70%` coverage**!
2. **Physical-Boundary Feldman–Cousins Belt ($\beta \ge 0$):** At the boundary $\beta_{\rm true} = 0^\circ$, the empirical 95% FC critical threshold is **$q_{95}^{\rm FC,phys} = 2.750$** (matching the exact Chernoff half-$\chi^2_1$ boundary value $2.7055$), smoothly transitioning in the interior ($\beta_{\rm true} = 0.28^\circ \approx 5\sigma$) to **$3.868$** (matching full $\chi^2_1 = 3.8415$).
3. **Catastrophic Failure of Diagonal-Only Covariance (`exact_diag`):** Dropping inter-frequency off-diagonal covariances degrades $\sigma(\hat\beta)$ by $+41\%$ ($0.0558^\circ \to 0.0788^\circ$), collapses 95% coverage to **`74.4%`**, inflates the $3\sigma$ null false-positive rate **29-fold** (from `0.24%` to **`7.82%`**), and artificially inflates median $T_{\rm det}$ at $\beta_{\rm true}=0.28^\circ$ from `25.32` ($5.03\sigma$) to `36.96` ($6.08\sigma$)!

### 3.2 First-Principles Discovery: Low-Dust-SNR Bartlett/Godambe Inflation (1,000 Mocks)
When the 353 GHz dust-anchoring SNR is weak (clean high-latitude BICEP-like dust $D_{80}^{EE,353}=55\,\mu\mathrm{K}^2$, Planck-only noise `[115, 70, 105, 430]` $\mu\mathrm{K}\cdot\mathrm{arcmin}$, $f_{\rm sky}=0.70 \Rightarrow \sigma(\hat\beta) = 0.652^\circ$), the Minami–Komatsu $\chi^2(\boldsymbol{\alpha},\beta)$ behaves as a quasi-likelihood whose score variance $\mathbf{J}$ exceeds expected curvature $\mathbf{I}$ due to noisy $\hat C_\ell^{EE}$ entering $\partial \mathbf{r}/\partial \alpha_k$:
- Observed $\mathbb{E}[T_{\rm FC}(0)] = \mathbf{1.108}$ (vs asymptotic $1.000$), causing naive Wilks $\Delta\chi^2 \le 3.8415$ intervals to **under-cover** at **`93.0%`** ($z = -2.90\sigma$, and `93.22%` on 5,000 mocks in our pre-run diagnostic!).
- Empirical split-half Feldman–Cousins calibration ($q_{95}^{\rm FC} = 4.516$) restores holdout coverage to **`96.4%`** (consistent with $\ge 95\%$!).
- **Wave 2 Audit Rule:** Any small-patch or clean-sky high-$|b|$ split analysis with weak dust-anchoring SNR MUST use mock-calibrated Feldman–Cousins thresholds rather than raw Wilks $\Delta\chi^2$.

### 3.3 Large-Angle Finite-Rotation & Mis-Specified Likelihood Stress Test
#### Deterministic Noiseless Bias Table ($\beta_{\rm true} = 0.28^\circ$)

| Miscalibration Config $\boldsymbol{\alpha}_{\rm true}$ [deg] | `exact_full` $\Delta\beta$ [deg] | `linearized_full` $\Delta\beta$ [deg] | `linearized_full` $\max|\Delta\alpha|$ [deg] | `exact_lndet` $\Delta\beta$ [deg] |
| :--- | :---: | :---: | :---: | :---: |
| `[0.35, -0.45, 0.55, -0.80]` | $-2.0\times 10^{-16}$ | $-0.00019$ | $0.00063$ | $-0.00039$ |
| `[0.80, 1.00, 1.10, 1.40]` | $+9.9\times 10^{-17}$ | **$-0.00192$** | **$0.00393$** | $-0.00039$ |
| `[1.50, 1.80, 2.00, 2.20]` | $+1.3\times 10^{-15}$ | **$-0.00513$** | **$0.01609$** | $-0.00039$ |
| `[0.90, -1.10, 1.25, -1.50]` | $+2.1\times 10^{-15}$ | $-0.00008$ | **$0.00550$** | $-0.00039$ |

- On 2,000 noisy paired mocks at $\boldsymbol{\alpha}_{\rm true} = [0.80^\circ, 1.00^\circ, 1.10^\circ, 1.40^\circ]$, $\beta_{\rm true} = 0.28^\circ$:
  - `exact_full`: bias $+0.00118 \pm 0.00125^\circ$, cov95 = **0.9495**, cov99.7 = **0.9960**, $\sigma_\beta = 0.0560^\circ$.
  - `linearized_full`: paired shift relative to `exact_full` is **$-0.00195^\circ$** (matching the deterministic $-0.00192^\circ$ bias to 3 significant figures!), with $\max|\text{bias}(\alpha)| = 0.00331^\circ$.
  - `exact_diag` and `naive_diag_sigma` (zeroing all off-diagonals of $\mathbf{\Sigma}$): BOTH catastrophically fail coverage (**`74.15%` / `74.25%`** at 95% CL; **`91.75%` / `91.80%`** at 99.7% CL), inflate $\sigma_\beta$ to $0.0794^\circ$, and inflate median $T_{\rm det}$ from `25.51` to `36.88` / `36.12`.
  - `exact_lndet`: exhibits persistent deterministic bias ($-0.00039^\circ$ even at zero noise) from violating the exact Minami–Komatsu score-cancellation theorem.

---

## 4. Flat-Angle Degeneracy Theorem, Identifiable Nested DAG, & Adversarial $\beta_{\rm true} \equiv 0$ Dust-$EB$ Stress Test

1. **Exact Flat-Angle Degeneracy Theorem (Verified to $7.48\times 10^{-18}$):** Under $(\alpha_i, \beta, \psi_d) \mapsto (\alpha_i + \delta, \beta - \delta, \psi_d - \delta)$, every single one of the 78 observed cross-spectra $C_\ell^{X_i Y_j,\rm obs}$ is **identically invariant**. Consequently, an unconstrained achromatic dust angle $\psi_d$ with identical $(EE-BB)$ shape CANNOT be separated from $\beta$ without external priors, filament conditioning (e.g., HI4PI), or scale/frequency-dependent breaking.
2. **Identifiable 6-Model Nested DAG (`tol = 1e-6`, 0/6 violations on both mocks; negative unit test catches $+10^{-3}$ violation):**

| Model ($k$ params) | Clean Signal Mock ($\beta_{\rm true} = 0.28^\circ$, dust $EB = 0$) | Adversarial Null Mock ($\beta_{\rm true} \equiv 0^\circ$, $\psi_d^{\rm tilt} = -0.35^\circ$, $\eta_{\rm asym} = +0.25^\circ$) |
| :--- | :--- | :--- |
| `M0_null` ($k=0$) | $\chi^2 = 13435.42$ | $\chi^2 = 11679.43$ |
| `M1_alpha_only` ($k=4$) | $\chi^2 = 154.55$ ($\Delta\chi^2 = 13280.87$) | $\chi^2 = 191.34$ ($\Delta\chi^2 = 11488.09$) |
| `M2_alpha_beta` ($k=5$) | $\chi^2 = 127.62$, $\hat\beta = \mathbf{0.286^\circ}$ ($\Delta\chi^2 = 26.92$, **$5.19\sigma$**) | $\chi^2 = 117.23$, $\hat\beta = \mathbf{+0.481^\circ}$ ($\Delta\chi^2 = 74.10$, **$8.61\sigma$ FAKE POSITIVE!**) |
| `M1d_alpha_dustScale` ($k=5$, $\beta\equiv 0$) | $\chi^2 = 131.00$ (worse than `M2` by $+3.38$) | $\chi^2 = \mathbf{103.45}$ (**beats `M2` by $\Delta\chi^2 = 13.79$!**) |
| `M3_alpha_beta_dustScale` ($k=6$) | $\chi^2 = 127.03$, $\hat\beta = 0.215^\circ$ (`M2`$\to$`M3` $\Delta\chi^2 = 0.59$, $p=0.44$; `M1d`$\to$`M3` $\Delta\chi^2=3.97$, $p=0.046$) | $\chi^2 = 102.51$, $\hat\beta = \mathbf{0.108^\circ}$ (`M2`$\to$`M3` $\Delta\chi^2 = \mathbf{14.72}$, $3.84\sigma$; **`M1d`$\to$`M3` $\Delta\chi^2 = 0.94$, $0.97\sigma$, $p=0.33$ — $\beta$ collapses!**) |
| `M4_alpha_beta_dustScaleAsym` ($k=7$) | $\chi^2 = 125.73$, $\hat\beta = 0.156^\circ$ ($\Delta\chi^2 = 1.30$, $p=0.25$) | $\chi^2 = 102.07$, $\hat\beta = \mathbf{0.074^\circ}$ ($\Delta\chi^2 = 0.44$, $p=0.51$) |

This directly demonstrates the core Topic N1 falsification diagnostic: naive Minami–Komatsu (`M2`) suffers an **$8.6\sigma$ false positive ($\hat\beta = +0.481^\circ$)** on a $\beta_{\rm true} \equiv 0^\circ$ scale-tilted/frequency-twisted Galactic dust sky, while the nested DAG (`M1d` vs `M2` vs `M3`) immediately diagnoses the dust $EB$ ($\Delta\chi^2 = 14.72$, $3.84\sigma$) and collapses the residual $\beta$ significance to $0.97\sigma$!

---

## 5. Wave 2 Readiness Checklist (For Auditing Blue Team / Seat 2 & Seat 1 Public Data)
`wave1_verifier_harness.py` exports reusable classes (`Spin2RotationEngine`, `FullKnoxCovarianceEngine`, `MultiFreqBirefringenceSolver`, `RoundN1AuditChecker`) ready to immediately verify in Wave 2:
1. Frozen public data file integrity (`CHARTER.md` self-test verified: 3,410 bytes, 22 lines, SHA-256 `059b267b...60e1ec`) on all Planck PR4/PR3, ACT DR6, WMAP, and HI4PI downloaded tables.
2. Exact finite-angle vs small-angle re-computation of Seat 2's $\hat\beta$, $\hat\alpha_i$, and $\chi^2$ values across all frequency combinations and multipole splits.
3. Strict nested monotonicity audit (`tol = 1e-6`) across Seat 2's entire model hierarchy.
4. Full off-diagonal covariance & Feldman–Cousins empirical coverage verification (explicitly guarding against diagonal-covariance significance inflation, $+\ln\det\mathbf{V}$ bias, low-dust-SNR Bartlett inflation, and $T_{\rm det}$/$T_{\rm excl}$ confusion).
