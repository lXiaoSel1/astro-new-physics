# Topic N1 (Wave 1, Seat N1-2 — Blue Team Main Lead)
# First-Principles Mathematical Framework, Exact Identifiability & Degeneracy Rank Theorems, and Multi-Frequency Estimator Architecture for Cosmic Birefringence

- **Seat:** `N1-2` (Blue Team Main Lead), `dot-six-agent-research` v2.3
- **Workspace:** `d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-2\`
- **Companion Code & Verified Machine Output:**
  - `wave1_birefringence_engine.py` (self-contained Python 3.12 / NumPy / SciPy engine, CPU-only `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`)
  - `wave1_blue_results.json` (complete numerical audit, unit tests, rank tables, and synthetic benchmarks)
- **Strict Provenance & Zero-Hype Boundary:**
  - **Analytical theorems** in Sections 1–4 are exact mathematical derivations verified symbolically (`SymPy`) and numerically to machine precision ($\le 10^{-13}$).
  - **ALL numerical datasets and benchmarks (`B1`–`B4`, rank tables, MC runs)** in Wave 1 are **SYNTHETIC** fiducial benchmarks calibrated to published nominal Planck HFI / ACT DR6 / WMAP specifications. **ZERO claims on real public CMB sky maps are made in Wave 1.** The `MultiFreqDataset` / `BinData` architecture is designed to directly ingest Seat `N1-1`'s downloaded real public spectra, masks, and covariance matrices in Wave 2.

---

## 0. Explicit Conventions & Units

1. **Polarization Angle Sign Convention (COSMO / HEALPix vs. IAU):**
   Throughout this framework we adopt the standard CMB (`COSMO`/`HEALPix`, Minami & Komatsu 2020; Diego-Palazuelos et al. 2022; Eskilt 2022) convention for spin-$\pm 2$ linear polarization:
   $$(Q \pm i U)(\hat{\mathbf{n}}) = \sum_{\ell m} \left(E_{\ell m} \pm i B_{\ell m}\right)\,{}_{\pm 2}Y_{\ell m}(\hat{\mathbf{n}}).$$
   Under a rotation of the linear polarization plane by angle $\theta$ such that $(Q \pm iU)_{\rm obs} = (Q \pm iU)_{\rm true}\,e^{\pm 2i\theta}$:
   $$\begin{pmatrix} E_{\ell m}^o \\ B_{\ell m}^o \end{pmatrix} = \mathbf{R}(2\theta)\begin{pmatrix} E_{\ell m} \\ B_{\ell m} \end{pmatrix}, \qquad \mathbf{R}(\varphi) \equiv \begin{pmatrix} \cos\varphi & -\sin\varphi \\ \sin\varphi & \cos\varphi \end{pmatrix} \in SO(2).$$
   Hence a positive rotation $\theta > 0$ produces a **positive** $EB$ cross-spectrum $C_\ell^{EB,o} = +\frac{1}{2}\sin(4\theta)(C_\ell^{EE} - C_\ell^{BB})$ whenever $C_\ell^{EE} > C_\ell^{BB}$.
   *Wave 2 Ingestion Warning:* In the IAU convention, $U_{\rm IAU} = -U_{\rm COSMO}$, which sends $B_{\ell m} \to -B_{\ell m}$, $C_\ell^{EB} \to -C_\ell^{EB}$, $C_\ell^{TB} \to -C_\ell^{TB}$, and $\theta \to -\theta$. Every real map/spectrum ingested in Wave 2 must have its polarization convention verified explicitly before cross-correlating across experiments.

2. **Units & Thermodynamic Conversions:**
   All power spectra $C_\ell$ and bandpowers $D_\ell \equiv \ell(\ell+1)C_\ell/(2\pi)$ are expressed in thermodynamic CMB temperature units $\mu\text{K}_{\rm CMB}^2$ with $T_{\rm CMB} = 2.7255\text{ K}$. Converting specific intensity $I_\nu$ or Rayleigh–Jeans brightness temperature $T_{\rm RJ}(\nu)$ to thermodynamic $\Delta T_{\rm CMB}$ uses the exact Planck derivative ($x \equiv h\nu/(k_B T_{\rm CMB})$):
   $$\frac{\partial B_\nu}{\partial T}\Big|_{T_{\rm CMB}} = \frac{2 k_B \nu^2}{c^2}\,\frac{x^2 e^x}{(e^x - 1)^2}, \qquad \frac{\Delta T_{\rm CMB}}{\Delta T_{\rm RJ}} = \frac{(e^x - 1)^2}{x^2 e^x} \xrightarrow{\nu \to 0} 1.$$
   (Unit test check at $\nu = 1\text{ MHz}$: $\Delta T_{\rm CMB}/\Delta T_{\rm RJ} = 1.0000000000258$.)
   Angles $(\alpha_i, \beta_i, \psi_\ell)$ are computed in radians internally and reported in degrees.

---

## 1. First-Principles Field-Theoretic Derivation of Cosmic Birefringence

Consider an electromagnetic field $A_\mu$ (field strength $F_{\mu\nu} = \partial_\mu A_\nu - \partial_\nu A_\mu$, dual $\tilde{F}^{\mu\nu} = \frac{1}{2}\epsilon^{\mu\nu\rho\sigma}F_{\rho\sigma}$ with $\epsilon^{0123} = +1/\sqrt{-g}$) coupled to a parity-odd pseudoscalar (axion-like or quintessence) field $\phi(x)$ via the lowest-dimension ($d=5$) gauge-invariant Chern–Simons operator in a spatially flat FLRW spacetime $ds^2 = a^2(\eta)(d\eta^2 - d\mathbf{x}^2)$:
$$\mathcal{S} = \int d^4x\,\sqrt{-g}\left[-\frac{1}{4}F_{\mu\nu}F^{\mu\nu} - \frac{1}{4}g_{\phi\gamma}\,\phi\,F_{\mu\nu}\tilde{F}^{\mu\nu} + \frac{1}{2}g^{\mu\nu}(\partial_\mu\phi)(\partial_\nu\phi) - V(\phi)\right].$$
Because Maxwell electrodynamics and the Chern–Simons term are classically Weyl-invariant in 4D ($\sqrt{-g}\,g^{\mu\rho}g^{\nu\sigma}F_{\mu\nu}F_{\rho\sigma} = \eta^{\mu\rho}\eta^{\nu\sigma}F_{\mu\nu}F_{\rho\sigma}$ and $\sqrt{-g}\,\epsilon^{\mu\nu\rho\sigma} = [\mu\nu\rho\sigma]_{\rm Levi\text{-}Civita}$), the scale factor $a(\eta)$ cancels identically in the photon equations of motion in conformal coordinates $(\eta, \mathbf{x})$:
$$\partial_\mu F^{\mu\nu} + g_{\phi\gamma}(\partial_\mu \phi)\tilde{F}^{\mu\nu} = 0, \qquad \partial_\mu \tilde{F}^{\mu\nu} = 0,$$
where indices are raised with the Minkowski metric $\eta^{\mu\nu} = \operatorname{diag}(+1,-1,-1,-1)$. Choosing radiation gauge $A_0 = 0$, $\nabla\cdot\mathbf{A} = 0$ and transforming to spatial Fourier modes $\mathbf{A}(\eta, \mathbf{k}) = \sum_{\lambda = \pm} A_\lambda(\eta, \mathbf{k})\,\mathbf{e}_\lambda(\hat{\mathbf{k}})$ in the circular-polarization helicity basis ($i\hat{\mathbf{k}} \times \mathbf{e}_\pm = \pm \mathbf{e}_\pm$) yields the exact helicity-split wave equation:
$$\left[\partial_\eta^2 + k^2 \pm g_{\phi\gamma} k\left(\phi' + \hat{\mathbf{k}}\cdot\nabla\phi\right)\right] A_\pm(\eta, \mathbf{k}) = 0,$$
where primes denote conformal-time derivatives $\partial_\eta$. In the geometric-optics (WKB) limit $k \gg |\phi'/\phi|, |\nabla\phi/\phi|, \mathcal{H}$ (satisfied by CMB photons by $> 25$ orders of magnitude since $k_{\rm CMB}/\mathcal{H}_0 \sim 10^{29}$), the dispersion relation is:
$$\omega_\pm(k) = k \sqrt{1 \pm \frac{g_{\phi\gamma}}{k}\frac{d\phi}{d\eta}\Big|_{\rm ray}} = k \pm \frac{1}{2}g_{\phi\gamma}\frac{d\phi}{d\eta}\Big|_{\rm ray} + \mathcal{O}\left(\frac{g_{\phi\gamma}^2(\phi')^2}{k}\right),$$
where $\frac{d\phi}{d\eta}\big|_{\rm ray} = \phi' + \hat{\mathbf{k}}\cdot\nabla\phi$ is the total derivative along the null geodesic. Integrating the phase difference $\Delta\Phi_+ - \Delta\Phi_-$ from emission at conformal time $\eta_{\rm emit}$ along direction $\hat{\mathbf{n}}$ to observation at $\eta_0$ rotates the plane of linear polarization by:
$$\beta(\hat{\mathbf{n}}, \eta_{\rm emit}) = \frac{1}{2}\int_{\eta_{\rm emit}}^{\eta_0} (\omega_+ - \omega_-)\,d\eta = \frac{1}{2}g_{\phi\gamma}\int_{\eta_{\rm emit}}^{\eta_0} \frac{d\phi}{d\eta}\Big|_{\rm ray}\,d\eta = \frac{1}{2}g_{\phi\gamma}\left[\phi(\eta_0, \mathbf{x}_0) - \phi(\eta_{\rm emit}, \mathbf{x}_{\rm emit})\right].$$

**Key First-Principles Physical Properties:**
1. **Strict Achromaticity:** Because $\omega_+ - \omega_- = g_{\phi\gamma}\frac{d\phi}{d\eta}$ is **independent of photon wavenumber $k$** to $\mathcal{O}(k^{-2})$, dimension-5 Chern–Simons birefringence is strictly **frequency-independent**: $\beta(\nu) \equiv \beta$ (i.e., power-law index $p = 0$ in $\beta(\nu) = \beta_0(\nu/\nu_0)^p$). By contrast:
   - Magneto-ionic Faraday rotation scales as $\beta_{\rm FR}(\nu) = {\rm RM}\cdot c^2/\nu^2 \propto \nu^{-2}$ ($p = -2$);
   - Higher-dimension Lorentz-violating SME operators of mass dimension $d \ge 5$ scale as $\beta_d(\nu) \propto \nu^{d-4}$ ($p = d-4 \ge 1$).
2. **Topological Endpoint Dependence & Redshift Selectivity:** For a homogeneous field $\phi(\eta)$, $\beta(z_{\rm emit}) = \frac{1}{2}g_{\phi\gamma}[\phi(0) - \phi(z_{\rm emit})]$ depends ONLY on the field excursion between emission and today:
   - **Galactic foregrounds** ($z_{\rm fg} \approx 0$, distance $\sim 1\text{ kpc}$, $\Delta\eta/\eta_0 \sim 10^{-7}$) experience **zero** cosmic birefringence ($\beta_{\rm fg} = 0$).
   - **CMB photons** emitted at **recombination** ($z_{\rm rec} \approx 1090$, multipoles $\ell \gtrsim 50$) experience $\beta_{\rm rec} = \frac{1}{2}g_{\phi\gamma}[\phi(0) - \phi(z_{\rm rec})]$, whereas photons scattered at **reionization** ($z_{\rm reio} \approx 7.7$, multipoles $\ell \lesssim 20$) experience $\beta_{\rm reio} = \frac{1}{2}g_{\phi\gamma}[\phi(0) - \phi(z_{\rm reio})]$.
3. **Natural Dimensionless Scale:** For a QCD-like or string axion anomaly coupling $g_{\phi\gamma} = c_{\phi\gamma}\frac{\alpha_{\rm EM}}{2\pi f_a}$:
   $$\beta = \frac{c_{\phi\gamma}\alpha_{\rm EM}}{4\pi}\frac{\Delta\phi}{f_a} = 0.033272^\circ \, c_{\phi\gamma}\left(\frac{\Delta\phi}{f_a}\right).$$
   Thus $\beta \approx 0.28^\circ$ requires $c_{\phi\gamma}(\Delta\phi/f_a) \approx 8.42$.

---

## 2. Exact Finite-Angle Multi-Frequency $E/B$ Framework & Statistical Theorems

### 2.1 Exact Finite-Angle Master Matrix Equation

Consider $N_\nu$ frequency channels ($\nu_1, \dots, \nu_{N_\nu}$), each with an arbitrary instrumental polarization-angle miscalibration $\alpha_i$ (acting on the entire observed sky: CMB + foregrounds) and a general channel- and multipole-dependent cosmological rotation $\beta_{\ell,i}$ (acting exclusively on the CMB, allowing tests of both achromaticity $\beta_{\ell,i} \equiv \beta_\ell$ and tomography $\beta_{\ell,i} \equiv \beta(\ell)$):
$$\begin{pmatrix} E_{i,\ell m}^o \\ B_{i,\ell m}^o \end{pmatrix} = \mathbf{R}(2\alpha_i + 2\beta_{\ell,i}) \begin{pmatrix} E_{\ell m}^{\rm CMB} \\ B_{\ell m}^{\rm CMB} \end{pmatrix} + \mathbf{R}(2\alpha_i) \begin{pmatrix} E_{i,\ell m}^{\rm fg} \\ B_{i,\ell m}^{\rm fg} \end{pmatrix} + \begin{pmatrix} n_{E,i,\ell m} \\ n_{B,i,\ell m} \end{pmatrix}.$$
Assuming statistical independence of CMB, foregrounds, and instrumental noise, the exact $2 \times 2$ cross-spectrum matrix between channels $i$ and $j$ is:
$$\mathbf{C}_\ell^{ij,o} \equiv \begin{pmatrix} C_\ell^{E_i E_j,o} & C_\ell^{E_i B_j,o} \\ C_\ell^{B_i E_j,o} & C_\ell^{B_i B_j,o} \end{pmatrix} = \mathbf{R}(2\alpha_i + 2\beta_{\ell,i})\,\mathbf{C}_\ell^{\rm CMB}\,\mathbf{R}(-2\alpha_j - 2\beta_{\ell,j}) + \mathbf{R}(2\alpha_i)\,\mathbf{C}_\ell^{ij,\rm fg}\,\mathbf{R}(-2\alpha_j) + \mathbf{N}_\ell^{ij},$$
where $C_\ell^{B_i E_j} \equiv C_\ell^{E_j B_i}$, $\mathbf{C}_\ell^{\rm CMB} = \operatorname{diag}(C_\ell^{EE,\rm CMB}, C_\ell^{BB,\rm CMB})$ (assuming zero intrinsic parity-violating CMB $EB$ before propagation), and $\mathbf{N}_\ell^{ij} = \mathbf{0}$ in expectation for all cross-frequency pairs ($i \neq j$) and for same-frequency cross-split estimators ($i_A \times i_B$, as in Planck PR4 A/B detsets and ACT DR6 splits).

Left-multiplying by $\mathbf{R}(-2\alpha_i)$ and right-multiplying by $\mathbf{R}(2\alpha_j) = \mathbf{R}(-2\alpha_j)^T$ yields the **exact non-perturbative master identity** (verified symbolically via `SymPy`):
$$\mathbf{R}(-2\alpha_i)\left(\mathbf{C}_\ell^{ij,o} - \mathbf{N}_\ell^{ij}\right)\mathbf{R}(2\alpha_j) = \mathbf{R}(2\beta_{\ell,i})\,\mathbf{C}_\ell^{\rm CMB}\,\mathbf{R}(-2\beta_{\ell,j}) + \mathbf{C}_\ell^{ij,\rm fg}. \tag{1}$$

### 2.2 Exact Orthogonal Symmetric / Antisymmetric Block-Diagonalization

Decompose the observed cross-spectra for $i < j$ into the Frobenius-orthonormal symmetric/antisymmetric basis:
$$S_\ell^{ij,o} \equiv \frac{1}{2}\left(C_\ell^{E_i B_j,o} + C_\ell^{B_i E_j,o}\right), \qquad A_\ell^{ij,o} \equiv \frac{1}{2}\left(C_\ell^{E_i B_j,o} - C_\ell^{B_i E_j,o}\right),$$
and similarly decompose the foreground $EB$ spectrum into $S_\ell^{ij,\rm fg} \equiv \frac{1}{2}(C_\ell^{E_i B_j,\rm fg} + C_\ell^{B_i E_j,\rm fg})$ and $A_\ell^{ij,\rm fg} \equiv \frac{1}{2}(C_\ell^{E_i B_j,\rm fg} - C_\ell^{B_i E_j,\rm fg})$. Taking the sum and difference of the $(1,2)$ and $(2,1)$ entries of Eq. (1) **decouples the $4 \times 4$ $SO(4)$ conjugation into two strictly orthogonal $2 \times 2$ rotations** (verified symbolically to exact zero in `SymPy`):

1. **Exact Finite-Angle Symmetric Channel** (all pairs $i \le j$, with $S_\ell^{ii,o} = C_\ell^{E_i B_i,o}$):
   $$\mathcal{S}_\ell^{ij}(\alpha_i, \alpha_j) \equiv \cos(2\alpha_i + 2\alpha_j)\,S_\ell^{ij,o} - \frac{1}{2}\sin(2\alpha_i + 2\alpha_j)\left(C_\ell^{E_i E_j,o} - C_\ell^{B_i B_j,o}\right) = \frac{1}{2}\sin(2\beta_{\ell,i} + 2\beta_{\ell,j})\left(C_\ell^{EE,\rm CMB} - C_\ell^{BB,\rm CMB}\right) + S_\ell^{ij,\rm fg}. \tag{2a}$$
2. **Exact Finite-Angle Antisymmetric Channel** (cross-frequency pairs $i < j$):
   $$\mathcal{A}_\ell^{ij}(\alpha_i, \alpha_j) \equiv \cos(2\alpha_j - 2\alpha_i)\,A_\ell^{ij,o} - \frac{1}{2}\sin(2\alpha_j - 2\alpha_i)\left(C_\ell^{E_i E_j,o} + C_\ell^{B_i B_j,o}\right) = \frac{1}{2}\sin(2\beta_{\ell,j} - 2\beta_{\ell,i})\left(C_\ell^{EE,\rm CMB} + C_\ell^{BB,\rm CMB}\right) + A_\ell^{ij,\rm fg}. \tag{2b}$$

**Physical Significance of Eq. (2b):**
- Under **achromatic** birefringence ($\beta_{\ell,i} \equiv \beta_\ell$), $\sin(2\beta_{\ell,j} - 2\beta_{\ell,i}) \equiv 0$ identically at all angles.
- Under **single-SED** Galactic dust ($M = 1$, $C_\ell^{E_i B_j,\rm dust} = f_1(\nu_i)f_1(\nu_j)C_\ell^{E_1 B_1}$), $A_\ell^{ij,\rm fg} \equiv 0$ identically at all angles.
- Therefore, **$\mathcal{A}_\ell^{ij}(\alpha_i,\alpha_j)$ is an exact finite-angle, $\beta$-free, single-SED-dust-free null observable** that simultaneously (i) anchors all $N_\nu - 1$ relative miscalibration angles $(\alpha_j - \alpha_i)$, (ii) directly detects chromatic birefringence $(\beta_j - \beta_i \neq 0)$, and (iii) directly detects 3D line-of-sight frequency-decorrelated magnetic-field-twisted dust $A_\ell^{ij,\rm fg} \neq 0$!
- Dividing Eqs. (2a)–(2b) by $\cos(2\alpha_i + 2\alpha_j)$ and $\cos(2\alpha_j - 2\alpha_i)$ and recombining recovers the exact Minami–Komatsu (2020) / Diego-Palazuelos et al. (2022) / Eskilt (2022) solved-for-$(EB, BE)$ equations with Jacobian determinant $\det\mathbf{J}_{\rm MK}^{-1} = \prod_{i} \cos(4\alpha_i) \prod_{i<j} \cos(2\alpha_i+2\alpha_j)\cos(2\alpha_j-2\alpha_i)$, whereas Eqs. (2a)–(2b) are **singularity-free for all angles** and **Frobenius-orthonormal**.

### 2.3 Theorem 2.1: Exact Equivalence of Full Profile Likelihood, Annihilator $\chi^2$, and the Unimodular Marginal Determinant Identity

At multipole bin $b$, let $\mathbf{x}_b \in \mathbb{R}^{D_b}$ stack all observed spectra ($[EE, BB, EB]$ for $i=j$, $[EE, BB, EB, BE]$ for $i<j$) with Wishart covariance $\mathbf{\Sigma}_b \succ 0$. The generative expectation is $\boldsymbol{\mu}_b = \mathbf{m}_b^{\rm full}(\alpha, \beta, \mathbf{G}^{\rm fg}) + \mathbf{U}_b(\alpha)\boldsymbol{\theta}_b^{\rm fg}$, where $\boldsymbol{\theta}_b^{\rm fg} \in \mathbb{R}^{K_b}$ ($K_b = 2 N_{{\rm pairs},b}$) are the completely unconstrained foreground $(EE, BB)$ spectra and $\mathbf{U}_b(\alpha)$ is their exact rotation design matrix. Let $\mathbf{A}_b(\alpha) \in \mathbb{R}^{R_b \times D_b}$ ($R_b = D_b - K_b$) be the annihilator of Eqs. (2a)–(2b), satisfying $\mathbf{A}_b(\alpha)\mathbf{U}_b(\alpha) \equiv \mathbf{0}$, with residual $\mathbf{v}_b \equiv \mathbf{A}_b(\alpha)\mathbf{x}_b - \mathbf{m}_b^{\rm RHS}$ and transformed covariance $\mathbf{M}_b(\alpha) \equiv \mathbf{A}_b(\alpha)\mathbf{\Sigma}_b\mathbf{A}_b(\alpha)^T$.

**Theorem 2.1:**
1. *(Exact Profile-Likelihood Equivalence):* For ANY invertible row transformation $\mathbf{J}(\alpha)$ (including $\mathbf{A}_{\rm rot}$ and $\mathbf{A}_{\rm MK} = \mathbf{J}_{\rm MK}\mathbf{A}_{\rm rot}$):
   $$\min_{\boldsymbol{\theta}_b^{\rm fg} \in \mathbb{R}^{K_b}} \left(\mathbf{x}_b - \mathbf{m}_b^{\rm full} - \mathbf{U}_b\boldsymbol{\theta}_b^{\rm fg}\right)^T \mathbf{\Sigma}_b^{-1} \left(\mathbf{x}_b - \mathbf{m}_b^{\rm full} - \mathbf{U}_b\boldsymbol{\theta}_b^{\rm fg}\right) \equiv \mathbf{v}_b^T \mathbf{M}_b(\alpha)^{-1}\mathbf{v}_b \equiv \mathbf{v}_{{\rm MK},b}^T \mathbf{M}_{{\rm MK},b}(\alpha)^{-1}\mathbf{v}_{{\rm MK},b}.$$
   *Proof:* Both $\mathbf{\Sigma}_b^{1/2}[\mathbf{\Sigma}_b^{-1} - \mathbf{\Sigma}_b^{-1}\mathbf{U}_b(\mathbf{U}_b^T\mathbf{\Sigma}_b^{-1}\mathbf{U}_b)^{-1}\mathbf{U}_b^T\mathbf{\Sigma}_b^{-1}]\mathbf{\Sigma}_b^{1/2}$ and $\mathbf{\Sigma}_b^{1/2}\mathbf{A}_b^T(\mathbf{A}_b\mathbf{\Sigma}_b\mathbf{A}_b^T)^{-1}\mathbf{A}_b\mathbf{\Sigma}_b^{1/2}$ are symmetric idempotent orthogonal projectors onto $[\operatorname{col}(\mathbf{\Sigma}_b^{-1/2}\mathbf{U}_b)]^\perp = \operatorname{row}(\mathbf{A}_b\mathbf{\Sigma}_b^{1/2})$, which is unique. $\square$
   *(Numerical check at large finite angles $\alpha_i \in [-7.2^\circ, +11.3^\circ], \beta = 2.7^\circ$ in `wave1_blue_results.json`: relative discrepancy $= 1.34 \times 10^{-16}$!)*

2. *(Exact Frobenius Marginal Determinant Identity):* In the Frobenius-orthonormal basis ($\mathbf{A}_{\rm frob}\mathbf{A}_{\rm frob}^T = \mathbf{I}$, $\mathbf{U}_{\rm frob}^T\mathbf{U}_{\rm frob} = \mathbf{I}$, $\begin{pmatrix}\mathbf{A}_{\rm frob}\\\mathbf{U}_{\rm frob}^T\end{pmatrix} \in O(D_b)$), the flat-prior marginalization over $\boldsymbol{\theta}_b^{\rm fg}$ yields the exact determinant identity:
   $$\ln\det\left(\mathbf{A}_{\rm frob}\mathbf{\Sigma}_{\rm frob}\mathbf{A}_{\rm frob}^T\right) = \ln\det\left(\mathbf{\Sigma}_{\rm frob}\right) + \ln\det\left(\mathbf{U}_{\rm frob}^T \mathbf{\Sigma}_{\rm frob}^{-1} \mathbf{U}_{\rm frob}\right).$$
   *(Verified numerically to $1.14 \times 10^{-13}$.)* By contrast, inserting $\ln\det\mathbf{M}_{\rm MK}$ into a marginal likelihood adds a spurious angle-dependent Jacobian $-2\sum_b [\sum_i \ln|\cos 4\alpha_i| + \sum_{i<j}\ln|\cos(2\alpha_i+2\alpha_j)\cos(2\alpha_j-2\alpha_i)|]$.

### 2.4 Theorem 2.2: Exact Score Unbiasedness & The Godambe Errors-in-Variables Sandwich Covariance Theorem

Because $\mathbf{A}_b(\alpha)$ multiplies the **noisy** observed vector $\mathbf{x}_b = \boldsymbol{\mu}_b + \boldsymbol{\epsilon}_b$ ($\boldsymbol{\epsilon}_b \sim \mathcal{N}(\mathbf{0}, \mathbf{\Sigma}_b)$), the profile-likelihood score equation $\mathbf{g}_{\rm prof}(\theta) \equiv \nabla_\theta \sum_b \mathbf{v}_b^T \mathbf{M}_b(\alpha)^{-1}\mathbf{v}_b = \mathbf{0}$ has exact $\alpha_k$-component:
$$(\mathbf{g}_{\rm prof})_k = \sum_b \left[ 2\,\mathbf{v}_b^T \mathbf{M}_b^{-1} (\partial_{\alpha_k}\mathbf{A}_b)\mathbf{x}_b - \mathbf{v}_b^T \mathbf{M}_b^{-1}(\partial_{\alpha_k}\mathbf{M}_b)\mathbf{M}_b^{-1}\mathbf{v}_b \right].$$

**Theorem 2.2 (Exact Score Unbiasedness & EIV Godambe Variance Excess):**
1. At $\theta = \theta_{\rm true}$, $\mathbf{v}_b = \mathbf{A}_b\boldsymbol{\epsilon}_b$, and $\mathbb{E}[2\boldsymbol{\epsilon}_b^T\mathbf{A}_b^T\mathbf{M}_b^{-1}(\partial_{\alpha_k}\mathbf{A}_b)\boldsymbol{\epsilon}_b] = \operatorname{Tr}[\mathbf{M}_b^{-1}\partial_{\alpha_k}\mathbf{M}_b] = \mathbb{E}[\mathbf{v}_b^T\mathbf{M}_b^{-1}(\partial_{\alpha_k}\mathbf{M}_b)\mathbf{M}_b^{-1}\mathbf{v}_b]$. Hence the profile likelihood $\chi^2_{\rm prof} = \sum_b \mathbf{v}_b^T \mathbf{M}_b^{-1}\mathbf{v}_b$ (WITHOUT $+\ln\det\mathbf{M}_b$) satisfies **exact score unbiasedness**: $\mathbb{E}[\mathbf{g}_{\rm prof}(\theta_{\rm true})] = \mathbf{0}$. Conversely, adding $+\ln\det\mathbf{M}_b$ injects a nonzero score bias $+\sum_b \operatorname{Tr}[\mathbf{M}_b^{-1}\partial_{\alpha_k}\mathbf{M}_b] \neq \mathbf{0}$.
2. Computing the naive observed Fisher matrix $\mathbf{F}_{\rm obs} = \sum_b \mathbf{J}_{b,\rm obs}^T\mathbf{M}_b^{-1}\mathbf{J}_{b,\rm obs}$ from noisy $\mathbf{x}_b$ suffers a positive-definite Errors-in-Variables (EIV) noise-squared bias $(\mathbf{B}_{\rm EIV})_{kl} = \sum_b \operatorname{Tr}[\mathbf{M}_b^{-1}(\partial_{\alpha_k}\mathbf{A}_b)\mathbf{\Sigma}_b(\partial_{\alpha_l}\mathbf{A}_b)^T]$ ($k, l < N_\nu$), which is removed exactly by $\mathbf{F}_{\rm deb} = \mathbf{F}_{\rm obs} - \mathbf{B}_{\rm EIV}$.
3. **Critical Coverage Result:** Even with the exact noiseless Fisher matrix $\mathbf{F}_{\rm true}$, the score $\frac{1}{2}\mathbf{g}_{\rm prof}(\theta_{\rm true})$ contains a **quadratic-in-noise fluctuation** $\boldsymbol{\epsilon}_b^T \mathbf{P}_{b,k} \boldsymbol{\epsilon}_b$, where
   $$\mathbf{P}_{b,k} \equiv \frac{1}{2}\left[(\partial_{\alpha_k}\mathbf{A}_b)^T\mathbf{M}_b^{-1}\mathbf{A}_b + \mathbf{A}_b^T\mathbf{M}_b^{-1}(\partial_{\alpha_k}\mathbf{A}_b) - \mathbf{A}_b^T\mathbf{M}_b^{-1}(\partial_{\alpha_k}\mathbf{M}_b)\mathbf{M}_b^{-1}\mathbf{A}_b\right].$$
   By Wick's theorem, the true sampling covariance of the profile-likelihood estimator $\hat{\theta}$ is the **exact Godambe sandwich covariance**:
   $$\operatorname{Cov}_{\rm Godambe}(\hat{\theta}) = \mathbf{F}_{\rm deb}^{-1}\left(\mathbf{F}_{\rm deb} + \mathbf{V}_{\rm EIV}\right)\mathbf{F}_{\rm deb}^{-1}, \qquad (\mathbf{V}_{\rm EIV})_{kl} = 2\sum_b \operatorname{Tr}\left(\mathbf{P}_{b,k}\mathbf{\Sigma}_b\mathbf{P}_{b,l}\mathbf{\Sigma}_b\right) \quad (k, l < N_\nu). \tag{3}$$
   **Practical Impact Verified in Benchmark B1 (40 MC runs on 12ch `H3`):**
   - Naive Fisher predicts $\sigma_{\rm naive}(\beta) = 0.634^\circ$ (empirical pull std $= \mathbf{1.894}$ — nearly $2\times$ under-coverage!).
   - Exact Godambe EIV sandwich predicts $\sigma_{\rm Godambe}(\beta) = 1.422^\circ$, matching the 40-run MC empirical scatter $\text{std}(\hat{\beta}) = 1.292^\circ$ with **calibrated pull $-0.075 \pm 0.885$** (expected $0 \pm 1.00 \pm 0.11$ for $N=40$) and mean $\chi^2 = 1717.0$ vs $\text{dof} = 1718$!
   - Even in standard zero-dust-$EB$ `H1` (12ch), EIV inflates $\sigma(\beta)$ by $+8.1\%$ ($0.1306^\circ \to 0.1412^\circ$).
   - **Mandatory Beam Cutoff Rule:** Channels whose beam factor $b_i(\ell)^2 \ll 1$ (e.g. WMAP 23 GHz at $\ell \sim 1500$ where $b^2 \sim e^{-95}$) MUST be masked per bin ($b_i(\ell)^2 \ge 0.05$) to prevent catastrophic noise-amplification in $\mathbf{P}_{b,k}\mathbf{\Sigma}_b$.

---

## 3. Multi-Component 3D Frequency-Decorrelated Galactic Dust & Exact Identifiability / Degeneracy Rank Theorems

### 3.1 Radiative Transfer & Exact $M$-Component 3D Dust $EB$ Matrix

Integrating optically thin polarized dust emission along the 3D line of sight $s$ over spatially varying temperature $T_d(\mathbf{r})$, spectral index $\beta_d(\mathbf{r})$, and plane-of-sky magnetic field angle $\gamma_B(\mathbf{r})$ yields, in an $M$-component SED basis $\{f_a(\nu)\}_{a=1}^M$ (either physical warm/cold MBB clouds or a moment expansion $f_1 = f_{\rm MBB}, f_2 = \partial_{\beta_d}f_{\rm MBB} = f_1\ln(\nu/\nu_0)$):
$$\mathbf{C}_\ell^{EE,\rm fg} = \mathbf{F}\,\mathbf{E}_\ell^{\rm fg}\,\mathbf{F}^T, \qquad \mathbf{C}_\ell^{BB,\rm fg} = \mathbf{F}\,\mathbf{B}_\ell^{\rm fg}\,\mathbf{F}^T, \qquad \mathbf{C}_\ell^{EB,\rm fg} = \mathbf{F}\,\mathbf{G}_\ell^{\rm fg}\,\mathbf{F}^T = \mathbf{F}\left(\mathbf{S}_\ell^{\rm fg} + \mathbf{A}_\ell^{\rm fg}\right)\mathbf{F}^T,$$
where $\mathbf{F} = [\mathbf{f}_1, \dots, \mathbf{f}_M] \in \mathbb{R}^{N_\nu \times M}$, $\mathbf{S}_\ell^{\rm fg} = (\mathbf{S}_\ell^{\rm fg})^T$ is symmetric ($\frac{M(M+1)}{2}$ modes/bin), and $\mathbf{A}_\ell^{\rm fg} = -(\mathbf{A}_\ell^{\rm fg})^T$ is skew-symmetric ($\frac{M(M-1)}{2}$ modes/bin).

For $M = 2$ partially correlated LOS dust clouds whose magnetic-field orientations are twisted by $\gamma_1, \gamma_2$ (Tassis & Pavlidou 2015; Vacher et al. 2023), $\mathbf{C}_\ell^{(12)} = \mathbf{R}(2\gamma_1)\operatorname{diag}(\tilde{C}_\ell^{E_1 E_2}, \tilde{C}_\ell^{B_1 B_2})\mathbf{R}(-2\gamma_2)$ produces (verified in `SymPy`):
$$S_{\ell,12}^{EB} = \frac{1}{2}\sin\left(2(\gamma_1+\gamma_2)\right)\left(\tilde{C}_\ell^{E_1 E_2} - \tilde{C}_\ell^{B_1 B_2}\right), \qquad A_{\ell,12}^{EB} = \frac{1}{2}\sin\left(2(\gamma_2-\gamma_1)\right)\left(\tilde{C}_\ell^{E_1 E_2} + \tilde{C}_\ell^{B_1 B_2}\right). \tag{4}$$
Notice the **plus sign** in $A_{\ell,12}^{EB}$: even when every individual cloud has zero filament misalignment ($\gamma_1 + \gamma_2 = 0$, $S_{\ell,12}^{EB} = 0$, and $C_\ell^{E_i B_i,\rm dust} = 0$ at every single frequency!), a 3D LOS magnetic field twist $\gamma_2 - \gamma_1 \neq 0$ generates a **strictly nonzero antisymmetric cross-frequency dust $EB$ spectrum**:
$$C_\ell^{E_i B_j,\rm dust} - C_\ell^{E_j B_i,\rm dust} = 2\left[f_1(\nu_i)f_2(\nu_j) - f_2(\nu_i)f_1(\nu_j)\right] A_{\ell,12}^{EB} = 2 f_1(\nu_i)f_1(\nu_j)\left[r(\nu_j) - r(\nu_i)\right] A_{\ell,12}^{EB}, \tag{5}$$
where $r(\nu) \equiv f_2(\nu)/f_1(\nu)$ (for the spectral-index moment basis, $r(\nu) = \ln(\nu/\nu_0)$).

### 3.2 Exact Matrix Zero-Mode Equation & Three Degeneracy Rank Theorems

Linearizing Eq. (1) around a parity-even sky ($\mathbf{C}_\ell^{ij,o} = \mathbf{C}_\ell^{\rm CMB} + \mathbf{C}_\ell^{ij,\rm fg}$) gives the exact $N_\nu \times N_\nu$ matrix condition for a zero mode $(\delta\boldsymbol{\alpha}, \delta\boldsymbol{\beta}, \{\delta\mathbf{G}_\ell^{\rm fg}\})$ at multipole $\ell$ (with $\mathbf{D}_{\delta\alpha} = \operatorname{diag}(\delta\boldsymbol{\alpha})$ and $\mathbf{1} = (1,\dots,1)^T \in \mathbb{R}^{N_\nu}$):
$$2\left(\mathbf{F}\mathbf{E}_\ell^{\rm fg}\mathbf{F}^T\right)\mathbf{D}_{\delta\alpha} - 2\mathbf{D}_{\delta\alpha}\left(\mathbf{F}\mathbf{B}_\ell^{\rm fg}\mathbf{F}^T\right) + 2 C_\ell^{EE,\rm CMB}\mathbf{1}(\delta\boldsymbol{\alpha}+\delta\boldsymbol{\beta})^T - 2 C_\ell^{BB,\rm CMB}(\delta\boldsymbol{\alpha}+\delta\boldsymbol{\beta})\mathbf{1}^T + \mathbf{F}\,\delta\mathbf{G}_\ell^{\rm fg}\,\mathbf{F}^T = \mathbf{0}. \tag{6}$$

Projecting Eq. (6) onto $\mathcal{S}_F \equiv \operatorname{col}(\mathbf{F})$ and its orthogonal complement $\mathcal{S}_F^\perp$ (via orthogonal projectors $\mathbf{P}_F$ and $\mathbf{P}_\perp = \mathbf{I} - \mathbf{P}_F$) yields **three exact algebraic theorems**:

#### Theorem 3.1 (Exact Global Rotation Gauge Zero Mode — Nullity = 1)
Suppose ALL foreground components in $\mathbf{F}$ are allowed to have free $EB$ spectra $\mathbf{G}_\ell^{\rm fg}$ (including a single-SED dust sky with constant misalignment $\psi_0$, or a 2-component dust sky with `H3` modes $S_{11}, S_{22}, S_{12}$). Then for **ANY** $N_\nu \ge 1$ and **ANY** number of multipole bins $N_b \ge 1$, the system possesses an **EXACT finite-angle 1-dimensional zero mode**:
$$\alpha_i \mapsto \alpha_i - \delta, \qquad \beta \mapsto \beta + \delta, \qquad \mathbf{C}_\ell^{ij,\rm fg} \mapsto \mathbf{R}(2\delta)\,\mathbf{C}_\ell^{ij,\rm fg}\,\mathbf{R}(-2\delta)$$
(linearized: $\delta\alpha_i = -\delta$, $\delta\beta = +\delta$, $\delta\mathbf{G}_\ell^{\rm fg} = +2\delta(\mathbf{E}_\ell^{\rm fg} - \mathbf{B}_\ell^{\rm fg})$).
*Proof:* Substituting into Eq. (1) cancels $\delta$ identically in $\alpha_i + \beta$ and in $\mathbf{R}(2(\alpha_i-\delta))\mathbf{R}(2\delta) = \mathbf{R}(2\alpha_i)$. Furthermore, because temperature $T$ is spin-0, $C_\ell^{T_i B_j,o} = \sin(2\alpha_j+2\beta)C_\ell^{TE,\rm CMB} + \sin(2\alpha_j+2\psi_0)\tilde{C}_\ell^{T_i E_j,\rm fg}$ is **ALSO identically invariant** under $(\alpha_j, \beta, \psi_0) \mapsto (\alpha_j-\delta, \beta+\delta, \psi_0+\delta)$! $\square$

*Exact Conditions That Break Theorem 3.1:*
1. **External calibration prior on $\alpha_i$** (e.g., Tau A / hardware optics modeling $\alpha_i \sim \mathcal{N}(\alpha_i^{\rm cal}, \sigma_{\alpha,i}^2)$);
2. **An unrotated second foreground component** (specifically **Galactic synchrotron** at WMAP 23–61 GHz / Planck LFI 30–70 GHz with $C_\ell^{EB,\rm sync} = 0$, which forces $\delta G_{\rm sync} = 2\delta(E_{\rm sync} - B_{\rm sync}) = 0 \implies \delta = 0$);
3. **$TB/TE$-coupled filament amplitude mismatch** (Diego-Palazuelos et al. 2022): if dust $EB$ obeys $C_\ell^{EB,\rm dust} = A_d \sin(4\psi_\ell) C_\ell^{EE,\rm dust}$ with $A_d$ fixed away from $\frac{1}{2}(1 - C_\ell^{BB,\rm dust}/C_\ell^{EE,\rm dust}) \approx 0.24$, OR if $\psi_\ell$ varies strongly with $\ell$ with known HI4PI filament phase;
4. **Multipole-tomographic contrast $\Delta\beta_{\rm tomo} = \beta_{\rm rec} - \beta_{\rm reio}$** (Theorem 4.1 below — invariant under $\delta$, though it measures $\beta_{\rm rec} - \beta_{\rm reio}$ rather than the absolute level!).

#### Theorem 3.2 (Exact Identifiability of Relative Angles & SED-Span Collapse Condition)
Assume $\mathbf{1} \notin \mathcal{S}_F = \operatorname{col}(\mathbf{F})$ (requiring $N_\nu \ge M + 1$, quantified by the principal angle $\sin\theta_{\rm CMB\text{-}fg} \equiv \|\mathbf{P}_\perp\mathbf{1}\|_2/\|\mathbf{1}\|_2 > 0$), and assume $\det(C_\ell^{EE,\rm CMB}\mathbf{E}_\ell^{\rm fg} - C_\ell^{BB,\rm CMB}\mathbf{B}_\ell^{\rm fg}) \neq 0$ (guaranteed physically since $C_\ell^{EE,\rm CMB}/C_\ell^{BB,\rm CMB} \gtrsim 10^2$ while $C_\ell^{EE,\rm dust}/C_\ell^{BB,\rm dust} \approx 2$). Then:
1. Projecting Eq. (6) by $\mathbf{P}_\perp(\cdot)\mathbf{P}_\perp$ forces $\mathbf{P}_\perp(\delta\boldsymbol{\alpha} + \delta\beta\mathbf{1}) = \mathbf{0} \implies \delta\boldsymbol{\alpha} + \delta\beta\mathbf{1} = \mathbf{F}\mathbf{q}$.
2. Projecting Eq. (6) by $(\perp, F)$ and $(F, \perp)$ yields $\mathbf{P}_\perp \mathbf{D}_{\mathbf{F}\mathbf{q}}\mathbf{F}\mathbf{E}_\ell^{\rm fg} = C_\ell^{BB,\rm CMB}(\mathbf{P}_\perp\mathbf{1})\mathbf{q}^T$ and $\mathbf{P}_\perp \mathbf{D}_{\mathbf{F}\mathbf{q}}\mathbf{F}\mathbf{B}_\ell^{\rm fg} = C_\ell^{EE,\rm CMB}(\mathbf{P}_\perp\mathbf{1})\mathbf{q}^T$. Forming $C_\ell^{EE,\rm CMB}\times\text{(1)} - C_\ell^{BB,\rm CMB}\times\text{(2)}$ forces $\mathbf{P}_\perp\mathbf{D}_{\mathbf{F}\mathbf{q}}\mathbf{F} = \mathbf{0}$, which forces $\mathbf{q} = \mathbf{0}$!
3. **Consequence:** Even with **unconstrained bin-by-bin $M^2$ modes of $M$-component decorrelated dust $EB$**, ALL $N_\nu - 1$ relative miscalibration angles $(\alpha_i - \alpha_j)$ are **strictly identifiable** iff $\mathbf{1} \notin \operatorname{col}(\mathbf{F})$, and the **ONLY** exact zero mode is the 1D global shift of Theorem 3.1!
4. **SED-Span Collapse (Second Zero Mode):** A **second** independent zero mode with $\delta\boldsymbol{\alpha} = \mathbf{0}$ and $\delta\beta \neq 0$ exists at fixed $\ell$ **if and only if** $\mathbf{1} = \mathbf{F}\mathbf{c} \in \operatorname{col}(\mathbf{F})$ ($\sin\theta_{\rm CMB\text{-}fg} = 0$), given by $\delta\mathbf{G}_\ell^{\rm fg} = -2\delta\beta(C_\ell^{EE,\rm CMB} - C_\ell^{BB,\rm CMB})\mathbf{c}\mathbf{c}^T$. When $\sin\theta_{\rm CMB\text{-}fg} \ll 1$, per-bin marginalized Fisher information degrades as $\mathcal{F}_{\beta\beta}^{\rm eff} \propto \sin^4\theta_{\rm CMB\text{-}fg}$ ($\sigma_\beta \propto \sin^{-2}\theta$). Because this mode oscillates with **CMB acoustic peaks**, imposing smooth $\ell$-dependence on $\mathbf{G}_\ell^{\rm fg}$ (power-law dust template) breaks it completely!

#### Theorem 3.3 (3D LOS-Twisted Dust Mimicry of $\alpha_i$ & Single-SED Breakdown)
Comparing Eq. (5) to the dust-dominated antisymmetric instrumental term $2(\alpha_j - \alpha_i) f_1(\nu_i)f_1(\nu_j)(C_\ell^{E_1 E_1} + C_\ell^{B_1 B_1})$ shows that 3D LOS magnetic-field twist $A_{\ell,12}^{EB}$ acts on dust cross-spectra identically to a frequency-dependent instrumental miscalibration drift:
$$\Delta\alpha_i^{\rm eff}(\ell) = \frac{A_{\ell,12}^{EB}}{C_\ell^{E_1 E_1} + C_\ell^{B_1 B_1}}\,\frac{f_2(\nu_i)}{f_1(\nu_i)} = \frac{A_{\ell,12}^{EB}}{C_\ell^{E_1 E_1} + C_\ell^{B_1 B_1}}\ln\left(\frac{\nu_i}{\nu_0}\right).$$
Crucially, two clouds with opposite-sign misalignments ($\psi_1 > 0 > \psi_2$) can **cancel dust $EB$ at 353 GHz** ($C_\ell^{E_{353}B_{353},\rm dust} \approx 0$), yet leave nonzero $EB$ at 90–220 GHz and strong $A_{\ell,12}^{EB} \neq 0$, injecting a large spurious bias into BOTH `H1` (zero dust $EB$) and `H2` (single-SED dust $EB$)! This bias is broken ONLY by jointly fitting `H3` (all 4 modes $S_{11}, S_{22}, S_{12}, A_{12}$) + CMB-acoustic-peak antisymmetric cross-spectra + synchrotron/calibration anchoring.

### 3.3 Exact Quantitative Rank & Principal-Angle Table (Synthetic Nominal Experiments)

From `wave1_blue_results.json` (beam cutoff $b_i(\ell)^2 \ge 0.05$, $f_{\rm sky}=0.70$, $D_{80}^{EE,\rm dust}(353)=350\,\mu\text{K}^2$, $D_{80}^{EE,\rm sync}(30)=6\,\mu\text{K}^2$, $\ell \in [6, 1550]$):

| Experiment Suite ($N_\nu$) | $\sin\theta_{\rm 1d}$ | $\sin\theta_{\rm 2d,phys}$ | $\sin\theta_{\rm 2d+sync}$ | `H3` Nullity (Dust-only, no prior) | `H3` Nullity (+Sync, no prior) | $\sigma_\beta(H_1)$ no prior | $\sigma_\beta(H_3)$ no prior (+sync) | $\sigma_\beta(H_3)$ + cal prior |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **ACT DR6** (3ch: 98,150,224) | `0.5916` | `0.1525` | **`0.0000`** | **1** ($\sigma_\beta=\infty$) | 0 | `0.154°` | `1.306°` | `0.064°` |
| **Planck HFI** (4ch: 100–353) | `0.7986` | `0.3642` | `0.1110` | **1** ($\sigma_\beta=\infty$) | 0 | `0.241°` | `5.639°` | `0.163°` |
| **HFI + ACT** (7ch) | `0.8440` | `0.3955` | `0.1257` | **1** ($\sigma_\beta=\infty$) | 0 | `0.132°` | `1.268°` | `0.059°` |
| **HFI + ACT + WMAP** (12ch) | `0.9065` | `0.6040` | **`0.4673`** | **1** ($\sigma_\beta=\infty$) | **0** | `0.129°` | **`0.523°`** | **`0.059°`** |

*Key Algebraic Findings Verified Exactly:*
1. On **ACT DR6 alone (3ch)**, $\sin\theta_{\rm 2d+sync} = 5.0 \times 10^{-16} \equiv 0$ (exact SED-span collapse of Theorem 3.2!) and $\sin\theta_{\rm 2d,phys} = 0.1525$ ($\sin^{-2}\theta \approx 43\times$ variance inflation for per-bin dust!).
2. On **ALL FOUR suites** under dust-only without priors, `H3_const` has **exact nullity = 1**, and the numerically extracted null vector is **literally** $\delta\alpha_i = -1.0000\;\forall i$, $\delta\beta = +1.0000$, $(\delta d_{S11}, \delta d_{S22}, \delta d_{S12}, \delta d_{A12}) = (+0.3777, +0.1619, +0.2102, 0.0000) = 2(\mathbf{E}^{\rm fg} - \mathbf{B}^{\rm fg})$ — verifying Theorem 3.1 to 4+ significant figures!
3. Adding **WMAP 23–94 GHz** raises $\sin\theta_{\rm 2d+sync}$ from `0.1257` to `0.4673` ($3.7\times$) and cuts prior-free `H3` $\sigma_\beta$ from `1.268°` (7ch) / `5.639°` (HFI) down to `0.523°` (naive Fisher; `1.42°` Godambe EIV on our full $\ell$ grid)!
4. With nominal hardware/Tau A calibration priors ($\sigma_\alpha^{\rm ACT}=0.10^\circ$, $\sigma_\alpha^{\rm HFI}=0.28^\circ$), $\sigma_\beta(H_3) = 0.059^\circ$ (matching Eskilt 2026's $0.057^\circ$ precision scale!).
5. `H5_free` (free per-channel $\beta_i$ with zero dust $EB$) has **full rank $2 N_\nu$ (nullity = 0)** on every suite!

---

## 4. Multipole Tomography $\beta(\ell)$: Evolving Axion Dark Energy (DESI DR2 $w(z)$) vs. Ultralight Axions vs. Dust-Induced $\beta_{\rm eff}(\ell)$

### 4.1 Exact Boltzmann Visibility-Weighted Tomography & Gauge-Invariant Contrast

Solving the polarization Boltzmann hierarchy $(\partial_\eta + ik\mu + \dot{\tau} \mp 2i\beta'(\eta))\Delta_P^\pm = \dot{\tau}\Pi\frac{3}{4}(1-\mu^2)$ with bimodal Thomson visibility function $g(\eta) = g_{\rm rec}(\eta) + g_{\rm reio}(\eta)$ ($\int g_{\rm rec}\,d\eta = e^{-\tau_{\rm reio}} \approx 0.947$, $\int g_{\rm reio}\,d\eta = 1 - e^{-\tau_{\rm reio}} \approx 0.053$) splits the primordial $E$-mode into recombination ($z \approx 1090$) and reionization ($z \approx 7.7$) components $E_{\ell m} = E_{\ell m}^{\rm rec} + E_{\ell m}^{\rm reio}$. For smooth evolution of $\phi(\eta)$ across each visibility shell:
$$C_\ell^{EB,\rm CMB} = \frac{1}{2}\sin(4\beta_{\rm rec})C_\ell^{EE,\rm rec} + \frac{1}{2}\sin(4\beta_{\rm reio})C_\ell^{EE,\rm reio} + \sin\left(2(\beta_{\rm rec}+\beta_{\rm reio})\right)C_\ell^{EE,\rm rec\times reio} - \frac{1}{2}\sin(4\beta_{\rm rec})C_\ell^{BB,\rm lens}.$$
In the physical small-angle regime, the effective multipole-dependent birefringence angle is:
$$\beta_{\rm eff}(\ell) = w_{\rm rec}(\ell)\,\beta_{\rm rec} + w_{\rm reio}(\ell)\,\beta_{\rm reio}, \qquad w_{\rm rec}(\ell) \equiv \frac{C_\ell^{EE,\rm rec} + C_\ell^{EE,\rm rec\times reio}}{C_\ell^{EE,\rm tot}}, \qquad w_{\rm rec}(\ell) + w_{\rm reio}(\ell) \equiv 1. \tag{7}$$
- For $\ell \lesssim 10$, $w_{\rm reio}(\ell) \approx 0.90\text{–}0.99 \implies \beta_{\rm eff}(\ell) \approx \beta_{\rm reio}$.
- For $\ell \gtrsim 50$, $w_{\rm rec}(\ell) > 0.99 \implies \beta_{\rm eff}(\ell) \approx \beta_{\rm rec}$.

#### Theorem 4.1 (Exact Gauge-Invariance of Tomographic Contrast $\Delta\beta_{\rm tomo}$)
Under the exact global shift gauge symmetry of Theorem 3.1 ($\alpha_i \mapsto \alpha_i - \delta$, $\beta_{\rm rec} \mapsto \beta_{\rm rec} + \delta$, $\beta_{\rm reio} \mapsto \beta_{\rm reio} + \delta$, $\mathbf{C}_\ell^{\rm fg} \mapsto \mathbf{R}(2\delta)\mathbf{C}_\ell^{\rm fg}\mathbf{R}(-2\delta)$), the tomographic contrast
$$\Delta\beta_{\rm tomo} \equiv \beta_{\rm rec} - \beta_{\rm reio} = \frac{1}{2}g_{\phi\gamma}\left[\phi(z_{\rm reio}) - \phi(z_{\rm rec})\right]$$
is **EXACTLY GAUGE-INVARIANT** (strictly orthogonal to the dust–calibration null vector $\mathbf{v}_{\rm null}$).
*Numerical Verification (Benchmark B3, 7ch dust-only, NO priors, nullity = 1):* Even when the unconstrained valley drifts by $+21.5^\circ$ ($\hat{\beta}_{\rm rec} = 21.7558^\circ, \hat{\beta}_{\rm reio} = 21.4758^\circ$), the contrast vector satisfies $|\mathbf{c}_{\rm diff}\cdot\mathbf{v}_{\rm null}| = 9.8 \times 10^{-9}$ and recovers $\widehat{\Delta\beta}_{\rm tomo} = 0.28000003^\circ$ vs truth $0.280000^\circ$!

### 4.2 Exact First-Principles Connection to DESI DR2 $w(z)$ & Ultralight Axion Mass $m_\phi$

For a **canonical** minimally coupled scalar field $\phi(t)$ with energy density $\rho_\phi = \frac{1}{2}\dot{\phi}^2 + V(\phi) = 3 M_{\rm Pl}^2 H^2 \Omega_\phi(z)$ and pressure $p_\phi = w_\phi\rho_\phi$, $\dot{\phi}^2 = \rho_\phi(1 + w_\phi)$ together with $dt/dz = -[(1+z)H(z)]^{-1}$ yields the exact $H(z)$-independent field-excursion integral:
$$\frac{|\Delta\phi(z)|}{M_{\rm Pl}} = \int_0^z \frac{dz'}{1+z'}\sqrt{3\,\Omega_\phi(z')\left[1 + w_\phi(z')\right]}. \tag{8}$$
**Zero-Hype Theoretical Caveat on DESI DR2:** Eq. (8) requires the canonical non-phantom bound $1 + w_\phi(z) \ge 0$ everywhere. Because unconstrained CPL fits to DESI DR2 BAO + CMB + SNe prefer $w_0 > -1, w_a < 0$ crossing $w = -1$ at $z \sim 0.4\text{–}0.6$, a single canonical minimally coupled axion quintessence field **cannot** cross $w = -1$ (requiring either thawing quintessence bounded by $w(z) \ge -1$, multi-field dynamics, or non-minimal coupling). Solving Eq. (8) for canonical non-phantom CPL models and solving the exact Klein–Gordon ODE $\frac{d^2\phi}{dN^2} + (3 + \frac{d\ln H}{dN})\frac{d\phi}{dN} + (m_\phi/H)^2\phi = 0$ ($N = \ln a$, `DOP853` to `rtol=1e-10`) gives:

| Physical Dark-Sector Model | $\Delta\phi(z_{\rm rec})/M_{\rm Pl}$ | $\mathcal{R}_{\rm tomo} \equiv \beta_{\rm reio}/\beta_{\rm rec}$ | Required $g_{\phi\gamma} M_{\rm Pl}$ ($\beta_{\rm rec}=0.28^\circ$) | Tomographic Signature |
|---|---:|---:|---:|---|
| Thawing DE ($w_0=-0.90, w_a=-0.10$) | `0.3233` | **`0.9811`** | `0.0302` | Nearly flat $\beta(\ell)$ |
| DESI-like non-phantom ($w_0=-0.82, w_a=-0.50$, $w\ge -1$) | `0.1581` | **`1.0000`** | `0.0618` | Strictly flat $\beta(\ell)$ (all rolling at $z<1$) |
| Constant $w = -0.85$ | `0.6207` | `0.9214` | `0.0157` | Mild 8% drop at $\ell \lesssim 15$ |
| Tracker DE ($w_0=-0.70, w_a=+0.20$) | `1.5035` | `0.7747` | `0.0065` | 23% drop at $\ell \lesssim 15$ |
| Ultralight Axion $m_\phi/H_0 = 1.5$ ($2.2\times 10^{-33}\text{ eV}$) | — | `0.9972` | — | Late rolling ($\mathcal{R}_{\rm tomo}\approx 1$) |
| Ultralight Axion $m_\phi/H_0 = 30$ ($4.3\times 10^{-32}\text{ eV}$) | — | `0.7115` | — | Partial suppression at $\ell \lesssim 20$ |
| Ultralight Axion $m_\phi/H_0 = 100$ ($1.4\times 10^{-31}\text{ eV}$) | — | **`-0.2235`** | — | **Sign flip** at $\ell \lesssim 20$ (oscillatory!) |
| Ultralight Axion $m_\phi/H_0 = 1000$ ($1.4\times 10^{-30}\text{ eV}$) | — | **`+0.0177`** | — | Step drop $\beta_{\rm reio}\approx 0$, $\Delta\beta_{\rm tomo} \approx \beta_{\rm rec}$ |

**Contrast vs. Unmodeled Galactic Dust-Induced $\beta_{\rm eff}^{\rm dust}(\ell)$:**
- Unmodeled residual dust $EB$ (power law $\propto \ell^{-2.42}$) induces $\beta_{\rm eff}^{\rm dust}(\ell) = C_\ell^{EB,\rm dust,res}/[2(C_\ell^{EE,\rm CMB} - C_\ell^{BB,\rm CMB})]$, which in `B3` (for $1^\circ$ unmodeled dust at 143 GHz, $f_{\rm sky}=0.70$) explodes at low $\ell$ (`38.4°` at $\ell=5$, `31.0°` at $\ell=30$), collapses to `0.24°` at $\ell=100$ and `0.006°` at $\ell=1500$, and **oscillates anti-phase with the CMB $EE$ acoustic peaks** (`0.0095°` at peak $\ell=500$ vs `0.0121°` at trough $\ell=600$).
- *Honest Boundary Condition:* A globally uniform dust rotation $\psi_0$ absorbed via the gauge shift $\alpha_i \to \alpha_i - \psi_0$ mimics a **flat** $\beta(\ell) = \psi_0$ (identical to late-time thawing DE $\mathcal{R}_{\rm tomo} \approx 1$!). Thus tomography cleanly separates **intermediate-mass axions** ($m_\phi \gtrsim 10^{-31}\text{ eV}$, $\Delta\beta_{\rm tomo} \neq 0$) from BOTH uniform dust and late-time DE, whereas separating **flat** $\beta(\ell)$ from uniform dust requires frequency/synchrotron/calibration/sky-patch breaking!

---

## 5. Nested-Model Hierarchy, Synthetic Benchmarks & Three Pre-Audit Checks

### 5.1 Strictly Nested Model Lattice (`H0`–`H5`)

Every inclusion below is enforced by exact parameter embedding and strict `assert chi2(child) <= chi2(parent) + 1e-8`:
- `H0` ($\beta \equiv 0$, free $\{\alpha_i\}$, zero dust $EB$) $\subset$ `H1` (isotropic constant $\beta$, free $\{\alpha_i\}$, zero dust $EB$) $\subset$ `H2` (+ single-SED dust $EB$ $S_{11}$) $\subset$ `H3` (+ 2-component decorrelated dust $EB$ $S_{11}, S_{22}, S_{12}, A_{12}$);
- `H1` $\subset$ `H4_D0` (tomographic $\beta_{\rm rec}, \beta_{\rm reio}$) $\subset$ `H4_D1` (nests `H2`) $\subset$ `H4_D2` (nests `H3`);
- `H1` $\subset$ `H5_pl` (chromatic power law $\beta(\nu) = \beta_0(\nu/\nu_{\rm ref})^p$) $\subset$ `H5_free` (free per-channel $\beta_i$).

### 5.2 Summary of Synthetic Benchmarks (`B1`–`B4`, ALL SYNTHETIC)

1. **Benchmark B1 (12ch Asimov Recovery + 40-Run MC Coverage, $\beta_{\rm true} = 0.28^\circ$, 2-comp dust + sync):**
   - Exact Asimov $\chi^2$ monotonicity: `H0: 0.708` $\ge$ `H1: 0.699` ($\hat{\beta}=0.013^\circ$, biased by unmodeled 2-comp dust!) $\ge$ `H2: 0.362` ($\hat{\beta}=0.224^\circ$) $\ge$ `H3: 1.43e-25` ($\hat{\beta} = 0.2800000000000005^\circ$, abs error $4.44 \times 10^{-16}\text{ deg}$!).
   - 40-run MC on `H3`: $\langle\hat{\beta}\rangle = +0.181^\circ \pm 0.204^\circ$ (std $1.292^\circ$), Godambe EIV prediction $1.422^\circ$, **Godambe pull = $-0.075 \pm 0.885$**, mean $\chi^2 = 1717.0 / 1718$ dof.

2. **Benchmark B2 (Adversarial 2-Component 3D LOS-Twisted Dust Counterexample, $\beta_{\rm true} \equiv 0^\circ$):**
   Constructed with $\psi_1 = +2.2^\circ, \psi_2 = -4.25^\circ$, LOS twist $\gamma_2 - \gamma_1 = 5.0^\circ$, so single-frequency dust $EB$ at 353 GHz **nearly cancels** ($C_\ell^{E_{353}B_{353},\rm dust}/C_\ell^{E_{353}E_{353},\rm dust} = -0.0035$):
   - **7ch (HFI+ACT, no prior):** `H1` yields $-0.148^\circ$ ($-1.09\sigma$); single-SED `H2` yields a **spurious $+2.518^\circ \pm 1.031^\circ$ ($+2.44\sigma$)** bias!; `H3` has exact nullity $= 1$ (global shift valley).
   - **7ch + hardware calibration prior:** `H1` has $\chi^2 = 8.97$, `H2` has $\chi^2 = 7.15$, and **`H3` recovers $\hat{\beta} = -4.5\times 10^{-14}\,\text{deg} \pm 0.059^\circ$** with $\Delta\chi^2_{H_2 \to H_3} = 7.15$ ($\Delta\chi^2_{H_1\to H_3} = 8.97$)!
   - **12ch (HFI+ACT+WMAP, with synchrotron, NO prior):** `H2` yields spurious $+1.262^\circ \pm 0.696^\circ$ ($+1.81\sigma$), while **`H3` recovers $\hat{\beta} = 3.1\times 10^{-12}\,\text{deg}$** cleanly with $\Delta\chi^2_{H_2 \to H_3} = 3.68$ and $\Delta\chi^2_{H_1 \to H_3} = 7.85$!

3. **Benchmark B3 (Axion Multipole Tomography, $\beta_{\rm rec} = 0.28^\circ, \beta_{\rm reio} = 0^\circ$):**
   - 12ch `H4_D2` recovers $\hat{\beta}_{\rm rec} = 0.280000^\circ$, $\hat{\beta}_{\rm reio} = 0.000000^\circ$, $\widehat{\Delta\beta}_{\rm tomo} = 0.2800^\circ \pm 0.3400^\circ$ ($\Delta\chi^2_{\rm tomo\ vs\ const} = 0.68$ — note the honest physical finding: with Planck/WMAP low-$\ell$ noise, detecting $\Delta\beta_{\rm tomo} = 0.28^\circ$ at $>3\sigma$ requires cosmic-variance-limited low-$\ell$ space polarization such as LiteBIRD, where $\sigma(\Delta\beta_{\rm tomo}) \lesssim 0.05^\circ$!).

4. **Benchmark B4 (Achromaticity vs. Faraday $\nu^{-2}$, 12ch):**
   - Injecting Faraday rotation $\beta(\nu) = 0.28^\circ(\nu/150\text{ GHz})^{-2}$ yields $\Delta\chi^2(H_1 \text{ vs } H_{5,\rm pl}) = \mathbf{75.8}$ and recovers $\hat{p} = -2.0000 \pm 0.1543$ ($\hat{\beta}_0 = 0.2800^\circ$).
   - Injecting achromatic $\beta = 0.28^\circ$ recovers $\hat{p} = 0.0000 \pm 0.3835$ with $\Delta\chi^2 = 0.00$.

### 5.3 Three Pre-Audit Checks (All Passed)

- **Check (a) — Leading terms, boundaries & smooth weights:**
  Exact $w_{\rm rec}(\ell) + w_{\rm reio}(\ell) = 1$ to $10^{-15}$; exact RJ limit $\Delta T_{\rm CMB}/\Delta T_{\rm RJ}(1\text{ MHz}) = 1 + 2.58\times 10^{-11}$; physical per-bin beam cutoff $b_i(\ell)^2 \ge 0.05$ eliminates WMAP high-$\ell$ beam blowup; exact `A_rot @ U_fg == 0` to $4.9\times 10^{-17}$.
- **Check (b) — Normalization consistency & exact equivalences:**
  Full-data profile likelihood vs. orthogonal annihilator $\chi^2_{\rm rot}$ vs. Minami–Komatsu $\chi^2_{\rm MK}$ agree to **$1.34 \times 10^{-16}$** at large finite angles ($\alpha_i \in [-7.2^\circ, 11.3^\circ], \beta = 2.7^\circ$); exact Frobenius determinant identity holds to $1.14 \times 10^{-13}$; analytic vs. central finite-difference $\nabla\chi^2$ (including exact $\partial\mathbf{M}/\partial\alpha$ and $\partial\ln\det\mathbf{M}/\partial\alpha$) agrees to $8.17 \times 10^{-10}$.
- **Check (c) — Error margins, numerical convergence & coverage:**
  Wishart covariance strictly PD ($\lambda_{\min} = 4.76\times 10^{-12} > 0$); multipole-bin refinement convergence for 12ch `H1` $\sigma_\beta$: `0.13291°` ($N_b=15$) $\to$ `0.13276°` ($N_b=30$) $\to$ `0.13275°` ($N_b=60$, relative drift $< 0.01\%$); 40-run MC pull calibrated to $-0.075 \pm 0.885$ via exact Godambe EIV sandwich covariance (catching and fixing the $1.89\times$ naive-Fisher under-coverage!).

### 5.4 Explicit Limitations & Wave 2 Real-Data Ingestion Readiness
1. Wave 1 uses an analytic $\Lambda$CDM-calibrated fiducial CMB template (no CAMB installed in `.venv-astro`); in Wave 2, real Planck 2018 / ACT DR6 fiducial CAMB theory $C_\ell^{EE,\rm CMB}, C_\ell^{BB,\rm CMB}$ downloaded by Seat `N1-1` will be plugged directly into `MultiFreqDataset.Cl_EE_cmb` / `Cl_BB_cmb`.
2. Wave 1 uses diagonal-in-$\ell$ Gaussian Wishart bin covariances; in Wave 2, full non-Gaussian / mask-coupled empirical or FFP10/NPIPE simulation bandpower covariance matrices (including bin-to-bin mode coupling if non-negligible) must be verified and accommodated.
3. The 2-component dust SED basis $(f_1, f_2)$ in `H3` assumes known nominal SEDs (or moment expansion $f_1, f_1\ln(\nu/\nu_0)$); in Wave 2 we must ALSO stress-test non-parametric/free-SED dust decorrelation and sky-patch ($b>0$ vs $b<0$, $f_{\rm sky}$ ladder, HI4PI filament-conditioned) splits against Seat `N1-4`'s adversarial counterexamples!
