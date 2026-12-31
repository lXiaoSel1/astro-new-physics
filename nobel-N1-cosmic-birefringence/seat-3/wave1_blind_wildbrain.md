# Seat N1-3 (Blind Wild-Brain) — Wave 1 Independent Theoretical Proposal
**Topic N1:** Cosmic Birefringence ($4.8\sigma$ Macroscopic Parity Violation in Public CMB Sky Maps)  
**Author Seat:** Seat N1-3 (Strictly Blind — Zero reads of `seat-1`, `seat-2`, `seat-4`, `seat-5`, or `seat-6`)  
**Timestamp (UTC):** `2026-12-30T20:10:00Z`  
**Data Provenance Declaration:** **100% ANALYTICAL, SYMBOLIC (SymPy), AND SYNTHETIC WISHART MOCK VERIFICATION.** No real sky map numbers are claimed in this Wave 1 blind manuscript.  
**Verification Artifacts:**
- Script: `d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-3\wave1_wildbrain_verify.py`
- Results JSON: `d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-3\wave1_wildbrain_results.json`
- SHA-256 Receipt: `d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-3\wave1_receipt.txt`

---

## Executive Summary (First-Principles Core Idea)

Standard Minami–Komatsu (2020) and Eskilt (2022/2026) cosmic birefringence estimators work directly on real power spectra $(C_\ell^{E_i E_j}, C_\ell^{B_i B_j}, C_\ell^{E_i B_j})$ and assume either vanishing foreground $EB$ or a **parametric single-SED dust-$EB$ ansatz** (e.g. Clark et al. filament misalignment $\sin(4\psi_\ell)$ scaled by one effective SED). This leaves them vulnerable to 3D line-of-sight frequency-decorrelated multi-component dust, spatially varying spectral indices $\beta_d(\hat n)$, and instrumental miscalibration degeneracies.

From first principles, we reformulate the multi-frequency CMB polarization problem as a **$U(1)^{N_\nu}$ gauge theory** acting on two exact complex $N_\nu \times N_\nu$ cross-spectrum tensors at every multipole $\ell$:
- The **Hermitian ($\beta$-blind, spin-0) tensor** $\mathbf{H}_\ell^{\rm obs} = (\mathbf{C}_\ell^{EE} + \mathbf{C}_\ell^{BB}) + i(\mathbf{C}_\ell^{BE} - \mathbf{C}_\ell^{EB})$, transforming in the **adjoint** representation $\mathbf{U}(\boldsymbol{\alpha})\,\mathbf{H}_\ell^{\rm sky}\,\mathbf{U}(\boldsymbol{\alpha})^\dagger$;
- The **Complex-Symmetric ($\beta$-charged, spin-4) tensor** $\mathbf{S}_\ell^{\rm obs} = (\mathbf{C}_\ell^{EE} - \mathbf{C}_\ell^{BB}) + i(\mathbf{C}_\ell^{EB} + \mathbf{C}_\ell^{BE})$, transforming in the **symmetric rank-2** representation $\mathbf{U}(\boldsymbol{\alpha})\,\mathbf{S}_\ell^{\rm sky}\,\mathbf{U}(\boldsymbol{\alpha})^T$ with cosmological phase $e^{i4\beta}$.

This exact complex tensor decomposition splits the $(\boldsymbol{\alpha}, \beta, \text{3D-dust-}EB)$ problem cleanly into **one exact no-go theorem** and **three non-parametric, SED-free constructions**:
1. **Theorem 0 (Exact Global Gauge Obstruction):** Proves the exact global shift symmetry $(\alpha_i, \beta, P_i^{\rm fg}) \mapsto (\alpha_i + \delta, \beta - \delta, e^{-i2\delta}P_i^{\rm fg})$ of all 2-point spectra, establishing the sharp mathematical boundary of what *no* 2-point estimator can break.
2. **Theorem 1 ($U(1)^{N_\nu}$ Wilson-Loop Closure Phase $\Phi_{ijk}(\ell)$):** $\Phi_{ijk}(\ell) \equiv \arg(H_{ij}^{\rm obs} H_{jk}^{\rm obs} H_{ki}^{\rm obs})$ cancels **all** instrumental angles $\alpha_i$ and $\beta$ identically to all orders, vanishes identically for any single-SED dust (even with huge arbitrary $C_\ell^{EB,\rm dust}$), and directly detects 3D twisted magnetic-field dust chirality $\mathcal{X}_{ab}(\ell) = C_\ell^{E_a B_b} - C_\ell^{E_b B_a}$.
3. **Stage 1 — Exact Dust-Free Recovery of $\gamma_i \equiv \alpha_i + \beta$ (Theorems 2A, 2B, 2C):**
   - **Theorem 2A (Acoustic-Harmonic Differential Filter):** Applies an exact smooth-power-law-annihilating matched filter $\mathcal{D}$ to $\mathbf{H}_\ell^{\rm obs}, \mathbf{S}_\ell^{\rm obs}$ over the CMB acoustic peaks ($\ell \in [200, 1350]$), extracting $\gamma_i = \alpha_i + \beta$ with zero matrix inversion, immunity to arbitrary $K$ (even continuous $K=\infty$) smooth foregrounds, and realistic Planck+ACT precision $\sigma(\gamma_{143}) = 0.067^\circ$ (bias $< 0.004^\circ$).
   - **Theorem 2B (Exact Joint Hermitian–Symmetric Matrix Pencil):** Even for **non-smooth, arbitrarily wiggly** $K$-component chiral 3D dust ($K < N_\nu$), solving $\widehat{\mathbf{H}}_{\rm peak}\mathbf{w}_0 = \lambda_0 \widehat{\mathbf{H}}_{\rm trough}\mathbf{w}_0$ yields the exact calibrated foreground annihilator $\mathbf{A}^\dagger \mathbf{w}_0 = \mathbf{0}$ and recovers $\gamma_i = \frac{1}{4}\arg((\mathbf{H}_\ell^{\rm obs}\mathbf{w}_0)_i(\mathbf{S}_\ell^{\rm obs}\mathbf{w}_0^*)_i)$ to machine precision ($10^{-13}\,\mathrm{deg}$).
   - **Theorem 2C (Cross-Resolution Low-Frequency Calibration):** Extends $\gamma_j$ cleanly to low-resolution synchrotron channels (23, 30, 70 GHz) inside their own beam windows by cross-correlating against the dust-nulled high-resolution CMB field.
4. **Stage 2 — CMB-Nulled Foreground Tensor $\mathbf{M}_\ell = e^{-i4\beta}\mathbf{D}\mathbf{S}_\ell^{\rm fg}\mathbf{D}^T$ (Theorems 3A, 3B, 3C):**
   Derotating all channels by $-\gamma_i$ eliminates **all $N_\nu$ angles $\alpha_i$** and aligns the CMB to zero rotation; applying any CMB-nulling contrast matrix $\mathbf{D}$ ($\mathbf{D}\mathbf{1} = \mathbf{0}$) eliminates CMB cosmic variance mode-by-mode and leaves **pure foregrounds rotated by $-4\beta$**:
   - **Theorem 3A:** The minor eigenvalue $\mu_2 = \chi^2_{\rm null}(\hat\beta)$ of the $2\times 2$ Phase-Coherence Gram Matrix is a non-parametric $\chi^2$ test rejecting multi-component chromatic dust-$EB$ mimics without any dust SED template.
   - **Theorem 3B & 3C (Chiral-Rank Pencil & Blind Chiral-Nulling Rayleigh Quotient):** Recovers $\beta_{\rm true}$ blindly (zero SED formula, zero dust-$EB$ template) whenever at least one foreground component has zero self-chirality ($B_{KK} = 0$), **even in the presence of arbitrary self-chirality $B_{aa}(\ell)$ and inter-component cross-chirality $B_{aK}(\ell), \mathcal{X}_{aK}(\ell) \neq 0$**.

Crucially, our honest 150-realization cross-split Wishart Monte Carlo reveals a sharp, fundamental astrophysical limitation on **current** public data: while Stage 1 ($\hat\gamma_{143}^{\rm acoustic}$, $\sigma = 0.067^\circ$) and Theorem 3A ($\chi^2_{\rm null}$) operate immediately at high precision on Planck PR4 + ACT DR6, pure self-calibrated synchrotron-anchored separation of $\beta$ without hardware angle priors is fundamentally limited by current LFI 30 / WMAP K beam-noise calibration ($\sigma(\gamma_{30}) \approx 0.50^\circ \implies \sigma_{\rm tot}(\hat\beta) \approx 0.60^\circ$), tightening to $\sigma_{\rm tot}(\hat\beta) \approx 0.13^\circ$ (with calibrated 63%–70% / 93%–94% empirical coverage) only with next-generation low-frequency resolution/sensitivity (LiteBIRD/SO-like 23–70 GHz).

---

## 1. Exact $U(1)^{N_\nu}$ Gauge-Tensor Formulation

Consider $N_\nu$ frequency channels $i \in \{1,\dots,N_\nu\}$ in CMB thermodynamic temperature units ($\mu\mathrm{K}_{\rm CMB}$) after beam deconvolution, with cross-split spectra ($A \times B$) so instrumental noise bias vanishes identically in expectation on all entries including $i = j$. Define the complex polarization harmonic field:
$$P_{i,\ell m}^{\rm obs} \equiv E_{i,\ell m}^{\rm obs} + i B_{i,\ell m}^{\rm obs} = e^{i2\alpha_i}\left(e^{i2\beta} P_{\ell m}^{\rm CMB} + P_{i,\ell m}^{\rm fg}\right) + n_{i,\ell m}^P, \qquad \bar{P}_{i,\ell m}^{\rm obs} \equiv E_{i,\ell m}^{\rm obs} - i B_{i,\ell m}^{\rm obs}.$$
Because real Stokes maps satisfy $E_{\ell m}^* = (-1)^m E_{\ell,-m}$ and $B_{\ell m}^* = (-1)^m B_{\ell,-m}$, the cross-spectra $C_\ell^{X_i Y_j} \equiv \frac{1}{2\ell+1}\sum_{m=-\ell}^{\ell} X_{i,\ell m} Y_{j,\ell m}^*$ are strictly real, with $\mathbf{C}_\ell^{EE}, \mathbf{C}_\ell^{BB}$ symmetric but $\mathbf{C}_\ell^{EB}$ **asymmetric** ($\mathbf{C}_\ell^{BE} = (\mathbf{C}_\ell^{EB})^T \neq \mathbf{C}_\ell^{EB}$).

Form the three exact complex correlation tensors (bijective to all 2-point cross-spectra):
$$H_{ij}^{\rm obs}(\ell) \equiv \frac{1}{2\ell+1}\sum_m P_{i,\ell m}^{\rm obs}(P_{j,\ell m}^{\rm obs})^* = \left(C_\ell^{E_i E_j,\rm obs} + C_\ell^{B_i B_j,\rm obs}\right) + i\left(C_\ell^{E_j B_i,\rm obs} - C_\ell^{E_i B_j,\rm obs}\right),$$
$$S_{ij}^{\rm obs}(\ell) \equiv \frac{1}{2\ell+1}\sum_m P_{i,\ell m}^{\rm obs}(\bar{P}_{j,\ell m}^{\rm obs})^* = \left(C_\ell^{E_i E_j,\rm obs} - C_\ell^{B_i B_j,\rm obs}\right) + i\left(C_\ell^{E_i B_j,\rm obs} + C_\ell^{E_j B_i,\rm obs}\right),$$
$$V_{ij}^{\rm obs}(\ell) \equiv \frac{1}{2\ell+1}\sum_m P_{i,\ell m}^{\rm obs}(T_{j,\ell m}^{\rm obs})^* = C_\ell^{E_i T_j,\rm obs} + i C_\ell^{B_i T_j,\rm obs}.$$

Let $\mathbf{U}(\boldsymbol{\alpha}) \equiv \mathrm{diag}(e^{i2\alpha_1}, \dots, e^{i2\alpha_{N_\nu}}) \in U(1)^{N_\nu}$, $\mathbf{u} \equiv e^{i2\beta}\mathbf{U}(\boldsymbol{\alpha})\mathbf{1} = (e^{i2(\alpha_1+\beta)}, \dots, e^{i2(\alpha_{N_\nu}+\beta)})^T$, $I_\ell^{\rm CMB} \equiv C_\ell^{EE,\rm CMB} + C_\ell^{BB,\rm CMB}$, and $\Delta_\ell^{\rm CMB} \equiv C_\ell^{EE,\rm CMB} - C_\ell^{BB,\rm CMB}$. Under a $K$-component foreground model $P_{i,\ell m}^{\rm fg} = \sum_{a=1}^{K} f_a(\nu_i) P_{a,\ell m}$ with SED matrix $\mathbf{F} \in \mathbb{R}^{N_\nu \times K}$ and calibrated mixing matrix $\mathbf{A} \equiv \mathbf{U}(\boldsymbol{\alpha})\mathbf{F}$, expectation values obey the **exact all-angles identities**:
$$\mathbf{H}_\ell^{\rm obs} = I_\ell^{\rm CMB}\,\mathbf{u}\mathbf{u}^\dagger + \mathbf{A}\,\mathbf{\Gamma}_\ell^{\rm fg}\,\mathbf{A}^\dagger, \qquad \mathbf{S}_\ell^{\rm obs} = \Delta_\ell^{\rm CMB}\,\mathbf{u}\mathbf{u}^T + \mathbf{A}\,\mathbf{\Sigma}_\ell^{\rm fg}\,\mathbf{A}^T, \qquad \mathbf{V}_\ell^{\rm obs} = \mathbf{U}(\boldsymbol{\alpha})\left[e^{i2\beta} C_\ell^{TE,\rm CMB}\mathbf{1}\mathbf{1}^T + \mathbf{V}_\ell^{\rm fg}\right],$$
where $\mathbf{\Gamma}_\ell^{\rm fg} \in \mathbb{C}^{K\times K}$ is Hermitian PSD and $\mathbf{\Sigma}_\ell^{\rm fg} \in \mathbb{C}^{K\times K}$ is complex symmetric, both completely unconstrained functions of $\ell$.

---

## 2. Exact Theorems & Sharp Counterexample Boundaries

### Theorem 0 (Exact Global Gauge Obstruction)
**Statement:** For any $\delta \in \mathbb{R}$, the simultaneous global transformation
$$(\alpha_i,\;\beta,\;P_{i,\ell m}^{\rm fg}) \;\longmapsto\; (\alpha_i + \delta,\;\beta - \delta,\;e^{-i2\delta}P_{i,\ell m}^{\rm fg}),$$
under which $\mathbf{\Gamma}_\ell^{\rm fg} \mapsto \mathbf{\Gamma}_\ell^{\rm fg}$, $\mathbf{\Sigma}_\ell^{\rm fg} \mapsto e^{-i4\delta}\mathbf{\Sigma}_\ell^{\rm fg}$, and $\mathbf{V}_\ell^{\rm fg} \mapsto e^{-i2\delta}\mathbf{V}_\ell^{\rm fg}$, leaves **all** observed 2-point spectra $(\mathbf{H}_\ell^{\rm obs}, \mathbf{S}_\ell^{\rm obs}, \mathbf{V}_\ell^{\rm obs}, \mathbf{C}_\ell^{TT,\rm obs})$ **identically invariant** at every multipole $\ell$ and frequency pair $(i, j)$.

**Proof & Consequence:** $\mathbf{U}(\boldsymbol{\alpha}+\delta\mathbf{1}) = e^{i2\delta}\mathbf{U}(\boldsymbol{\alpha})$; the factors $e^{\pm i2\delta}$ cancel identically in $\mathbf{H}_\ell^{\rm obs}$, $\mathbf{S}_\ell^{\rm obs}$, and $\mathbf{V}_\ell^{\rm obs}$ (symbolically verified in SymPy). Consequently, **no** 2-point estimator can break the global $(\bar\alpha, \beta)$ degeneracy without *either* (a) external hardware/astrophysical angle calibration on at least one channel, *or* (b) a physical symmetry/structure condition violated by rigid rotation $P_i^{\rm fg} \mapsto e^{-i2\delta} P_i^{\rm fg}$ (such as at least one foreground component or sky-region/filament sub-sector being parity-even, or $f_{\rm fil} < 1$ spin-2/spin-4 phase splitting).

---

### Theorem 1 (Exact $U(1)^{N_\nu}$ Wilson-Loop Closure Phase for 3D Chiral Dust)
**Definition:** For any frequency triple $(i, j, k)$ and multipole $\ell$, define the Hermitian holonomy (closure phase):
$$\Phi_{ijk}(\ell) \equiv \arg\!\Big(H_{ij}^{\rm obs}(\ell)\,H_{jk}^{\rm obs}(\ell)\,H_{ki}^{\rm obs}(\ell)\Big) \in (-\pi, \pi].$$

**Theorem:**
1. **Exact All-Orders Invariance:** $\Phi_{ijk}(\ell) = \arg(H_{ij}^{\rm sky} H_{jk}^{\rm sky} H_{ki}^{\rm sky})$ is identically independent of all instrumental miscalibration angles $\{\alpha_1, \dots, \alpha_{N_\nu}\}$ and of isotropic cosmic birefringence $\beta$.
2. **Exact Single-SED Null Identity:** If foregrounds have real SEDs ($\mathbf{F} \in \mathbb{R}^{N_\nu \times K}$) and either $K = 1$ (arbitrary scale-dependent parity violation $C_\ell^{EB,\rm dust}(\ell) \neq 0$!) or all inter-component antisymmetric cross-chiralities vanish ($\mathcal{X}_{ab}(\ell) \equiv C_\ell^{E_a B_b}(\ell) - C_\ell^{E_b B_a}(\ell) = 0$ for all $a < b$), then $\mathbf{H}_\ell^{\rm sky}$ is real symmetric and $\Phi_{ijk}(\ell) \equiv 0 \pmod{\pi}$ at every $\ell$.
3. **Direct 3D Magnetic-Twist Signature:** Whenever $K \ge 2$ foreground components have distinct real SEDs and non-zero line-of-sight magnetic twist $\mathcal{X}_{ab}(\ell) \neq 0$,
   $$\mathrm{Im}\,H_{ij}^{\rm sky}(\ell) = -\sum_{1 \le a < b \le K} \big(f_a(\nu_i)f_b(\nu_j) - f_b(\nu_i)f_a(\nu_j)\big)\,\mathcal{X}_{ab}(\ell) \neq 0,$$
   generating generically non-zero $\Phi_{ijk}(\ell) \neq 0$ and $\ell$-dependent pair phases $\partial_\ell\arg H_{ij}^{\rm obs}(\ell) \neq 0$.

**Sharp Failure Modes / Counterexamples:**
- Uncorrelated or untwisted 2-component chiral dust ($\mathcal{X}_{12} = 0$, $C_\ell^{E_1 B_1} \neq 0$, $C_\ell^{E_2 B_2} \neq 0$) yields $\Phi_{ijk} \equiv 0$ (caught instead by Theorems 3A–3C).
- Frequency-dependent Faraday rotation ($f_a(\nu) \propto e^{i2\mathrm{RM}\lambda^2} \in \mathbb{C}$) breaks the real-SED hypothesis and also generates $\Phi_{ijk} \neq 0$ (explicitly verified in Suite 1 at $\mathrm{RM} = 150\,\mathrm{rad/m^2}$: $|\Phi|_{\max} = 0.883^\circ$).

---

### Stage 1: Exact Dust-Free Recovery of $\gamma_i \equiv \alpha_i + \beta$ (Theorems 2A, 2B, 2C)

#### Theorem 2A (Acoustic-Harmonic Differential Filter — Noise-Optimal, $K = \infty$ Smooth-Foreground Immune)
Let $\mathcal{D}[g] \equiv \sum_{\ell \in \mathcal{L}} d_\ell g(\ell)$ be a linear multipole filter supported on the CMB acoustic regime $\mathcal{L} \subset [200, 1350]$ constructed orthogonal to a smooth foreground basis $\mathcal{B}_{\rm smooth} = \{\ell^{q_m}, \ell^{-\gamma_0}\ln\ell, \ell^{-\gamma_0}\ln^2\ell\}$ ($\mathcal{D}[b] = 0\;\forall b \in \mathcal{B}_{\rm smooth}$) and matched to $\Delta_\ell^{\rm CMB}$ ($\mathcal{D}[\Delta^{\rm CMB}] = 1$). Applying $\mathcal{D}$ to $\mathbf{H}_\ell^{\rm obs}$ and $\mathbf{S}_\ell^{\rm obs}$ across high-resolution bands $\mathcal{H}$ yields exact rank-1 matrices (up to non-smooth residuals $\mathbf{E}_{\mathcal{D}}$):
$$\mathbf{H}_{\mathcal{D}} = \mathcal{D}[I^{\rm CMB}]\,\mathbf{u}_{\mathcal{H}}\mathbf{u}_{\mathcal{H}}^\dagger + \mathbf{E}_{\mathcal{D}}^{(H)}, \qquad \mathbf{S}_{\mathcal{D}} = \mathcal{D}[\Delta^{\rm CMB}]\,\mathbf{u}_{\mathcal{H}}\mathbf{u}_{\mathcal{H}}^T + \mathbf{E}_{\mathcal{D}}^{(S)}.$$
The leading eigenvector of noise-weighted $\mathbf{H}_{\mathcal{D}}$ yields all relative angles $\delta\alpha_i = \alpha_i - \alpha_{\rm ref}$ without matrix inversion, and the derotated contraction $\mathbf{w}_{\rm ch}^T \mathbf{S}_{\mathcal{D}}^{\rm derot} \mathbf{w}_{\rm ch}$ yields $\gamma_{\rm ref} = \alpha_{\rm ref} + \beta$, hence **all $\gamma_i = \alpha_i + \beta$ ($i \in \mathcal{H}$)**.
- **Sharp Failure Mode:** Fails if foreground power oscillates in phase with CMB baryon acoustic oscillations ($\mathbf{E}_{\mathcal{D}} \neq \mathbf{0}$; verified in Suite 1 `counterexample_wiggly_acoustic_dust`, where Theorem 2A acquires a $0.185^\circ$ bias — which Theorem 2B eliminates completely!).

#### Theorem 2B (Exact Joint Hermitian–Symmetric Matrix Pencil — Smoothness-Free!)
**Hypotheses:** (i) $N_\nu \ge K + 1$ channels; (ii) real foreground SED matrix $\mathbf{F} \in \mathbb{R}^{N_\nu \times K}$ with $\mathbf{1} \notin \mathrm{col}(\mathbf{F})$, and completely **arbitrary** (even BAO-wiggly, twisted, chiral!) $\mathbf{\Gamma}_\ell^{\rm fg}, \mathbf{\Sigma}_\ell^{\rm fg}$; (iii) $\Delta_\ell^{\rm CMB} > 0$; (iv) two multipole aggregates (e.g. acoustic peaks vs. troughs) for which $\lambda_0 = I_{\rm peak}^{\rm CMB} / I_{\rm trough}^{\rm CMB}$ is distinct from the eigenvalues of $(\mathbf{\Gamma}_{\rm peak}^{\rm fg}, \mathbf{\Gamma}_{\rm trough}^{\rm fg})$.

**Theorem:** Project $\mathbf{H}_{\rm peak}^{\rm obs}, \mathbf{H}_{\rm trough}^{\rm obs}$ onto their $(K+1)$-dimensional active range $\mathcal{R} = \mathrm{col}(\mathbf{Q})$ and solve the reduced Hermitian generalized eigenproblem $\widehat{\mathbf{H}}_{\rm peak}\widehat{\mathbf{w}}_0 = \lambda_0 \widehat{\mathbf{H}}_{\rm trough}\widehat{\mathbf{w}}_0$, lifting $\mathbf{w}_0 = \mathbf{Q}\widehat{\mathbf{w}}_0$. Then:
1. $\mathbf{A}^\dagger \mathbf{w}_0 = \mathbf{0}$ **exactly**, and since $\mathbf{F}$ is real, $\mathbf{A}^T \mathbf{w}_0^* = (\mathbf{A}^\dagger \mathbf{w}_0)^* = \mathbf{0}$ **automatically**!
2. Defining $\mathbf{v}_0(\ell) \equiv \mathbf{H}_\ell^{\rm obs}\mathbf{w}_0 = I_\ell^{\rm CMB}(\mathbf{u}^\dagger\mathbf{w}_0)\mathbf{u}$ and $\mathbf{s}_0(\ell) \equiv \mathbf{S}_\ell^{\rm obs}\mathbf{w}_0^* = \Delta_\ell^{\rm CMB}(\mathbf{u}^\dagger\mathbf{w}_0)^*\mathbf{u}$:
   - $\mathbf{v}_0(\ell)$ has **strictly equal moduli** $|(\mathbf{v}_0)_1| = \dots = |(\mathbf{v}_0)_{N_\nu}|$ (uniquely tagging the achromatic CMB eigenvector!), and
   - the arbitrary complex phase of $\mathbf{w}_0$ cancels identically in the componentwise product:
   $$(\mathbf{v}_0(\ell))_i\,(\mathbf{s}_0(\ell))_i = I_\ell^{\rm CMB}\,\Delta_\ell^{\rm CMB}\,|\mathbf{u}^\dagger\mathbf{w}_0|^2\,e^{i4(\alpha_i + \beta)} \implies \boxed{\gamma_i \equiv \alpha_i + \beta = \frac{1}{4}\arg\!\Big((\mathbf{H}_\ell^{\rm obs}\mathbf{w}_0)_i\,(\mathbf{S}_\ell^{\rm obs}\mathbf{w}_0^*)_i\Big) \pmod{\frac{\pi}{2}}.}$$
- **Sharp Failure Modes:** Breaks if $K \ge N_\nu$ (subspace saturation) or $\mathbf{F} \notin \mathbb{R}^{N_\nu \times K}$ (complex SED / Faraday rotation). Under realistic noise, inverting a near-singular $\widehat{\mathbf{H}}_{\rm trough}$ amplifies noise on weak foreground modes (hence Theorem 2A is preferred for noisy Stage-1 data while Theorem 2B proves smoothness-free exactness).

#### Theorem 2C (Exact Cross-Resolution Extension to Low-Frequency Bands)
Given $\gamma_a$ ($a \in \mathcal{H}$) and real CMB-preserving dust-nulling weights $\mathbf{c}_0$ ($\mathbf{c}_0^T \mathbf{1} = 1$, $\mathbf{c}_0^T \mathbf{F}_{\mathcal{H}} = \mathbf{0}$) on high-resolution bands $\mathcal{H}$, any low-resolution channel $j \notin \mathcal{H}$ (e.g. 23, 30, 70 GHz) is calibrated inside its own clean beam window $\ell \le \ell_{\max}(j)$ with zero foreground bias via:
$$h_j(\ell) \equiv \mathbf{c}_0^T\mathbf{U}(-\boldsymbol{\gamma}_{\mathcal{H}})\mathbf{H}_{\mathcal{H},j}^{\rm obs}(\ell) = e^{-i2\gamma_j} I_\ell^{\rm CMB}, \qquad s_j(\ell) \equiv \mathbf{c}_0^T\mathbf{U}(-\boldsymbol{\gamma}_{\mathcal{H}})\mathbf{S}_{\mathcal{H},j}^{\rm obs}(\ell) = e^{+i2\gamma_j}\Delta_\ell^{\rm CMB},$$
$$\boxed{\gamma_j \equiv \alpha_j + \beta = \frac{1}{2}\arg\!\left(\sum_{\ell \le \ell_{\max}(j)} w_{j,\ell}\big[s_j(\ell) + h_j^*(\ell)\big]\right).}$$

---

### Stage 2: CMB-Nulled Foreground Tensor & Blind Separation of $\beta$ (Theorems 3A, 3B, 3C)

Derotate all $N_\nu$ channels by $-\gamma_i = -(\alpha_i + \beta)$:
$$\tilde{P}_{i,\ell m} \equiv e^{-i2\gamma_i} P_{i,\ell m}^{\rm obs} = P_{\ell m}^{\rm CMB} + e^{-i2\beta} P_{i,\ell m}^{\rm fg} + \tilde{n}_{i,\ell m}^P.$$
**All $N_\nu$ instrumental angles $\alpha_i$ vanish identically**, the CMB becomes rotation-free, and every foreground component at every frequency acquires the exact common cosmological phase $e^{-i2\beta}$. Applying any real orthonormal $(N_\nu - 1) \times N_\nu$ Helmert contrast matrix $\mathbf{D}$ satisfying $\mathbf{D}\mathbf{1} = \mathbf{0}$ eliminates the CMB (and CMB cosmic variance) identically:
$$\mathbf{M}_\ell \equiv \mathbf{D}\,\tilde{\mathbf{S}}_\ell\,\mathbf{D}^T = e^{-i4\beta}\,\mathbf{D}\,\mathbf{F}\,\mathbf{\Sigma}_\ell^{\rm fg}\,\mathbf{F}^T\,\mathbf{D}^T, \qquad \mathbf{H}_\ell^{\rm fg,D} \equiv \mathbf{D}\,\tilde{\mathbf{H}}_\ell\,\mathbf{D}^T = \mathbf{D}\,\mathbf{F}\,\mathbf{\Gamma}_\ell^{\rm fg}\,\mathbf{F}^T\,\mathbf{D}^T.$$

#### Theorem 3A (Non-Parametric Achromatic Phase-Coherence Gram Test)
Stack $(\mathrm{Re}\,M_{pq\ell}, \mathrm{Im}\,M_{pq\ell})$ over all frequency-contrast pairs and foreground multipoles with inverse-variance weights $w_{pq\ell}$ into the $2 \times 2$ real symmetric Gram matrix $\mathbf{G}$ with eigenvalues $\mu_1 \ge \mu_2 \ge 0$ and leading eigenvector $(\cos\theta_*, \sin\theta_*)^T$. Under true isotropic $\beta$ plus arbitrary $K$-component **parity-even** foregrounds ($\mathbf{\Sigma}_\ell^{\rm fg} \in \mathbb{R}^{K\times K}$):
$$\mu_2 = \min_{\beta'} \sum_{p \le q,\ell} w_{pq\ell}\big[\mathrm{Im}(e^{i4\beta'} M_{pq\ell})\big]^2 = \chi^2_{\rm null}(\hat\beta) \equiv 0 \text{ (noiseless)}, \qquad \hat\beta = -\frac{1}{4}\theta_* \pmod{\frac{\pi}{4}}.$$
Excess $\chi^2_{\rm null} = \mu_2$ directly falsifies single-angle achromatic parity violation without any dust SED template.

#### Theorem 3B (Chiral-Rank Drop Pencil & Band-Ordered Dust Nulling)
Suppose the foreground sector has $K \le N_\nu - 1$ real-SED components: $K_c$ arbitrarily chiral components and $K_0 \ge 1$ parity-even components with zero symmetric cross-$EB$ into the chiral block ($\mathrm{Im}\,\Sigma_{\rm cross} = \mathbf{0}$, arbitrary real cross-correlation $\mathrm{Re}\,\Sigma_{\rm cross} \neq \mathbf{0}$ allowed!). Restricting $\mathbf{M}_\ell = \mathbf{R}_\ell + i\mathbf{I}_\ell$ to the $K$-dimensional active real foreground subspace $\mathcal{F} \subset \mathbb{R}^{N_\nu - 1}$, the real symmetric pencil $\widehat{\mathbf{I}}_\ell \mathbf{y} = -\tan(4\beta')\widehat{\mathbf{R}}_\ell \mathbf{y}$ has $t_* = \tan(4\beta)$ as an **exact generalized eigenvalue of multiplicity $\ge K_0$** at every $\ell$.
- **Practical Noisy Implementation (Band-Ordered Dust Nulling, Theorem 3B-BO):** On the high-SNR 2D foreground manifold $\mathcal{F}_2 = \mathrm{col}(\mathbf{Q}_{\rm fg})$ discovered blindly from whitened $\mathbf{H}_\ell^{\rm fg,D}$, the CMB-nulled cross-vector with the highest dust-dominated channel $\mathbf{h}_{\rm hi} \equiv \sum_\ell w_\ell \mathrm{Re}(\mathbf{Q}_{\rm fg}^T \mathbf{D}\tilde{\mathbf{H}}_\ell \mathbf{e}_{353})$ points strictly along the dust subspace (since $\mathbf{D}\mathbf{1} = \mathbf{0}$ nulls CMB and $f_{\rm sync}(353) \approx 0$). Its unique orthogonal unit vector $\mathbf{q}_{\rm sync} \perp \mathbf{h}_{\rm hi}$ inside $\mathcal{F}_2$ blindly nulls dust **without any SED formula or dust-$EB$ model**, yielding $\hat\beta$ from $\mathbf{q}_{\rm sync}^T \mathbf{M}_\ell \mathbf{q}_{\rm sync}$ while propagating both Stage-1 $\sigma(\hat\gamma_i)$ and Stage-2 foreground variance!

#### Theorem 3C (Blind Chiral-Nulling Rayleigh Quotient — Kills Inter-Cloud Cross-Chirality $B_{12} \neq 0$!)
**Hypotheses:** $K \le N_\nu - 1$ real-SED components, of which at least one component $K$ has zero self-chirality ($B_{KK}(\ell) \equiv 0$), while the remaining $K - 1$ components have **completely arbitrary** self-chirality $B_{aa}(\ell)$ AND **arbitrary symmetric & antisymmetric cross-chirality** $B_{aK}(\ell), \mathcal{X}_{aK}(\ell) \neq 0$ (even breaking Theorem 3B's determinant!).
**Theorem:** For $\mathbf{q}_* \in \mathcal{F}$ orthogonal to the $K-1$ chiral components ($\mathbf{q}_*^T \mathbf{D}\mathbf{f}_a = 0$ for $a < K$, $\mathbf{q}_*^T \mathbf{D}\mathbf{f}_K \neq 0$), all $B_{aa}$ and **all cross-chirality terms $B_{aK}$ cancel identically**:
$$\mathbf{q}_*^T \mathbf{M}_\ell \mathbf{q}_* = e^{-i4\beta}(\mathbf{q}_*^T \mathbf{D}\mathbf{f}_K)^2 A_{KK}(\ell) \implies \mathcal{R}(\mathbf{q}_*) \equiv \frac{\mu_2(\mathbf{q}_*)}{\mu_1(\mathbf{q}_*)} \equiv 0, \qquad \hat\beta(\mathbf{q}_*) = \beta.$$
- **Sharp Failure Modes:** (i) If a chiral component has a strictly $\ell$-independent phase $\psi_1(\ell) \equiv \psi_0$, $\mathcal{R}(\mathbf{q})$ has a second zero-valley at $\beta - \psi_0$ (resolved by band-order labeling of $\mathbf{c} = \mathbf{D}^T\mathbf{Q}_{\rm fg}\mathbf{q}$); (ii) under finite noise when $\mathrm{Var}_\ell(\psi_{\rm dust})$ has small $\Delta\chi^2$, blind `argmin_q chi2(q)` jumps between valleys unless band-order labeled (explicitly discovered in our v2 MC and solved by Theorem 3B-BO in v3); (iii) if all $K$ components are rigidly rotated by $\psi_0$, Theorem 0 forbids identifiability.

---

## 3. Verification Results (Symbolic + Exact Noiseless + 150-Realization Wishart MC)

**All numbers below are from `wave1_wildbrain_verify.py` (`wave1_wildbrain_results.json`) — SYNTHETIC MOCKS & SYMBOLIC ALGEBRA ONLY.**

### 3.1 Suite 0 — SymPy Symbolic Verification: **12 / 12 Exact `True`**
Symbolically verified to exact zero residual: Theorem 0 invariance of $(\mathbf{H}, \mathbf{S}, \mathbf{V})$; Theorem 1 Wilson-loop invariance, $K=1$ nullity, and $K=2$ antisymmetric factorization; Theorem 2B exact 3-channel recovery for arbitrary complex $\mathbf{\Gamma}^{\rm fg}, \mathbf{\Sigma}^{\rm fg}$; Theorem 2C cross-resolution calibration; Theorem 3B determinant zero at $\beta'=\beta$ even with $A_{12}\neq 0$; Theorem 3C exact vanishing of $\mathrm{Im}(e^{i4\beta}\mathbf{q}_*^T\mathbf{M}\mathbf{q}_*)$ even with $B_{11}, B_{12} \neq 0$; and Theorem 3B counterexample $\det(\mathrm{Im}\,\mathbf{\Sigma}_{3c}) = -B_{12}^2$.

### 3.2 Suite 1 — Exact Noiseless Recovery & Counterexample Boundaries (7-Band `[23, 30, 70, 100, 143, 217, 353]` GHz + HFI-4Band)

| Synthetic Scenario | $\beta_{\rm true}$ | Thm 1 $|\Phi|_{\max}$ | Thm 2B $\max|\Delta\gamma|$ | Thm 3C $\hat\beta$ | Thm 3B-BO $\hat\beta$ | HFI-MK (no dust $EB$) | HFI-MK (1-SED $EB$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `true_beta_twisted` ($K=3$, $12^\circ$ twist, $B_{01}\neq 0$) | $+0.28^\circ$ | $0.532^\circ$ | $4.0\times 10^{-13\circ}$ | **$+0.280000^\circ$** | **$+0.28000^\circ$** | $-2.6444^\circ$ | $+0.4064^\circ$ |
| `adversarial_null_mimic` (2-comp decorr. dust mimic) | $0.00^\circ$ | $0.115^\circ$ | $3.2\times 10^{-14\circ}$ | **$+0.000000^\circ$** | **$+0.00000^\circ$** | $+0.5500^\circ$ | $+0.4849^\circ$ |
| `counterexample_rigid_rotation` (**Thm 0 boundary**) | $0.00^\circ$ | $0.000^\circ$ | $6.3\times 10^{-15\circ}$ | $+0.280000^\circ$ | $+0.28000^\circ$ | $+0.2800^\circ$ | $+0.2800^\circ$ |
| `counterexample_continuous_beta_d` (25 sub-comp, $\sigma_\beta=0.15$) | $+0.28^\circ$ | $0.000^\circ$ | $5.6\times 10^{-6\circ}$ | **$+0.280001^\circ$** | **$+0.28000^\circ$** | $-0.2341^\circ$ | $+0.9685^\circ$ |
| `counterexample_faraday_complex_sed` ($\mathrm{RM}=150$, **complex SED**) | $+0.28^\circ$ | **$0.883^\circ$** | $4.4\times 10^{-14\circ}$ | $-0.693018^\circ$ | $-1.16936^\circ$ | $-0.0817^\circ$ | $+0.5705^\circ$ |
| `counterexample_wiggly_acoustic_dust` (BAO-phase dust!) | $+0.28^\circ$ | $0.611^\circ$ | **$1.6\times 10^{-13\circ}$** | **$+0.280000^\circ$** | **$+0.28000^\circ$** | $-2.6062^\circ$ | $+0.6301^\circ$ |
| `hfi_4band_K2_no_sync_with_B01` (**4 HFI bands ONLY, no Sync**) | $+0.28^\circ$ | $0.135^\circ$ | $3.2\times 10^{-12\circ}$ | **$+0.279996^\circ$** | — | — | — |

### 3.3 Suite 2 — Realistic Cross-Split Wishart Monte Carlo ($N_{\rm MC} = 150$ Realizations, $f_{\rm sky}=0.60$, $\ell \in [30, 1770]$)

| Noise Regime & Synthetic Scenario | $\beta_{\rm true}$ | Thm 2A $\Delta\gamma_{143}$ (bias $\pm$ std) | Thm 2C $\Delta\gamma_{30}$ (bias $\pm$ std) | Thm 3A $\chi^2_{\rm null}$ / dof | Thm 3B-BO $\hat\beta$ (mean $\pm$ emp std) | Analytic $\sigma_{\rm tot}$ (cov68 / cov95) | HFI-MK Baseline (no dust / 1-SED) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Regime A (Current Public-Like)** `true_beta_twisted` | $+0.28^\circ$ | $+0.0029 \pm 0.0668^\circ$ | $-0.0297 \pm 0.5081^\circ$ | $63.5 \pm 27.6$ / 26 | $+0.229 \pm 0.600^\circ$ | $0.717^\circ$ (0.77 / 0.99) | $-2.57^\circ$ ($-20.7\sigma$) / $-1.57^\circ$ |
| **Regime A (Current Public-Like)** `adversarial_null_mimic` | $0.00^\circ$ | $-0.0043 \pm 0.0683^\circ$ | $-0.0009 \pm 0.4796^\circ$ | $31.5 \pm 11.4$ / 26 | $+0.050 \pm 0.611^\circ$ | $0.718^\circ$ (0.73 / 0.99) | **$+0.493^\circ$ ($+4.0\sigma$ fake!)** / $+0.241^\circ$ |
| **Regime B (Next-Gen Low-Freq)** `true_beta_twisted` | $+0.28^\circ$ | $-0.0052 \pm 0.0238^\circ$ | $-0.0055 \pm 0.0496^\circ$ | $380.4 \pm 72.9$ / 47 | **$+0.257 \pm 0.141^\circ$** | $0.129^\circ$ (**0.63 / 0.93**) | — |
| **Regime B (Next-Gen Low-Freq)** `adversarial_null_mimic` | $0.00^\circ$ | $-0.0001 \pm 0.0240^\circ$ | $+0.0037 \pm 0.0506^\circ$ | $58.4 \pm 16.1$ / 47 | **$+0.002 \pm 0.125^\circ$** | $0.129^\circ$ (**0.70 / 0.94**) | — |

*(Regime A noise: WMAP K / Planck LFI / Planck HFI+ACT-like `[340, 210, 190, 45, 25, 55, 280]` $\mu\mathrm{K}\cdot\mathrm{arcmin}$, beams `[50', 32', 13', 7', 5', 5', 5']`. Regime B noise: LiteBIRD/SO-like low-freq `[25, 18, 15, 20, 12, 25, 120]` $\mu\mathrm{K}\cdot\mathrm{arcmin}$, beams `[20', 17', 10', 7', 5', 5', 5']`, achieving $1.92\sigma$ completely blind separation per sky realization with zero dust template and zero hardware calibration, approaching the synchrotron cosmic-variance limit $\sigma_{\rm CV} \approx 0.10^\circ$.)*

---

## 4. Concrete Falsifiable Prediction & Cheapest Kill-Test on Real Public Data

### Falsifiable Prediction (Not Used in Construction)
If the reported $\beta \approx 0.28^\circ$ in Planck PR4 + ACT DR6 is **true isotropic cosmic birefringence** (and not a 2-component frequency-decorrelated Galactic dust-$EB$ mimic):
1. **Acoustic vs. Full-Spectrum Consistency (HFI + ACT):** For every high-resolution channel $i \in \{90, 100, 143, 150, 217, 220\}$ GHz, the non-parametric Theorem 2A acoustic-peak rotation angle $\hat\gamma_i^{\rm acoustic} = \widehat{\alpha_i + \beta}$ (extracted strictly from BAO peaks vs. troughs in $\ell \in [200, 1350]$ with zero dust model) must agree within $1\sigma$ ($\sim 0.07^\circ$) with $\hat\alpha_i^{\rm MK} + \hat\beta^{\rm MK}$ from standard Minami–Komatsu / Eskilt, **AND** must remain constant across independent acoustic peak subsets (Peaks 1–2 vs. Peaks 3–5);
2. **CMB-Nulled Phase Universality (Theorem 3A + 3B-BO):** After derotating all Planck PR4 (LFI 30/44/70 + HFI 100/143/217/353) and WMAP maps by $-\hat\gamma_i$, the CMB-nulled foreground tensor $\mathbf{M}_\ell = \mathbf{D}\tilde{\mathbf{S}}_\ell\mathbf{D}^T$ must exhibit a **universal negative phase** $\arg(\mathbf{q}_{\rm sync}^T \mathbf{M}_\ell \mathbf{q}_{\rm sync}) \approx -4\beta \approx -1.12^\circ$ in the dust-nulled low-frequency (synchrotron) sector **consistent** with the high-frequency dust sector (modulo positive Clark et al. dust $EB$), whereas a dust-only mimic at $\beta_{\rm true} = 0$ produces $\beta_{\rm sync} \approx 0^\circ \neq \beta_{\rm dust}$ and elevated $\chi^2_{\rm null}$ in Theorem 3A;
3. **Wilson-Loop Closure Phase Null (Theorem 1):** Across frequency triples $(100, 217, 353)$ and $(143, 217, 353)$ GHz at $\ell \in [30, 360]$, any detection of $|\Phi_{ijk}| > 3\sigma$ directly proves 3D twisted-magnetic-field multi-component dust chirality $\mathcal{X}_{12} \neq 0$, falsifying every single-SED dust-$EB$ model used in existing birefringence bounds.

### Cheapest Kill-Test on Real Public Data (Executable in < 10 Minutes on CPU!)
Using **already-public Planck PR4 NPIPE half-mission / DetSet cross-spectra** $(C_\ell^{E_i E_j}, C_\ell^{B_i B_j}, C_\ell^{E_i B_j})$ across `100, 143, 217, 353` GHz (plus `30, 70` GHz LFI and ACT DR6 `90, 150, 220` GHz):
1. Compute the complex matrices $\mathbf{H}_\ell^{\rm obs}, \mathbf{S}_\ell^{\rm obs}$ directly from the published bandpowers (zero mapmaking required!).
2. Run **Theorem 1** $\Phi_{ijk}(\ell)$ on `(100, 217, 353)` and `(143, 217, 353)` — immediate zero-parameter test for 3D twisted dust chirality.
3. Run **Theorem 2A** $\hat\gamma_i^{\rm acoustic}$ on HFI + ACT (`\ell \in [200, 1350]`) split by acoustic peak parity (odd vs. even peaks) and Galactic latitude masks ($f_{\rm sky} = 0.40$ vs. $0.70$) — if $\hat\gamma_i^{\rm acoustic}$ shifts significantly with $f_{\rm sky}$ or diverges from $\hat\alpha_i^{\rm MK} + \hat\beta^{\rm MK}$, the single-SED foreground model is immediately falsified.
4. Run **Theorem 3A** $\chi^2_{\rm null}$ on the CMB-nulled matrix $\mathbf{M}_\ell$ across Planck LFI + HFI — immediate zero-SED test of achromatic foreground phase coherence.
