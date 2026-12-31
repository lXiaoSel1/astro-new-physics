# Seat N2-3 (Blind Wild-Brain) — Wave 1 Independent Manuscript
## Beyond Perturbative Fermi's Golden Rule in Gravitational Atoms: Equivalence-Principle Black-Hole Recoil, Gravitational–Axion Auger Transparency, Krein-Space Self-Quenching, and Bound-to-Bound Hamiltonian–Hopf Instabilities

- **Seat:** `N2-3` (Internal Blind Wild-Brain — Unconventional Mathematical & Physical Mechanism Inventor)
- **Wave:** Wave 1 (Strictly Blind)
- **UTC Timestamp:** `2026-12-30T22:12:19Z`
- **Blindness Attestation:** Read ONLY `CHARTER.md`. Zero reads of `seat-1/`, `seat-2/`, `seat-4/`, `seat-5/`, `seat-6/`, or any external project directory.
- **Hardware & Software:** Strictly CPU-only (`OMP_NUM_THREADS=2`, `MKL_NUM_THREADS=2`, `OPENBLAS_NUM_THREADS=2`, `NUMEXPR_NUM_THREADS=2`, RAM `< 300 MB`, ZERO GPU). Executed via `.venv-astro` (`numpy 2.6.0`, `scipy 1.18.1`, `sympy 1.14.0`, `mpmath 1.3.0`).
- **Companion Executable Code & Verified Data:**
  - `seat-3/wave1_blind_wildbrain.py`
  - `seat-3/wave1_wildbrain_results.json` (SHA-256: `5359ecb08fc0b1b7e20d2389fac82a02ff375626eff658b95de21596f50327b4`)

---

## Executive Summary

Perturbative two-body Fermi's Golden Rule (FGR) on fixed hydrogenic orbitals around a stationary central potential misses **four structural, leading-order physical mechanisms** inherent to the exact 3D nonlinear Schrödinger–Poisson + moving-Kerr-black-hole system. Each mechanism below is derived from first principles, proved symbolically in SymPy and to 35-digit precision in `mpmath`, and independently verified with a non-perturbative semi-infinite Chebyshev-spectral Complex-Scaled Bogoliubov–de Gennes (BdG) eigensolver (`N = 90–100`, hydrogenic energies exact to 12 digits, complex-scaling angle invariance verified to 6 digits).

| # | Mechanism | Leading Physical Effect | Sharp Falsifiable Wave-2 Prediction | Cheapest Kill-Test |
|---|---|---|---|---|
| **I** | **Equivalence-Principle Black-Hole Recoil ($\hat{H}_{\rm rec} = +\frac{1}{2M_{\rm BH}}\hat{\mathbf{P}}_{\rm cloud}^2$)** | Flips the sign of the $L=1$ dipole Gravitational Auger amplitude from attractive ($-$) to effectively repulsive ($+$); cuts $C_{\rm Auger}$ by **33.7%** (`211->100`) and **65.3%** (`322->211`); creates an exact **Gravitational–Axion Auger Transparency Null Line** at GUT-scale $f_a^{\rm zero}(\alpha)$. | At $\eta_\lambda = 18.989$ ($f_a = 0.08113\,\alpha M_{\rm Pl}$), a pinned-BH 3D PDE simulation yields **3.3x enhanced** (`C=0.0150`) Auger growth, while the momentum-conserving moving-BH PDE yields **zero** (`C = 6.2e-9`). | Two short 3D FP64 GPU runs of seeded $|211\rangle$ at $\eta_\lambda = 18.99$ with $\tilde{\mathbf{P}}_{\rm cloud}\cdot(-i\tilde\nabla)$ OFF vs ON. |
| **II** | **Opposite-Krein Friedrichs–Fano Instability, $|211\rangle$ Sub-Threshold No-Go, & Continuum-to-Rydberg-Corona Crossover** | Proves isolated $|211\rangle \to |100\rangle + |k22\rangle$ is strictly sub-threshold ($\epsilon_{\rm crit} \ge 55.2\,\alpha^{3/2} \gg \epsilon_{\rm max}^{\rm SR}$) for all astrophysical $\alpha > 3.3\times 10^{-4}$; $|322\rangle \to |211\rangle + |k33\rangle$ ignites at $\epsilon_{\rm crit} \approx 5.44\,\alpha^{7/2} \ll \epsilon_{\rm max}^{\rm SR}$, then undergoes nonlinear self-gravity threshold crossing at $\epsilon_{\rm cross} \approx 0.128\text{–}0.132$ into **bound Rydberg-halo Krein trapping** ($E_k < 0$, zero escape to infinity). | For $|322\rangle$ at $\epsilon = 0.16$, complex-scaled ($\theta=-0.22$) and real-grid ($\theta=0$) BdG yield identical bound growth rate $\Gamma_{\rm Ryd} = 4.504\times 10^{-4}\alpha^2\mu$ with $E_k = -0.00398 < 0$ (no outgoing flux at $r \to \infty$). | Measure outgoing radial probability flux at $r = 150\,a_0$ in 3D FP64 $|322\rangle$ run at $\epsilon = 0.08$ (strong continuum outflow) vs $\epsilon = 0.16$ (trapped Rydberg corona). |
| **III** | **Self-Gravity-Tuned Bound-to-Bound Krein-Collision Instability ($2|433\rangle \to |322\rangle + |n_2, 4, 4\rangle$)** | Adjacent continuum Auger is kinematically forbidden for all $n_0 \ge 4$ ($n_0 > 2+\sqrt{2}$). However, recoil-corrected self-gravity sweeps $2\omega_{433} - \omega_{322} - \omega_{844}$ through exact zero at $\epsilon_{\rm res} = 0.0193$ (and $n_2 = 7$ at $\epsilon = 0.077$), igniting an **$O(\epsilon)$ Hamiltonian–Hopf instability** **1025x faster** than continuum Auger $2|433\rangle \to |211\rangle + |k55\rangle$. | Seeded moving-BH $|433\rangle$ at $\epsilon = 0.0193$ grows exponentially into $|322\rangle + |8,4,4\rangle$ at $\Gamma_{\rm HH} = 5.50\times 10^{-5}\alpha^2\mu$; pinned-BH at $\epsilon = 0.0193$ is **strictly stable** ($\Gamma_{\rm HH} = 0$) and falsely places the tongue at $\epsilon \in [0.038, 0.075]$. | Seeded 3D PDE evolution of $|433\rangle$ at $\epsilon = 0.0193$ vs $\epsilon = 0.055$ (moving-BH vs pinned-BH). |
| **IV** | **Lambert-$W$ Q-Switched Canard Pulses, Topological Vortex-Splitting, & Strict GW Multipole Selection Rules** | Derives closed-form Canard overshoot $X_{\rm peak} = \sqrt{-W_{-1}(-e^{-(1+2\Lambda\Gamma_S/\Gamma_A)})}$ and mirror undershoot $X_{\rm min} = 1/X_{\rm peak}$; proves $m=2 \to 1+1$ quantized vortex splitting with orbit $\rho_v = 6 a_0 W_0(\frac{27\sqrt{2}}{16}|c_{211}/c_{322}|)$; proves $I_{2M} \equiv 0$ for $\Delta\ell=1$ beats and computes $\alpha^{10}$ mass-quadrupole GW lines for $\Delta m = 2$ transitions ($|322\rangle\leftrightarrow |844\rangle, |744\rangle, |200\rangle$). | Monochromatic $\alpha^{10}$ quadrupole GW beat line at $f_{\rm GW} = \frac{7}{144}\alpha^2\mu/(2\pi)$ (200x–$10^4$x below $2\mu$ annihilation GWs), landing in decihertz/LISA/PTA bands ($h_0 \sim 1.2\times 10^{-21}$ at 1.26 Hz for $10\,M_\odot$ @ 10 kpc; $1.2\times 10^{-17}$ at 12.6 nHz for $10^9\,M_\odot$ @ 100 Mpc at $\epsilon_a\epsilon_b=10^{-4}$). | Check $I_{2M}=0$ and track the orbiting $m=1$ vortex zero + counter-orbiting BH recoil $R_{\rm BH}$ in 3D GPU $|322\rangle+|211\rangle$ evolution; compare with ODE Canard burst amplitudes. |

---

## 0. Dimensionless Bohrian Formulation of the Exact System

Let $\hbar = c = 1$, $G = 1/M_{\rm Pl}^2$ ($M_{\rm Pl} = 1.22089\times 10^{19}\,\text{GeV}$), gravitational radius $r_g = G M_{\rm BH}$, fine-structure coupling $\alpha = G M_{\rm BH}\mu \ll 1$, Bohr radius $a_0 = (\alpha\mu)^{-1} = r_g/\alpha^2$, and Bohr energy $E_0 = \alpha^2\mu$. Define dimensionless coordinates $\tilde{\mathbf{x}} = \mathbf{x}/a_0$, $\tilde{t} = E_0 t$, and cloud wavefunction $\tilde{\psi}(\tilde{\mathbf{x}}, \tilde{t})$ normalized to the cloud-to-black-hole mass fraction:
$$\int_{\mathbb{R}^3} |\tilde{\psi}(\tilde{\mathbf{x}}, \tilde{t})|^2 \, d^3\tilde{x} = \epsilon \equiv \frac{M_c}{M_{\rm BH}}.$$
In the exact center-of-mass / BH-centered frame (derived in Mechanism I), the non-relativistic self-gravitating scalar field with optional attractive axion quartic potential $V(\Phi) = \frac{1}{2}\mu^2\Phi^2 - \frac{\lambda}{4!}\Phi^4$ ($\lambda = \mu^2/f_a^2 > 0$) obeys the **exact momentum-conserving Schrödinger–Poisson–Gross–Pitaevskii–Recoil PDE**:
$$i \partial_{\tilde t} \tilde{\psi}(\tilde{\mathbf{x}}, \tilde{t}) = \left[ -\frac{1}{2}\tilde{\nabla}^2 - \frac{1}{\tilde{x}} - \int \frac{|\tilde{\psi}(\tilde{\mathbf{x}}', \tilde{t})|^2}{|\tilde{\mathbf{x}} - \tilde{\mathbf{x}}'|} d^3\tilde{x}' + \tilde{\mathbf{P}}_{\rm cloud}(\tilde{t}) \cdot (-i \tilde{\nabla}) - \eta_\lambda |\tilde{\psi}(\tilde{\mathbf{x}}, \tilde{t})|^2 \right] \tilde{\psi}(\tilde{\mathbf{x}}, \tilde{t}), \tag{1}$$
where
$$\tilde{\mathbf{P}}_{\rm cloud}(\tilde{t}) \equiv \int \tilde{\psi}^*(\tilde{\mathbf{x}}, \tilde{t}) (-i \tilde{\nabla}) \tilde{\psi}(\tilde{\mathbf{x}}, \tilde{t})\, d^3\tilde{x}, \qquad \eta_\lambda \equiv \frac{\lambda M_{\rm Pl}^2}{8 \mu^2}\alpha^2 = \frac{1}{8}\left(\frac{M_{\rm Pl}}{f_a}\right)^2 \alpha^2. \tag{2}$$
In the purely gravitational limit ($\eta_\lambda = 0$), **every factor of $\alpha$, $G$, $M_{\rm BH}$, and $\mu$ cancels out**: the entire non-relativistic dynamics depends solely on the cloud mass ratio $\epsilon = M_c/M_{\rm BH}$, while relativistic Kerr horizon absorption/superradiance rates enter as explicit $\alpha$-dependent non-Hermitian perturbations.

---

## Mechanism I: Equivalence-Principle Black-Hole Recoil ($\hat{H}_{\rm rec} = +\frac{1}{2M_{\rm BH}}\hat{\mathbf{P}}_{\rm cloud}^2$) and the Gravitational–Axion Auger Transparency Line

### I.1 Exact First-Principles Derivation (Three Independent Routes)

Consider an isolated system of a black hole of mass $M_{\rm BH}$ at inertial position $\mathbf{R}(t)$ and $N$ ultralight bosons of mass $\mu$ at $\mathbf{r}_i(t)$ in asymptotically flat spacetime. By the Strong Equivalence Principle (verified for black holes in GR to leading Newtonian order), the black hole obeys total momentum conservation $\mathbf{P}_{\rm BH} + \sum_{i=1}^N \mathbf{p}_i = \mathbf{0}$ in the center-of-mass frame. Transforming canonically to BH-centered relative coordinates $\mathbf{x}_i = \mathbf{r}_i - \mathbf{R}$ with conjugate momenta $\mathbf{\pi}_i = \mathbf{p}_i$ and $\mathbf{P}_{\rm BH} = -\sum_i \mathbf{\pi}_i$:
$$T = \frac{\mathbf{P}_{\rm BH}^2}{2 M_{\rm BH}} + \sum_{i=1}^N \frac{\mathbf{p}_i^2}{2\mu} = \sum_{i=1}^N \frac{\mathbf{\pi}_i^2}{2\mu} + \frac{1}{2 M_{\rm BH}} \left(\sum_{i=1}^N \mathbf{\pi}_i\right)^2 = \sum_{i=1}^N \frac{\mathbf{\pi}_i^2}{2\mu_{\rm red}} + \underbrace{\frac{1}{M_{\rm BH}}\sum_{i < j} \mathbf{\pi}_i \cdot \mathbf{\pi}_j}_{\text{Gravitational Hughes–Eckart Term}}. \tag{3}$$
In second quantization (or classical field theory), this adds the exact normal-ordered two-body recoil Hamiltonian $+\frac{1}{2 M_{\rm BH}} :\hat{\mathbf{P}}_{\rm cloud}^2:$, whose functional derivative gives the $+\tilde{\mathbf{P}}_{\rm cloud}\cdot(-i\tilde{\nabla})$ term in Eq. (1).

**Crucial Scaling Discovery:** Because $p \sim a_0^{-1} = \alpha\mu$, the recoil interaction has magnitude
$$\left|\frac{\mathbf{\pi}_1 \cdot \mathbf{\pi}_2}{M_{\rm BH}}\right| \sim \frac{\alpha^2 \mu^2}{M_{\rm BH}} = \frac{G \mu^2}{a_0} \sim \left|-\frac{G\mu^2}{|\mathbf{x}_1 - \mathbf{x}_2|}\right|.$$
Black-hole recoil is **NOT** suppressed by $\alpha$, $\mu/M_{\rm BH}$, or $\epsilon$: it enters at **exact unit order $O(1)$** relative to direct Newtonian self-gravity!

**Equivalence-Principle One-Line Proof of Sign Flip:** Equivalently, performing a unitary Galilean transformation to the non-inertial accelerating BH frame adds the celestial-mechanics indirect potential $\Phi_{\rm ind}(\mathbf{x}, t) = +\mathbf{x}\cdot \ddot{\mathbf{R}}_{\rm BH} = +G\int \rho(\mathbf{x}') \frac{\mathbf{x}\cdot\mathbf{x}'}{|\mathbf{x}'|^3} d^3x'$. This acts exclusively in the $L = 1$ dipole multipole, where it combines with direct self-gravity $-\frac{r_<}{r_>^2}$ into the effective $L=1$ radial kernel:
$$\mathcal{K}_{L=1}^{\rm eff}(r, r') \equiv -\frac{r_<}{r_>^2} + \frac{r}{r'^2} = \begin{cases} 0, & r \le r' \quad \text{(Strong Equivalence Principle screening)}, \\[6pt] +\dfrac{r^3 - r'^3}{r^2 r'^2} > 0, & r > r' \quad \text{(strictly positive everywhere!)}. \end{cases} \tag{4}$$
**Theorem I.1 (Exact Dipole Sign-Inversion Theorem):** *Because $-\frac{r_<}{r_>^2} < 0$ everywhere while $\mathcal{K}_{L=1}^{\rm eff}(r, r') \ge 0$ everywhere, enforcing total momentum conservation (BH recoil) flips the sign of EVERY $L=1$ dipole gravitational exchange interaction from attractive ($-$) to effectively repulsive ($+$).*

We independently verified Eq. (4) by **four** completely separate methods in `wave1_blind_wildbrain.py`: (a) Hughes–Eckart $\langle a,b|\mathbf{\pi}_1\cdot\mathbf{\pi}_2|c,d\rangle = +(E_a-E_c)^2 \langle a|\mathbf{x}|c\rangle\cdot\langle b|\mathbf{x}|d\rangle$ on shell; (b) indirect potential $\langle a|\frac{\mathbf{x}}{x^3}|c\rangle\cdot\langle b|\mathbf{x}|d\rangle$; (c) integration of the positive kernel (4) (matching Hughes–Eckart to $2.35\times 10^{-38}$); and (d) explicit zero-shortcut Cartesian differentiation $-i\nabla$ on $\phi_{100}, \phi_{211}, \phi_{k22}$.

### I.2 Exact Recoil-Corrected Matrix Elements & Rate Suppression

Define the dimensionless Bose-stimulated Auger rate coefficient $C_{\rm Auger} \equiv \sum_{\ell_k} \frac{2\pi |\tilde{V}_{\ell_k}|^2}{\tilde{k}_*}$, so $\Gamma_{\rm stim} = C_{\rm Auger}\,\epsilon^2 (\alpha^2\mu)$ at small $\epsilon$:

| Auger Channel | $E_{k_*}^{(0)}$ | $\tilde{V}_{\rm direct}$ (Pinned BH) | $\tilde{V}_{\rm recoil}$ (BH Recoil) | $\tilde{V}_{\rm total}$ (Moving BH) | $C_{\rm Auger}$ (Pinned BH) | $C_{\rm Auger}$ (Moving BH) | Rate Ratio $\frac{\rm Moving}{\rm Pinned}$ |
|---|---|---|---|---|---|---|---|
| $2|211\rangle \to |100\rangle + |k22\rangle$ ($L=1$ only) | $+\frac{1}{4}$ | $-0.02255137$ | $+0.04091163$ | $+0.01836026$ | $0.00451898$ | **$0.00299539$** | **$0.6628$** ($-33.7\%$) |
| $2|322\rangle \to |211\rangle + |k33\rangle$ ($L=1+3$, $+\ell_k=5$) | $+\frac{1}{72}$ | $-0.02076654$ | $+0.03299322$ | $+0.01222668$ | $0.01626241$ | **$0.00564041$** | **$0.3468$** ($-65.3\%$) |
| $2|322\rangle \to |200\rangle + |k44\rangle$ ($L=2$ only) | $+\frac{1}{72}$ | $+0.00965255$ | $0$ | $+0.00965255$ | $0.00351249$ | **$0.00351249$** | $1.0000$ |
| $2|433\rangle \to |211\rangle + |k55\rangle$ ($L=2,4$) | $+\frac{1}{16}$ | $-0.00284603$ | $0$ | $-0.00284603$ | $0.00014395$ | **$0.00014395$** | $1.0000$ |

*Remark:* In $2|322\rangle \to |211\rangle + |k33\rangle$, BH recoil not only overshoots $V_{L=1}^{\rm direct}$ by $1.64\times$, it also flips the $L=1 / L=3$ interference from constructive to destructive, reducing total $C_{\rm Auger}^{(322\to 211)}$ by a factor of **$2.88\times$**! Consequently, the quadrupole channel $2|322\rangle \to |200\rangle + |k44\rangle$ (unaffected by recoil) rises to **62.3%** of the $2|322\rangle \to |211\rangle$ rate coefficient.

### I.3 Exact Gravitational–Axion Auger Transparency Line (Falsifiable Prediction #1)

For an attractive ultralight axion ($\lambda = +\mu^2/f_a^2 > 0$, $-\eta_\lambda |\tilde\psi|^2$), the quartic contact matrix element $\tilde{V}_{\rm quart}$ is **strictly negative** ($\tilde{V}_{\rm quart}^{(211\to 100)} = -9.6688\times 10^{-4}$, $\tilde{V}_{\rm quart}^{(322\to 211)} = -1.3878\times 10^{-4}$). Because BH recoil flips $\tilde{V}_{\rm grav}^{\rm tot}$ to **positive**, the combined amplitude $\tilde{V}_{\rm tot}(\eta_\lambda) = \tilde{V}_{\rm grav}^{\rm tot} + \eta_\lambda \tilde{V}_{\rm quart}$ **destructively cancels to exact zero** along a sharp line in the $(\alpha, f_a)$ plane right at the GUT/string scale:

- **$2|211\rangle \to |100\rangle + |k22\rangle$ Exact Null Line:**
  $$\eta_\lambda^{\rm zero}(211) = 18.9892 \implies \boxed{f_a^{\rm zero}(\alpha) = 0.081134\,\alpha M_{\rm Pl} \approx 9.91 \times 10^{16}\,\text{GeV}\left(\frac{\alpha}{0.1}\right)}. \tag{5a}$$
- **$2|322\rangle \to |211\rangle + |k33\rangle$ Transparency Line** (suppresses total rate by $1200\times$ down to the $\ell_k=5$ $L=3$ floor $C_{\ell_k=5} = 4.70\times 10^{-6}$):
  $$\eta_\lambda^{\rm zero}(322) = 88.1008 \implies \boxed{f_a^{\rm zero}(\alpha) = 0.037667\,\alpha M_{\rm Pl} \approx 4.60 \times 10^{16}\,\text{GeV}\left(\frac{\alpha}{0.1}\right)}. \tag{5b}$$

**Non-Perturbative BdG Verification (at $\epsilon = 0.005$, `wave1_wildbrain_results.json`):**

| $\eta_\lambda$ | $C_{\rm eff}$ (Pinned BH — Violates Momentum) | $C_{\rm eff}$ (Moving BH — Exact Momentum) |
|---|---|---|
| $0.0$ | $4.545 \times 10^{-3}$ | $3.036 \times 10^{-3}$ |
| $10.0$ | $9.297 \times 10^{-3}$ | $6.819 \times 10^{-4}$ |
| $15.0$ | $1.231 \times 10^{-2}$ | $1.345 \times 10^{-4}$ |
| **$18.9892$** | **$1.502 \times 10^{-2}$ (3.3x enhanced!)** | **$6.17 \times 10^{-9}$ (2.4M-fold null!)** |
| $38.0$ | $3.165 \times 10^{-2}$ | $3.062 \times 10^{-3}$ |

- **Recovery of Known Limits:** As $f_a \to \infty$ ($\eta_\lambda \to 0$), pure gravitational Auger is recovered; as $f_a \ll f_a^{\rm zero}$ ($\eta_\lambda \gg 10^2$), standard $\lambda\phi^4$ quartic scattering (Baryakhtar+ 2021) is recovered; in the $M_{\rm BH} \to \infty$ limit at fixed $G M_{\rm BH}$ (unphysical infinite inertia), $\hat{H}_{\rm rec} \to 0$ recovers the pinned-BH rate.
- **Cheapest Wave-2 3D GPU Kill-Test:** Evolve a seeded $|211\rangle$ cloud ($\epsilon = 0.02$, seed $c_{100}(0) = 10^{-3}$) at $\eta_\lambda = 18.99$ in 3D FP64 with the 1-line Fourier recoil term $+\tilde{\mathbf{P}}_{\rm cloud}\cdot \mathbf{k}$ OFF vs ON. The pinned-BH run will show rapid $|100\rangle$ growth at $C \approx 0.015$; the momentum-conserving run will show near-zero Auger growth ($< 10^{-7}$).

---

## Mechanism II: Opposite-Krein Friedrichs–Fano Instability, $|211\rangle$ Sub-Threshold No-Go, and Continuum-to-Rydberg-Corona Crossover

### II.1 Exact Krein-Space Spectral Theory of Macroscopic Auger Amplification

Linearizing Eq. (1) around the exact nonlinear stationary cloud $\tilde\psi_0(\mathbf{x}, t) = \psi_0(\mathbf{x}) e^{-i\omega_0 t}$ via $\delta\psi = u e^{-i\nu t} + v^* e^{+i\nu^* t}$ yields the exact non-Hermitian (Krein-symmetric) BdG operator:
$$\mathcal{L}_{\rm BdG} \begin{pmatrix} u \\ v \end{pmatrix} = \begin{pmatrix} \mathcal{H}_0 + \mathcal{K}_F & \mathcal{K}_P \\ -\mathcal{K}_P^* & -(\mathcal{H}_0^* + \mathcal{K}_F^*) \end{pmatrix} \begin{pmatrix} u \\ v \end{pmatrix} = \nu \begin{pmatrix} u \\ v \end{pmatrix}, \tag{6}$$
where $\mathcal{K}_F$ and $\mathcal{K}_P$ include BOTH direct Coulomb exchange AND the positive rank-1 recoil operator $+\epsilon|\mathbf{p}\rangle\langle\mathbf{p}|$. Each azimuthal channel $\Delta m = m_0 - m_u = m_{v^*} - m_0$ decouples exactly.

**Theorem II.1 (Opposite-Krein Friedrichs–Fano Instability):** *Unlike atomic Fano auto-ionization (where discrete and continuum states share positive Krein signature $K=+1$, pushing the resonance onto the unphysical second Riemann sheet with $\text{Im}\,\nu < 0$), in a macroscopic superradiant condensate the discrete daughter state $|n_1 \ell_1 m_1\rangle$ carries positive Krein signature ($K = +1$, $\nu_1^+ = E_1 - \omega_0 < 0$) while its continuum pair partner $|k, \ell_k, 2m_0 - m_1\rangle$ enters the lower BdG block with negative Krein signature ($K = -1$, $\nu_k^- = \omega_0 - E_k \in (-\infty, \omega_0]$). Whenever $2\omega_0 - E_1 > 0$, $\nu_1^+$ is embedded inside the negative-Krein continuum, splitting into a complex-conjugate pair of **true $L^2(\mathbb{R}^3)$ exponentially growing eigenmodes** on the physical sheet:*
$$\nu = \nu_R + i\frac{\Gamma_{\rm stim}}{2}, \qquad \Gamma_{\rm stim} = +2\pi \epsilon^2 \left.\frac{|\tilde{V}_k|^2}{dE_k/dk}\right|_{E_k = 2\omega_0 - E_1^{\rm BdG}} + O(\epsilon^3). \tag{7}$$

### II.2 Exact Leaver Verification & the $|211\rangle$ Sub-Threshold No-Go vs $|322\rangle$ Hierarchy Inversion Theorem

In the coupled bosonic master equation, spontaneous Auger depletion scales as $\Gamma_{\rm spont}/N_0 \sim 10^{-77} \alpha^2\mu$ (negligible). Macroscopic cloud depletion occurs **only above the Bose-stimulated laser threshold** $\Gamma_{\rm stim}(\epsilon) > \Gamma_{\rm daughter}^{\rm abs}(\alpha, a_*)$:
$$\frac{dN_{\rm daughter}}{dt} = \left[\Gamma_{\rm stim}(\epsilon) - \Gamma_{\rm daughter}^{\rm abs}(\alpha, a_*)\right] N_{\rm daughter} + \Gamma_{\rm stim}(\epsilon). \tag{8}$$
To eliminate any factor-of-2 ambiguity in horizon absorption rates, we solved the exact Schwarzschild radial Klein–Gordon Leaver continued fraction to $10^{-20}$ tolerance (`Module 2`), confirming $\Gamma_{100}^{\rm abs}(a_*=0) \to 16\alpha^5\mu$ ($\Gamma_{100}^{\rm abs}(a_*) = 8(1+\sqrt{1-a_*^2})\alpha^5\mu$, enhanced to $30.7\alpha^5\mu$ at $\alpha=0.10$ and $46.5\alpha^5\mu$ at $\alpha=0.20$) and $\Gamma_{211}^{\rm abs}(a_*=0) \to \frac{1}{6}\alpha^9\mu$ ($0.267\alpha^9\mu$ at $\alpha=0.10$).

Comparing $\Gamma_{\rm stim}(\epsilon) = C_{\rm Auger}\epsilon^2\alpha^2\mu$ against $\Gamma_{\rm daughter}^{\rm abs}$ yields a stark hierarchy inversion:

1. **$|211\rangle \to |100\rangle + |k22\rangle$ Sub-Threshold No-Go:**
   $$\epsilon_{\rm crit}^{(211\to 100)}(\alpha, a_*) = \sqrt{\frac{8(1+\sqrt{1-a_*^2})}{C_{\rm Auger}^{(211,\rm rec)}}}\,\alpha^{3/2} \in [55.20, 73.09]\,\alpha^{3/2}. \tag{9a}$$
   Comparing with the maximum superradiant cloud mass $\epsilon_{\rm max}^{\rm SR} \approx \alpha \Delta a_* \lesssim 0.1$, ignition requires $\alpha \le 3.28\times 10^{-4} (\Delta a_*)^2$ — where the $|211\rangle$ superradiance growth time exceeds $10^{26}\,\text{s} \gg t_{\rm Hubble}$ for all stellar-mass and supermassive BHs! **Pure gravitational $2|211\rangle \to |100\rangle + |k22\rangle$ is strictly sub-threshold across the entire observable astrophysical parameter space.**
2. **$|322\rangle \to |211\rangle + |k33\rangle$ Ignition Dominance:**
   Because $|211\rangle$ has $\ell=1$ ($\Gamma_{211}^{\rm abs} \le \frac{1}{6}\alpha^9\mu$, vanishing as $a_* \to a_{\rm crit}(211)$), the $|322\rangle$ threshold drops by **two powers of $\alpha$**:
   $$\epsilon_{\rm crit}^{(322\to 211)}(\alpha, a_*) \le \sqrt{\frac{1/6}{C_{\rm Auger}^{(322,\rm rec)}}}\,\alpha^{7/2} = 5.436\,\alpha^{7/2} \quad \begin{cases} 1.72\times 10^{-3} & (\alpha = 0.10), \\ 1.94\times 10^{-2} & (\alpha = 0.20), \\ 8.04\times 10^{-2} & (\alpha = 0.30). \end{cases} \tag{9b}$$
   *Physical Consequence:* Pure Gravitational Auger leaves isolated $|211\rangle$ clouds intact on the Regge plane, while selectively igniting on $|322\rangle$ clouds!

### II.3 Non-Perturbative Complex-Scaled BdG: Nonlinear Enhancement & Continuum-to-Rydberg-Corona Crossover

Because $2 E_{n,n-1,n-1} - E_{n-1,n-2,n-2} > 0 \iff n < 2 + \sqrt{2} = 3.414$, **$n=3$ ($2|322\rangle \to |211\rangle + |k33\rangle$) is the last adjacent-level continuum Auger channel in the hydrogenic spectrum**, sitting razor-thin above threshold at $E_{k_*}^{(0)} = +\frac{1}{72} = 0.013889$. Including exact Hartree, direct-Fock, AND recoil-Fock shifts (`F_rec(211,322) = +10616832/244140625 = +0.043487`), the continuum kinetic energy shifts steeply **downward**:
$$\frac{dE_{k_*}}{d\epsilon} = 2 H_{322,322} - H_{211,322} - F_{\rm dir}(211,322) - F_{\rm rec}(211,322) = -0.099461, \tag{10}$$
predicting linear threshold crossing at $\epsilon = 0.1396$ (vs $0.2481$ without recoil).

Solving the **exact non-perturbative self-consistent Hartree + BdG eigenproblem** on a 95-node semi-infinite Chebyshev-Lobatto spectral grid under Complex Scaling $r \to r e^{i\theta}$ ($\theta = -0.22$; $\theta$-invariance verified across $\theta \in \{-0.18, -0.22, -0.26\}$ to $< 2\times 10^{-5}$ relative error):

| $\epsilon = M_c/M_{\rm BH}$ | $E_k^{\rm eff}$ (Moving BH) | $C_{\rm eff} = \Gamma_{\rm NL}/\epsilon^2$ (CS $\theta=-0.22$) | $\Gamma_{\rm NL}$ (CS $\theta=-0.22$) | $\Gamma_{\rm Ryd}$ (Real Grid $\theta=0$) | Physical Regime |
|---|---|---|---|---|---|
| $0.001$ | $+0.01379$ | $0.005663$ (analytic: $0.005636$) | $5.66\times 10^{-9}$ | — | Perturbative continuum Auger |
| $0.050$ | $+0.00875$ | $0.007264$ (**$+28.9\%$** NL gain) | $1.82\times 10^{-5}$ | — | Nonlinear continuum Auger |
| $0.100$ | $+0.00324$ | $0.009672$ (**$+71.6\%$** NL gain) | $9.67\times 10^{-5}$ | — | Near-threshold Sommerfeld gain |
| $0.120$ | $+0.00091$ | $0.010975$ (**$+94.7\%$** NL gain) | $1.58\times 10^{-4}$ | — | Threshold imminent |
| **$0.130$** | **$-0.00028$** | $0.011727$ | $1.98\times 10^{-4}$ | — | **Continuum shutoff ($\epsilon_{\rm cross} \approx 0.128$)** |
| **$0.160$** | **$-0.00398$** | $0.017593$ | **$4.5038\times 10^{-4}$** | **$4.5037\times 10^{-4}$** | **Bound Rydberg-corona Krein trapping!** |
| **$0.180$** | **$-0.00670$** | $0.020195$ | **$6.5432\times 10^{-4}$** | **$6.5432\times 10^{-4}$** | **Bound Rydberg-corona Krein trapping!** |

**Physical Discovery (Quantum-Defect / Rydberg-Krein Continuity):** Because the attractive Coulomb continuum has a non-vanishing Wigner threshold step as $k \to 0^+$ while Rydberg Krein-tongue widths scale as $n^{-3/2} \gg \Delta E_n \sim n^{-3}$, the instability rate does **not** drop to zero at $\epsilon_{\rm cross} = 0.128$. Instead, the **physical fate of the ejected bosons changes discontinuously**: below $\epsilon_{\rm cross} = 0.128$ bosons escape to $r \to \infty$ ($E_k > 0$), whereas above $\epsilon_{\rm cross} = 0.128$ ($E_k < 0$) the mode becomes a **true $\theta$-independent bound-state instability** (`CS = 4.5038e-4`, `Real = 4.5037e-4` at $\epsilon=0.16$) that traps all mass inside a giant bound dark-matter Rydberg corona ($r \sim 100\text{–}300\,a_0$)! (Note: relativistic fine structure adds $+0.0902\alpha^2$ to $E_{k_*}$, shifting $\epsilon_{\rm cross}(\alpha) \approx 0.128 + 0.91\alpha^2$, while remaining fully testable at $\alpha \to 0$ in the Wave-2 3D Schrödinger–Poisson solver.)

---

## Mechanism III: Self-Gravity-Tuned Bound-to-Bound Krein-Collision Instability ($2|433\rangle \to |322\rangle + |n_2, 4, 4\rangle$)

For $n_0 = 4$, adjacent continuum Auger is forbidden ($2 E_4 - E_3 = -\frac{1}{144} < 0$), leaving only the weak quadrupole continuum channel $2|433\rangle \to |211\rangle + |k55\rangle$ ($C_{\rm cont} = 1.439\times 10^{-4}$). However, $-\frac{1}{144}$ sits just $\delta_0 = +\frac{1}{1152} = +8.6806\times 10^{-4}$ above the discrete Rydberg level $|8, 4, 4\rangle$ ($E_8 = -\frac{1}{128}$) and $+3.2596\times 10^{-3}$ above $|7, 4, 4\rangle$ ($E_7 = -\frac{1}{98}$).

Because the recoil-corrected Hartree–Fock detuning slope is strongly negative ($\frac{d\delta}{d\epsilon} = -0.044393$), **as a growing $|433\rangle$ superradiant cloud increases in mass $\epsilon$, self-gravity sweeps the positive-Krein $|322\rangle$ mode into exact Krein collision (Hamiltonian–Hopf bifurcation) with discrete negative-Krein $|n_2, 4, 4\rangle$ bound states!** Inside each resonance tongue $|\delta(\epsilon)| < 2|\tilde{V}_{\rm tot}|\epsilon$, the instability growth rate scales **linearly in $\epsilon$**:
$$\Gamma_{\rm HH}(\epsilon) = 2\sqrt{4 |\tilde{V}_{\rm tot}|^2 \epsilon^2 - \delta(\epsilon)^2}\,(\alpha^2\mu) \propto O(\epsilon) \gg O(\epsilon^2). \tag{11}$$

**Exact Non-Perturbative Real-Grid BdG Verification (`Module 3`, zero complex scaling):**

| $\epsilon$ | $\Gamma_{\rm cont}$ ($2|433\rangle \to |211\rangle + |k55\rangle$) | $\Gamma_{\rm HH}$ (Pinned BH) | $\Gamma_{\rm HH}$ (Moving BH — Exact) | Enhancement $\Gamma_{\rm HH}/\Gamma_{\rm cont}$ |
|---|---|---|---|---|---|
| $0.0180$ | $4.66\times 10^{-8}$ | $0$ | $0$ | $0$ |
| **$0.0185$** | $4.93\times 10^{-8}$ | $0$ | **$4.02\times 10^{-5}$** | **$816\times$** |
| **$0.0193$** | $5.36\times 10^{-8}$ | **$0$ (misses!)** | **$5.50\times 10^{-5}$** ($n_2 = 8$ peak) | **$1025\times$** |
| $0.0205$ | $6.05\times 10^{-8}$ | $0$ | $9.64\times 10^{-6}$ | $159\times$ |
| $0.0500$ | $3.60\times 10^{-7}$ | **$3.00\times 10^{-4}$ (spurious!)** | $0$ | $0$ |
| $0.0720$ | $7.46\times 10^{-7}$ | $1.87\times 10^{-4}$ | **$2.71\times 10^{-4}$** | **$363\times$** |
| **$0.0770$** | $8.53\times 10^{-7}$ | **$0$ (misses!)** | **$3.61\times 10^{-4}$** ($n_2 = 7$ peak) | **$423\times$** |

**Falsifiable Prediction #3 & Caveat:** Because $\Gamma_{\rm HH} \sim 5.5\times 10^{-5}\alpha^2\mu$ exceeds $|322\rangle$ horizon absorption ($\Gamma_{322}^{\rm abs} \propto \alpha^{13}\mu$) by $> 10^9\times$, a growing non-relativistic $|433\rangle$ cloud hits an **impassable Krein-collision wall at $\epsilon = 1.81\%$** (long before the $\sim 10\%$ superradiant mass ceiling), rapidly converting $|433\rangle$ into $|322\rangle + |8, 4, 4\rangle$. *Scope Caveat:* Astrophysical $|433\rangle$ clouds require $\alpha \gtrsim 0.4$ to grow within $t_{\rm Hubble}$ (orbital velocity $v/c = \alpha/4 \sim 0.10\text{–}0.15$), where $O(\alpha^2)$ Kerr fine structure shifts $\delta_0$ and selects a specific $\alpha$-dependent Rydberg state $n_2(\alpha)$ along the same ladder; quantifying the exact relativistic Kerr fine-structure shift of the resonance tongue map is an explicit Wave-2 priority.

- **Cheapest Wave-2 3D GPU Kill-Test:** Initialize $|433\rangle$ with $10^{-3}$ seed in $|322\rangle$ at $\epsilon = 0.0193$ and $\epsilon = 0.055$. Moving-BH 3D FP64 evolution must explode into $|322\rangle + |8,4,4\rangle$ at $\epsilon = 0.0193$ and remain stable at $\epsilon = 0.055$; pinned-BH evolution must do the exact opposite.

---

## Mechanism IV: Exact Lambert-$W$ Q-Switched Canard Laser Pulses, Topological Vortex-Splitting, and Strict GW Multipole Selection Rules

### IV.1 Closed-Form Q-Switched Canard Overshoot & Mirror Undershoot

When superradiance ($\Gamma_S \equiv \Gamma_{322}^{\rm SR}$) drives $\epsilon_3$ across the laser threshold $\epsilon_{\rm crit}$ while the daughter $|211\rangle$ mode starts at the quantum spontaneous floor $\epsilon_2(0) \sim 1/N_{\rm BH} \sim 10^{-77}$ ($\Lambda \equiv \ln(\epsilon_2^{\rm peak}/\epsilon_2^{\rm cross}) \sim 160\text{–}190$), the delayed bifurcation produces a giant **Q-switched Gravitational Auger pulse** with exact closed-form peak overshoot $X_{\rm peak} \equiv \epsilon_3^{\rm peak}/\epsilon_{\rm crit}$, burst amplitude $\epsilon_2^{\rm peak}$, and mirror undershoot $X_{\rm min} \equiv \epsilon_3^{\rm min}/\epsilon_{\rm crit}$:
$$X_{\rm peak} = \sqrt{-W_{-1}\!\left(-e^{-(1 + 2\Lambda\Gamma_S/\Gamma_A)}\right)}, \qquad \epsilon_2^{\rm peak} = \frac{\epsilon_{\rm crit}}{2}\frac{(X_{\rm peak}-1)^2}{X_{\rm peak}}, \qquad X_{\rm min} = \frac{1}{X_{\rm peak}}. \tag{12}$$
Near the $|211\rangle$ superradiance boundary ($\Gamma_A \sim \Gamma_S$), $X_{\rm peak} \sim 3\text{–}10$ dumps $30\%\text{–}50\%$ of the cloud in a single coherent burst, followed by underdamped relaxation oscillations of quality factor $Q = 2\sqrt{2\Gamma_A/\Gamma_S} \gg 1$. Direct Radau ODE verification (`Module 4`) confirms Eq. (12) for $\epsilon_2^{\rm peak}$ to **$0.10\%\text{–}0.54\%$** across $r_{SA} \in [0.01, 0.20]$ and seeds down to $10^{-40}$.

### IV.2 Topological Vortex-Splitting Theorem ($W = 2 \to 1 + 1$) & BH Recoil Wobble

In a pure $|322\rangle$ cloud, the Kerr spin axis hosts a doubly-quantized ($W = 2$) vortex line. Once Gravitational Auger coherently populates $|211\rangle$ with amplitude ratio $\beta = |c_{211}/c_{322}|$, topological winding conservation splits the central $W=2$ vortex into **one central $W=1$ vortex + one orbiting $W=1$ vortex** precessing in the equatorial plane at exact beat frequency $\Omega_{\rm beat} = \omega_{322} - \omega_{211} = \frac{5}{72}\alpha^2\mu$, at closed-form radius:
$$\frac{\rho_{\rm vortex}(\beta)}{a_0} = 6 \, W_0\!\left(\frac{27\sqrt{2}}{16}\,\beta\right) = \begin{cases} 1.177\,a_0 & (\beta = 0.1), \\ 3.800\,a_0 & (\beta = 0.5), \\ 5.616\,a_0 & (\beta = 1.0). \end{cases} \tag{13}$$
Simultaneously, exact CM conservation forces the black hole into a counter-orbiting recoil wobble of radius $R_{\rm BH} = 3.003\,\sqrt{\epsilon_{322}\epsilon_{211}}\,a_0$ at frequency $\Omega_{\rm beat}$.

### IV.3 Strict Gravitational-Wave Multipole Selection-Rule Audit & $\alpha^{10}$ Beat Lines

Verified strictly via SymPy Wigner-$3j$/Gaunt symbols (`Module 4`):
1. **Strict Selection Rule (No Dipole-GW Error):** For $\Delta\ell = 1, \Delta m = 1$ beats ($|211\rangle \leftrightarrow |100\rangle$ and $|322\rangle \leftrightarrow |211\rangle$), the **mass quadrupole moment vanishes identically ($I_{2M} \equiv 0$ for all $M$)** by parity $(-1)^{\ell_a+\ell_b} = -1 \neq (-1)^2$. Their leading radiation is gravitomagnetic current quadrupole $S_{21}$ ($P \propto \alpha^{12}$) and second-harmonic BH-recoil quadrupole ($2\Omega_{\rm beat}$, $P \propto \epsilon_a^2\epsilon_b^2 \alpha^{10}$).
2. **True $\alpha^{10}$ Mass-Quadrupole Monochromatic Beat Lines ($\Delta\ell = 2, \Delta m = 2$):**
   For $\Delta m = 2$ bound-bound beats excited directly by our **Mechanism III Krein-collision tongues** ($|322\rangle \leftrightarrow |8,4,4\rangle$ and $|322\rangle \leftrightarrow |7,4,4\rangle$) and the quadrupole Auger channel ($|322\rangle \leftrightarrow |200\rangle$), the mass quadrupole $I_{22} \neq 0$ radiates at **four to eight powers of $\alpha$ stronger** than annihilation GWs ($\alpha^{10}$ vs $\alpha^{14}/\alpha^{18}$!):
   $$P_{\rm GW}^{(I_2)} = \frac{16\pi}{75}\left(\frac{c^5}{G}\right) |\tilde{q}_{22}|^2\,\tilde{\omega}^6\,\epsilon_a\epsilon_b\,\alpha^{10}, \qquad f_{\rm GW} = \frac{\tilde{\omega}\,\alpha^3}{2\pi \tau_g}. \tag{14}$$

| Transition Channel ($\Delta m = 2$) | $\tilde{q}_{22}$ | $\tilde{\omega}$ | Benchmark System ($\alpha = 0.20, \epsilon_a\epsilon_b = 10^{-4}$) | $f_{\rm GW}$ | Strain $h_0$ | Band |
|---|---|---|---|---|---|---|
| $|322\rangle \leftrightarrow |8,4,4\rangle$ (Krein tongue) | $+10.629$ | $\frac{7}{144}$ | $10\,M_\odot$ @ $10\,\text{kpc}$ | $1.26\,\text{Hz}$ | $1.24\times 10^{-21}$ | Decihertz (DECIGO/AION) |
| $|322\rangle \leftrightarrow |8,4,4\rangle$ (Krein tongue) | $+10.629$ | $\frac{7}{144}$ | $10^6\,M_\odot$ @ $100\,\text{Mpc}$ | $1.26\times 10^{-5}\,\text{Hz}$ | $1.24\times 10^{-20}$ | Low-LISA / $\mu$Hz |
| $|322\rangle \leftrightarrow |8,4,4\rangle$ (Krein tongue) | $+10.629$ | $\frac{7}{144}$ | $10^9\,M_\odot$ @ $100\,\text{Mpc}$ | $12.6\,\text{nHz}$ | $1.24\times 10^{-17}$ | PTA (NANOGrav/SKA) |
| $|322\rangle \leftrightarrow |200\rangle$ (Quadrupole Auger) | $-14.847$ | $\frac{5}{72}$ | $10\,M_\odot$ @ $10\,\text{kpc}$ | $1.80\,\text{Hz}$ | $3.55\times 10^{-21}$ | Decihertz |
| $|322\rangle \leftrightarrow |200\rangle$ (Quadrupole Auger) | $-14.847$ | $\frac{5}{72}$ | $10^9\,M_\odot$ @ $100\,\text{Mpc}$ | $18.0\,\text{nHz}$ | $3.55\times 10^{-17}$ | PTA |

*(Honest astrophysical caveat: for $M_{\rm BH} = 10^9\,M_\odot$, $|433\rangle$ superradiance within $t_{\rm Hubble}$ requires $\alpha \gtrsim 0.5\text{–}0.6$, which shifts $f_{\rm GW} \propto \alpha^3$ upward by $\sim 15\text{–}27\times$ into the $200\text{–}340\,\text{nHz}$ PTA band and raises $h_0 \propto \alpha^2$ by $\sim 6\text{–}9\times$; whereas $|322\rangle$ grows at $\alpha \ge 0.30$ within $5\times 10^9\,\text{yr}$.)*

---

## Wave-2 Unblinding & Falsification Roadmap

All four mechanisms deliver sharp, inexpensive numerical tests for our Wave-2 3D Full-FP64 GPU Schrödinger–Poisson solver (which requires only **1 line** of FFT-space code to toggle exact BH recoil $+\tilde{\mathbf{P}}_{\rm cloud}\cdot\mathbf{k}$):
1. **Kill-Test 1 (Recoil & Transparency):** Seeded $|211\rangle$ at $\eta_\lambda = 0$ (ratio $0.663$) and $\eta_\lambda = 18.99$ (ratio $< 10^{-5}$ moving vs $3.3\times$ enhanced pinned).
2. **Kill-Test 2 (Rydberg Crossover):** Seeded $|322\rangle$ at $\epsilon = 0.08$ vs $\epsilon = 0.16$, measuring radial flux at $r = 150\,a_0$ (continuum escape vs bound Rydberg corona).
3. **Kill-Test 3 (Krein-Collision Tongue):** Seeded $|433\rangle$ at $\epsilon = 0.0193$ vs $\epsilon = 0.055$, verifying the $1025\times$ moving-BH $O(\epsilon)$ Hamiltonian–Hopf burst into $|322\rangle + |8,4,4\rangle$ and its complete reversal under pinned-BH evolution.
4. **Kill-Test 4 (Real Public BH Catalogs):** Re-evaluating ultralight-boson Regge exclusion bounds incorporating our **$|211\rangle$ Sub-Threshold No-Go**, **$|322\rangle$ Recoil-Corrected Threshold ($2.88\times$ weaker rate)**, and **GUT-Scale Gravitational–Axion Transparency Window** $f_a \approx 4.6\times 10^{16}\,(\alpha/0.1)\,\text{GeV}$!
