# Seat B4 — Round 5 Theory & Astrophysics Rebuild (Closing Codex Round 2 Audit)

**Track:** Track B-Main (`track-B-tidal-bosenova`, Seat B4 — Red Team Adversary)  
**Date:** 2026-12-30  
**Audit Reference:** Codex (`gpt-6.3-astra max`) Round 2 Referee Report ([codex_audit_round2_gpt63_astra_max_20261230.md](file:///d:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_round2_gpt63_astra_max_20261230.md), §B.1–§B.6, lines 796–1365).  
**Preservation:** All prior Wave 1, Wave 2, Round 4 Phase 1, and Round 4 3D Reconciliation files remain **100% untouched**.  
**Self-Contained Verification Script (`OMP/MKL/OPENBLAS/NUMEXPR=2`, CPU-only, 5.10 s):** [round5_theory_and_astro.py](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round5_theory_and_astro.py) $\to$ [round5_results.json](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round5_results.json).

---

## 0. Explicit Summary of Round 5 Retractions & Fixes

Accepting every verified mathematical critique in Codex Round 2 (§B.1, §B.2, §B.3, §B.6), we **formally retract and replace**:

1. **§B.1 (Theorem 1.1 Proof Scope):** Withdraw any claim of an infinite-domain global existence theorem for stationary full-PDE solutions under an unbounded static traceless quadrupole saddle. Reframe strictly as an **Exact Local Formal-Perturbative Full-3D-GPP Stabilization Result**, explicitly documenting function spaces, zero-mode orthogonality, constrained turning-point reduction, the exact division of labor between $SO(3)$ Schur's Lemma and numerical $\ell=2$ spectral positivity, and the non-perturbative WKB Stark-tunneling resonance caveat.
2. **§B.2 (AC Kapitza `"155x ionization suppression"`):** **Retract** the `"exact 155x ionization suppression"` claim (`round4_3d_reconciliation.md:49,58`), as `M_mov = 0.902` measures moving-aperture depletion (vs `0.9212` box mass) rather than continuum ionization, and Born FGR is perturbative at strong drive ($\Omega_0/\Omega_s = 3.2$). Replace with an **exact test-particle Mathieu/Floquet stability & constant-$V_{\rm pond}$ frequency-scaling ladder** ($\nu/\omega_Q \in \{2.2, 2.6, 3.0, 3.5\}$) paired directly to Seat B2's GPU frequency-scaling experiment.
3. **§B.3 (Keplerian `27/27` & Universal Prohibition):** **Retract** all claims that *"all 27 Keplerian binaries permanently unbind"*, *"all 27 have positive remnant energy"*, or *"physical Keplerian binaries universally cannot collapse"*. Report the exact raw JSON breakdown (`0/27` collapse, `22/27` disrupted, `5/27` bound including `4` negative-energy remnants with $E_{\rm rem} \in [-2.10, -1.27]$). Pair $V_{\rm eff,plane} = (-\frac{1}{4}+\frac{9}{32}q_m)\Omega_{\rm tid}^2(x^2+y^2)$ with Codex's exact rotating-frame discriminant $q_m(9q_m-8)$, and prove the exact **separation-hierarchy & companion-mass-independent Hill-radius obstruction** governing the super-quadrupole Kapitza frequency regime ($2n = 2.2\,\omega_Q$) while noting large-separation ($a \gg R_{\rm rms}$) recovery of a stable isolated star.
4. **§B.6 (Astrophysical Grid Bugs & Counterexamples B4–B5):**
   - Fix the grid count from erroneous `4,745` to exact **`65 × 65 = 4,225`** (verified programmatically).
   - **Strictly separate** the **2D general non-QCD ALP grid (`4,225` pts)** from a dedicated **1D strict QCD axion line (`200` log-spaced masses across $m_a \in [0.1\,\mu\text{eV}, 10\,\text{meV}]$ enforcing $m_a f_a = (75.5\,\text{MeV})^2$)**—eliminating any mislabeling of ALP counts as QCD counts (**Counterexample B4**).
   - **Fix the $\sqrt{3}$ spherical double-counting bug**: use individual-axis $\Omega_{\rm axis} = \sqrt{4\pi G\rho/3}$ trace-matched to 1D disk $\Omega_z = \sqrt{4\pi G\rho}$ (recovering exact **$8.88\times 10^{-3}\,\text{g cm}^{-3}$** resonant / **$4.83\times 10^{-2}\,\text{g cm}^{-3}$** static at $10\,\mu\text{eV}$, plus exact full-PDE 3D spherical adiabatic calibration).
   - **Retract `"zero QCD points in all disks"`** (**Counterexample B5**): explicitly audit $m_a = 100\,\mu\text{eV}$ ($Q=0.70$, $10^6 M_\odot, 10^3 R_g$ AGN disk) across 3 resonant gates (`R1` amplitude, `R2` frequency-match to exact $\omega_B$, `R3` $\ge 8$-cycle coherence), and report the newly uncovered heavy QCD static embedded band ($m_a \ge 138.1\,\mu\text{eV}$).
   - Frame the entire astrophysical section strictly as **conditional order-of-magnitude illustrations**, explicitly noting unproved rotating-disk and exterior-approach caveats.

---

## 1. Tightened Theorem 1.1 Proof Scope (§B.1)

### 1.1 Cross-Verified 7-Digit Full-PDE Numerical Anchors (`round5_theory_and_astro.py` Module 1)

| Quantity | B4 Chebyshev ($M=80, L=2.5$) | Codex Independent `solve_bvp` | Agreement |
| :--- | :---: | :---: | :---: |
| Critical chemical potential $\mu_c$ | `-4.5364622488` | `-4.536462249` | 10 digits |
| Critical mass $M_c$ | `3.5892055430` | `3.5892055432` | 10 digits |
| Critical RMS radius $R_{\rm rms}(\mu_c)$ | `0.6787722211` | `0.6787722212` | 10 digits |
| Turning-point curvature $M''(\mu_c)$ | `-0.128974` | `-0.128974` | 6 digits |
| Lowest $\ell=2$ eigenvalue $\lambda_{\min}(\mathcal{L}_{+,\ell=2})$ | `+3.754838` | `+3.754838` | 7 digits |
| Quadratic mass-shift coefficient $M_2$ | `+0.077768621` | `+0.077768638` | `2.2e-7` rel |
| Normalized shift $C_{\rm B2} = M_2/M_c$ | `+0.02166736` | `+0.02166736` | 8 digits |
| RMS-normalized coefficient $c_{\rm exact,rms}$ | **`+6.1321429`** | **`+6.1321442`** | **`2.1e-7` rel** |

### 1.2 Rigorous Statement & Exact Scope of the Local Formal-Perturbative Theorem

**Proposition 1.1 (Exact Local Formal-Perturbative Static Tidal Stabilization of 3D GPP Solitons).**  
Let $(\psi_0(r), \Phi_0(r))$ be the radially symmetric, exponentially decaying ground-state critical soliton of the 3D Gross–Pitaevskii–Poisson (GPP) equations at the non-degenerate mass turning point $\mu = \mu_c = -4.536462249$ ($M'(\mu_c) = 0$, $M''(\mu_c) = -0.128974 < 0$), perturbed by an arbitrary static, symmetric, **traceless** external tidal potential $V_{\rm tidal}(\mathbf{x}) = \frac{1}{2} x_i T_{ij} x_j$ ($\operatorname{Tr} T = 0$, $\varepsilon^2 \sim \|T\| \ll 1$). Under the following explicit local formal-perturbative hypotheses:

1. **Function space & localized tail decay:** The formal power series $\psi = \psi_0 + \varepsilon^2 \psi_2 + \varepsilon^4 \psi_4 + \dots$, $\Phi = \Phi_0 + \varepsilon^2 \Phi_2 + \dots$ is constructed term-by-term in the exponentially weighted localized Sobolev space $\psi_k \in H^2(\mathbb{R}^3) \cap L^2((1+r^2)^m\,d^3x)$ for all $m \ge 0$, with regularity at $r=0$ and $\psi_k(r) \sim e^{-\sqrt{2|\mu_c|}r}$ as $r\to\infty$.
2. **Symmetry & zero-mode elimination:** Restricting to real-valued, parity-even ($\psi(-\mathbf{x}) = \psi(\mathbf{x})$) profiles fixes both the 3D translation zero modes $\nabla\psi_0$ ($\ell = 1$, parity-odd) and the $U(1)$ phase zero mode $i\psi_0$ ($\mathcal{L}_-\psi_0 = 0$).
3. **Constrained radial turning-point reduction:** At $\mu = \mu_c$, the $\ell=0$ operator $\mathcal{L}_{+,\ell=0}$ has a 1D kernel spanned by $\partial_\mu \psi_0$. Because $V_{\rm tidal}\psi_0$ is purely quadrupolar ($\ell=2$), it is strictly orthogonal to $\ker(\mathcal{L}_{+,\ell=0})$, so the first-order localized response $\psi_2 = -\mathcal{L}_{+,\ell=2}^{-1}(V_{\rm tidal}\psi_0)$ exists uniquely in the localized space (since $\lambda_{\min}(\mathcal{L}_{+,\ell=2}) = +3.754838 > 0$). Imposing the turning-point tangency condition $\partial_\mu M(\mu_c(T), T) = 0$ with $M''(\mu_c) < 0$ determines the leading critical-mass shift purely from the $\ell=2$ response via the Hellmann–Feynman grand-potential expansion:
   $$\boxed{\frac{\Delta M_c(T)}{M_c(0)} = +0.02166736\,\frac{\operatorname{Tr}(T^2)}{6} + O(\|T\|^3) = +6.132144\,\tilde{\Omega}_{\rm rms}^4 + O(\tilde{\Omega}_{\rm rms}^6),}$$
   where $\tilde{\Omega}_{\rm rms}^2 \equiv \sqrt{\frac{4\pi}{27}}\,\frac{\Omega_{\rm tid}^2 R_{\rm rms}^3}{G M_c}$ for axisymmetric $\operatorname{Tr}(T^2) = 6\Omega_{\rm tid}^4$ (a $+12.13\%$ exact full-PDE correction above the Gaussian value `5.46875`).
4. **Exact division of labor between $SO(3)$ Schur's Lemma and numerical response:** Because the background $(\psi_0, \Phi_0)$ is $SO(3)$-invariant and $T_{ij}$ transforms in the irreducible 5-dimensional $\ell=2$ representation of $SO(3)$, **Schur's Lemma establishes the universal rotational-invariant quadratic dependence $\Delta M_c \propto \operatorname{Tr}(T^2)$** (extending axisymmetric calculations to arbitrary triaxial orientations at $O(\|T\|^2)$). The **positive sign** ($M_2 = +0.07776864 > 0$, i.e. local static tidal *stabilization*) is established strictly by the numerical spectral positivity of the full nonlocal $\ell=2$ operator ($\lambda_{\min}(\mathcal{L}_{+,\ell=2}) = +3.754838 > 0$) and the sign of $dI_{\ell=2}/d\mu|_{\mu_c} > 0$.
5. **Unbounded external potential & metastable resonance caveat:** Because any nonzero static traceless quadratic potential $V_{\rm tidal}(\mathbf{x})$ is unbounded below along at least one ray to infinity, the full infinite-domain Hamiltonian has no true stationary $H^1(\mathbb{R}^3)$ ground state; physically, the perturbed soliton is a **metastable Stark-like tunneling resonance** whose barrier escape rate $\Gamma_{\rm tun} \sim \exp(-C/\|T\|^{1/2})$ is non-perturbatively small (zero to all orders in $\|T\|$). Establishing an infinite-domain global existence theorem for this metastable Gamow/Stark resonance requires complex-scaling (Aguilar–Balslev–Combes) spectral-deformation machinery beyond our local formal-perturbative calculation; our truncated $\ell \in \{0,2,4\}$ localized nonlinear PDE checks verify the perturbative Taylor coefficients, not infinite-domain global existence.

---

## 2. AC Kapitza Floquet–Mathieu Ladder & Corrected Keplerian Scope (§B.2 & §B.3)

### 2.1 Retraction of `"155x Ionization Suppression"` & Exact Test-Particle Floquet–Mathieu Scaling

We **retract** the `"155x ionization suppression"` number (`round4_3d_reconciliation.md:49,58`). As Codex (§B.2) demonstrated, `M_mov = 0.902` is a moving-aperture mass fraction (while the simulation box still retains `0.9212` of the initial mass), not a direct continuum ionization measurement, and Born FGR ($\Gamma_{\rm Born} = 2.15$) is a weak-drive perturbative rate extrapolated into the strong-drive regime ($\Omega_0/\Omega_s = 3.2$). What remains defensible is the qualitative observation that strong oscillatory quadrupole driving preserves $>90\%$ of the core over $\tau_{\rm coll} \approx 7.5$ rather than catastrophically evaporating—and the **exact linear test-particle Mathieu/Floquet analysis** below provides sharp, quantitative scaling predictions to pair directly with Seat B2's GPU frequency-scaling experiment.

For the ideal untapered AC quadrupole $V_{\rm AC}(\mathbf{r}, t) = \frac{1}{2}\Omega_0^2\cos(\nu t)(x^2+y^2-2z^2)$, the decoupled linear test-particle equations $\ddot{x} + \Omega_0^2\cos(\nu t)x = 0$, $\ddot{z} - 2\Omega_0^2\cos(\nu t)z = 0$ reduce to canonical $a=0$ Mathieu equations $u''(\tau) - 2q\cos(2\tau)u(\tau) = 0$ ($\tau = \nu t/2$) with:
$$q_\perp = \frac{2\Omega_0^2}{\nu^2}, \qquad q_z = \frac{4\Omega_0^2}{\nu^2} = 2 q_\perp, \qquad q_{\rm crit}(a=0) = \mathbf{0.9080463337},$$
and leading high-frequency Kapitza ponderomotive potential $V_{\rm pond}(\mathbf{r}) = \frac{\Omega_0^4}{4\nu^2}(x^2 + y^2 + 4z^2)$, $\nabla^2 V_{\rm pond} = \frac{3\Omega_0^4}{\nu^2} > 0$, with leading frequencies $\omega_{\rm Kap,\perp} = \Omega_0^2/(\sqrt{2}\nu)$ and $\omega_{\rm Kap,z} = \sqrt{2}\,\Omega_0^2/\nu$.

Integrating the exact monodromy matrix (`DOP853`, `rtol=1e-12, atol=1e-14`) at B2's $0.99\,M_c$ flagship parameters ($\omega_Q^{\rm B2} = 3.01400, \Omega_s = 0.80852$, holding $\nabla^2 V_{\rm pond} = 3.0574$ strictly constant via $\Omega_0^2/\nu = 1.009521$ across $\nu/\omega_Q \in \{2.2, 2.6, 3.0, 3.5\}$):

| $\nu/\omega_Q^{\rm B2}$ | $\nu$ | $\Omega_0/\Omega_s$ | $q_z$ ($\%$ of $q_{\rm crit}$) | $\omega_{\rm Fl,\perp}$ (Kap `0.7138`) | $\omega_{\rm Fl,z}$ (Kap `1.4277`) | Axial Floquet Stiffening | $\nabla^2 V_{\rm Fl}^{\rm eff}$ (Kap `3.0574`) | Micromotion $\delta z/z_0 \approx q_z/2$ | Mathieu Ceiling $\Omega_{0,\max}/\Omega_s$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`2.2`** (B2 Flagship) | `6.631` | `3.200` | `0.6090` (`67.1%`) | **`0.7275`** | **`1.5606`** | **`+9.31%`** | **`3.4938`** (`+14.3%`) | `0.304` | `3.91` |
| **`2.6`** | `7.836` | `3.479` | `0.5153` (`56.7%`) | `0.7235` | `1.5153` | `+6.13%` | `3.3428` (`+9.3%`) | `0.258` | `4.62` |
| **`3.0`** | `9.042` | `3.737` | `0.4466` (`49.2%`) | `0.7210` | `1.4905` | `+4.40%` | `3.2612` (`+6.7%`) | `0.223` | `5.33` |
| **`3.5`** | `10.549` | `4.036` | `0.3828` (`42.2%`) | `0.7191` | `1.4722` | `+3.12%` | `3.2016` (`+4.7%`) | `0.191` | `6.22` |
| $\infty$ (Kapitza limit) | $\infty$ | $\propto \sqrt{\nu}$ | $0$ | `0.7138` | `1.4277` | `0.00%` | `3.0574` (`0.0%`) | $0$ | $\infty$ |

- **Exact agreement with Codex §B.2:** At $\nu = 2.2\,\omega_Q$, our exact monodromy solver reproduces Codex's flagship table to all 4 digits (`0.7138 vs 0.7275` transverse, `1.4277 vs 1.5606` axial, $\nabla^2 V_{\rm pond} = 3.0574$).
- **Sharp falsifiable predictions for B2's GPU frequency-scaling & amplitude-ceiling tests:**
  1. **Constant-$V_{\rm pond}$ persistence & stiffening relaxation:** Because $\nabla^2 V_{\rm Fl}^{\rm eff}$ stays firmly above $3.20$ across $\nu/\omega_Q \in [2.2, 3.5]$ while micromotion shrinks by $37\%$, genuine Kapitza self-focusing must **persist across all four frequencies**, with $\tau_{\rm coll}(\nu)$ converging smoothly (and slightly lengthening as the $+9.3\%$ axial Floquet stiffening at $2.2\,\omega_Q$ relaxes toward asymptotic Kapitza!).
  2. **Upper Mathieu instability ceiling at $\nu = 2.2\,\omega_Q$:** At fixed $\nu = 2.2\,\omega_Q$, our amplitude scan shows sharp growth of $\nabla^2 V_{\rm Fl}^{\rm eff}$ from `1.924` ($\Omega_0/\Omega_s=2.8$) to `3.494` (`3.2`), followed by a **hard linear parametric instability ceiling at $\Omega_0/\Omega_s = 3.908$** ($q_z = 0.9080$; by $\Omega_0/\Omega_s = 4.0$, axial Mathieu growth rate is $\gamma_z = 0.6447$).
  3. **Numerical qualifications explicitly acknowledged:** As Codex (§B.2, Qualifications B1 & B2) proved, the box-boundary spatial taper $W(\mathbf{x})$ introduces nonzero outer-layer $\nabla^2(QW)$ and the finite temporal ramp $h(t)$ introduces a ramp-average residual (`+0.0961`); B2's dedicated phase-sweep, zero-integral envelope, and fixed-resolution box/taper tests are therefore essential to confirm pure AC Kapitza self-focusing.

---

### 2.2 Corrected Keplerian Scope: Raw Recount, $q_m = 8/9$ Discriminant, & Hill-Radius Obstruction (§B.3)

1. **Exact Raw JSON Recount of B2's 27 Keplerian Runs (Correcting Overstated Synthesis):**  
   Direct audit of `B2/round4_gpu_results.json` yields: **0/27 triggered collapse**, **22/27 were classified as disrupted**, and **5/27 remained bound**—including **4 negative-energy remnants** ($E_{\rm rem} \in [-2.1007, -1.2688]$, retaining `76.2%–96.8%` core mass at sub-Roche forcing $\Omega_{\rm tid}/\Omega_s = 0.7$ or near-limit eccentric orbits) plus 1 bound-labeled remnant at $E_{\rm rem} = +0.060$. Accordingly, **all claims that "all 27 permanently unbind", "all 27 have $E_{\rm rem} > 0$", or "physical Keplerian binaries universally cannot collapse" are formally withdrawn.**

2. **Exact Dynamical Origin & Proper Scope of $q_m = 8/9$:**  
   For a circular Newtonian binary ($q_m \equiv \Omega_{\rm tid}^2/n^2 = M_{\rm comp}/M_{\rm tot} \in (0, 1]$), the 2nd-order time-averaged in-plane potential is:
   $$V_{\rm eff, plane}^{\rm Kepler}(x, y) = \left(-\frac{1}{4} + \frac{9}{32} q_m\right)\Omega_{\rm tid}^2(x^2 + y^2),$$
   changing sign at $q_m = 8/9 = 0.888889$. Independently, transforming the exact linearized test-particle equations into the co-rotating frame ($\ddot{x}' - 2n\dot{y}' = (1+2q_m)n^2 x'$, $\ddot{y}' + 2n\dot{x}' = (1-q_m)n^2 y'$) yields Codex's exact characteristic polynomial (verified across all $q_m \in (0,1]$ in Module 2):
   $$s^4 + (2 - q_m) s^2 + (1 + 2q_m)(1 - q_m) = 0, \qquad \Delta_{s^2} = \mathbf{q_m(9 q_m - 8)}.$$
   - For **$0 < q_m < 8/9$**: $\Delta_{s^2} < 0 \implies$ complex-conjugate $s^2$ with $\max\operatorname{Re}(s/n) > 0$ (peaking at `0.3536` at $q_m = 0.50$), confirming that $q_m = 8/9$ is the exact Krein-collision / Hamiltonian-Hopf boundary of a **free test particle** (marginal double root $s = \pm i\sqrt{5}/3$ at $q_m = 8/9$; purely imaginary Coriolis-stabilized oscillations for $8/9 < q_m < 1$; classical Hill equations at $q_m = 1$).
   - **Why this is NOT a universal no-collapse/unbinding theorem:** That instability applies strictly to a *free test particle*. Restoring the soliton's own self-gravity + quartic attraction at fixed $q_m$ and sufficiently large binary separation $a \gg R_{\rm rms}$ ($\Omega_{\rm tid} \ll \Omega_{\rm strip}$) trivially recovers an isolated, stable, negative-energy bound star—directly explaining B2's 4 negative-energy bound runs!

3. **Exact Separation-Hierarchy & Companion-Mass-Independent Hill-Radius Obstruction at $2n = 2.2\,\omega_Q$:**  
   In GPP units ($G = 1$, $M_{0.99} = 3.5533$, $R_{\rm rms}(0.99\,M_c) = 0.774905$), fixing the circular binary mass ratio $q_m$ and orbital frequency $n = \frac{1}{2}(2.2\,\omega_Q^{\rm B2}) = 3.3154$ uniquely fixes both the physical separation $a = \left(\frac{M_{\rm star}}{(1-q_m)n^2}\right)^{1/3}$ and the companion-mass-independent Hill radius $R_{\rm Hill} = a\left(\frac{M_{\rm star}}{3 M_{\rm comp}}\right)^{1/3} = \left(\frac{M_{\rm star}}{3 q_m n^2}\right)^{1/3} \xrightarrow{q_m \to 1} \left(\frac{M_{\rm star}}{3 n^2}\right)^{1/3}$:

   - **B2's 3 tuned Keplerian-Kapitza runs ($0.99\,M_c, 2n = 2.2\,\omega_Q$):**
     - $q_m = 0.342$: $a = \mathbf{0.7891}$ ($a/R_{\rm rms} = \mathbf{1.018}$), $\Omega_{\rm tid}/\Omega_s = 2.40$, $V_{\rm eff}$ coeff $= -0.1538$.
     - $q_m = 0.608$: $a = \mathbf{0.9378}$ ($a/R_{\rm rms} = \mathbf{1.210}$), $\Omega_{\rm tid}/\Omega_s = 3.20$, $V_{\rm eff}$ coeff $= -0.0790$.
     - $q_m = 0.858$: $a = \mathbf{1.3155}$ ($a/R_{\rm rms} = \mathbf{1.698}$), $\Omega_{\rm tid}/\Omega_s = 3.80$, $V_{\rm eff}$ coeff $= -0.0087$.
     All three closely match Codex's recovered separations (`0.789, 0.938, 1.315`) and strongly **violate the quadrupole separation hierarchy $a \gg R_{\rm rms}$**!
   - **Enforcing quadrupole validity ($a / R_{\rm rms} \ge 5$) at $2n = 2.2\,\omega_Q$** requires $q_m \ge \mathbf{0.99444}$ (extreme mass ratio $M_{\rm comp} \ge 179\,M_{\rm star}$). Yet in this limit, **independent of $M_{\rm comp}$ and $a$**:
     $$\frac{R_{\rm Hill}}{R_{\rm rms}} = \frac{1}{R_{\rm rms}}\left(\frac{M_{\rm star}}{3 n^2}\right)^{1/3} = \frac{0.4759}{0.7749} = \mathbf{0.6141 < 1}, \qquad \frac{\Omega_{\rm tid}}{\Omega_{\rm strip}} \to \frac{n}{\Omega_s} = \mathbf{4.10}!$$
     The soliton strictly **overfills its own Hill/Roche lobe** (by $63\%$) while sitting $>4\times$ above the static stripping limit! Conversely, keeping the soliton cleanly inside its Hill lobe ($R_{\rm Hill} \ge 2 R_{\rm rms}$) forces **$2n \le 0.3743\,\omega_Q \ll 2.2\,\omega_Q$**, far below the AC Kapitza frequency window.
   - **Defensible B2–B4–B5 Conclusion:** None of the 27 tested Keplerian binaries triggered collapse (`22` disrupted, `5` bound). While large-separation binaries remain stably bound, a weakly perturbed circular Newtonian binary ($a \gg R_{\rm rms}$ and $R_{\rm Hill} \gtrsim 2 R_{\rm rms}$) cannot cleanly reach the super-quadrupole AC Kapitza frequency regime ($2n \ge 2.2\,\omega_Q$) without overfilling its Hill lobe.

---

## 3. Bug-Fixed & Rebuilt Conditional Astrophysical Screen (§B.6)

> **CRITICAL SCOPE FRAMING (Honoring Codex §B.5 & §B.6):**  
> Every count below is strictly a **conditional order-of-magnitude illustration** applying our local fixed-axis compression thresholds ($\chi_{\rm crit}^{\rm 3D} = 4.50$, $\Omega_{z,\rm stat} = 0.7593$, $\Omega_{z,\rm res} = 0.3258$, exact BdG $\omega_B(0.98\,M_c) = 1.0680$) to idealized self-consistent profiles. These numbers are **not** proved astrophysical population rates and do **not** replace dedicated 3D simulations of (i) rotating shearing-box disks with Coriolis forces (required to verify whether steady $Q=1$ disks always strip) or (ii) full exterior-approach + interior-residence stellar encounters (extending **Eby et al. 2017** `arXiv:1701.01476`).

### 3.1 Exact Hydrostatic Calibration & Elimination of the $\sqrt{3}$ Spherical Double-Counting Bug

1. **Exact coupled isothermal hydrostatic balance** (integrated via Codex's exact first integral $Q(\chi) = 2/[\chi\int_0^\infty e^{-\phi}(2[\phi+\chi(1-e^{-\phi})])^{-1/2}\,d\phi]$):
   $$\chi(Q=1.00) = \mathbf{2.916508}, \quad \chi(Q=0.70) = \mathbf{5.151830}, \quad Q(\chi=4.00) = \mathbf{0.81736433}, \quad Q(\chi=4.50) = \mathbf{0.75995993}.$$
2. **Exact elimination of the $\sqrt{3}$ isotropic double-counting bug (`round5_theory_and_astro.py` Module 1 & 3):**
   - For a 1D disk ($V_{\rm disk} = \frac{1}{2}\Omega_z^2 z^2$), $\nabla^2 V = \Omega_z^2 = 4\pi G \rho_{\rm mid}$.
   - For a 3D isotropic sphere ($V_{\rm sph} = \frac{1}{2}\Omega_{\rm axis}^2 r^2$), the **individual-axis frequency** is $\Omega_{\rm axis} = \sqrt{4\pi G \rho / 3}$ ($\nabla^2 V = 3\Omega_{\rm axis}^2 = 4\pi G\rho$). Trace-matching $\nabla^2 V_{\rm sph} = \nabla^2 V_{\rm disk}$ sets $\Omega_{\rm axis,stat}^{\rm trace} = 0.7593/\sqrt{3} = 0.4384$ and $\Omega_{\rm axis,res}^{\rm trace} = 0.3258/\sqrt{3} = 0.1881$, so the $\sqrt{3}$ factors **cancel identically** in the density threshold:
     - **Trace-matched $10\,\mu\text{eV}$ QCD thresholds** ($t_0 = 3774.34\,\text{s}$, invariant QCD scale $\ell_0 = 149.43\,\text{km}$):
       - **Static:** $\rho_{\rm req}^{\rm stat}(10\,\mu\text{eV}) = \mathbf{4.825\times 10^{-2}\,\text{g cm}^{-3}}$ (identical for 1D disk & trace-matched 3D sphere).
       - **Resonant ($5.43\times$):** $\rho_{\rm req}^{\rm res}(10\,\mu\text{eV}) = \mathbf{8.884\times 10^{-3}\,\text{g cm}^{-3}}$ (exact match to Codex's `8.88e-3 g/cm^3`; the earlier double-counted `2.96e-3 g/cm^3` is **retracted**!).
   - **Independent Exact Full-PDE 3D Spherical Adiabatic Check (Module 1):** Adding $V_{\rm sph}(r) = \frac{1}{2}\Omega_{\rm axis}^2 r^2$ directly into our exact spherical Chebyshev GPP solver at $0.98\,M_c$ yields the exact adiabatic saddle-node turning point $\Omega_{\rm axis,crit}^{\rm adiab\text{-}PDE} = \mathbf{0.536670} \implies \sqrt{4\pi G\rho_{\rm crit}} = \sqrt{3}\,\Omega_{\rm axis,crit} = \mathbf{0.929539}$ ($\rho_{\rm req}^{\rm adiab}(10\,\mu\text{eV}) = 7.232\times 10^{-2}\,\text{g cm}^{-3}$, $1.499\times$ above B2's fast-ramp dynamic quench threshold `0.7593`—cleanly explained by dynamic overshoot during B2's fast ramp!).
   - **Collapse duration $t_{5\times}$:** For 1D disks we use B2's exact $128^3$ FP64 measurement $\Omega_z t_{5\times} = 0.8736 \times 3.1265 = 2.731$; for 3D isotropic spheres we evaluate the exact 3D spherical compression ODE ($\sqrt{4\pi G\rho}\,t_{5\times} \in [1.639, 2.22]$, asymptoting to $\sqrt{3}\arccos(5^{-1/3}) = 1.6388$).

### 3.2 Three-Gate Resonant Screening Definition (`R1`, `R2`, `R3`)

Replacing the overly permissive Round 4 amplitude-only `s_res` check, every sub-static resonant candidate ($\Omega_{\rm eff,res} \le \Omega_{\rm eff} t_0 < \Omega_{\rm eff,stat}$) is audited sequentially through **3 physical gates** calibrated to our exact $0.98\,M_c$ BdG breathing mode ($\omega_B = 1.067969$, $T_B = 5.8833\,t_0$, $8 T_B = 47.07\,t_0$):
- **Gate `R1` (Amplitude only):** $\Omega_{\rm eff} t_0 \in [\Omega_{\rm eff,res}, \Omega_{\rm eff,stat})$ (plus $\chi \ge 4.50$, $R_{\rm rms} \le 0.3 L_{\rm scale}$, and cosmological bounds).
- **Gate `R2` (+ Fundamental Frequency Matching):** Physical bound-orbit crossing frequency band $[\omega_{\rm drive,min}, \omega_{\rm drive,max}]\,t_0$ overlaps $[0.75\,\omega_B, 1.25\,\omega_B]$ (disks: $[2\Omega_K, 2\sqrt{\Omega_z^2+\Omega_K^2}]$; spheres: $[0.5\Omega_{\rm axis}, 2\Omega_{\rm axis}]$).
- **Gate `R3` (+ Multi-Cycle Coherence $\ge 8 T_B$):** Environment coherence lifetime $t_{\rm coh} \ge 8 T_B t_0$ (steady MW disk / NSC: $10\,\text{Gyr}$; transiently fragmenting $Q=0.70$ AGN disk: Toomre fragmentation $t_{\rm frag} \sim 3\,\Omega_K^{-1}$; unbound MS Solar core: single-pass only $\implies 0$ multi-cycle resonances).

---

### 3.3 Table A — 2D General Non-QCD ALP Grid (`65 × 65 = 4,225` Points, Strictly Separate from QCD!)

Grid: $\log_{10}(m_a/\text{eV}) \in [-20, -4]$ ($65$ pts) $\times$ $\log_{10}(f_a/\text{GeV}) \in [9, 17]$ ($65$ pts) $= \mathbf{4,225}$ total points (with $\Omega_a h^2 \le 0.12$ and BH superradiance cuts).

| Self-Consistent Environment | $\chi = \Omega_z^2/\Omega_K^2$ | $\rho_{\rm mid}$ [$\text{g cm}^{-3}$] | Static Inclined (`S_incl`) | Static Embedded (`S_emb`) | Res `R1` (Amp) | Res `R2` (+Freq) | Res `R3` (+8 cyc) | Surviving ALP Range (Strongest Gate) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Steady $Q=1.0$ AGN** ($10^8 M_\odot, 10^3\text{–}10^4 R_g$)* | `2.92` | $1.4\times 10^{-8\text{ to }-11}$ | `0` | `0` | `0` | `0` | `0` | *0 under fixed-axis $\chi \ge 4.50$ (rotating-disk check open!)* |
| **Unstable $Q=0.70$ AGN** ($10^6 M_\odot, 10^3 R_g$) | `5.15` | $2.53\times 10^{-4}$ | `0` | **`555`** | `28` | `28` | `0` | `S_emb`: $m_a\in[10^{-12.0}, 10^{-4}]\,\text{eV}, f_a\in[10^9, 10^{14}]$ |
| **Unstable $Q=0.70$ AGN** ($10^8 M_\odot, 10^3 R_g$) | `5.15` | $2.53\times 10^{-8}$ | `0` | **`660`** | `42` | `42` | `0` | `S_emb`: $m_a\in[10^{-15.25}, 10^{-4}]\,\text{eV}, f_a\in[10^9, 10^{15.25}]$ |
| **Unstable $Q=0.70$ AGN** ($10^8 M_\odot, 10^4 R_g$) | `5.15` | $2.53\times 10^{-11}$ | `0` | **`576`** | `49` | `49` | `0` | `S_emb`: $m_a\in[10^{-15.75}, 10^{-4.25}]\,\text{eV}, f_a\in[10^9, 10^{14.75}]$ |
| **MW Galactic Disk** (Solar Circle) | `7.15` | $6.77\times 10^{-24}$ | `0` | `0` | `40` | `40` | **`40`** | **`R3` (full res)**: $m_a\in[10^{-20}, 10^{-10.25}]\,\text{eV}, f_a\in[10^9, 10^{13.88}]$ |
| **NSC Outer Core** ($r=3\,\text{pc} > r_{\rm infl}$) | `8.52` | $6.80\times 10^{-18}$ | **`625`** | `0` | `49` | `0` | `0` | **`S_incl`**: $m_a\in[10^{-19.5}, 10^{-7.5}]\,\text{eV}, f_a\in[10^9, 10^{15}]$ |
| **MS Solar Core** ($r < 0.17 R_\odot$, **Eby 2017**)* | $\infty$ | $1.00\times 10^2$ | **`376`** | `0` | `14` | `0` | `0` | **`S_incl`**: $m_a\in[10^{-9.25}, 10^{-4}]\,\text{eV}, f_a\in[10^9, 10^{13.75}]$ |

*Note on spheres (`R2 = 0` for NSC & Solar Core):* Because individual-axis oscillations in a uniform 3D sphere are $\sqrt{3}\times$ slower ($\Omega_{\rm axis} = \Omega_z/\sqrt{3}$) than vertical oscillations in a 1D disk of identical density, $2\Omega_{\rm axis} t_0$ across the sub-static resonant band lies mostly below the fundamental breathing window $[0.75\,\omega_B, 1.25\,\omega_B]$.

---

### 3.4 Table B — Dedicated 1D Strict QCD Axion Line (`200` Points, $m_a f_a = (75.5\,\text{MeV})^2$)

Line: `200` log-spaced masses across $m_a \in [0.1\,\mu\text{eV}, 10\,\text{meV}]$ ($f_a \in [5.70\times 10^8, 5.70\times 10^{13}]\,\text{GeV}$, all above SN1987A $4\times 10^8\,\text{GeV}$). Along the QCD line, $\ell_0^{\rm QCD} = \mathbf{149.43\,\text{km}}$ is **invariant** while $t_0^{\rm QCD} = 3774.34\,\text{s}\,(m_a / 10\,\mu\text{eV}) \propto m_a$, making heavier QCD axion stars ($\rho_{\rm star} \propto m_a^{-2}$) much more dilute and easier to trigger!

| Self-Consistent Environment | $\chi$ | `S_incl` (of 200) | `S_emb` (of 200) | Standard $O(1)$ Band ($m_a \ge 5.7\,\mu\text{eV}$) Static | Res `R1` (Amp) | Res `R2` (+Freq) | Res `R3` (+8 cyc) | Surviving Strict QCD Mass Window |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Steady $Q=1.0$ AGN** ($10^8 M_\odot, 10^3\text{–}10^4 R_g$)* | `2.92` | `0` | `0` | `0` | `0` | `0` | `0` | *0 under fixed-axis $\chi \ge 4.50$* |
| **Unstable $Q=0.70$ AGN ($10^6 M_\odot, 10^3 R_g$)** | `5.15` | `0` | **`75`** | **`75`** | `14` | `12` | `0` | **`S_emb`: $m_a \in [138.4\,\mu\text{eV}, 10\,\text{meV}]$**; `R1/R2`: $[61.5, 130.6]\,\mu\text{eV}$ |
| **Unstable $Q=0.70$ AGN ($10^8 M_\odot, 10^3 R_g$)** | `5.15` | `0` | `0` | `0` | `10` | `8` | `0` | `R1/R2` only: $m_a \in [5.94, 10.0]\,\text{meV}$ (fails `R3` coherence) |
| **Unstable $Q=0.70$ AGN ($10^8 M_\odot, 10^4 R_g$)** | `5.15` | `0` | `0` | `0` | `0` | `0` | `0` | None ($\rho_{\rm mid}$ too low even at $10\,\text{meV}$) |
| **MW Galactic Disk** / **NSC Outer Core** | `7.15` / `8.52` | `0` | `0` | `0` | `0` | `0` | `0` | None ($\rho$ far too dilute for QCD axions) |
| **MS Solar Core** ($r < 0.17 R_\odot$, **Eby 2017**)* | $\infty$ | **`185`** | `0` | **`130 / 130` (`100%`)** | `14` | `1` | `0` | **`S_incl`: $m_a \in [0.238\,\mu\text{eV}, 10\,\text{meV}]$** (*subject to exterior-approach tidal kick!*) |

---

### 3.5 Explicit Forensic Audit of Codex Counterexample B5

Evaluating Codex's Counterexample B5 ($m_a = 100\,\mu\text{eV}$, $f_a = 5.70025\times 10^{10}\,\text{GeV}$, $t_0 = 37743.40\,\text{s}$) inside the transiently unstable $10^6 M_\odot, 10^3 R_g, Q = 0.70$ AGN disk ($\rho_{\rm mid} = 2.53175\times 10^{-4}\,\text{g cm}^{-3}$, $\chi = 5.1518$):

- **Gate `R1` (Amplitude):** $\Omega_z t_0 = \mathbf{0.5500} > \Omega_{z,\rm res} = 0.3258$ (and $< \Omega_{z,\rm stat} = 0.7593$) $\implies$ **PASS** (confirming Codex's exact arithmetic!).
- **Gate `R2` (Fundamental Frequency Matching):** Disk-bound vertical crossings span $\omega_{\rm drive} t_0 \in [2\Omega_K t_0, 2\sqrt{\Omega_z^2+\Omega_K^2}\,t_0] = [0.4846, \mathbf{1.2020}]$, with $\omega_{\rm drive}^{\rm vert}/\omega_B = \mathbf{1.126}$ inside $[0.75, 1.25]$ $\implies$ **PASS** (whereas high-inclination Keplerian crossings at $2\Omega_K t_0 = 0.485$ with $\Omega_z t_{\rm cross,incl} = 0.091$ fail!).
- **Gate `R3` (Multi-Cycle Coherence Duration):** Reaching B2's $8$-cycle resonant collapse requires $T_{\rm res} = 8 T_B t_0 = 1.776\times 10^6\,\text{s} = \mathbf{11.40\,\Omega_K^{-1}}$, which **exceeds** the local Toomre fragmentation lifetime $t_{\rm frag} \sim 1\text{–}3\,\Omega_K^{-1}$ of a $Q = 0.70$ disk by $\sim 4\text{–}11\times$ $\implies$ **FAIL** (unless embedded in a long-lived coherent bound fragment!).
- **Key Positive Discovery Triggered by Counterexample B5:** Extending the 1D QCD line above $100\,\mu\text{eV}$ reveals that heavy QCD axions **$m_a \ge 138.1\,\mu\text{eV}$** (up to SN1987A $\sim 14.2\,\text{meV}$, `75/200` points, all inside standard $O(1)$ misalignment $f_a \le 10^{12}\,\text{GeV}$) exceed even the **static** embedded threshold ($\Omega_z t_0 \ge 0.7593$, $\Omega_z t_{\rm cross,emb} = 4.54 > 2.73$) in the $10^6 M_\odot, 10^3 R_g, Q=0.70$ disk! Thus the earlier blanket statement of *"0 QCD points in all disks"* is **retracted and corrected**.

---

## 4. Prior-Art Positioning (Retained Explicitly)

All theoretical and conditional astrophysical results maintain explicit credit and separation from prior literature:
- **Static tidal stabilization of self-gravitating compact objects:** **Lai (1996)** (`arXiv:astro-ph/9605095`) for compressible polytropic binaries (extended here to the exact nonlocal 3D GPP turning point with $c_{\rm exact,rms} = +6.132144$).
- **Tidal disruption of bosonic solitons:** **Glennon, Prescod-Weinstein & Musoke (2022)** (`arXiv:2205.10336`).
- **Stellar-encounter / baryonic-environment induced axion-star collapse:** **Eby et al. (2017)** (`arXiv:1701.01476`) and **Chaika et al. (2026)** (`arXiv:2612.02768`).
- **Non-relativistic effective $\phi^6$ self-interaction sign:** **Braaten, Mohapatra & Zhang (2016)** (`arXiv:1604.00669`), where $v_3 = \lambda_6 - \frac{17}{8}\lambda_4^2 < 0$ rules out a stabilizing repulsive sextic term for standard instanton/chiral QCD axions.
