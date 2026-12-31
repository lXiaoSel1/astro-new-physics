# Seat B4 (Blind Red Team Adversary) — Wave 1 Merciless First-Principles Kill-Test

**Track**: Track B — Sub-Critical Tidal Bosenova & Periodic Burst Trains + CHIME/FRB Catalog 2  
**Date**: 2026-12-30  
**Protocol Compliance**: Strictly BLIND Wave 1 (zero reads of Seats B1/B2/B3/B5/B6; only `MASTER_CHARTER.md`, public `data/chimefrbcat2.csv`, first-principles derivations, and independent CPU-only Python audits with `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=4`).  
**Reproducible Verification Scripts & Outputs (all in `seat-4/`)**:
- `virial_roche_audit.py` $\to$ `virial_roche_results.json`
- `virial_precision_followups.py` $\to$ `virial_precision_results.json`
- `astro_cosmo_bounds.py` $\to$ `astro_cosmo_results.json`
- `chime_cat2_mimic_audit.py` $\to$ `chime_cat2_audit.json`

---

## Executive Kill-Verdict

> **OVERALL WAVE-1 VERDICT: LETHAL KILL ON BOTH (A) STATIC/ADIABATIC TIDAL BOSENOVA AND (B) AXION-STAR EXPLANATION OF FRB 20210601A — WITH TWO NARROW, QUANTITATIVELY MAPPED PHYSICS LOOPHOLES SURVIVING FOR 3D GPU FALSIFICATION.**

1. **Fundamental Physics Killer (Static Harmonic Tides — 100% KILLED)**: We prove analytically (via exact Hellmann–Feynman concavity + 3D Scalar Virial Theorem + volume-preserving quadrupole reduction) and verify numerically (both 2D/3D triaxial variational equilibrium **and** a non-ansatz 3D spectral Gross–Pitaevskii–Poisson PDE solver) that **any static or adiabatic harmonic tidal potential** $\Phi_{\rm tid} = \frac{1}{2}\Omega^2(x^2 + y^2 - 2z^2)$ (as well as the oblate orbit-averaged tidal field and the co-rotating Roche potential $\Phi_{\rm Roche} = \frac{1}{2}\Omega^2(y^2 - 3z^2)$) has the **EXACT WRONG SIGN** to induce collapse. It **dilutes** the central density monotonically, **raises** the critical mass by
   $$\frac{\Delta M_{\rm crit}(\tilde{\Omega})}{M_{\rm crit}(0)} = +5.47\,\tilde{\Omega}^4 > 0,$$
   and **always terminates in tidal disruption ($z \to \infty$) at the Roche saddle before Bosenova collapse can occur**.
2. **Exact Dynamical Loopholes That Survive (and Their Immediate Self-Defeating Obstructions)**:
   - **Loophole L1 (Nonlinear Tidal-Slingshot Rebound under Eccentric Resonant Pulsing)**: Survives in the 2D coherent Gaussian ODEs **ONLY** for ultra-fine-tuned masses $\mu \equiv M/M_{\rm crit} \ge 0.980$ (where the collapse barrier drops below $3.5\%$ of the binding energy) driven by super-Roche periastron pulses ($\tilde{\Omega}_{\rm peak}^2 \in [1.0, 2.2]\,\tilde{\Omega}_{\rm Roche}^2$) tuned near $\omega_{\rm orb} \in [0.5, 1.25]\,\omega_0$. **Critical 3D PDE Obstruction**: Because $\tilde{\Omega}_{\rm peak}^2 \ge \tilde{\Omega}_{\rm Roche}^2$, a real 3D wavepacket sheds outer-halo mass on its first periastron pass; losing even $\Delta M/M = -2\%$ drops $\mu = 0.99 \to 0.97$, *exiting* the collapse window (negative feedback).
   - **Loophole L2 (Non-Harmonic Compressive Interior Potential, $\nabla^2\Phi_{\rm ext} = 4\pi G \rho_{\rm ext} > 0$)**: Passing *inside* an extended mass distribution of density $\rho_{\rm ext} \gtrsim (1-\mu^2)^{3/2}\rho_{\rm star}$ genuinely compresses the star and lowers $M_{\rm crit}$ (verified as our positive control in both 2D variational and 3D GPP PDE).
3. **Six Independent Astrophysical & Cosmological Killers (FRB 20210601A & Cosmological FRB Rate — 100% KILLED for QCD Axions and Standard ALPs)**:
   - **Roche-Period Killer**: At $m_a = 5\,\mu\text{eV}$ (QCD axion decay $\nu = 600\,\text{MHz}$), $P_{\rm Roche} = 1.72\times 10^4\,\text{s}$ ($4.8\,\text{hr}$) — **$1,400\times$ too long** for a $\sim 12\,\text{s}$ orbital train; surviving a $12\,\text{s}$ orbit requires $\rho_{\rm star} > 1.96\times 10^7\,\text{g cm}^{-3}$, exceeding the QCD axion star core ($23.2\,\text{g cm}^{-3}$) by **$8.5\times 10^5\times$**.
   - **Tidal-Capture Impossibility Theorem**: Universal $m_a$-independent escape velocity $v_{\rm esc} \approx 7(f_a/M_{\rm Pl})c = 0.30\,\text{km s}^{-1}$ at $f_a = 1.14\times 10^{12}\,\text{GeV}$. Hence $(v_{\rm rel}/v_{\rm esc})^2 = 5.3\times 10^5$: tidal capture from the Galactic halo into a bound eccentric orbit is **kinematically impossible by half a million times** (requiring $f_a \gtrsim 1.3\times 10^{15}\,\text{GeV}$, which overcloses the Universe by $\Omega_{\rm ALP} h^2 \sim 3.3\times 10^3$ at $5\,\mu\text{eV}$).
   - **Scale-Invariant QCD Lasing Deficit**: $\tau_{\rm PR} \sim g_{a\gamma\gamma} f_a \approx 2.2\times 10^{-3} \ll 1$ ($500\times$ below parametric lasing threshold).
   - **ADMX + Misalignment + Lasing Triple Squeeze**: For photophilic ALPs at $m_a = 2.5\text{–}6.5\,\mu\text{eV}$, requiring $\Omega_{\rm ALP} h^2 \le 0.12$ ($\theta_i=1$) forces $f_a \le (7.4\text{–}9.4)\times 10^{12}\,\text{GeV}$, which with $g_{a\gamma\gamma} f_a \ge 1$ requires $g_{a\gamma\gamma} \ge (1.1\text{–}1.4)\times 10^{-13}\,\text{GeV}^{-1}$ — **violating ADMX DFSZ haloscope bounds ($g_{a\gamma\gamma} \lesssim 3\times 10^{-15}\,\text{GeV}^{-1}$) by $36\text{–}45\times$** (unless $f_{\rm local} \lesssim 6\times 10^{-4}$).
   - **Magnetar-Magnetosphere Rate Deficit**: Even for $f_{\rm AS}=100\%$ of DM in $M_{\rm crit}$ stars and ignoring tidal shredding at $R_{\rm Roche} \sim 1.1\times 10^6\,\text{km}$ ($10^4\times$ outside the $100\,\text{km}$ conversion zone!), the magnetar-magnetosphere encounter rate is $2.4\times 10^{-3}\,\text{Gpc}^{-3}\text{yr}^{-1}$ — **$10^7\text{–}10^8\times$ below** the observed FRB rate ($\sim 10^4\text{–}10^5\,\text{Gpc}^{-3}\text{yr}^{-1}$).
   - **One-Shot Mass-Depletion Killer**: A single bosenova ejects $30\text{–}60\%$ of $M_{\rm crit}$ (Levkov, Panin & Tkachev 2017), permanently dropping the remnant to $\mu \sim 0.4\text{–}0.7$ and extinguishing any subsequent tidal collapses.
4. **CHIME Cat 2 Forensic Destruction of FRB 20210601A & Magnetar Mimic**:
   - **Data-Hygiene Artifact**: `FRB20210601H` (`event_id=172714732`) and `FRB20210601I` (`172714733`) are separated by **`dt_inf = +4.50 ms` (`dt_400 = -8.70 ms` due to `dDM = -0.509`)** with identical widths (`5.921` vs `5.936 ms`) and peak frequencies (`692.66` vs `693.20 MHz`) — a multi-beam/sidelobe split trigger, leaving **8 distinct bursts** (and published CHIME follow-up confirms the storm was caught in a **sidelobe**, implying $\ge 21$ true bursts, even higher true fluences, and magnetized $|\text{RM}_{\rm exc}| \sim 150\text{–}170\,\text{rad m}^{-2}$).
   - **Zero Periodicity**: Rayleigh $Z_1^2$ periodogram gives look-elsewhere Monte Carlo **$p = 0.478$** ($P\in[0.5,40]\,\text{s}$) and **$p = 0.802$** ($P\in[2,35]\,\text{s}$); wait times (`31.6, 17.1, 28.4, 6.1, 7.3, 10.8, 5.2 s`, $\text{CV}=0.715$) are fully consistent with a homogeneous Poisson process (**KS $p = 0.503$**).
   - **Lethal Spectral-Hopping & Sad-Trombone Killer**: Peak frequency hops non-monotonically across **`418.3–714.9 MHz` (ratio $1.709$, fractional span $52.4\%$)** in 106.5 s while each burst stays narrowband (median $\Delta\nu/\nu = 30.3\%$) and exhibits textbook downward sub-burst drift (`A: 446.8 -> 418.3 MHz`, `H: 692.7 -> 668.3 MHz`) — **100% indistinguishable from standard magnetar repeater burst forests** (e.g., `FRB20220912A` in Cat 2 and Galactic SGR 1935+2154 / SGR 1900+14) and **physically impossible for fixed-mass axion decay/conversion**.

---

## 1. Pillar I — The Virial / Roche Killer (Exact 3D Analytical + Numerical Proof)

### 1.1 Exact GPP Energy Functional and Model-Independent Virial / Concavity Theorem

Consider a non-relativistic bosonic soliton (axion star) of mass $M = \int d^3x\,|\psi|^2$ with density $\rho = |\psi|^2$ and attractive quartic self-interaction $g_4 = \frac{4\pi\hbar^2|a_s|}{m^3} = \frac{\hbar^3}{8 c m^2 f_a^2}$ (matching $V(\phi) = m^2 f_a^2[1-\cos(\phi/f_a)] \implies a_s = -\frac{m}{32\pi f_a^2}$):
$$E[\psi] = T[\psi] + W[\psi] + U[\psi] + V_{\rm tid}[\psi],$$
$$T = \frac{\hbar^2}{2m^2}\int |\nabla\psi|^2\,d^3x > 0,\qquad W = -\frac{G}{2}\iint \frac{\rho(\mathbf{x})\rho(\mathbf{x}')}{|\mathbf{x}-\mathbf{x}'|}\,d^3x\,d^3x' < 0,$$
$$U = -\frac{g_4}{2}\int \rho^2\,d^3x < 0,\qquad V_{\rm tid} = \int \Phi_{\rm tid}(\mathbf{x})\rho(\mathbf{x})\,d^3x.$$
For a companion of mass $M_c$ at distance $d$ along $\hat{\mathbf{z}}$ in the freely falling center-of-mass frame, the quadrupolar tidal potential is **harmonic (trace-free, $\nabla^2\Phi_{\rm tid}=0$)**:
$$\Phi_{\rm tid}(\mathbf{x}) = \frac{1}{2}\Omega^2(x^2 + y^2 - 2z^2), \qquad \Omega^2 \equiv \frac{G M_c}{d^3}.$$

**Theorem 1.1 (Exact Hellmann–Feynman Sign Theorem, Ansatz-Free)**:  
Let $\psi_{\rm eq}(\Omega^2)$ be any local energy minimizer of $E[\psi] = E_0[\psi] + \Omega^2 Q[\psi]$ where $Q[\psi] \equiv \frac{1}{2}\int(x^2+y^2-2z^2)|\psi|^2\,d^3x$. Because $E_{\rm eq}(\Omega^2) = \min_\psi(E_0[\psi] + \Omega^2 Q[\psi])$ is the pointwise infimum of affine functions of $\Omega^2$, it is strictly concave on the stable branch, and by spherical symmetry at $\Omega^2=0$, $Q[\psi_{\rm eq}(0)] = 0$. Therefore, by Hellmann–Feynman:
$$\frac{\partial E_{\rm eq}}{\partial(\Omega^2)} = Q[\psi_{\rm eq}(\Omega^2)] < 0 \quad \Longrightarrow \quad V_{\rm tid} = \Omega^2 Q[\psi_{\rm eq}(\Omega^2)] < 0 \qquad \forall\,\Omega^2 > 0.$$
Under isotropic spatial rescaling $\psi_s(\mathbf{x}) = s^{-3/2}\psi(\mathbf{x}/s)$, $E(s) = s^{-2}T + s^{-1}W + s^{-3}U + s^2 V_{\rm tid}$, yielding the **exact 3D Scalar Virial identity** and isotropic curvature:
$$2T + W + 3U - 2V_{\rm tid} = 0, \qquad E''(1) = 2T + 6U + 6V_{\rm tid}.$$
*Subtlety resolved*: Although $6V_{\rm tid} < 0$ lowers the isotropic curvature $E''(1)$, it does **not** drive collapse ($s\to 0$). Because $V_{\rm tid} = -\frac{1}{2}\alpha_Q(R)\Omega^4 < 0$ scales with radius as a steep negative power $\Delta E_{\rm eff}(R) \propto -R^5\text{ to }-R^6$, its radial force $F_R^{\rm tid} = -\partial_R(\Delta E_{\rm eff}) > 0$ is **strictly outward (diluting)** — driving the star to **expand** toward the Roche disruption saddle ($z\to\infty$), never inward toward collapse!

### 1.2 Exact Volume-Preserving Derivation of the Anti-Collapse Sign ($\Delta M_{\rm crit} > 0$)

To prove the sign with explicit coefficients, take the axisymmetric triaxial Gaussian ansatz $\rho(r_\perp,z) = \frac{M}{\pi^{3/2}R_\perp^2 R_z}\exp(-r_\perp^2/R_\perp^2 - z^2/R_z^2)$. In dimensionless variables normalized to the exact Gaussian critical point $R_* = \sqrt{\frac{3|a_s|\hbar^2}{Gm^3}}$, $M_{\rm crit}^{\rm G} = \sqrt{\frac{3\pi}{8}}\frac{\hbar}{\sqrt{Gm|a_s|}} = 10.88\frac{f_a M_{\rm Pl}}{m}$ (within $7.5\%$ of the exact 3D numerical value $10.12\frac{f_a M_{\rm Pl}}{m}$), $\mu \equiv M/M_{\rm crit}$, $(x,z) = (R_\perp/R_*, R_z/R_*)$, energy unit $E_0 = \frac{GM^2}{\sqrt{2\pi}R_*}$, time unit $t_* = (2\pi)^{1/4}\sqrt{R_*^3/(GM)}$, and dimensionless tidal strength $\tilde{\Omega}^2 \equiv \frac{1}{2}\Omega^2 t_*^2 = \sqrt{\frac{\pi}{2}}\frac{\Omega^2 R_*^3}{GM}$:
$$\mathcal{E}(x, z; \mu, \tilde{\Omega}) = \frac{1}{\mu}\left(\frac{2}{3x^2} + \frac{1}{3z^2}\right) - \mathcal{F}(x,z) - \frac{1}{3x^2 z} + \tilde{\Omega}^2(x^2 - z^2),$$
where $\mathcal{F}(x,z) = \frac{1}{2}\int_0^\infty \frac{du}{(u+x^2)\sqrt{u+z^2}} = \frac{\operatorname{arccosh}(z/x)}{\sqrt{z^2-x^2}}$ ($z>x$). At $\tilde{\Omega}=0$, the spherical extrema are $R_\pm(\mu) = \frac{1\pm\sqrt{1-\mu^2}}{\mu}$, where $R_+$ is the stable dilute minimum and $R_-$ is the unstable collapse barrier of height $\Delta\mathcal{E}_{\rm coll}(\mu) = \mathcal{E}(R_-) - \mathcal{E}(R_+)$.

Now apply the **exact volume-preserving parameterization** $x = R e^{-\epsilon}$, $z = R e^{2\epsilon}$ (so $x^2 z = R^3$ and the quartic attraction $U = -\frac{1}{3R^3}$ is **strictly invariant** under $\epsilon$):
$$\mathcal{E}(R,\epsilon) = \mathcal{E}_{\rm iso}(R) + \left(\frac{4}{\mu R^2} + \frac{4}{5R}\right)\epsilon^2 - 6\tilde{\Omega}^2 R^2 \epsilon + O(\epsilon^3),$$
where we verified the exact self-gravity quadrupole stiffness coefficient $-4/5 = -0.800000$ numerically to $10^{-6}$ (`virial_roche_audit.py`). Integrating out $\epsilon$ at fixed $R$ yields the **exact leading-order effective 1D radial energy landscape**:
$$\epsilon_{\rm eq}(R) = \frac{3\tilde{\Omega}^2 R^4}{\frac{4}{\mu} + \frac{4}{5}R} > 0, \qquad \mathcal{E}_{\rm eff}(R) = \mathcal{E}_{\rm iso}(R) - \frac{9\tilde{\Omega}^4 R^6}{\frac{4}{\mu} + \frac{4}{5}R}.$$
Look at the derivative of the tidal correction:
$$\frac{d}{dR}\left(\Delta\mathcal{E}_{\rm eff}\right) = -9\tilde{\Omega}^4 \frac{R^5\left(\frac{24}{\mu} + 4R\right)}{\left(\frac{4}{\mu} + \frac{4}{5}R\right)^2} < 0 \qquad \forall\,R>0,\,\forall\,\text{sign of }\tilde{\Omega}^2\text{!}$$
Because $\mathcal{E}'_{\rm iso}(R) \approx 2(1 - 1/\mu) + (R-1)^2$ near the critical inflection point $(R=1,\mu=1)$, subtracting $\left|\Delta\mathcal{E}'_{\rm eff}(1)\right| = \frac{9\times 28}{23.04}\tilde{\Omega}^4 = 10.9375\,\tilde{\Omega}^4$ shifts $\mathcal{E}'_{\rm eff}(R)$ **downward**, which:
1. Moves $R_+$ **outward** (star expands, central density $\rho_0 \propto R^{-3}$ drops);
2. Moves $R_-$ **inward** (collapse barrier rises);
3. **RAISES the critical mass for collapse** to:
$$\frac{M_{\rm crit}(\tilde{\Omega})}{M_{\rm crit}(0)} = 1 + \frac{10.9375}{2}\tilde{\Omega}^4 + O(\tilde{\Omega}^6) = 1 + 5.469\,\tilde{\Omega}^4 > 1!$$
Moreover, because $\Delta\mathcal{E}_{\rm eff} \propto -\tilde{\Omega}^4 = -(\pm\tilde{\Omega}^2)^2$, this **exact same anti-collapse sign holds identically for BOTH prolate ($\tilde{\Omega}^2 > 0$) and oblate orbit-averaged ($\tilde{\Omega}^2 < 0$) harmonic tidal potentials!**

### 1.3 Numerical Verification: 2D/3D Triaxial Variational + Exact 3D Spectral GPP PDE

| Regime / Potential | $\mu = M/M_{\rm crit}$ | $\tilde{\Omega}^2_{\rm crit}$ | Roche Param $2\tilde{\Omega}_c^2 R_+^3$ | $\rho_c/\rho_0$ at Bifurcation | $\max(\rho_c/\rho_0)$ | Unstable Mode Direction | Outcome |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **Pure Tidal** $\frac{1}{2}\Omega^2(x^2+y^2-2z^2)$ | $0.500$ | $0.000824$ | $0.0857$ | $0.7197$ | **$1.0000$** | $d\ln V = +0.321$ (Expand) | **Tidal Disruption** |
| **Pure Tidal** (2D & 3D) | $0.900$ | $0.010140$ | $0.0824$ | $0.6921$ | **$1.0000$** | $d\ln V = +0.847$ (Expand) | **Tidal Disruption** |
| **Pure Tidal** (2D & 3D) | $0.950$ | $0.014947$ | $0.0788$ | $0.6761$ | **$1.0000$** | $d\ln V = +1.015$ (Expand) | **Tidal Disruption** |
| **Pure Tidal** (2D & 3D) | $0.990$ | $0.022438$ | $0.0687$ | $0.6282$ | **$1.0000$** | $d\ln V = +1.267$ (Expand) | **Tidal Disruption** |
| **Pure Tidal** (2D) | $0.999$ | $0.025433$ | $0.0582$ | $0.5567$ | **$1.0000$** | $d\ln V = +1.379$ (Expand) | **Tidal Disruption** |
| **Co-Rotating Roche** $\frac{1}{2}\Omega^2(y^2-3z^2)$ (3D) | $0.950$ | $0.007234$ | $0.0381$ | $0.5163$ | **$1.0000$** | Unbinding ($\nabla^2\Phi=-2\Omega^2<0$) | **Disrupts at $0.48\times$ pure tide** |
| **Co-Rotating Roche** (3D) | $0.990$ | $0.010001$ | $0.0306$ | $0.4412$ | **$1.0000$** | Unbinding | **Disrupts at $0.45\times$ pure tide** |
| **Oblate Orbit-Avg** $\frac{1}{2}\Omega^2(y^2-\frac{1}{2}x^2-\frac{1}{2}z^2)$ (3D) | $0.950$ | $0.038685$ | $0.2039$ | $0.5926$ | **$1.0000$** | Expansion in orbital plane | **Tidal Disruption** |
| **Positive Control (Interior $\nabla^2\Phi>0$)** | $0.950$ | $0.075489$ | — | **$4.2480$** | **$4.2480$** | Compression ($R\to R_-$) | **Bosenova Collapse** |

**Exact Verification of $+5.469\,\tilde{\Omega}^4$ Critical Mass Shift** (`virial_precision_followups.py`):
- Prolate static tide: $\tilde{\Omega}^2 = +0.001 \implies \Delta M_{\rm crit}/M_{\rm crit} = +0.0005\%$ (theory: $+0.00055\%$); $\tilde{\Omega}^2 = +0.003 \implies +0.0049\%$ (theory: $+0.00492\%$); $\tilde{\Omega}^2 = +0.006 \implies +0.0200\%$ (theory: $+0.0197\%$); $\tilde{\Omega}^2 = +0.015 \implies +0.1342\%$.
- Oblate orbit-averaged tide: $\tilde{\Omega}^2 = -0.015 \implies +0.1230\%$; $\tilde{\Omega}^2 = -0.025 \implies +0.3607\%$.
- **Zero static parameter points anywhere in prolate, oblate, or co-rotating harmonic tides lower $M_{\rm crit}$.**

**Ansatz-Free 3D Spectral GPP PDE Confirmation** (`virial_roche_audit.py`, $32^3$ box $L=16$, truncated Vico–Greengard isolated Poisson Green's function, imaginary-time split-step relaxation, $\hat{M}=3.30 \approx 0.97\,\hat{M}_{\rm crit}$):
- **Harmonic Tidal Potential** $V = \frac{1}{2}\Omega^2(x^2+y^2-2z^2)$: Central density $\rho(0)$ **strictly decreases** at every $\Omega^2$: $1.8205$ ($\Omega^2=0.002$) $\to 1.8198$ ($0.010$) $\to 1.8179$ ($0.020$) $\to 1.8101$ ($0.040$) $\to \mathbf{1.5622}$ ($0.060$, **$-15.2\%$ drop**, aspect ratio $\sqrt{\langle z^2\rangle/\langle x^2\rangle} = 2.55$, $V_{\rm tid} = -0.405 < 0$).
- **Positive Control** ($V = +\frac{1}{2}\Omega^2 r^2$, $\nabla^2 V > 0$): Central density **strictly increases**: $1.833 \to 1.851 \to 1.882 \to 1.945 \to \mathbf{2.074}$ (**$+12.6\%$ rise** toward collapse).

### 1.4 Dynamical Loophole Audit (Impulsive Flyby & Resonant Eccentric Slingshot)

Using the exact time-dependent Gaussian GPP Lagrangian $\mathcal{L} = \frac{1}{2}\dot{x}^2 + \frac{1}{4}\dot{z}^2 - \mathcal{E}(x,z; \mu, \tilde{\Omega}^2(t))$ (exact EOM: $\ddot{x} = -\partial_x\mathcal{E}$, $\ddot{z} = -2\partial_z\mathcal{E}$):

1. **Loophole 1D — Impulsive Hyperbolic Tidal Kick ($\dot{x}_0 = -\eta R_+$, $\dot{z}_0 = +2\eta R_+$)**:  
   Although $V(t) \propto (1-\eta t)^2(1+2\eta t) = 1 - 3\eta^2 t^2 + 2\eta^3 t^3$ initially dips at $O(\eta^2 t^2)$, the injected kinetic energy $\Delta K \propto 6\eta^2$ unbinds $z$ before $R_-$ is reached. Across a high-resolution scan of $9\times 121 = 1{,}089$ trajectories ($\mu \in [0.80, 0.995]$, $\eta/\omega_{\rm nat} \in [0.05, 0.65]$), **0/1,089 cleanly collapsed** (only a measure-zero chaotic separatrix sliver right at the disruption threshold $\eta/\omega_{\rm nat} \approx 0.47$, where a single coarse-grid hit appeared at $\mu=0.95$). **Verdict: Effectively KILLED (fine-tuning $<0.5\%$ in impact parameter right on the shredding boundary).**

2. **Loophole 1E — Resonant Eccentric Periastron Pulses ("Nonlinear Tidal-Slingshot Rebound")**:  
   Driving $\tilde{\Omega}^2(t) = A\left[\frac{1-\cos(\omega_d t)}{2}\right]^p$ ($p=1$ sinusoidal; $p=6$ eccentric periastron pulse train) reveals the **EXACT surviving dynamical mechanism** — and its brutal fine-tuning boundary:

   | $\mu = M/M_{\rm crit}$ | $R_+$ | $R_-$ | Barrier $\Delta\mathcal{E}_{\rm coll}/|E_+|$ | Slingshot Collapse Hits (out of 20 resonant pulse runs) | Broad Sweep Collapses (out of 120) | Broad Sweep Disruptions (out of 120) |
   | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
   | $0.900$ | $1.595$ | $0.627$ | $55.62\%$ | **0 / 20** | — | — |
   | $0.950$ | $1.381$ | $0.724$ | $15.85\%$ | **0 / 20** | **0 / 120** | 67 / 120 |
   | $0.970$ | $1.282$ | $0.780$ | $6.75\%$ | **0 / 20** | — | — |
   | **$0.980$** | $1.223$ | $0.817$ | **$3.51\%$** | **1 / 20** | 0 / 120 | 73 / 120 |
   | $0.985$ | $1.190$ | $0.840$ | $2.23\%$ | 4 / 20 | — | — |
   | $0.990$ | $1.153$ | $0.868$ | $1.19\%$ | 7 / 20 | **6 / 120** | 74 / 120 |
   | $0.995$ | $1.105$ | $0.905$ | $0.41\%$ | 11 / 20 | — | — |

   **Physics of the Slingshot Loophole & Its Self-Defeating 3D PDE Obstruction**:  
   When $\mu \ge 0.980$, the collapse barrier is $\le 3.5\%$ of the binding energy. A super-Roche periastron pulse ($A \in [1.0, 2.2]\tilde{\Omega}_{\rm Roche}^2$) tuned to $\omega_d \approx (0.5\text{–}1.0)\omega_0$ briefly stretches the star along $z$; when the tide switches off post-periastron, nonlinear quadrupole-to-monopole rebound slingshots the star inward over the tiny barrier in $1.2\text{–}3.5$ orbits.  
   **HOWEVER, the 2D Gaussian ansatz forbids mass shedding!** In full 3D GPP, a pulse with $A \ge 1.0\,\tilde{\Omega}_{\rm Roche}^2$ strips the outer wavepacket halo on the first pass. Because the slingshot window is ONLY $\Delta\mu = 0.02$ wide ($\mu \in [0.98, 1.00)$), **tidal stripping of merely $\ge 2\%$ of the star's mass on pass #1 pushes $\mu$ below $0.98$ and permanently kills the slingshot collapse!** Testing whether 3D tidal mass-loss destroys the $\mu\in[0.98,1.00)$ slingshot island is the **single sharpest falsification test** for any 3D GPU simulation!

---

## 2. Pillar II — Astrophysical & Cosmological Killers

Using exact numerical 3D critical axion star scalings (Levkov, Panin & Tkachev 2017, PRL 118, 011301): $M_{\rm crit} = 10.12\frac{f_a M_{\rm Pl}}{m_a}$, $R_{99} = 0.55\frac{M_{\rm Pl}}{m_a f_a}$, $R_* = 0.173\frac{M_{\rm Pl}}{m_a f_a}$, and QCD relation $m_a f_a = (75.5\,\text{MeV})^2$:

### 2.1 Master Parameter-Space Kill Table (`astro_cosmo_bounds.py`)

| Benchmark Model | $m_a$ [eV] | $f_a$ [GeV] | $M_{\rm crit}$ [$M_\odot$] | $E_{\rm rest}$ [erg] | $R_{99}$ [km] | $\tau_{\rm ff}$ [s] | $v_{\rm esc}$ [km/s] | $P_{\rm Roche}$ [s] | $\Omega_{\rm ALP}h^2(\theta_i=1)$ | $\mathcal{R}_{\rm mag,mz}$ [$\text{Gpc}^{-3}\text{yr}^{-1}$] | Primary Killers |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **QCD decay (600 MHz)** | $5.0\times 10^{-6}$ | $1.14\times 10^{12}$ | $2.53\times 10^{-11}$ | $4.5\times 10^{43}$ | $232$ | $804$ | $0.30$ | **$1.72\times 10^4$** | *(QCD $\sim 0.1$)* | $2.4\times 10^{-3}$ | Lasing ($500\times$), $P_{\rm Roche}$ ($1400\times$), Capture ($5\times 10^5$), Rate ($10^7$), Freq hop |
| **QCD conv (600 MHz)** | $2.5\times 10^{-6}$ | $2.28\times 10^{12}$ | $1.01\times 10^{-10}$ | $1.8\times 10^{44}$ | $232$ | $402$ | $0.61$ | **$8.60\times 10^3$** | *(QCD $\sim 0.2$)* | $5.9\times 10^{-4}$ | Shredded $10^4\times$ outside magzone, Rate ($10^8$), Capture ($10^5$), Freq hop |
| **ALP CAST-edge** | $5.0\times 10^{-6}$ | $1.50\times 10^{10}$ | $3.32\times 10^{-13}$ | $5.9\times 10^{41}$ | $1.77\times 10^4$ | $4.6\times 10^6$ | $0.004$ | $9.9\times 10^7$ | $4.4\times 10^{-7}$ | $1.8\times 10^{-1}$ | $\tau_{\rm ff}\sim 54\text{ d}$, $E_{\rm rest}$ marginal, Capture ($3\times 10^9$), Freq hop |
| **ALP $\tau_{\rm ff}\sim 10\,\text{s}$** | $5.0\times 10^{-6}$ | $1.00\times 10^{13}$ | $2.22\times 10^{-10}$ | $4.0\times 10^{44}$ | $26.5$ | $10.5$ | $2.66$ | **$224$** | **$0.19$** (overclose) | $2.7\times 10^{-4}$ | **ADMX ($42\times$)**, $P_{\rm Roche}$ ($20\times$), Capture ($7\times 10^3$), Microlensing, Freq hop |
| **ALP capture-viable** | $5.0\times 10^{-6}$ | $1.30\times 10^{15}$ | $2.88\times 10^{-8}$ | $5.1\times 10^{46}$ | $0.20$ | $6.2\times 10^{-4}$ | $346$ | $0.013$ | **$3.3\times 10^3$** | $2.1\times 10^{-6}$ | **Overcloses Universe by $2.7\times 10^4\times$**, Microlensing, ADMX |
| **ULDM $10^{-12}\text{ eV}$** | $1.0\times 10^{-12}$ | $1.00\times 10^{15}$ | $0.11$ | $2.0\times 10^{53}$ | $1.3\times 10^6$ | $5.2\times 10^3$ | $266$ | $1.1\times 10^5$ | **$1.4$** | $5.4\times 10^{-13}$ | No GHz emission, BH superradiance, Microlensing (EROS/OGLE), Rate ($10^{17}$) |

### 2.2 Six Explicit Astrophysical & Cosmological Killers

1. **Killer A — Universal Roche-Period & Dynamical Timescale Mismatch**:  
   By Kepler's third law, the minimum orbital period before tidal shredding around *any* compact object of mass $M_c$ is independent of $M_c$:
   $$P_{\rm Roche} = 2\pi\sqrt{\frac{R_{\rm Roche}^3}{GM_c}} \approx 2\pi\sqrt{\frac{2 R_{99}^3}{G M_{\rm crit}}} \propto \frac{1}{m_a f_a^2}.$$
   For a $5\,\mu\text{eV}$ QCD axion star, $P_{\rm Roche} = 1.72\times 10^4\,\text{s}$ ($4.8\,\text{hr}$) and $\tau_{\rm ff} = 804\,\text{s}$. Explaining FRB 20210601A's $\sim 12\,\text{s}$ spacing via an eccentric orbit around a $1.4\,M_\odot$ NS ($a_{\rm orb} = 8{,}784\,\text{km}$) requires a star density $\rho_{\rm star} > 1.96\times 10^7\,\text{g cm}^{-3}$, exceeding the QCD axion star core ($23.2\,\text{g cm}^{-3}$) by **$8.5\times 10^5\times$**! Even at the ALP overclosure ceiling ($f_a = 7.9\times 10^{12}\,\text{GeV}$), $P_{\rm Roche} = 360\,\text{s}$ — still $30\times$ too long!

2. **Killer B — The Universal Tidal-Capture Impossibility Theorem**:  
   The self-gravitational escape velocity of a critical axion star is **strictly independent of $m_a$**:
   $$v_{\rm esc} = \sqrt{\frac{2 G M_{\rm crit}}{R_*}} \approx 7.7\,\frac{f_a}{M_{\rm Pl}}\,c = 0.30\,\text{km s}^{-1}\left(\frac{f_a}{1.14\times 10^{12}\,\text{GeV}}\right).$$
   By the Fabian–Pringle–Rees energy bound, tidally capturing a body from a hyperbolic halo orbit ($v_{\rm rel} \approx 220\,\text{km s}^{-1}$) into a bound eccentric orbit requires absorbing $\Delta E_{\rm orb} > \frac{1}{2}M v_{\rm rel}^2$ into bound internal modes, whereas the star unbinds once $\Delta E \gtrsim \frac{1}{2}M v_{\rm esc}^2$. Since $(v_{\rm rel}/v_{\rm esc})^2 = 5.3\times 10^5$, **tidal capture of a Galactic QCD axion star into an eccentric binary is kinematically impossible by half a million times**! Overcoming this requires $f_a \gtrsim 1.3\times 10^{15}\,\text{GeV}$, which for $m_a = 5\,\mu\text{eV}$ overcloses the Universe by $\Omega_{\rm ALP} h^2 \approx 3.3\times 10^3$ (unless initial misalignment is fine-tuned to $\theta_i \lesssim 6\times 10^{-3}$).

3. **Killer C — Scale-Invariant Parametric Lasing Deficit (QCD Axions)**:  
   For parametric decay $a \to \gamma\gamma$, the Floquet growth rate is $\mu_{\rm Fl} = \frac{1}{4}g_{a\gamma\gamma}m_a\phi_0$. At both the critical dilute star ($\phi_0 \sim f_a^2/M_{\rm Pl}$, $R_* \sim M_{\rm Pl}/(m_a f_a)$) and the relativistic bosenova core ($\phi_0 \sim f_a$, $R_{\rm core} \sim \text{few}\times m_a^{-1}$), the lasing optical depth is **scale-invariant**:
   $$\tau_{\rm PR} = \mu_{\rm Fl} R \sim g_{a\gamma\gamma} f_a.$$
   For standard QCD axions ($g_{a\gamma\gamma} f_a = \frac{\alpha}{2\pi}|E/N - 1.92| \sim 10^{-3}$), $\tau_{\rm PR} \approx 2\times 10^{-3}$ is **$500\times$ below** the parametric radio burst threshold $g_{a\gamma\gamma} f_a \gtrsim 0.5\text{–}2$ (Levkov, Panin & Tkachev 2020, PRD 102, 023501).

4. **Killer D — The ADMX + Misalignment + Lasing Triple Squeeze (Photophilic ALPs)**:  
   Attempting to rescue lasing in CHIME's band ($m_a \in [2.5, 6.5]\,\mu\text{eV}$ for $z\approx 0.3$) with a non-QCD photophilic ALP hits a simultaneous three-way vise:
   - Misalignment overclosure ($\Omega_{\rm ALP} h^2 \le 0.12$ for $\theta_i = 1$) $\implies f_a \le (7.4\text{–}9.4)\times 10^{12}\,\text{GeV}$;
   - Parametric lasing threshold ($g_{a\gamma\gamma} f_a \ge 1$) $\implies g_{a\gamma\gamma} \ge (1.1\text{–}1.4)\times 10^{-13}\,\text{GeV}^{-1}$ (passes CAST/HB $< 6.6\times 10^{-11}\,\text{GeV}^{-1}$, **but**);
   - **ADMX Haloscope DFSZ Limits** ($g_{a\gamma\gamma} \lesssim 3\times 10^{-15}\,\text{GeV}^{-1}$ across $2.6\text{–}4.2\,\mu\text{eV}$, right inside CHIME's band!) are **violated by $36\text{–}45\times$** unless the local unclustered axion DM fraction at Earth is suppressed to $f_{\rm local} \lesssim 6\times 10^{-4}$ (which simultaneously invokes extreme minicluster sequestration while *still* failing Killers A, B, F, and spectral hopping!).

5. **Killer E — Magnetosphere Conversion Shredding & Volumetric Rate Deficit**:  
   Bypassing lasing via $a \to \gamma$ conversion in a magnetar magnetosphere ($r_{\rm mag} \sim 100\,\text{km}$) fails twice:
   - The $5\,\mu\text{eV}$ QCD axion star is tidally shredded at $R_{\rm Roche} = 1.1\times 10^6\,\text{km}$ — **$10^4\times$ further out** than the conversion zone;
   - Even ignoring shredding and setting $f_{\rm AS} = 100\%$ of Galactic DM ($\rho_{\rm DM} = 0.4\,\text{GeV cm}^{-3}$) in $M_{\rm crit}$ stars, the gravitationally focused magnetar encounter rate ($N_{\rm mag}=10^3$/gal, $n_{\rm gal}=10^7\,\text{Gpc}^{-3}$) is only **$2.4\times 10^{-3}\,\text{Gpc}^{-3}\text{yr}^{-1}$** — **$10^7\text{–}10^8\times$ below** the observed volumetric FRB rate ($\sim 10^4\text{–}10^5\,\text{Gpc}^{-3}\text{yr}^{-1}$)! (Even counting all $10^9$ dead/old NSs per galaxy gives $2.4\times 10^3\,\text{Gpc}^{-3}\text{yr}^{-1}$ *before* $f_{\rm AS}\ll 1$, sub-critical fine-tuning $f_{\rm fine} \le 0.02$, and dead-NS weak-$B$ conversion efficiency $\ll 10^{-4}$!)

6. **Killer F — Energy Budget & One-Shot Bosenova Mass-Depletion**:  
   From FRB 20210601A's $\text{DM}_{\rm exc} = 384.5\,\text{pc cm}^{-3}$ ($z\approx 0.25\text{–}0.40$, $D_L \approx 1.3\text{–}2.2\,\text{Gpc}$), the 8 distinct catalog bursts already carry **$E_{\rm iso, tot} \approx (2\text{–}8)\times 10^{40}\,\text{erg}$** (peak single burst $0.6\text{–}2.5\times 10^{40}\,\text{erg}$) — and since the storm occurred in a CHIME **sidelobe** ($\ge 21$ true bursts), the true energy is even larger. While $M_{\rm crit} c^2 \sim 4.5\times 10^{43}\,\text{erg}$ for a $5\,\mu\text{eV}$ QCD axion star covers this rest-mass budget, full relativistic 3D bosenova simulations (Levkov et al. 2017) show that a collapse ejects $\Delta M/M_{\rm crit} \approx 0.3\text{–}0.6$ as relativistic axions on the **first** collapse, permanently dropping the remnant to $\mu_{\rm rem} \sim 0.4\text{–}0.7$ — deep in the stable regime where **no 2nd–9th tidal collapses can occur**! (And for lower-$f_a$ ALPs near CAST, $E_{\rm rest} \sim 6\times 10^{41}\,\text{erg}$, demanding an unphysical $\gtrsim 10\%$ total rest-mass-to-GHz-radio conversion efficiency.)

---

## 3. Pillar III — Forensic Audit of FRB 20210601A (`chimefrbcat2.csv`) & The Strongest Mundane Mimic

### 3.1 Forensic Dismantling of FRB 20210601A in CHIME/FRB Catalog 2

Direct analysis of `data/chimefrbcat2.csv` (`chime_cat2_mimic_audit.py`) exposes **four fatal observational contradictions** against a periodic tidal bosenova interpretation of FRB 20210601A:

1. **Multi-Beam / Sidelobe Split-Trigger Artifact (`H` vs `I`)**:  
   `FRB20210601H` (`event_id = 172714732`) and `FRB20210601I` (`172714733`) have **`dt_inf = +4.497 ms`**, **`dt_400 = -8.703 ms`** (inverted arrival order at 400 MHz solely from a fit shift $\Delta\text{DM} = -0.509\,\text{pc cm}^{-3}$), virtually identical widths (`5.921` vs `5.936 ms`), identical peak frequencies (`692.66` vs `693.20 MHz`), and identical band edges (`600.6–798.8` vs `601.5–798.8 MHz`), while the event positions scatter by $\Delta\text{RA} = 4.7^\circ$ (`193.35°` to `198.03°`) — classic CHIME sidelobe ambiguity (independently confirmed by the dedicated CHIME/FRB study finding FRB 20210601A was detected in a sidelobe with $\ge 21$ true bursts and excess Faraday rotation $|\text{RM}_{\rm exc}| \sim 150\text{–}170\,\text{rad m}^{-2}$). Thus the catalog contains **8 distinct bursts**, not 9.
2. **Zero Statistically Significant Periodicity**:  
   The 7 inter-burst wait times of the 8 distinct bursts are **`[31.622, 17.107, 28.353, 6.062, 7.317, 10.822, 5.236] s`** (mean $15.22\,\text{s}$, std $10.88\,\text{s}$, coefficient of variation **$\text{CV} = 0.715$**, vs $0$ for periodic and $1$ for Poisson):
   - Exact Rayleigh $Z_1^2$ periodogram ($P\in[0.5,40]\,\text{s}$, 500-trial MC look-elsewhere correction): 9 triggers $\max Z_1^2 = 12.22$ ($P=1.223\,\text{s}$, **$p_{\rm MC} = 0.322$**); 8 distinct bursts $\max Z_1^2 = 11.35$ ($P=1.224\,\text{s}$, **$p_{\rm MC} = 0.478$**, median Poisson noise $=11.23$).
   - Over $P\in[2.0,35]\,\text{s}$: $\max Z_1^2 = 7.98$ ($P=5.90\,\text{s}$, **$p_{\rm MC} = 0.802$**, *below* median random Poisson noise $9.32$!).
   - Kolmogorov–Smirnov test of the 7 wait times against a pure homogeneous Poisson (Exponential) distribution: **$\text{KS} = 0.291$, $p = 0.503$**; Weibull shape $k = 1.60$ (indistinguishable from $k=1$ for $N=7$).
3. **Lethal Narrowband Peak-Frequency Hopping & "Sad-Trombone" Drift**:  
   Across just 106.5 s, FRB 20210601A's 13 sub-bursts hop non-monotonically between **`418.3 MHz` and `714.9 MHz` (ratio $1.709$, fractional span $52.4\%$)** (`447 -> 608 -> 488 -> 508 -> 715 -> 660 -> 693 -> 512 MHz`), while each individual burst is **narrowband** (median fractional bandwidth $(\nu_{\rm high}-\nu_{\rm low})/\nu_{\rm peak} = 30.3\%$, range $24.9\text{–}40.6\%$) and multi-component bursts show classic downward frequency drift (**"sad trombone"**): `FRB20210601A`: `446.8 -> 418.3 MHz`; `FRB20210601H`: `692.7 -> 668.3 MHz`.
   - **Why this kills axion stars**: Fixed-$m_a$ decay ($a\to\gamma\gamma$) or magnetospheric conversion ($a\to\gamma$) fixes the rest frequency $\nu_0 = m_a/(4\pi)$ or $m_a/(2\pi)$. A $12\,\text{s}$ orbit around a $1.4\,M_\odot$ NS has $v_{\rm orb}/c = 0.0153$ (maximum Doppler shift $\Delta\nu/\nu \le 3.1\%$, **$17\times$ too small** to explain the $52.4\%$ jumps!). Relativistic bosenova ejecta ($v\sim 0.5c$) would smear *every* burst into a broad continuum, never discrete narrowband ($\sim 30\%$) spectral islands jumping randomly up and down every 5–15 s.
4. **Catalog-Wide Context (`chimefrbcat2.csv`)**:  
   Across all 83 repeaters (981 bursts) in CHIME Cat 2, we find **56 single-transit burst storms ($\ge 3$ bursts within $600\,\text{s}$)**. Notably, textbook active magnetar-like repeater **`FRB20220912A`** (373 bursts in Cat 2) exhibits single-transit storms of **5–11 bursts in 114–704 s** with median waits `14–58 s` and **identical peak-frequency hopping (`445–751 MHz`, ratio `1.36–1.69`)**! Even the narrowest-spread repeaters in Cat 2 (`FRB20190929E`, `FRB20201221B`) still show $11\text{–}13\%$ frequency spread (CHIME band-edge clipping), never a $<1\%$ monochromatic line.

### 3.2 The Strongest Mundane Mimic: Magnetar Crust-Quake / Alfvén-Wave Episodic Burst Forest

The **single genuinely unusual feature** of FRB 20210601A in CHIME Cat 2 is that it is the **only repeater among 83** whose entire $\ge 3$-burst catalog activity occurred inside a single 106.5 s window out of $\sim 180\text{–}320\,\text{hr}$ of cumulative exposure (burst rate during storm $\sim 300\text{–}700\,\text{hr}^{-1}$ vs quiescent upper limit $< 0.01\,\text{hr}^{-1}$, an on/off contrast $> 3\times 10^4$).

**Why a standard magnetar crust-quake / Alfvén-wave flare storm reproduces EVERY observable of FRB 20210601A without any new physics**:
- **Episodic 1–3 Minute Burst Forests After Years of Dormancy**: Galactic magnetars (**SGR 1900+14** in 2006, **SGR 1806–20**, **1E 1547.0–5408** in 2009, **SGR 1935+2154** in April 2020 & October 2022) routinely sit dormant for years and then unleash intense **1–5 minute "burst forests"** of 10–100 short flares separated by $1\text{–}30\,\text{s}$ (Poisson/clustered wait times, $\text{CV} \sim 0.7\text{–}1.5$) when internal crustal shear stress reaches the yielding/thermoplastic-wave threshold, launching cascading Alfvén wave packets along twisted magnetospheric flux tubes (Beloborodov 2020; Yuan et al. 2020; Lu, Kumar & Zhang 2020).
- **CHIME Transit Duty-Cycle Selection Effect**: At $\delta = +65.9^\circ$, CHIME observes a source for $\sim 15\text{–}25\,\text{min/day}$ (duty cycle $\sim 1.5\%$ in main lobe, $\sim 5\%$ including sidelobes). If an extragalactic magnetar fires a $2\text{–}5\,\text{min}$ storm once every $\sim 1\text{–}3\,\text{yr}$ (typical SGR active-outburst recurrence!), across $\sim 10^4$ monitored extragalactic magnetars CHIME will inevitably catch $\sim 1\text{–}5$ sources **solely during a single 2-minute sidelobe/main-lobe storm** while seeing zero bursts during the other 200–300 hours of quiescent transits!
- **Exact Match to Micro-Physics**: Millisecond widths ($0.4\text{–}6.6\,\text{ms}$), energies ($10^{39}\text{–}10^{40}\,\text{erg}$, directly bridging SGR 1935+2154's $10^{35}\,\text{erg}$ Galactic FRB and active cosmological repeaters), narrowband $\Delta\nu/\nu \sim 30\%$ emission hopping randomly across $418\text{–}715\,\text{MHz}$ (different Alfvén-wave charge-starvation radii/Lorentz factors along distinct twisted field lines), downward sad-trombone drift (radius-to-frequency mapping / decelerating blast-wave / magnetospheric plasma drift), and magnetized host $|\text{RM}_{\rm exc}| \sim 150\text{–}170\,\text{rad m}^{-2}$ are **all quantitative predictions of magnetar models**.

---

## 4. Complete Counterexample, Mimic & Survival Matrix

| Attack / Mimic | Assumptions Satisfied | Conclusion Refuted | What Remains Alive (If Anything) | Exact Modified Observable / Regime That Survives |
| :--- | :--- | :--- | :--- | :--- |
| **1. Static Harmonic Tidal Theorem** (2D/3D Variational + 3D GPP PDE) | Exact 3D GPP with attractive quartic $\lambda>0$ + vacuum tidal field $\nabla^2\Phi_{\rm tid}=0$ (prolate, oblate, or co-rotating Roche). | Static/adiabatic tidal fields NEVER lower $M_{\rm crit}$ or induce collapse; they dilute $\rho_0$, raise $M_{\rm crit}$ by $+5.47\tilde{\Omega}^4$, and disrupt at the Roche saddle. | (a) **Dynamical resonant slingshot** at $\mu\ge 0.980$, $A\in[1.0,2.2]\tilde{\Omega}_R^2$, $\omega_d\approx(0.5\text{–}1)\omega_0$; (b) **Interior compressive potential** ($\nabla^2\Phi_{\rm ext}=4\pi G\rho_{\rm ext}>0$). | Full 3D GPU GPP simulation proving whether the $\mu\in[0.98,1.00)$ slingshot island survives 3D outer-halo tidal stripping (negative feedback check!), OR sub-critical collapse inside a dense stellar/DM-spike interior ($\rho_{\rm ext}\gtrsim(1-\mu^2)^{3/2}\rho_{\rm star}$). |
| **2. Impulsive Flyby Kill** (1,089 ODEs) | Fast hyperbolic tidal kick ($\tau_{\rm flyby} \ll \omega_0^{-1}$). | Single hyperbolic encounter disrupts rather than collapses across $\mu\in[0.80,0.995]$ (0/1,089 clean collapses). | Measure-zero chaotic separatrix sliver ($\Delta\eta/\eta < 0.5\%$) right at disruption boundary. | Astrophysically negligible cross-section; NOT viable as a population channel. |
| **3. Tidal-Capture & Roche-Period Kill** | Halo dark-matter axion stars ($v_{\rm rel}=220\,\text{km/s}$) encountering NS/BH; $m_a\sim\mu\text{eV}$. | Refutes formation of eccentric NS–axion-star binaries via tidal capture ($(v_{\rm rel}/v_{\rm esc})^2=5\times 10^5$) AND refutes $P_{\rm orb}\sim 12\,\text{s}$ ($P_{\rm Roche}=1.7\times 10^4\,\text{s}$). | *In-situ* / primordial already-bound dark-sector binaries OR dark-halo self-interactions (no galactic halo capture), with $P_{\rm orb} \ge P_{\rm Roche} \sim \text{hours}$. | Search for **hour-to-day** (not 10 s!) strictly periodic transient radio lines, OR non-astrophysical **cold-atom BEC** laboratory realization of tidal-slingshot bosenova. |
| **4. QCD Lasing + ADMX Triple Squeeze** | Standard QCD axions or DM ALPs at $m_a=2.5\text{–}6.5\,\mu\text{eV}$ with $g_{a\gamma\gamma}$ constrained by CAST/HB & ADMX. | Refutes QCD axion parametric radio lasing ($\tau_{\rm PR}\approx 2\times 10^{-3}\ll 1$) and squeezes photophilic DM ALPs by $36\text{–}45\times$ against ADMX + overclosure. | Non-DM / minicluster-sequestered ($f_{\rm local} \lesssim 6\times 10^{-4}$) photophilic ALP with $g_{a\gamma\gamma} f_a \gtrsim 1$, OR **non-EM** (gravitational-wave / dark-radiation) bosenova signatures. | Target axion mass windows **outside** ADMX ($m_a > 40\,\mu\text{eV}$, i.e., $>5\,\text{GHz}$ mm-wave/sub-mm, or $<0.5\,\mu\text{eV}$ low-freq LOFAR/SKA-Low), or sterile/dark-sector signals. |
| **5. One-Shot Bosenova Mass-Depletion** | Full nonlinear GPP/relativistic bosenova dynamics ($\Delta M/M_{\rm crit}\sim 0.3\text{–}0.6$). | Refutes repeated identical orbital bosenova collapses on orbits #2–#9 after collapse #1 drops $\mu_{\rm rem}\sim 0.4\text{–}0.7$. | **Single-collapse multi-bounce train** (2–5 rapid bounces on $\tau_{\rm dyn}$ with monotonically decaying amplitude/evolving spacing), OR sub-collapse non-destructive breathing. | Test for **strictly monotonic amplitude/fluence decay and period chirp** across a 2–5 burst train (NOT stationary/erratic bursts like FRB 20210601A!). |
| **6. Magnetar Crust-Quake / Alfvén Storm Mimic** | Standard magnetar crust yielding + CHIME Cat 2 FRB 20210601A data. | Explains 100% of FRB 20210601A (8 bursts + H/I split trigger, Poisson waits KS $p=0.50$, zero periodicity $p_{\rm MC}=0.48\text{–}0.80$, $418\text{–}715\,\text{MHz}$ narrowband hopping, sad-trombone drift, $|\text{RM}_{\rm exc}|\sim 160$, 1-episode transit selection). | **NOTHING** in FRB 20210601A requires new physics. | **What a Magnetar CANNOT Fake** (see Section 5 below). |

---

## 5. Exact Observables Impossible for a Magnetar to Fake (Survival Prescription)

If any bosonic/axion-star bosenova phenomenon is ever to be distinguished cleanly from magnetar flaring in CHIME/FRB or future radio surveys, it **MUST** exhibit at least **three** of the following magnetar-impossible signatures (FRB 20210601A fails **every single one**):

1. **Universal Rest-Frame Monochromatic Line Across Redshifts**: Individual bursts with ultra-narrow fractional bandwidth $\Delta\nu/\nu \lesssim 10^{-3}\text{–}10^{-2}$ (NOT $30\%$!) whose peak frequency stays **strictly invariant** across bursts from the same source (zero random hopping, zero sad-trombone downward drift) **AND** scales strictly as $\nu_{\rm obs} = \nu_0/(1+z)$ across **multiple localized host galaxies at different redshifts $z$** (testing a universal particle mass $m_a$, which a magnetar plasma cannot replicate across unrelated hosts).
2. **Deterministic Mass-Depletion / Chirped Timing Law (Non-Poisson, $\text{CV} \ll 1$)**: Either a strictly phase-coherent orbital train ($p_{\rm look-elsewhere} < 10^{-5}$ with $\text{CV} < 0.05$) **with orbital period $P_{\rm orb} \ge P_{\rm Roche}$**, OR a single-bosenova multi-bounce train exhibiting a **reproducible monotonic fluence decay and spacing evolution** governed by $\Delta M/M_{\rm crit}$ (never erratic Poisson intervals with peak fluence occurring on burst #7 as in FRB 20210601H!).
3. **Quiet/Non-Star-Forming Dark-Halo Localization & Zero Magnetized-Nebula RM**: Localization to an old elliptical galaxy halo, dwarf spheroidal, or globular cluster **far from star formation**, with near-zero host Faraday rotation ($|\text{RM}_{\rm host}| \lesssim 5\,\text{rad m}^{-2}$, contrary to FRB 20210601A's $|\text{RM}_{\rm exc}| \sim 160\,\text{rad m}^{-2}$) and zero persistent X-ray/magnetar counterpart down to deep limits.
4. **Distinct Polarization Symmetry of $a\to\gamma\gamma$**: Equal-intensity dual-chirality (unpolarized or symmetric circular polarization from stimulated $a\to\gamma\gamma$ helicity conservation) rather than the high linear polarization + swinging polarization angle (PA) of magnetized synchrotron/curvature magnetar emission.

---

## 6. Universal Research Ruler Log (Wave 1)

- **Prediction (Pre-Test)**: A harmonic tidal potential $\Phi_{\rm tid} = \frac{1}{2}\Omega^2(x^2+y^2-2z^2)$ might compress transversely along $(x,y)$ and trigger sub-critical bosenova collapse, or drive periodic FRB burst trains like FRB 20210601A.
- **Evidence (Verified Facts)**:
  1. Analytical Hellmann–Feynman + volume-preserving reduction + 2D/3D triaxial roots + exact 3D spectral GPP PDE prove static/adiabatic harmonic tides **always dilute** and **raise** $M_{\rm crit}$ by $+5.47\,\tilde{\Omega}^4$, disrupting at the Roche saddle.
  2. Time-dependent 2D variational ODEs reveal a narrow **nonlinear tidal-slingshot rebound** island strictly confined to $\mu \ge 0.980$, $A\in[1.0,2.2]\tilde{\Omega}_R^2$, $\omega_d\approx(0.5\text{–}1.0)\omega_0$ (plus the interior compressive loophole $\nabla^2\Phi_{\rm ext}>0$).
  3. Exact astrophysical scalings establish six independent killers ($P_{\rm Roche}$ by $1400\times$, tidal capture by $5\times 10^5\times$, QCD lasing by $500\times$, ADMX triple squeeze by $40\times$, magnetar encounter rate by $10^7\text{–}10^8\times$, bosenova mass depletion).
  4. Forensic audit of `chimefrbcat2.csv` shows FRB 20210601A has an H/I split trigger (8 bursts), zero periodicity ($p_{\rm MC}=0.48\text{–}0.80$, KS vs Poisson $p=0.50$), $418\text{–}715\,\text{MHz}$ narrowband hopping + sad-trombone drift, sidelobe detection, and $|\text{RM}_{\rm exc}|\sim 160$ — completely mimicked by a standard magnetar crust-quake burst storm.
- **Judgment Update**: The naive "static tidal bosenova" and "axion star explains FRB 20210601A" hypotheses are **REFUTED**. The **only** scientifically honest physics questions left alive in Track B are:
  1. *(Theoretical/Numerical Core)* Does the **$\mu\ge 0.980$ resonant tidal-slingshot collapse** (or **interior compressive transit collapse**) survive in full **3D GPU GPP PDE simulations** once outer-halo tidal stripping is resolved, OR does 3D tidal mass-loss kill even that narrow window (establishing a **No-Go Theorem for Tidal Bosenovas in Vacuum Gravitational Fields** — itself a sharp, publishable PRD/PRL result!)?
  2. *(Observational Pivot)* Rather than trying to force FRB 20210601A into an axion-star box, any CHIME Cat 2 search must screen for **magnetar-impossible narrowband fixed-frequency non-drifting bursts** or honest null limits.
- **Next Decisive Action (for Wave 2 Confrontation)**: Confront Seat B2's frozen draft directly against (i) the $+5.47\,\tilde{\Omega}^4$ static anti-collapse sign theorem, (ii) whether any claimed 3D GPU tidal collapse actually used a non-harmonic/truncated potential, excessive $\mu \ge 0.98$, or artificial box-reflection compression, and (iii) whether any CHIME Cat 2 periodicity/FRB 20210601A claim survives H/I deduplication, look-elsewhere correction, and the $418\text{–}715\,\text{MHz}$ spectral-hopping killer.

---
*Verified facts vs. hypotheses separation*: All numerical tables, PDE densities, ODE trajectories, CHIME Cat 2 statistics, and physical scaling numbers above were directly computed and verified in `seat-4/*.py` and saved to `seat-4/*.json`. Published context on FRB 20210601A's sidelobe status, $\ge 21$ true bursts, and $|\text{RM}_{\rm exc}|\sim 150\text{–}170\,\text{rad m}^{-2}$ and Levkov et al. (2017, 2020) lasing/ejection thresholds is cited from public literature; 3D time-dependent PDE stripping of the $\mu\ge 0.980$ slingshot island remains an explicit unverified hypothesis reserved for Wave 2 GPU confrontation.
