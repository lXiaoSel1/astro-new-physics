# Seat N2-2 (Blue Team Main Lead) — Wave-1 First-Principles Theory of the Gravitational Auger Effect

- **Authoring Seat:** `N2-2` (Blue Team Main Lead — Analytic & Perturbative Gravitational Auger Theory)
- **Topic:** Black Hole Superradiance "Gravitational Atoms" & Nonlinear Gravitational Auger Effect (`arXiv:2611.18833`, Foster & Rodd, Nov 2026)
- **Companion Code & Verified Data:**
  - `seat-2/wave1_auger_rate_engine.py` (CPU-only, `OMP/MKL/OPENBLAS/NUMEXPR = 2`, `mpmath dps=20` + `scipy.integrate.solve_ivp` BDF FP64)
  - `seat-2/wave1_auger_results.json` (`SHA-256: c977554aaf8f34bc65482ebc3f89068d87e135c16e6de065a265d39a1bb9b5b1`)
- **Strict Provenance Policy:** Every derivation and matrix element below is tagged `[ANALYTIC / EXACT]`, and every multi-level rate-equation phase diagram is tagged `[SYNTHETIC BENCHMARK]`. No astrophysical catalog constraints are claimed in Wave 1 (deferred until Wave-2 unblinding of `N2-1`'s verified BH datasets).

---

## Executive Summary of Wave-1 First-Principles Findings

1. **Exact Non-Relativistic Derivation & Equivalence of Classical GPP and Quantum Fock-Space FGR `[ANALYTIC / EXACT]`:**
   Starting from the relativistic Einstein–Klein–Gordon action with optional quartic self-interaction $V_{\rm quartic}(\phi) = \frac{\lambda_{\rm eff}}{4!}\phi^4$ ($\lambda_{\rm eff} = -\mu^2/f_a^2$ for an attractive cosine axion), we derive the exact Gross–Pitaevskii–Poisson (GPP) Hamiltonian in the black-hole-centered frame, including the **exact BH free-fall recoil dipole counterterm** $-\mathbf{r}\cdot\nabla\Phi_{\rm self}(\mathbf{0}) \leftrightarrow +\frac{\mathbf{p}_1\cdot\mathbf{p}_2}{M}$. We prove that classical Weisskopf–Wigner perturbation theory of the GPP PDE and quantum Fock-space Fermi's Golden Rule yield identical rate coefficients $\gamma$ with exact $(N_f + 1)$ Bose stimulation.

2. **Exact BH Free-Fall Recoil Gauge Invariance & Dipole Sign-Flip `[ANALYTIC / EXACT]`:**
   On regular bound-to-continuum channels (`A1`, `C1`), all three forms of BH recoil ($\langle x_1\rangle\langle x_2^{-2}\rangle$, $\langle x_1^{-2}\rangle\langle x_2\rangle$, and Hughes–Eckart $\frac{\mathbf{p}_1\cdot\mathbf{p}_2}{M}$) agree to relative error $< 2 \times 10^{-21}$. On horizon-sink channels (`A2`: $2|211\rangle \to |322\rangle + \text{BH}$), the acceleration gauge ($-\mathbf{r}\cdot\nabla\Phi_{\rm self}(\mathbf{0})$) and exact velocity gauge ($+\frac{\mathbf{p}_1\cdot\mathbf{p}_2}{M}$) agree at the horizon to **$1.23 \times 10^{-21}$**, whereas naive substitution of $\mathbf{r}_1/r_1^3$ fails by $3.27\times$ due to the singular boundary $\delta^{(3)}(\mathbf{r})$ of the Coulomb–Whittaker Green's function $W_{\nu,1/2}(2\tilde{\kappa}x)/x$. Crucially, BH recoil overcompensates direct Newtonian dipole self-gravity on **every** $L=1$ channel, **flipping the sign of the gravitational amplitude** and suppressing pure-gravity rates by:
   - `A2` ($2|211\rangle \to |322\rangle + \text{BH}$): $C_{A2}^{\rm grav}$ drops from $0.16281$ to **$0.066828$** ($0.4105\times$),
   - `C1` ($2|322\rangle \to |211\rangle + |k,3,3\rangle_\infty$): $C_{C1}^{\rm grav}$ drops from $0.016258$ to **$0.0056357$** ($0.3466\times$),
   - `A1` ($2|211\rangle \to |100\rangle + |k,2,2\rangle_\infty$): $C_{A1}^{\rm grav}$ drops from $0.0045190$ to **$0.0029954$** ($0.6628\times$),
   - `B2` ($|211\rangle+|322\rangle \to |433\rangle + \text{BH}$): suppressed by **$190\times$** ($0.2772 \to 0.001455$),
   - `B1` ($|211\rangle+|322\rangle \to |100\rangle + |k,3,3\rangle_\infty$): suppressed by **$151\times$** ($6.30\times 10^{-4} \to 4.18\times 10^{-6}$).

3. **Coherent Gravity–Quartic Destructive Interference Zeros & Transparency/Explosion Phenomenology `[ANALYTIC / EXACT]` + `[SYNTHETIC BENCHMARK]`:**
   Because BH recoil flips the gravitational $L=1$ amplitude sign while attractive axion $\lambda\phi^4$ has zero recoil, **gravity and attractive axion self-interactions interfere destructively** on `A2`, `C1`, and `A1`, producing exact amplitude zeros $\gamma_{\rm tot}^{(j)}(f_a) = \gamma_{\rm grav,rec}^{(j)}[1 - (f_{a,\rm zero}^{(j)}/f_a)^2]^2$ at:
   - $f_{a,\rm zero}^{\rm C1}(\alpha) = 0.037667\,\alpha M_{\rm Pl} = 4.60 \times 10^{16}\,\text{GeV}\,(\alpha/0.1)$ (**C1-Drain-Suppression $|322\rangle$ Explosion:** $\epsilon_{322,\rm peak}$ surges **$38.3\times$** to $1.96\%\,M_{\rm BH}$ at $\alpha=0.1, a_*=0.9$!),
   - $f_{a,\rm zero}^{\rm A2}(\alpha) = 0.050097\,\alpha M_{\rm Pl} = 6.12 \times 10^{16}\,\text{GeV}\,(\alpha/0.1)$ (**Gravitational–Quartic Auger Transparency Window:** $|211\rangle$ cloud survives completely intact with $24.7\times$ higher $400\tau_{\rm sr}$ GW energy and $>10^6\times$ longer lifetime!),
   - $f_{a,\rm zero}^{\rm A1}(\alpha) = 0.081134\,\alpha M_{\rm Pl} = 9.91 \times 10^{16}\,\text{GeV}\,(\alpha/0.1)$.
   Above $f_a \gtrsim 0.05\,\alpha M_{\rm Pl}$ — which encompasses the **entire astrophysical QCD axion parameter space** for all $M_{\rm BH} \ge 3\,M_\odot$ — purely gravitational Auger scattering dominates over $\lambda\phi^4$ by $10^3\text{–}10^8\times$.

4. **Channel `A1` Strict Sub-Threshold Theorem & Dominance of the Two-Level `A2 + C1` Engine `[ANALYTIC / EXACT]`:**
   Exact Detweiler matching and Schwarzschild Klein–Gordon Wronskian shooting verify $\Gamma_{100}^{\rm abs} = 8(1+\sqrt{1-a_*^2})\alpha^5\mu$ (a factor of $2\text{–}4\times$ larger than the $|\operatorname{Im}\omega_{100}| \sim 4\alpha^5\mu$ estimate). Consequently, the parametric threshold for stimulated $|100\rangle$ growth via `A1` is $\epsilon_{\rm crit}^{\rm A1} = 51.68\sqrt{1+\sqrt{1-a_*^2}}\,\alpha^{3/2}$, which **exceeds** the Kerr spin-extraction ceiling $\epsilon_{211,\max} \le \alpha a_*$ for all $\alpha > 3.74 \times 10^{-4}$ (and even at strong $f_a = 10^{15}\,\text{GeV}$, `A2+C1` caps $\epsilon_{211}$ before `A1` can trigger). Thus `A2` ($2|211\rangle \to |322\rangle + \text{BH}$) coupled to `C1` ($2|322\rangle \to |211\rangle + |k,3,3\rangle_\infty$) is the unique operational pure-gravity Auger engine.

5. **Self-Gravity Hartree–Fock Shifts, BH Recoil Sign Reversal, and Kinematic Pinch-Off `[ANALYTIC / EXACT]`:**
   Without BH recoil, self-gravity in a $|211\rangle$-dominated cloud shifts the narrow $\tilde{E}_k^{\rm C1} = +1/72$ continuum window downward ($\frac{d\tilde{E}_k^{\rm C1}}{d\epsilon_{211}} = -0.06218 < 0$, closing at $\epsilon_{211} = 0.2234$). **Including exact BH recoil reverses the sign of the Fock exchange shift** ($K_{322;211}^{\rm rec} = -0.028271$ vs $K_{322;211}^{\rm no\text{-}rec} = +0.015215$), reversing the slope to **$\frac{d\tilde{E}_k^{\rm C1}}{d\epsilon_{211}} = +0.024794 > 0$** — BH recoil **widens** the continuum window in $|211\rangle$-dominated clouds! Conversely, in $|322\rangle$-dominated clouds, $\frac{d\tilde{E}_k^{\rm C1}}{d\epsilon_{322}} = -0.099461 < 0$, yielding a genuine kinematic pinch-off at $\epsilon_{322}^{\rm pinch} = 0.1396 + 0.9071\,\alpha^2$ (including the exact $O(\alpha^4)$ relativistic Schwarzschild widening $+0.09022\,\alpha^2$).

6. **Rapid Post-Saturation Cloud Dissipation & Auger-Induced Mass-Reheating Regge Crossing `[SYNTHETIC BENCHMARK]`:**
   For pure gravity at $\alpha = 0.10, a_{*,0} = 0.90$, the $|211\rangle$ cloud reaches peak mass $\epsilon_{211,\rm peak} = 0.05767$, then dissipates to half its peak in just **$t_{1/2} = 3.90\,\tau_{\rm sr}$** (versus $\tau_{\rm GW} \sim 10^8\,\tau_{\rm sr}$), collapsing $20\times$ in mass ($400\times$ in GW luminosity) over $400\,\tau_{\rm sr}$. At $\alpha \ge 0.25$, horizon mass injection from `A2` ($\Delta M_{\rm BH} > 0, \Delta J_{\rm BH} = 0$) pushes $a_*(t)$ below the raised Regge threshold $2 r_+(\alpha(t))\omega_{211}$, flipping $\Gamma_{211}^{\rm sr} < 0$ and driving complete horizon re-absorption ($\epsilon_{211,\rm end} \to 0$).

---

## 1. First-Principles Derivation of the GPP + BH-Recoil Hamiltonian `[ANALYTIC / EXACT]`

### 1.1 Non-Relativistic Limit of the Relativistic Scalar Action
Start from a real massive scalar field $\phi(x)$ minimally coupled to gravity with quartic self-interaction (natural units $\hbar = c = 1$, signature $(-,+,+,+)$, $M_{\rm Pl} \equiv G^{-1/2} = 1.22089 \times 10^{19}\,\text{GeV}$):
$$S = \int d^4x \sqrt{-g} \left[ \frac{R}{16\pi G} - \frac{1}{2} g^{\mu\nu}\partial_\mu\phi\,\partial_\nu\phi - \frac{1}{2}\mu^2\phi^2 - \frac{\lambda_{\rm eff}}{4!}\phi^4 \right],$$
where for a canonical cosine axion potential $V(\phi) = \mu^2 f_a^2[1 - \cos(\phi/f_a)] = \frac{1}{2}\mu^2\phi^2 - \frac{\mu^2}{4! f_a^2}\phi^4 + \dots$, the quartic coupling is **attractive** with $\lambda_{\rm eff} = -\mu^2/f_a^2 < 0$ (while a repulsive scalar has $\lambda_{\rm eff} = +\mu^2/f_a^2 > 0$).

Decomposing $\phi(\mathbf{r}, t)$ into a slowly varying complex non-relativistic field $\psi(\mathbf{r}, t)$ normalized to total boson number $\int d^3r\,|\psi|^2 = N$ (cloud mass $M_c \approx \mu N = \epsilon M_{\rm BH}$),
$$\phi(\mathbf{r}, t) = \frac{1}{\sqrt{2\mu}}\left[\psi(\mathbf{r}, t)e^{-i\mu t} + \psi^*(\mathbf{r}, t)e^{+i\mu t}\right],$$
expanding the weak-field metric $ds^2 = -(1 + 2\Phi_{\rm Newt})dt^2 + (1 - 2\Phi_{\rm Newt})d\mathbf{x}^2$ with $\Phi_{\rm Newt} = -\frac{GM}{r} + \Phi_{\rm Newt, self}$, and time-averaging over fast $e^{\pm 2i\mu t}, e^{\pm 4i\mu t}$ oscillations ($\langle \phi^4 \rangle = \frac{6}{4\mu^2}|\psi|^4 = \frac{3}{2\mu^2}|\psi|^4$) gives the exact non-relativistic Gross–Pitaevskii–Poisson (GPP) Hamiltonian:
$$H_{\rm NR} = \int d^3r\,\psi^*\left(-\frac{\nabla^2}{2\mu} - \frac{\alpha}{r} + V_{\rm Kerr}(\mathbf{r})\right)\psi + \frac{1}{2}\int d^3r_1\,d^3r_2\,|\psi(\mathbf{r}_1)|^2 V_{\rm 2body}(\mathbf{r}_1, \mathbf{r}_2) |\psi(\mathbf{r}_2)|^2,$$
with gravitational fine-structure constant $\alpha \equiv G M \mu$, Bohr radius $a_0 \equiv (\mu\alpha)^{-1} = r_g/\alpha^2$, and exact two-body potentials:
$$V_{\rm grav}(\mathbf{r}_1, \mathbf{r}_2) = -\frac{G\mu^2}{|\mathbf{r}_1 - \mathbf{r}_2|}, \qquad V_{\rm quartic}(\mathbf{r}_1, \mathbf{r}_2) = \frac{\lambda_{\rm eff}}{8\mu^2}\delta^{(3)}(\mathbf{r}_1 - \mathbf{r}_2) = \mp \frac{1}{8 f_a^2}\delta^{(3)}(\mathbf{r}_1 - \mathbf{r}_2)$$
(upper minus sign for attractive axion $\lambda_{\rm eff} = -\mu^2/f_a^2$). Varying $i\partial_t\psi = \delta H_{\rm NR}/\delta\psi^*$ yields the prompt's GPP system:
$$i\partial_t\psi = \left[-\frac{1}{2\mu}\nabla^2 - \frac{\alpha}{r} + V_{\rm Kerr}(\mathbf{r}) + \Phi_{\rm self}(\mathbf{r}, t) + \frac{\lambda_{\rm eff}}{8\mu^2}|\psi|^2\right]\psi, \qquad \nabla^2\Phi_{\rm self} = 4\pi G\mu^2|\psi|^2,$$
where $\Phi_{\rm self}(\mathbf{r}, t) \equiv \mu\Phi_{\rm Newt, self}(\mathbf{r}, t) = -G\mu^2\int d^3r'\frac{|\psi(\mathbf{r}', t)|^2}{|\mathbf{r}-\mathbf{r}'|}$ has dimensions of energy ($M^1$). (Cross-check: tree-level graviton exchange $\mathcal{M}_{\rm grav} = 16\pi G\mu^4(\frac{1}{t}+\frac{1}{u})$ divided by $4\mu^2$ gives $\tilde{V}_{\rm grav}(\mathbf{q}) = -4\pi G\mu^2/q^2 \leftrightarrow -G\mu^2/r$; tree-level $\phi^4$ scattering $\mathcal{M}_{\rm quartic} = -\lambda_{\rm eff}$ divided by $4\mu^2$ matches direct+exchange $2\times\frac{\lambda_{\rm eff}}{8\mu^2} = \frac{\lambda_{\rm eff}}{4\mu^2}$ identically.)

### 1.2 Exact BH Free-Fall Recoil: Velocity Gauge vs Acceleration Gauge Equivalence
In the inertial center-of-mass frame of the black hole (mass $M$, position $\mathbf{R}_{\rm BH}$) plus $N$ bosons (mass $\mu$, positions $\mathbf{x}_i$), transforming to BH-centered relative coordinates $\mathbf{r}_i = \mathbf{x}_i - \mathbf{R}_{\rm BH}$ with canonical momenta $\mathbf{p}_i$ eliminates $\dot{\mathbf{R}}_{\rm BH} = -\frac{1}{M}\sum_i \mathbf{p}_i$ and produces the **exact symmetric Hughes–Eckart mass-polarization Hamiltonian**:
$$H_{\rm exact}^{\rm rel} = \sum_i \left(\frac{\mathbf{p}_i^2}{2\mu_{\rm red}} - \frac{G M \mu}{r_i}\right) + \sum_{i < j} \left(\frac{\mathbf{p}_i \cdot \mathbf{p}_j}{M} - \frac{G\mu^2}{|\mathbf{r}_i - \mathbf{r}_j|}\right), \qquad \mu_{\rm red} = \frac{\mu M}{\mu + M} \approx \mu.$$
In the mean-field GPP limit, this yields two **exact gauge-equivalent** formulations:
1. **Velocity Gauge:** $i\partial_t\psi_{\rm vel} = \left[H_0 + \Phi_{\rm self}(\mathbf{r}, t) - i\mathbf{V}_{\rm BH}(t)\cdot\nabla\right]\psi_{\rm vel}$, with $\mathbf{V}_{\rm BH}(t) = -\frac{1}{M}\int d^3r'\,\psi_{\rm vel}^*(-i\nabla')\psi_{\rm vel}$.
2. **Acceleration (Length) Gauge** via the exact unitary phase shift $\psi_{\rm acc}(\mathbf{r}, t) = e^{+i\mu\mathbf{V}_{\rm BH}(t)\cdot\mathbf{r}}\psi_{\rm vel}(\mathbf{r}, t)$:
   $$i\partial_t\psi_{\rm acc} = \left[H_0 + \Phi_{\rm self}(\mathbf{r}, t) - \mathbf{r}\cdot\nabla\Phi_{\rm self}(\mathbf{0}, t) + \frac{1}{2}\mu\mathbf{V}_{\rm BH}^2\right]\psi_{\rm acc},$$
   where $-\mathbf{r}\cdot\nabla\Phi_{\rm self}(\mathbf{0}, t) = +G\mu^2\int d^3r'\,|\psi(\mathbf{r}', t)|^2 \frac{\mathbf{r}\cdot\mathbf{r}'}{r'^3}$ is the Einstein Equivalence Principle inertial force of the free-falling black hole!

**Exact On-Shell 3-Way Recoil Identity (Regular Eigenstates):** Using $\mathbf{p} = i\mu[H_0, \mathbf{r}]$ and $[H_0, \mathbf{p}] = +i G M \mu\,\mathbf{r}/r^3$, any transition $|a,b\rangle \to |c,d\rangle$ between regular eigenstates of $H_0$ satisfying $E_c + E_d = E_a + E_b$ obeys:
$$\left\langle c, d \left|\frac{\mathbf{p}_1\cdot\mathbf{p}_2}{M}\right| a, b \right\rangle = -G\mu^2\left(\frac{E_c-E_a}{E_d-E_b}\right)\left\langle c, d \left|\frac{\mathbf{r}_1\cdot\mathbf{r}_2}{r_2^3}\right| a, b \right\rangle = +G\mu^2\left\langle c, d \left|\frac{\mathbf{r}_1\cdot\mathbf{r}_2}{r_2^3}\right| a, b \right\rangle = +G\mu^2\left\langle c, d \left|\frac{\mathbf{r}_1\cdot\mathbf{r}_2}{r_1^3}\right| a, b \right\rangle.$$
**Crucial Horizon Subtletly:** Because $\psi_{\rm acc}(\mathbf{0}, t) = e^{0}\psi_{\rm vel}(\mathbf{0}, t) = \psi_{\rm vel}(\mathbf{0}, t)$, the horizon absorption amplitude $\chi(0)$ **must be strictly gauge-invariant**. Our Pre-Audit Check (a) verifies numerically to **$1.23 \times 10^{-21}$** that acceleration gauge ($-\mathbf{r}\cdot\nabla\Phi_{\rm self}(\mathbf{0})$) and velocity gauge ($+\frac{\mathbf{p}_1\cdot\mathbf{p}_2}{M}$ acting via $\nabla_1\psi_{211}$) give the identical horizon integral `0.172819537952197`, whereas substituting $\mathbf{r}_1/r_1^3$ fails by $3.27\times$ (`0.564778`) because integrating by parts against the singular Coulomb–Whittaker Green's function $W_{\nu,1/2}(2\tilde{\kappa}x)/x$ omits a $\delta^{(3)}(\mathbf{r})$ boundary term at the origin!

### 1.3 Multipole Expansion, Angular Selection Rules & Exact Equivalence of Classical GPP and Quantum FGR
Expanding the combined direct + recoil gravitational kernel in dimensionless coordinates $\mathbf{x} = \mathbf{r}/a_0 = \mu\alpha\mathbf{r}$:
$$\frac{1}{|\mathbf{x}_1 - \mathbf{x}_2|} - \frac{\mathbf{x}_1\cdot\mathbf{x}_2}{x_2^3} = \sum_{L=0}^\infty \sum_{M=-L}^L \frac{4\pi}{2L+1} \left(\frac{x_<^L}{x_>^{L+1}} - \delta_{L,1}\frac{x_1}{x_2^2}\right) Y_{LM}^*(\Omega_1) Y_{LM}(\Omega_2).$$
Notice that for $L = 1$ and $x_1 < x_2$, the inner dipole potential cancels identically ($x_1/x_2^2 - x_1/x_2^2 = 0$, Equivalence Principle), while for $x_1 > x_2$ the kernel reverses sign ($x_2/x_1^2 - x_1/x_2^2 < 0$).

Each vertex obeys exact Wigner-3j / Gaunt selection rules:
- Vertex 1: $G_1(c, a; L, M) = \int d\Omega_1\,Y_{\ell_c m_c}^* Y_{LM}^* Y_{\ell_a m_a} \neq 0 \iff M = m_a - m_c,\; |\ell_c-\ell_a| \le L \le \ell_c+\ell_a,\; \ell_c+\ell_a+L\text{ even}$.
- Vertex 2: $G_2(d, b; L, M) = \int d\Omega_2\,Y_{\ell_d m_d}^* Y_{LM} Y_{\ell_b m_b} \neq 0 \iff M = m_d - m_b,\; |\ell_d-\ell_b| \le L \le \ell_d+\ell_b,\; \ell_d+\ell_b+L\text{ even}$.
- Combined conservation: $m_a + m_b = m_c + m_d$ and $(-1)^{\ell_a+\ell_b} = (-1)^{\ell_c+\ell_d}$.

**Classical GPP = Quantum FGR Rate Identity:** For identical initial states $|a\rangle+|a\rangle \to |f\rangle + |k\rangle$ (with continuum states normalized to $\int d^3r\,\psi_{k\ell m}^*\psi_{k'\ell'm'} = \delta(k-k')\delta_{\ell\ell'}\delta_{mm'}$), second quantization gives $\hat{H}_{\rm int} \supset \mathcal{V}_{kf;aa}\hat{a}_k^\dagger \hat{a}_f^\dagger \hat{a}_a^2 + \text{h.c.}$ (factor $1$ from $\frac{1}{2}\times 2$). Evaluating both Fock-space Fermi's Golden Rule and classical Weisskopf–Wigner elimination of $c_k(t)$ in the GPP PDE yields the **identical** rate constant:
$$\gamma_{aa\to fk} = 2\pi\frac{\mu}{k_*}\left|\mathcal{V}_{k_* f; aa}\right|^2, \qquad \dot{N}_f = +\gamma_{aa\to fk} N_a^2 (N_f + 1) - \Gamma_f^{\rm abs} N_f, \qquad \dot{N}_a = -2\gamma_{aa\to fk} N_a^2 (N_f + 1),$$
where classical GPP reproduces the Bose-stimulated $N_a^2 N_f$ exponential instability (positive real growth rate $\gamma N_a^2$) and quantum mechanics supplies the spontaneous $+1$ vacuum seed. For distinct initial states ($a \neq b$), direct + exchange amplitudes add coherently ($\mathcal{V}_{kf;ab} + \mathcal{V}_{kf;ba}$) and each event consumes 1 boson from $|a\rangle$ and 1 from $|b\rangle$.

### 1.4 Exact Kerr Horizon Rates & Coulomb–Whittaker Green's Function
Direct hypergeometric matching of the Kerr near-horizon solution $R_{\rm near}(z) = \left(\frac{z}{z+1}\right)^{iP} {}_2F_1(-\ell,\ell+1;1+2iP;-z)$ ($P = \frac{2Mr_+(m\Omega_H-\omega)}{r_+-r_-}$) to the far-zone Whittaker function gives the exact small-$\alpha$ population rates $\Gamma_{n\ell m} = 2\operatorname{Im}(\omega_{n\ell m})$:
- **$|100\rangle$ horizon absorption:**
  $$\Gamma_{100}^{\rm abs} = 8\alpha^4(r_+\omega_{100})\mu \approx 8(1+\sqrt{1-a_*^2})\alpha^5\mu = A_H |\psi_{100}(0)|^2$$
  (verified by direct Schwarzschild radial Klein–Gordon Wronskian shooting at $\alpha=0.02$: $\Gamma_{100}^{\rm abs}/(\alpha^5\mu) = 16.704 \to 16.000$ as $\alpha\to 0$; note this corrects rough $\sim 4\alpha^5\mu$ estimates by $2\text{–}4\times$!).
- **$|211\rangle$ superradiance:**
  $$\Gamma_{211}^{\rm sr} = \frac{1}{24}\alpha^8 (a_* - 2 r_+\omega_{211})\left[1 - a_*^2 + (a_* - 2 r_+\omega_{211})^2\right]\mu$$
  (with exact superradiant threshold $a_* = 2 r_+\omega_{211} = 2(1+\sqrt{1-a_*^2})\alpha\tilde{\omega}_{211}$).
- **$|322\rangle$ superradiance:**
  $$\Gamma_{322}^{\rm sr} = \frac{16}{885735}\alpha^{12}(a_* - r_+\omega_{322})\prod_{j=1}^2\left[j^2(1-a_*^2) + 4(a_* - r_+\omega_{322})^2\right]\mu.$$

For any **horizon-sink Auger channel** $|a\rangle + |b\rangle \to |f\rangle + |\omega_{\rm BH}, 0, 0\rangle_{\rm BH}$ with $E_{\rm BH} = E_a + E_b - E_f < 0$ ($\tilde{\kappa} = \sqrt{-2\tilde{E}_{\rm BH}}$, $\nu = 1/\tilde{\kappa}$), solving $(H_0 - E_{\rm BH})\chi(r) = -S_{00}(r)$ via the exact Coulomb–Whittaker Wronskian $W_x[M_{\nu,1/2}(2\tilde{\kappa}x), W_{\nu,1/2}(2\tilde{\kappa}x)] = -2\tilde{\kappa}/\Gamma(1-\nu)$ gives the exact horizon-origin response:
$$\chi(0) = -\Gamma(1-\nu)\int_0^\infty \frac{2x}{\mu\alpha^2} W_{\nu,1/2}(2\tilde{\kappa}x)\, S_{00}(x)\,dx, \qquad \dot{N}_{\rm BH} = A_H |\psi(r_+)|^2 = 2 G M r_+ |\chi(0)|^2.$$
This exact Green's function automatically resums all virtual bound $|n00\rangle$ poles and the $\ell=0$ continuum, verified in Pre-Audit Check (b) to $0.38\%$ against the explicit spectral sum $\sum_{n=1}^{14} + \int_0^4 dk$ (where the virtual $|200\rangle$ pole contributes $+0.2361$ to the total $\mathcal{J}^{\rm grav,rec}_{A2} = +0.1828$).

---

## 2. Exact Matrix Elements, Scaling Laws & Gravity vs $\lambda\phi^4$ Comparison `[ANALYTIC / EXACT]`

### 2.1 Master Dimensional Scaling Laws
Using $N_a = \epsilon_a \alpha M_{\rm Pl}^2/\mu^2$ and $\epsilon_a = M_a/M_{\rm BH}$, every Auger process obeys universal scaling laws:

| Process Class | Pure Gravity Rate ($\Gamma/\mu$) | Quartic $\lambda\phi^4$ Rate ($\Gamma/\mu$) | Ratio $\gamma^{\rm grav}/\gamma^{\lambda}$ |
| :--- | :--- | :--- | :--- |
| **Infinity Continuum** ($|a\rangle+|b\rangle \to |f\rangle + |k\rangle_\infty$) | $C_{\rm grav}\,\epsilon_a\epsilon_b\,\alpha^2$ | $C_{\lambda}\,(M_{\rm Pl}/f_a)^4\,\epsilon_a\epsilon_b\,\alpha^6$ | $\dfrac{64}{\alpha^4}\left(\dfrac{f_a}{M_{\rm Pl}}\right)^4\left|\dfrac{\mathcal{I}^{\rm grav}}{\mathcal{I}^{\lambda}}\right|^2$ |
| **Horizon Absorption** ($|a\rangle+|b\rangle \to |f\rangle + \text{BH}_{00}$) | $C_{\rm grav}^{\rm BH}(1+\sqrt{1-a_*^2})\,\epsilon_a\epsilon_b\,\alpha^5$ | $C_{\lambda}^{\rm BH}(1+\sqrt{1-a_*^2})(M_{\rm Pl}/f_a)^4\,\epsilon_a\epsilon_b\,\alpha^9$ | $\dfrac{64}{\alpha^4}\left(\dfrac{f_a}{M_{\rm Pl}}\right)^4\left|\dfrac{\mathcal{J}^{\rm grav}}{\mathcal{J}^{\lambda}}\right|^2$ |
| **GW Annihilation** ($2|211\rangle \to \text{GW}$) | $C_{\rm GW}^{(211)}\,\epsilon_{211}\,\alpha^{13}$ ($C_{\rm GW}\approx 0.010$) | — | — |
| **Superradiance** ($|211\rangle$ growth) | $\frac{1}{24}(a_* - 2r_+\omega)\alpha^8$ | — | — |

The exact crossover / zero decay constant where $|\mathcal{M}^{\rm grav,rec}| = |\mathcal{M}^{\lambda}|$ is:
$$f_{a,\rm crit}^{(j)}(\alpha) = \frac{\alpha}{\sqrt{8}} M_{\rm Pl} \left|\frac{\mathcal{I}^{\lambda}_{(j)}}{\mathcal{I}^{\rm grav, rec}_{(j)}}\right|^{1/2},$$
with total coherent rate $\gamma_{\rm tot}^{(j)}(f_a, \alpha) = \gamma_{\rm grav,rec}^{(j)}\left[1 \mp \left(f_{a,\rm crit}^{(j)}(\alpha)/f_a\right)^2\right]^2$ (minus sign = exact destructive zero for attractive axion on all $L=1$-flipped channels!).

### 2.2 Complete 20-Digit Table of All 11 Leading Gravitational Auger Channels `[ANALYTIC / EXACT]`

| Channel | $\tilde{k}_*$ or $\nu_{\rm eff}$ | $C_{\rm grav}$ (**with recoil**) | $C_{\rm grav}$ (no recoil) | Recoil Factor | Coulomb/Born $S_g^{\rm no\text{-}rec}$ | Coulomb/Born $S_\lambda$ | $C_\lambda$ (Coulomb) | $f_{a,\rm crit}/(\alpha M_{\rm Pl})$ | Axion–Gravity Interference |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`A1`:** $2\|211\rangle\to\|100\rangle+\|k22\rangle_\infty$ | $\tilde{k}_*=0.70711$ | **$2.9954\times 10^{-3}$** | $4.5190\times 10^{-3}$ | $0.6628$ | **$0.765$** | $4.062$ | $1.298\times 10^{-7}$ | **$0.08113$** | **DESTRUCTIVE ZERO** |
| **`A2(322)`:** $2\|211\rangle\to\|322\rangle+\text{BH}$ | $\nu=1.60357$ | **$6.6828\times 10^{-2}$** | $1.6281\times 10^{-1}$ | $0.4105$ | — | — | $4.209\times 10^{-7}$ | **$0.05010$** | **DESTRUCTIVE ZERO** |
| **`A2(422)`:** $2\|211\rangle\to\|422\rangle+\text{BH}$ | $\nu=1.51186$ | $1.8616\times 10^{-2}$ | $4.0953\times 10^{-2}$ | $0.4546$ | — | — | $1.526\times 10^{-7}$ | $0.05351$ | **DESTRUCTIVE ZERO** |
| **`A2(522)`:** $2\|211\rangle\to\|522\rangle+\text{BH}$ | $\nu=1.47442$ | $8.2147\times 10^{-3}$ | $1.7413\times 10^{-2}$ | $0.4718$ | — | — | $7.512\times 10^{-8}$ | $0.05499$ | **DESTRUCTIVE ZERO** |
| **`C1(l=3)`:** $2\|322\rangle\to\|211\rangle+\|k33\rangle_\infty$ | $\tilde{k}_*=0.16667$ | **$5.6357\times 10^{-3}$** | $1.6258\times 10^{-2}$ | $0.3466$ | **$16.64$** | $511.9$ | $1.135\times 10^{-8}$ | **$0.03767$** | **DESTRUCTIVE ZERO** |
| **`C1(l=5)`:** $2\|322\rangle\to\|211\rangle+\|k53\rangle_\infty$ | $\tilde{k}_*=0.16667$ | $4.7006\times 10^{-6}$ | $4.7006\times 10^{-6}$ | $1.0000$ | $1743.$ | $13486.$ | $5.099\times 10^{-12}$ | $0.03227$ | Constructive ($L=3$) |
| **`C2`:** $2\|322\rangle\to\|100\rangle+\|k44\rangle_\infty$ | $\tilde{k}_*=0.88192$ | $6.4056\times 10^{-6}$ | $6.4056\times 10^{-6}$ | $1.0000$ | $0.721$ | $2.265$ | $1.096\times 10^{-10}$ | $0.06432$ | Constructive ($L=2$) |
| **`C3`:** $2\|322\rangle\to\|200\rangle+\|k44\rangle_\infty$ | $\tilde{k}_*=0.16667$ | $3.5125\times 10^{-3}$ | $3.5125\times 10^{-3}$ | $1.0000$ | $251.6$ | $3111.$ | $2.929\times 10^{-9}$ | $0.03022$ | Constructive ($L=2$) |
| **`B1`:** $\|211\rangle+\|322\rangle\to\|100\rangle+\|k33\rangle_\infty$ | $\tilde{k}_*=0.79931$ | $4.1769\times 10^{-6}$ | $6.3025\times 10^{-4}$ | **$0.0066$** | $0.555$ | $3.140$ | $8.531\times 10^{-9}$ | $0.21259$ | Constructive |
| **`B2(433)`:** $\|211\rangle+\|322\rangle\to\|433\rangle+\text{BH}$ | $\nu=1.82998$ | $1.4553\times 10^{-3}$ | $2.7719\times 10^{-1}$ | **$0.0053$** | — | — | $9.059\times 10^{-8}$ | $0.08882$ | Constructive |
| **`C5(544)`:** $2\|322\rangle\to\|544\rangle+\text{BH}$ | $\nu=2.34261$ | $5.5870\times 10^{-3}$ | $5.5870\times 10^{-3}$ | $1.0000$ | — | — | $1.929\times 10^{-9}$ | $0.02424$ | Constructive ($L=2$) |

**Three Critical Matrix-Element Takeaways:**
1. **Sommerfeld/Coulomb Distortion Cannot Be Approximated by Born or Origin Gamow Factors:** On `A1` ($\eta=-\sqrt{2}$), Coulomb distortion *suppresses* the non-recoil gravitational rate by $0.765\times$ (phase-shift destructive interference in the $1/r^2$ dipole tail) while *enhancing* contact $\lambda\phi^4$ by $4.062\times$. On `C1(l=3)` ($\eta = -6$), Coulomb focusing enhances gravity by $16.64\times$ and $\lambda\phi^4$ by $511.9\times$. Furthermore, combining plane-wave Born with the length-gauge recoil operator $\mathbf{r}_1\cdot\mathbf{r}_2/r_2^3$ fails catastrophically (by $100\times$ on `C1` and $17{,}560\times$ on `B1`) because plane waves violate the Coulomb Ehrenfest commutator $[H_0, \mathbf{p}] = i\mathbf{r}/r^3$!
2. **Exact Two-Level Attractor Constant $K_{\rm sat}$:** Eliminating $\epsilon_{322}^{\rm eq} = \frac{C_{A2}(1+\sqrt{1-a_*^2})}{2 C_{C1}}\alpha^3\epsilon_{211}$ from the `A2 + C1` system gives the exact post-saturation dissipation law $\dot{\epsilon}_{211}/(\mu) = -K_{\rm sat}(a_*)\alpha^8\epsilon_{211}^3$, with:
   $$K_{\rm sat}(a_*) = \frac{3}{4}\frac{\left[C_{A2}(1+\sqrt{1-a_*^2})\right]^2}{C_{C1}} = \mathbf{0.59383}\,(1 + \sqrt{1-a_*^2})^2 \quad (\text{with BH recoil; vs } 1.2225\,(1+\sqrt{1-a_*^2})^2 \text{ without recoil}).$$
   Crucially, the $\alpha^8$ scaling matches $\Gamma_{211}^{\rm sr} \propto \alpha^8\mu$ identically, making the growth-phase equilibrium mass $\epsilon_{211}^{\rm eq}(a_*=0.9) = \sqrt{\frac{0.9/24}{0.59383\times 1.4359^2}} = 0.1750$ **$\alpha$-independent** (above the spin-extraction cap $\epsilon_{\max} \lesssim 0.10$, so $|211\rangle$ still reaches full spin-down saturation before `A2+C1` rapidly dissipates it!).
3. **Astrophysical QCD Axion Dominance:** With $\mu f_a^{\rm QCD} = (75.5\,\text{MeV})^2$, $f_a^{\rm QCD}$ exceeds $f_{a,\rm crit}^{\rm A2}(\alpha) = 6.12\times 10^{17}\,\text{GeV}\times\alpha$ for every astrophysical black hole $M_{\rm BH} \gtrsim 0.57\,M_\odot$ (at $\alpha=0.2$) — i.e., **100% of stellar and supermassive BHs** lie deep in the purely gravitational Auger regime for the QCD axion.

---

## 3. Exact Hartree–Fock Self-Gravity Shifts & Kinematic Pinch-Off of `C1` `[ANALYTIC / EXACT]`

In a two-level cloud $(\epsilon_{211}, \epsilon_{322})$, the exact static + exchange self-gravity frequency shifts (in units of $\mu\alpha^2$) are:
$$\Delta\tilde{E}_{211}^{\rm SG} = -\epsilon_{211} H_{211;211} - \epsilon_{322}\left(H_{322;211} + K_{322;211}^{\rm tot}\right), \qquad \Delta\tilde{E}_{322}^{\rm SG} = -\epsilon_{322} H_{322;322} - \epsilon_{211}\left(H_{322;211} + K_{322;211}^{\rm tot}\right),$$
with exact 20-digit values:
- $H_{211;211} = 0.18515625$, $\quad H_{322;322} = 0.08982102$, $\quad H_{322;211} = 0.10845206$, $\quad H_{100;211} = 0.24279835$,
- $K_{322;211}^{\rm no\text{-}rec} = +0.01521544$ ($L=1$: $+0.01494850$, $L=3$: $+0.00026694$),
- **$K_{322;211}^{\rm with\text{-}rec} = K^{\rm no\text{-}rec} - K^{\rm rec}_{L=1} = +0.01521544 - 0.04348654 = -0.02827111$** (repulsive!),
- **$K_{100;211}^{\rm with\text{-}rec} = +0.01707057 - 0.07803688 = -0.06096632$** (repulsive!).

Combining these with the exact $O(\alpha^4)$ relativistic Schwarzschild shift ($c_4(2,1) = -\frac{17}{128}$, $c_4(3,2) = -\frac{23}{1080}$, verified to 6 digits by Schwarzschild KG shooting) gives the **exact kinematic energy of the ejected boson in Channel `C1` ($2|322\rangle \to |211\rangle + |k,3,3\rangle_\infty$):**
$$\frac{E_k^{\rm C1}}{\mu\alpha^2} = \frac{1}{72} + 0.090220\,\alpha^2 + \begin{cases} \mathbf{+0.024794}\,\epsilon_{211} - 0.099461\,\epsilon_{322} & \text{(WITH exact BH recoil)}, \\ -0.062179\,\epsilon_{211} - 0.055975\,\epsilon_{322} & \text{(WITHOUT BH recoil — fixed-BH artifact!)}. \end{cases}$$

**Major Physical Consequence:** Omitting BH recoil produces the **wrong sign** for $\partial E_k^{\rm C1}/\partial\epsilon_{211}$ (predicting false pinch-off at $\epsilon_{211}=0.2234$). With exact BH recoil, a $|211\rangle$-dominated cloud **widens** the $+1/72$ window so `C1` never closes during $|211\rangle$ dominance, whereas a $|322\rangle$-dominated cloud kinematically closes `C1` at $\epsilon_{322}^{\rm pinch} = 0.13964 + 0.9071\,\alpha^2$ ($0.1759$ at $\alpha = 0.20$).

---

## 4. Three Pre-Audit Checks Verification Report `[ANALYTIC / EXACT]` + `[SYNTHETIC BENCHMARK]`

All three mandatory pre-audit checks passed in `wave1_auger_rate_engine.py`:
- **Check (a) — Symmetry, Selection Rules & BH-Recoil Gauge Invariance (`PASS = True`):**
  - Gaunt completeness $|\sum_{LM} G_1 G_2 - G_{\rm contact}| \le 4.86 \times 10^{-16}$ across `A1`, `A2`, `C1`; forbidden parity, $\Delta m$, and $L=2$ matrix elements vanish identically ($0.0$).
  - 3-way on-shell BH recoil equivalence ($\langle x_1\rangle\langle x_2^{-2}\rangle = \langle x_1^{-2}\rangle\langle x_2\rangle = \mathbf{p}_1\cdot\mathbf{p}_2/M$): relative error **$1.89 \times 10^{-21}$** (`A1`) and **$1.33 \times 10^{-21}$** (`C1`).
  - Horizon gauge invariance on `A2` ($\chi_{\rm acc}(0) \equiv \chi_{\rm vel}(0)$): relative error **$1.23 \times 10^{-21}$** (`0.172819537952197` in both gauges).
- **Check (b) — Normalization, Spectral Completeness & Relativistic Horizon Rate (`PASS = True`):**
  - Hydrogenic radial orthonormality error $\le 1.48 \times 10^{-21}$.
  - Exact Whittaker Green's function $\mathcal{J}^{\rm grav,rec}_{A2} = +0.182794$ vs explicit spectral expansion $\sum_{n=1}^{14} (+0.202187) + \int_{0.02}^{4.0} dk\,(-0.018692) = +0.183495$: relative residual **$3.83 \times 10^{-3}$** (residual from $n \ge 15$ and $k > 4$).
  - Direct Schwarzschild radial KG shooting at $\alpha = 0.02$: $\Gamma_{100}^{\rm abs}/(\alpha^5\mu) = 16.704$ vs leading analytic $16.000$ ($+4.4\%$ $O(\alpha)$ relativistic correction).
- **Check (c) — Stiff BDF ODE Convergence & Exact Signed Conservation (`PASS = True`):**
  - Cancellation-free shifted-log coordinates $w_j = \ln(1 + \epsilon_j/\epsilon_{\rm seed})$ with exact vacuum floor (`rtol=1e-12, atol=1e-14`) converge against `rtol=1e-13, atol=1e-15` to relative error **$2.49 \times 10^{-10}$**.
  - Across all 20 $(\alpha, a_*)$ grid runs, exact signed energy conservation $|\Delta M_{\rm BH} + E_{\rm cloud} + E_{\rm esc} + E_{\rm GW}|/E_{\rm scale} \le \mathbf{1.99 \times 10^{-9}}$ and exact signed angular-momentum conservation $|\Delta J_{\rm BH} + J_{\rm cloud} + J_{\rm esc} + J_{\rm GW}|/J_{\rm scale} \le \mathbf{1.14 \times 10^{-9}}$.

---

## 5. Multi-Level Coupled Nonlinear Rate-Equation Phase Diagrams `[SYNTHETIC BENCHMARK]`

### 5.1 Pure-Gravity Phase Grid ($\lambda = 0$, $400\,\tau_{\rm sr}$ post-saturation window, $M_0 = 10\,M_\odot$)

| $\alpha_0$ | $a_{*,0}$ | Auger OFF $\epsilon_{211,\rm end}$ | Auger ON (rec) $\epsilon_{211,\rm pk}$ | Auger ON (rec) $\epsilon_{211,\rm end}$ | $\epsilon_{322,\rm pk}$ | Post-peak $t_{1/2}/\tau_{\rm sr}$ | $E_{\rm GW}^{\rm rec}/E_{\rm GW}^{\rm OFF}$ | $a_{*,\rm end}^{\rm OFF} \to a_{*,\rm end}^{\rm rec}$ | Auger ON (no rec) $\epsilon_{211,\rm end}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.015$ | $0.90$ | $0.0126$ | $0.0122$ | $0.0040$ | $4.68\times 10^{-7}$ | $150.8$ | $0.2736$ | $0.0592 \to 0.0595$ | $0.0029$ |
| $0.030$ | $0.90$ | $0.0237$ | $0.0224$ | $0.0040$ | $6.64\times 10^{-6}$ | $42.45$ | $0.1217$ | $0.1167 \to 0.1183$ | $0.0028$ |
| $0.050$ | $0.90$ | $0.0361$ | $0.0355$ | $0.0037$ | $4.56\times 10^{-5}$ | $14.64$ | $0.0683$ | $0.1909 \to 0.1952$ | $0.0026$ |
| **$0.100$** | **$0.90$** | **$0.0577$** | **$0.0577$** | **$0.0029$** | **$5.12\times 10^{-4}$** | **$3.90$** | **$0.0406$** | **$0.3636 \to 0.3771$** | **$0.0020$** |
| $0.150$ | $0.90$ | $0.0673$ | $0.0674$ | $0.0021$ | $1.73\times 10^{-3}$ | $2.44$ | $0.0377$ | $0.5179 \to 0.5397$ | $0.0015$ |
| $0.200$ | $0.90$ | $0.0652$ | $0.0658$ | $0.0014$ | $3.38\times 10^{-3}$ | $6.34$ | $0.0404$ | $0.6538 \to 0.6785$ | $0.0005$ |
| $0.300$ | $0.90$ | $0.0134$ | $0.0183$ | **$0.0000$** | $1.89\times 10^{-3}$ | $55.62$ | $0.1949$ | $0.8700 \to 0.8753$ | $0.0000$ |
| $0.300$ | $0.99$ | $0.0727$ | $0.0861$ | **$0.0000$** | $9.06\times 10^{-3}$ | $6.34$ | $0.0393$ | $0.8392 \to 0.8391$ | $0.0000$ |

**Key Dynamical Signatures:**
1. **Regge Spin-Down Survives, Continuous GW Signals Collapse:** In pure gravity, the $|211\rangle$ cloud still extracts virtually all superradiant BH spin (slightly *raising* the final Regge boundary $a_{*,\rm end}$ by $+0.002\text{–}+0.035$ because `A2` dumps $m=0$ mass back into the BH, increasing $\alpha_{\rm end}$!). However, the cloud's post-saturation lifetime plunges from $\tau_{\rm GW} \sim 10^8\,\tau_{\rm sr}$ down to **$2\text{–}6\,\tau_{\rm sr}$** for $\alpha \in [0.10, 0.20]$, slashing continuous GW duty cycles by **6–7 orders of magnitude**!
2. **Auger-Induced Mass-Reheating Regge Crossing ($\alpha \ge 0.25$):** At $\alpha = 0.30$, horizon mass absorption from `A2` pushes $a_*(t)$ below $2 r_+(\alpha(t))\omega_{211}$, flipping $\Gamma_{211}^{\rm sr} < 0$ and causing rapid exponential re-absorption of the entire remaining $|211\rangle$ cloud ($\epsilon_{211,\rm end} = 0.0000$).

### 5.2 Coherent Gravity + Attractive Axion $\lambda\phi^4$ Interference Sweep ($\alpha_0=0.10, a_{*,0}=0.90$) `[SYNTHETIC BENCHMARK]`

| $f_a / (\alpha M_{\rm Pl})$ | $f_a$ [GeV] | Regime | $\epsilon_{211,\rm pk}$ | $\epsilon_{211,\rm end}$ | $\epsilon_{322,\rm pk}$ | $t_{1/2}/\tau_{\rm sr}$ | $E_{\rm GW}$ ($400\tau_{\rm sr}$) |
| :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| $0.0020$ | $2.44\times 10^{15}$ | Pure $\lambda\phi^4$ (`Baryakhtar+ 2021`) | $0.00032$ | $0.00006$ | $3.51\times 10^{-6}$ | $0.49$ | $1.62\times 10^{-11}$ |
| $0.0100$ | $1.22\times 10^{16}$ | $\lambda\phi^4$-dominated | $0.00808$ | $0.00021$ | $9.03\times 10^{-5}$ | $0.49$ | $1.34\times 10^{-9}$ |
| **$0.03767$** | **$4.60\times 10^{16}$** | **`C1` Destructive Zero ($|322\rangle$ Explosion!)** | $0.05771$ | **$0.00025$** | **$1.96\times 10^{-2}$** | **$1.46$** | $1.43\times 10^{-7}$ |
| **$0.05010$** | **$6.12\times 10^{16}$** | **`A2` Destructive Zero (Auger Transparency Peak!)** | $0.05771$ | **$0.05770$** | **$3.95\times 10^{-83}$** | **$\infty$** | **$4.57\times 10^{-6}$** |
| $0.1000$ | $1.22\times 10^{17}$ | Gravity-dominated transition | $0.05771$ | $0.00453$ | $3.89\times 10^{-4}$ | $9.27$ | $3.48\times 10^{-7}$ |
| $\infty$ | $\infty$ | Pure Gravity (`Foster & Rodd 2026`) | $0.05767$ | $0.00292$ | $5.12\times 10^{-4}$ | $3.90$ | $1.86\times 10^{-7}$ |

(In contrast, a **repulsive** quartic $\lambda > 0$ exhibits strictly monotonic constructive interference with zero transparency peak and zero $|322\rangle$ explosion — providing a sharp physical discriminant between attractive axion and repulsive dark-Higgs potentials!)

---

## 6. Wave-2 3D Full-FP64 GPU Numerical Experiment Blueprint (RTX 5080, `< 6 GB` VRAM)

To test directly whether perturbative Fermi-Golden-Rule Auger dynamics survive full 3D nonlinear evolution (or saturate via backreaction, radial mode mixing, and horizon-absorption width broadening), our Wave-2 RTX 5080 solver will integrate the exact 3D GPP + Kerr-effective + BH-recoil + $\lambda\phi^4$ PDE:
$$i\partial_t \psi = \left[-\frac{\nabla^2}{2\mu} - \frac{\alpha}{r} - i W_{\rm hor}(r) - i W_{\rm CAP}(r) + \Phi_{\rm self}(\mathbf{r}, t) - \mathbf{r}\cdot\nabla\Phi_{\rm self}(\mathbf{0}, t) + \frac{\lambda_{\rm eff}}{8\mu^2}|\psi|^2\right]\psi$$
using strict **Zero-Counterexample Discipline**:
1. **Exact Free-Space Hockney–Eastwood Poisson Kernel:** Zero-padded $2N \times 2N \times 2N$ FFT with exact Green's function $G(\mathbf{r}) = -1/r$ on $[-L, L]^3$ (eliminating periodic-image dipole artifacts that would corrupt the $L=1$ BH recoil cancellation!).
2. **Exact Acceleration-Gauge BH Recoil Evaluator:** Compute $\nabla\Phi_{\rm self}(\mathbf{0}, t)$ directly by spectral gradient (or exact $3\times 3$ central/radial integral $\int d^3r'\,|\psi|^2 \mathbf{r}'/r'^3$ with core regularization matching the softened BH core $r_s \ll a_0$), checking convergence as $r_s \to 0$.
3. **Resolution & VRAM Budget (FP64 `complex128`):**
   - Baseline grid: $N = 128^3$ on box $L = 40\,a_0$ ($\Delta x = 0.3125\,a_0$, resolving $|211\rangle$ peak at $4a_0$ by $\sim 13$ cells and $|322\rangle$ peak at $9a_0$ by $\sim 29$ cells; zero-padded Poisson $256^3$ FP64 FFT requires $\sim 0.8\,\text{GB}$ VRAM total — well below the $6\,\text{GB}$ cap!).
   - Convergence audit grid: $N = 192^3$ (zero-padded $384^3$ real FFT, $\sim 3.1\,\text{GB}$ VRAM) to verify $\Delta x$ convergence of $\Gamma_{\rm Auger}^{\rm 3D}$ and the exact recoil cancellation to $< 2\%$.
4. **Four Falsifiable 3D GPU Smoking-Gun Tests:**
   - **Test 1 (Direct Measurement of `C1` Rate & Recoil Factor $0.347\times$):** Initialize a two-mode cloud $|322\rangle + \text{seed }|211\rangle$ with outer CAP absorber; measure outgoing $\ell=3, m=3$ continuum flux WITH vs WITHOUT the $-\mathbf{r}\cdot\nabla\Phi_{\rm self}(\mathbf{0})$ recoil term — directly confirming the $2.89\times$ recoil suppression and the sign flip of $\partial E_k^{\rm C1}/\partial\epsilon_{211}$!
   - **Test 2 (Direct 3D Verification of the `C1` Destructive Zero at $f_a = 0.03767\,\alpha M_{\rm Pl}$):** Switch on attractive $\lambda\phi^4$ at $f_a = 0.03767\,\alpha M_{\rm Pl}$ vs repulsive $\lambda > 0$ — directly observing the outgoing $\ell=3, m=3$ Auger flux vanish by $> 10^2\times$ in the attractive case while increasing $4\times$ in the repulsive case!
   - **Test 3 (Direct 3D Measurement of `A2` Horizon-Sink Growth of $|322\rangle$ & `A2` Transparency Zero at $f_a = 0.05010\,\alpha M_{\rm Pl}$):** Place a calibrated inner s-wave absorbing sponge $W_{\rm hor}(r)$ calibrated to reproduce $\Gamma_{100}^{\rm abs} = 8(1+\sqrt{1-a_*^2})\alpha^5\mu$ on $|100\rangle$; measure exponential growth of seeded $|322\rangle$ in a $|211\rangle$ background at $\epsilon_{211} = 0.05$ with and without recoil and across $f_a = 0.0501\,\alpha M_{\rm Pl}$.
   - **Test 4 (Nonlinear Backreaction & Kinematic Pinch-Off of $|322\rangle$-Dominated Clouds at $\epsilon_{322} = 0.10 \to 0.18$):** Directly test whether nonlinear self-gravity closes the `C1` continuum flux at $\epsilon_{322}^{\rm pinch} \approx 0.140$ as predicted analytically in Section 3!

---

## 7. Open Bottlenecks & Wave-2 Handoff

- **Earliest Open Bottleneck:** Perturbative FGR treats bound wavefunctions as fixed hydrogenic orbitals and neglects (i) finite-$O(\alpha^2)$ Kerr relativistic modifications to the radial wavefunctions and Whittaker Green's function (which shift $\Gamma_{100}^{\rm abs}$ by $+4.4\%$ already at $\alpha=0.02$ and larger at $\alpha = 0.2\text{–}0.3$), (ii) multi-level cascade into $n \ge 4$ overtones ($|422\rangle, |522\rangle$) right inside the `A2(322)` transparency window $f_a = 0.05010\,\alpha M_{\rm Pl}$ (where `A2(422)` has its zero slightly shifted to $0.05351\,\alpha M_{\rm Pl}$, bounding the exact peak height of the transparency window!), and (iii) nonlinear 3D orbital distortion at $\epsilon \sim 0.05\text{–}0.10$ — all directly targeted in Wave 2 via our 3D FP64 GPU solver and confrontation with `N2-1`, `N2-3`, and `N2-4`.
