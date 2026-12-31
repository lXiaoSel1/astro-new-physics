# Seat N2-4 (Blind Red Team Adversary) — Wave 1 Counterexample & Failure-Mode Audit
**Topic N2:** Black Hole Superradiance "Gravitational Atoms" & Nonlinear Gravitational Auger Effect (`arXiv:2611.18833`)  
**Status:** Strictly Blind Wave-1 Adversarial Audit (CPU-only, ZERO GPU, zero cross-seat reads)  
**Executable Code & Machine-Readable Output:**  
- [`wave1_blind_redteam.py`](file:///d:/AIForMath/projects/astro-new-physics/nobel-N2-gravitational-auger/seat-4/wave1_blind_redteam.py)  
- [`wave1_redteam_results.json`](file:///d:/AIForMath/projects/astro-new-physics/nobel-N2-gravitational-auger/seat-4/wave1_redteam_results.json)

---

## 0. Executive Verdict: What Dies, What Breaks, and What Survives

Evaluating purely gravitational 2-body self-scattering in superradiant Kerr boson clouds from first principles yields a **sharp bifurcation** between naive bound-to-continuum Auger depletion and horizon-dissipated multi-level cascades:

| Target Proposition / Claim | Red-Team Verdict | Quantitative Kill / Restriction Bound | Exact Survival Condition (If Any) |
| :--- | :--- | :--- | :--- |
| **K1. Classical mean-field spontaneous $2\|211\rangle \to \|100\rangle + \|k22\rangle$ Auger** | **LETHALLY KILLED** | Exactly $0$ at classical PDE level ($U(1)_\phi$ invariance); quantum spontaneous fractional depletion is $\sim 1/N_{211} \sim 10^{-77}$. | None — requires Bose-stimulated parametric instability ($N_b \gg 1$). |
| **K2. Stimulated $2\|211\rangle \to \|100\rangle + \|k22\rangle$ (Process I) in Kerr BHs** | **LETHALLY KILLED** | Exact threshold $\epsilon_{\rm thr}^{(I)}(\alpha, a_*) = 42.08\sqrt{\tilde{r}_+ F_{\rm rel}}\,\alpha^{3/2}$ exceeds $\epsilon_{\max} = \alpha \Delta a_*$ by **$5.4\times$ to $3,688\times$** across $\alpha \in [0.01, 0.35]$; crosses only at $\alpha < 5.29\times 10^{-4}$ ($\tau_{\rm SR} = 7.5\times 10^{10}\,t_{\rm Hubble}$). | **Dead for all astrophysical BHs.** Only appears as a fake signal if Kerr $\Gamma_{100}^{\rm abs}$ is omitted! |
| **K3. Non-relativistic Schrödinger–Poisson accuracy at $\alpha \ge 0.10$** | **BROKEN ($O(100\text{–}400\%)$ error)** | Exact Kerr Leaver $\Gamma_{100}^{\rm abs}$ is $2.64\times$–$5.03\times$ larger than $8\tilde{r}_+\alpha^5\mu$ ($\|100\rangle$ overdamps with $Q_{100}<1$ at $\alpha \ge 0.24$; Process I closes kinematically at $\alpha \approx 0.39$). Exact Schwarzschild Process II ($2\|211\rangle \to \|322\rangle + \text{BH}$) deviates by **$+100.5\%$ at $\alpha=0.10$** and **$+259.3\%$ ($3.59\times$) at $\alpha=0.20$**. | Restrict pure NR Schrödinger–Poisson to $\alpha \lesssim 0.05$, or replace inner boundary with exact relativistic Kerr Green's function. |
| **K4. Single-$\|100\rangle$-pole approximation to Process II** | **REFUTED ($25\times$ error)** | Truncating the off-shell $m=0$ Green's function to $\|100\rangle$ alone underestimates $C_{\rm hor}^{(II)}$ by **$24.90\times$** ($0.00654$ vs exact Whittaker $0.16281$). | Must use exact Whittaker / relativistic radial Green's function summing all $n \ge 1$ + continuum. |
| **K5. Gravitational Auger dominance over quartic $\lambda\phi^4$ for generic ALPs** | **RESTRICTED TO $f_a \gtrsim 5\times 10^{16}\,\text{GeV}$** | Exact overlap ratios give $f_a^{\rm crit}(\alpha) = (3.5\text{–}8.9)\times 10^{17}\,\text{GeV}\cdot\alpha$ ($4.9\text{–}9.8\times 10^{16}\,\text{GeV}$ for Process II at $\alpha=0.1\text{–}0.2$). Repulsive $\lambda = (8/0.01286) G\mu^2$ produces an **exact destructive cancellation zero**. | Survives for QCD axion in stellar-BH window ($f_a \sim 10^{17.5}\text{–}10^{19}\,\text{GeV}$) and free/Planckian scalars. |
| **K6. Observable BH Regge-plane spin-down shift from Gravitational Auger** | **MASKED / UNOBSERVABLE ON $\|211\rangle$ LINE** | Coupled 2-level evolution gives $\|\Delta a_*^{\rm Auger}\| \le 0.029$ at $t=10^8\text{–}10^{10}\,\text{yr}$, **$5\times$–$17\times$ smaller** than real X-ray CF vs Fe-K$\alpha$ / $f_{\rm col}$ / GWTC systematics ($\Delta a_*^{\rm sys} \sim 0.15\text{–}0.50$). | **Does NOT falsify BH spin-down exclusion bounds**; the **surviving** observable is post-saturation **CW GW strain suppression** ($h_{\rm ON}/h_{\rm OFF} \sim 10^{-4}\text{–}10^{-8}$ at $\alpha \in [0.06, 0.10]$) and binary-inspiral cloud depletion. |
| **K7. Naive 3D Cartesian GPU SP simulations of Gravitational Auger** | **PRE-ARMED AGAINST 3 FAKE-SIGNAL TRAPS** | (3A) Missing horizon sink triggers fake Process I runaway; small GPU boxes ($R=25\text{–}35\,a_0$) distort Process III ($\lambda=37.7\,a_0$) by **$-69\%$ to $+165\%$** ($8.6\times$ swing!). (3B) Periodic / unpadded $R_{\rm trunc}=L$ Poisson kernels give **$-45.8\%$ / $+50.7\%$** $J_{211,211}$ error and **$18,000\times$ larger** $m=4$ cubic anisotropy than exact $2N$-padded Hockney–Eastwood. (3C) $\Delta x = 0.5\,a_0$ blunts $\|\psi_{100}(0)\|^2$ by **$-57.8\%$**. | Must pass all **6 Wave-2 Mandatory Survival Gates** (Section 3.4). |

**Bottom Line on What Genuinely Survives:**  
While naive direct bound-to-continuum $2|211\rangle \to |100\rangle + |k22\rangle$ Auger (Process I) is **100% dead** for all realistic astrophysical black holes, the **two-step horizon-catalyzed cascade** — **Process II** ($2|211\rangle \to |322\rangle + \text{BH}_{m=0}$, plus radial overtones $|422\rangle, |522\rangle$) coupled with **Process III** ($2|322\rangle \to |211\rangle + |k33\rangle$, yielding net $3|211\rangle \to 2\text{BH}_{m=0} + 1|k33\rangle_\infty$) — **survives** in the high-$f_a$ regime ($f_a \gtrsim 5\times 10^{16}\,\text{GeV}\,(\alpha/0.1)$). Even there, however, (i) its rate is shifted by $O(100\%\text{–}260\%)$ by exact Kerr/Schwarzschild relativity at $\alpha \in [0.10, 0.25]$, (ii) its Process III continuum energy is shifted downward by $-45\%$ at $\epsilon_1=0.10$ by Hartree–Fock self-gravity, and (iii) its net effect on the BH Regge spin-down plane is tiny compared to observational BH spin systematics (its real observable impact is suppressing **continuous GW signals** and late-time cloud masses, not erasing Regge spin-down exclusions).

---

## 1. Front 1 — Exact QFT / Schrödinger–Poisson Scaling, Selection Rules & Thresholds

### 1.1 Exact $U(1)_\phi$ Classical Symmetry Obstruction & $1/N$ Spontaneous Suppression
In dimensionless Bohr units ($\tilde{\mathbf{r}} = \mathbf{r}/a_0$, $a_0 = (\alpha\mu)^{-1}$, $\tilde{t} = \alpha^2\mu t$, $\int d^3\tilde{r}\,|\tilde{\psi}|^2 = 1$, $\epsilon \equiv M_c/M_{\rm BH} = N\mu/M_{\rm BH}$), the exact non-relativistic Schrödinger–Poisson equation is:
$$i \partial_{\tilde{t}} \tilde{\psi}(\tilde{\mathbf{r}}, \tilde{t}) = \left( -\frac{1}{2}\tilde{\nabla}^2 - \frac{1}{\tilde{r}} - \epsilon \int d^3\tilde{r}'\, \frac{|\tilde{\psi}(\tilde{\mathbf{r}}')|^2}{|\tilde{\mathbf{r}} - \tilde{\mathbf{r}}'|} \right) \tilde{\psi}(\tilde{\mathbf{r}}, \tilde{t}).$$
**Exact Proposition 1 (Classical Symmetry Obstruction):** If $\tilde{\psi}(\tilde{\mathbf{r}}, 0) = f(r,\theta) e^{i m_0 \phi}$ is a pure azimuthal eigenmode (such as $|211\rangle$, $m_0=1$), then $|\tilde{\psi}|^2 = |f(r,\theta)|^2$ is strictly axisymmetric ($m=0$). Consequently $\Phi_{\rm self}(\mathbf{r})$ is strictly $m=0$ for all $t > 0$, preserving the $m = m_0$ subspace identically. **Classical tree-level spontaneous generation of $|100\rangle$ ($m=0$), $|k22\rangle$ ($m=2$), or $|322\rangle$ ($m=2$) is identically ZERO.**

In second quantization, the exact Fermi Golden Rule rate equation for $2|a\rangle \to |b\rangle + |k\rangle$ (with escaping continuum $N_k = 0$) is:
$$\frac{d N_b}{dt} = \gamma_{aa\to bk} N_a^2 (N_b + 1) - \Gamma_b^{\rm abs} N_b = (\Gamma_{\rm stim} - \Gamma_b^{\rm abs}) N_b + \Gamma_{\rm stim}, \qquad \Gamma_{\rm stim} \equiv \gamma_{aa\to bk} N_a^2 = C_{aa\to bk} \, \epsilon_a^2 \alpha^2 \mu,$$
where $C_{aa\to bk} = \frac{2\pi}{\tilde{k}_*} |\tilde{V}_{bk;aa}|^2$. If $\Gamma_{\rm stim} < \Gamma_b^{\rm abs}$, $|b\rangle$ saturates at $N_b^{\rm ss} = \Gamma_{\rm stim}/(\Gamma_b^{\rm abs} - \Gamma_{\rm stim}) \lesssim O(1)$, so the fractional cloud depletion rate is:
$$-\frac{\dot{N}_a}{N_a} = \frac{2}{N_a} \frac{\Gamma_{\rm stim}\Gamma_b^{\rm abs}}{\Gamma_b^{\rm abs} - \Gamma_{\rm stim}} \sim \frac{\Gamma_{\rm stim}}{N_a} \sim 10^{-77}\,\Gamma_{\rm stim}$$
(for $M = 10\,M_\odot$, $\alpha = 0.2$, $\epsilon = 0.05$, $N_a \approx 4.2 \times 10^{76}$). Therefore, **any astrophysically relevant gravitational Auger depletion MUST exceed the Bose-stimulated parametric instability threshold $\Gamma_{\rm stim} > \Gamma_b^{\rm abs}$.**

### 1.2 Exact 2-Body Selection Rules & 25-Digit Auger Matrix Elements
For circular levels $2|n, n-1, n-1\rangle \to |n_b, \ell_b, m_b\rangle + |k\ell_c m_c\rangle$, continuum emission ($E_k > 0$) requires $2(-1/(2n^2)) > -1/(2n_b^2) \iff n_b < n/\sqrt{2}$:
- For **pure $|211\rangle$** ($n=2$): $n_b < 1.414 \implies n_b = 1$ ($|100\rangle$) is the **unique** open bound+continuum channel, and multipole parity/$m$-conservation restricts it uniquely to **$L=1$ dipole exchange** into $|k, 2, 2\rangle$ with $\tilde{k}_* = 1/\sqrt{2}$. Bound-to-bound $2|211\rangle \to |100\rangle + |322\rangle$ is off-resonant by $\Delta E = \frac{11}{36}\alpha^2\mu$.
- For **pure $|322\rangle$** ($n=3$): $n_b < 2.121 \implies n_b \in \{1, 2\}$ are open (dominant channel: $2|322\rangle \to |211\rangle + |k, 3, 3\rangle$ with $\tilde{k}_* = 1/6$, receiving coherent $L=1$ and $L=3$ contributions).
- For **horizon-mediated bound-to-bound** $2|211\rangle \to |n, 2, 2\rangle + \text{BH}(\ell=0, m=0)$ (Process II): the forced off-shell $s$-wave at $E_s = -\frac{1}{4} + \frac{1}{2n^2} < 0$ is solved exactly via the Whittaker Green's function $W_{1/\kappa, 1/2}(2\kappa r)$ with exact $s$-wave horizon flux $\Gamma_{\rm pump} = A_H |\delta\psi_{00}(0)|^2 = C_{\rm hor}\,\tilde{r}_+\,\epsilon_{211}^2\alpha^5\mu$ ($A_H = 8\pi\tilde{r}_+ r_g^2$).

All exact 25-digit constants computed in `wave1_blind_redteam.py` (and independently cross-checked to $<0.6\%$ by time-domain Bogoliubov PDE integration in Front 3):

| Channel | Process | $\tilde{k}_*$ or $E_s/\alpha^2\mu$ | Matrix Element / $\delta R_{00}(0)$ | Exact Rate Coefficient $C$ | Physical Scaling ($\Gamma_{\rm stim}$) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **I** | $2\|211\rangle \to \|100\rangle + \|k22\rangle$ | $\tilde{k}_* = 1/\sqrt{2}$ | $\tilde{V} = +0.02255137$ | **$C_I = 4.518981 \times 10^{-3}$** | $C_I\,\epsilon_1^2\alpha^2\mu$ |
| **II (n=3)** | $2\|211\rangle \to \|322\rangle + \text{BH}_{00}$ | $E_s = -7/36$ | $\delta R_{00}(0) = +0.28531542$ | **$C_{\rm hor}^{(322)} = 1.628098 \times 10^{-1}$** | $C_{\rm hor}\tilde{r}_+\epsilon_1^2\alpha^5\mu$ |
| **II (n=4)** | $2\|211\rangle \to \|422\rangle + \text{BH}_{00}$ | $E_s = -7/32$ | $\delta R_{00}(0) = +0.14309545$ | $C_{\rm hor}^{(422)} = 4.095261 \times 10^{-2}$ | $25.2\%$ of $\|322\rangle$ rate |
| **II (n=5)** | $2\|211\rangle \to \|522\rangle + \text{BH}_{00}$ | $E_s = -23/100$ | $\delta R_{00}(0) = +0.09330754$ | $C_{\rm hor}^{(522)} = 1.741259 \times 10^{-2}$ | $10.7\%$ of $\|322\rangle$ rate |
| **IIIa** | $2\|322\rangle \to \|211\rangle + \|k33\rangle$ | $\tilde{k}_* = 1/6$ | $\tilde{V} = +0.02076654$ | **$C_{III} = 1.625771 \times 10^{-2}$** | $C_{III}\,\epsilon_2^2\alpha^2\mu$ |
| **IIIb** | $2\|322\rangle \to \|211\rangle + \|k53\rangle$ | $\tilde{k}_* = 1/6$ | $\tilde{V} = -3.5311\times 10^{-4}$ | $4.700625 \times 10^{-6}$ | negligible ($0.03\%$ of IIIa) |
| **IIIc** | $2\|322\rangle \to \|100\rangle + \|k44\rangle$ | $\tilde{k}_* = \sqrt{7}/3$ | $\tilde{V} = +9.4821\times 10^{-4}$ | $6.405571 \times 10^{-6}$ | killed by $\Gamma_{100}^{\rm abs}$ |
| **IIId** | $2\|322\rangle \to \|200\rangle + \|k44\rangle$ | $\tilde{k}_* = 1/6$ | $\tilde{V} = -9.6526\times 10^{-3}$ | $3.512492 \times 10^{-3}$ | killed by $\Gamma_{200}^{\rm abs} \sim \tilde{r}_+\alpha^5\mu$ |
| **IV** | $\|211\rangle+\|322\rangle \to \|100\rangle+\|k33\rangle$ | $\tilde{k}_* = \sqrt{23}/6$ | $\tilde{V} = +8.9541\times 10^{-3}$ | $6.302466 \times 10^{-4}$ | killed by $\Gamma_{100}^{\rm abs}$ |

**Subtlety Caught on Process II:** Retaining only the $|100\rangle$ pole in the $m=0$ Green's function gives $\delta R_{00}^{(100)}(0) = 0.057183$ vs exact Whittaker $0.285315$, **underestimating the Process II rate by $24.90\times$** (because $E_s = -7/36 = -0.1944$ sits much closer to $|200\rangle$ at $-0.125$ than to $|100\rangle$ at $-0.5$, and all $n\ge 1$ + continuum states interfere constructively!).

### 1.3 LETHAL KILL #1 — Exact Instability Threshold for Process I ($2|211\rangle \to |100\rangle + |k22\rangle$)
From exact Kerr Leaver continued fractions (residual $< 10^{-13}$), the $|100\rangle$ horizon occupation-number absorption rate satisfies $\Gamma_{100}^{\rm abs}(\alpha, a_*) = 2|\text{Im}\,\omega_{100}| = 8\tilde{r}_+\alpha^5\mu \cdot F_{\rm rel}(\alpha, a_*)$ (note the exact factor of $8$, not $4$, for occupation number $N_{100} \propto |\psi_{100}|^2$, verified to $4$ digits at $\alpha = 0.01$). Requiring $\Gamma_{\rm stim}^{(I)} > \Gamma_{100}^{\rm abs}$ yields:
$$\epsilon_{\rm thr}^{(I)}(\alpha, a_*) = \sqrt{\frac{\Gamma_{100}^{\rm abs}(\alpha, a_*)}{C_I \alpha^2 \mu}} = 42.08 \sqrt{\tilde{r}_+ \, F_{\rm rel}(\alpha, a_*)} \, \alpha^{3/2}.$$
Comparing against the Kerr angular-momentum saturation cap $\epsilon_{\max}(\alpha, a_*) = \alpha\left(a_* - \frac{4\alpha}{1+4\alpha^2}\right)$ at $a_* = 0.95$ ($\tilde{r}_+ = 1.3122$):

| $\alpha$ | $\epsilon_{\max}(a_*=0.95)$ | $\epsilon_{\rm thr}^{(I)}$ (NR) | $\epsilon_{\rm thr}^{(I)}$ (Exact Kerr) | Kill Ratio $\epsilon_{\rm thr}/\epsilon_{\max}$ | Relativistic $F_{\rm rel} = \Gamma_{100}^{\rm abs}/(8\tilde{r}_+\alpha^5\mu)$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.01 | 0.0091 | 0.0482 | **0.0495** | **5.4×** | 1.06 |
| 0.02 | 0.0174 | 0.1363 | **0.1427** | **8.2×** | 1.10 |
| 0.05 | 0.0376 | 0.5389 | **0.6343** | **16.9×** | 1.39 |
| 0.10 | 0.0565 | 1.5242 | **2.4754** | **43.8×** | 2.64 |
| 0.15 | 0.0599 | 2.8001 | **5.9846** | **99.9×** | 4.57 |
| 0.20 | 0.0521 | 4.3110 | **9.6648** | **185.6×** | 5.03 |
| 0.25 | 0.0375 | 6.0248 | **11.9780** | **319.4×** | 3.95 |
| 0.30 | 0.0203 | 7.9198 | **13.0685** | **644.0×** | 2.72 |
| 0.35 | 0.0036 | 9.9801 | **13.4268** | **3,687.7×** | 1.81 |

Even for an extremal Kerr BH ($a_* = 0.998$), $\epsilon_{\rm thr}^{(I)} < \epsilon_{\max}$ requires $\alpha < \alpha_{\rm cross} = \frac{a_*^2 C_I}{8\tilde{r}_+} = \mathbf{5.292 \times 10^{-4}}$, at which a $5\,M_\odot$ black hole requires $\tau_{\rm SR}(180\text{ e-folds}) = \mathbf{7.52 \times 10^{10}\, t_{\rm Hubble}}$ to form a $|211\rangle$ cloud. **Conclusion:** Direct stimulated $2|211\rangle \to |100\rangle + |k22\rangle$ Auger is **100% killed** across all astrophysically realizable parameter space.

### 1.4 The Surviving Cascade (Process II + III) & Exact Quartic ($\lambda\phi^4$) Crossover
Unlike Process I, Process II ($2|211\rangle \to |322\rangle + \text{BH}_{00}$) pumps $|322\rangle$, which is superradiant ($\Gamma_{322}^{\rm SR} > 0$) and has **no horizon-absorption threshold**. Coupled with Process III ($2|322\rangle \to |211\rangle + |k33\rangle$), the two-level system exhibits an exact $\alpha^0$ cancellation in its quasi-stationary $|211\rangle$ equilibrium:
$$\epsilon_1^{\rm eq} = \sqrt{\frac{4\,C_{III}\,\Gamma_{211}^{\rm SR}}{3\,(C_{\rm hor}^{(322)}\tilde{r}_+)^2 \alpha^8 \mu}} = \mathbf{0.1846}\,\frac{\sqrt{a_* - 2\tilde{r}_+\alpha}}{\tilde{r}_+} \quad (\text{exceeds } \epsilon_{\max} \text{ until } a_* \to a_{*,\rm sat}!).$$
Once $|211\rangle$ saturates ($\Gamma_{211}^{\rm SR} \to 0$), the coupled cascade dissipates the $|211\rangle$ cloud via $\dot{\epsilon}_1 = -1.223\,\tilde{r}_+^2 \alpha^8 \mu\,\epsilon_1^3$, and once $a_* < a_{*,211}$ (making $|211\rangle$ absorptive), Process III caps $|322\rangle$ at $\epsilon_2^{\rm cap} = \mathbf{1.6009}\sqrt{2\tilde{r}_+\alpha - a_*}\,\alpha^3$.

**Exact Quartic ($\lambda\phi^4$) Competition Boundary:** Comparing $H_{\rm quartic} = -\frac{1}{16 f_a^2}\int d^3r\,|\psi|^4$ (cosine axion potential) against Newtonian gravity gives exact amplitude ratios $R_{\rm amp} = \frac{\alpha^2}{8}\left(\frac{M_{\rm Pl}}{f_a}\right)^2 \frac{\tilde{V}^Q}{\tilde{V}^G}$:
- **Process I:** $\tilde{V}^Q/\tilde{V}^G = +0.04287 \implies f_a^{\rm crit}(\alpha) = 8.94 \times 10^{17}\,\text{GeV}\cdot\alpha$ (`8.94e16` at $\alpha=0.1$; `1.79e17` at $\alpha=0.2$).
- **Process II:** $\tilde{V}^Q/\tilde{V}^G = +0.01286 \implies f_a^{\rm crit}(\alpha) = 4.90 \times 10^{17}\,\text{GeV}\cdot\alpha$ (`4.90e16` at $\alpha=0.1$; `9.79e16` at $\alpha=0.2$).
- **Process III:** $\tilde{V}^Q/\tilde{V}^G = +0.00668 \implies f_a^{\rm crit}(\alpha) = 3.53 \times 10^{17}\,\text{GeV}\cdot\alpha$ (`3.53e16` at $\alpha=0.1$; `7.06e16` at $\alpha=0.2$).

**Adversarial Restriction:** For ALL axion-like particles with $f_a \lesssim 5\times 10^{16}\,\text{GeV}\,(\alpha/0.1)$, quartic $\lambda\phi^4$ dominates over gravitational Auger by $(f_a^{\rm crit}/f_a)^4$. Furthermore, because $\tilde{V}^Q/\tilde{V}^G > 0$, a scalar with **repulsive** quartic coupling $+\frac{\lambda}{4!}\phi^4$ at $\lambda = 622\,G\mu^2$ (for Process II) or $1198\,G\mu^2$ (for Process III) **cancels the gravitational Auger amplitude identically to zero!**

---

## 2. Front 2 — Relativistic Kerr Metric & Hartree–Fock Self-Gravity Detuning

### 2.1 Exact Kerr Leaver Quasibound Spectrum ($a_* = 0.95$): Overdamping & Kinematic Closure
Solving the exact Kerr radial Klein–Gordon equation via Leaver's continued fraction (residual $< 10^{-13}$) for $|100\rangle$, $|211\rangle$, and $|322\rangle$ exposes three severe failures of non-relativistic Schrödinger–Poisson at $\alpha \ge 0.10$:

| $\alpha$ | $E_{100}/\alpha^2\mu$ | $Q_{100} \equiv \|E_{100}\|/\Gamma_{100}^{\rm abs}$ | $E_k^{(I)}/\alpha^2\mu$ (NR: $+0.2500$) | $E_k^{(III)}/\alpha^2\mu$ (NR: $+0.01389$) | $\Gamma_{100}^{\rm abs}/\mu$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.02 | $-0.5017$ | 5453 | $+0.2516$ | $+0.01392$ | $3.680 \times 10^{-8}$ |
| 0.05 | $-0.5112$ | 281.2 | $+0.2605$ | $+0.01411$ | $4.545 \times 10^{-6}$ |
| 0.10 | $-0.5518$ | 19.93 | $+0.2992$ | $+0.01476$ | $2.769 \times 10^{-4}$ |
| 0.15 | $-0.6146$ | 3.797 | $+0.3589$ | $+0.01584$ | $3.642 \times 10^{-3}$ |
| 0.20 | $-0.6234$ | 1.477 | $+0.3632$ | $+0.01740$ | $1.688 \times 10^{-2}$ |
| **0.25** | **$-0.5547$** | **0.856 ($<1$!)** | $+0.2885$ | $+0.01953$ | $4.052 \times 10^{-2}$ |
| 0.30 | $-0.4574$ | **0.593** | $+0.1833$ | $+0.02235$ | $6.946 \times 10^{-2}$ |
| 0.35 | $-0.3641$ | **0.447** | $+0.0800$ | $+0.02610$ | $9.980 \times 10^{-2}$ |
| 0.38 | $-0.3150$ | **0.386** | $+0.0234$ | $+0.02896$ | $1.178 \times 10^{-1}$ |
| **0.40** | **$-0.2854$** | **0.352** | **$-0.0119$ (CLOSED!)** | **$+0.03121$ ($+125\%$!)** | $1.296 \times 10^{-1}$ |

1. **$|100\rangle$ Overdamping:** For $\alpha \ge 0.24$, $\Gamma_{100}^{\rm abs} > |E_{100}|$ ($Q_{100} < 1$); $|100\rangle$ ceases to exist as a sharp bound state!
2. **Relativistic Kinematic Closure of Process I:** Because horizon swallowing pushes $\text{Re}(E_{100})/\alpha^2\mu$ upward from $-0.623$ to $-0.285$ while $\text{Re}(E_{211})/\alpha^2\mu$ deepens to $-0.149$, the Process I continuum kinetic energy $2\text{Re}(E_{211}) - \text{Re}(E_{100})$ **turns negative at $\alpha \approx 0.39$**.
3. **Relativistic Expansion of Process III:** Conversely, relativistic Kerr fine structure pushes $E_k^{(III)}$ upward by $+25\%$ at $\alpha = 0.20$ and $+125\%$ at $\alpha = 0.40$.

### 2.2 Exact Relativistic Schwarzschild Green's Function for Process II ($O(100\%\text{–}260\%)$ NR Error!)
Solving the exact Schwarzschild radial Klein–Gordon Green's function for the forced off-shell $s$-wave at $\omega_s = \alpha(1 - \frac{7}{36}\alpha^2)$ with purely ingoing horizon BC at $r_+ = 2r_g$ yields:

| $\alpha$ | 0.02 | 0.05 | 0.10 | 0.15 | **0.20** | 0.25 | 0.30 | 0.35 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $C_{\rm hor}^{\rm rel}(\alpha)$ | 0.1700 | 0.2024 | **0.3264** | **0.5405** | **0.5850** | 0.3830 | 0.2248 | 0.1394 |
| Ratio $C_{\rm hor}^{\rm rel}/C_{\rm hor}^{\rm NR}$ | $1.044\times$ | $1.243\times$ | **$2.005\times$** | **$3.320\times$** | **$3.593\times$** | $2.353\times$ | $1.380\times$ | **$0.856\times$** |

Non-relativistic Schrödinger–Poisson makes an **$O(100\%\text{–}260\%)$ systematic error** across the prime superradiance window $\alpha \in [0.10, 0.25]$ (peaking near $\alpha=0.20$ as the relativistic $|200\rangle$ pole sweeps downward toward $E_s = -7/36$, then turning over below $1\times$ at $\alpha = 0.35$ as horizon overdamping dominates). Meanwhile, relativistic $s$-channel graviton exchange ($q^0 \approx 2\mu$) yields a contact term $\propto G\delta^{(3)}(\mathbf{r}_1-\mathbf{r}_2)$, suppressed by $O(\alpha^2)$ relative to Newtonian $t$-channel $1/|\mathbf{r}_1-\mathbf{r}_2|$.

### 2.3 Exact 15-Digit Analytical Hartree–Fock Self-Gravity Detuning
Splitting the Slater integral analytically at $r_1 = r_2$ (benchmark $J(100,100) = 0.625000000000000$, error $2.2\times 10^{-16}$) yields:
- $J_{211,211} = 0.18515625$, $J_{322,322} = 0.0898210152$, $J_{100,211} = 0.2427983539$, $K_{100,211} = 0.0170705685$, $J_{322,211} = 0.1084520594$, $K_{322,211} = 0.0152154369$.
- Because an excited boson $|b\rangle$ in an $|a\rangle$ condensate experiences **both** Hartree ($J_{ba}$) and Fock exchange ($K_{ba}$) shifts ($\Delta E_b = -\epsilon_a(J_{ba}+K_{ba})$, vs condensate shift $\Delta E_a = -\epsilon_a J_{aa}$), the razor-thin Process III continuum energy shifts **downward**:
$$E_k^{(III)}(\epsilon_1, \epsilon_2) = \left(\frac{1}{72} - 0.062179\,\epsilon_1 - 0.055975\,\epsilon_2\right) \alpha^2\mu.$$
At $\epsilon_1 = 0.10$, $E_k^{(III)}$ shrinks by **$-44.8\%$** (from $0.01389$ to $0.00767\,\alpha^2\mu$), closing completely into bound Rydberg states at $\epsilon_1 = 0.2234$ (or $\epsilon_2 = 0.2481$, and even lower when attractive $\lambda\phi^4$ is added!). Because of attractive Coulomb Sommerfeld focusing as $\tilde{k} \to 0^+$, $C_{III}$ actually rises slightly from $0.01626$ ($\epsilon_1=0$) to $0.01829$ ($\epsilon_1=0.10$) and $0.02059$ ($\epsilon_1=0.20$) before dropping discontinuously to $0$ at closure — meaning a nonlinear self-gravity PDE must track the moving continuum momentum $\tilde{k}_*(\epsilon)$ and wavelength $\lambda = 2\pi/\tilde{k}_* \to \infty$!

---

## 3. Front 3 — Executable Numerical & PDE Artifact Traps (Wave-2 GPU Survival Gates)

### 3.1 Trap 3A — Missing Horizon Sink & Box/Sponge Standing-Wave Resonances
Our 1D radial time-domain Bogoliubov PDE solver independently reproduces both analytic FGR rates in matched reference boxes (**Process I: PDE/FGR = `1.0057`; Process III: PDE/FGR = `0.9957`**) and demonstrates two lethal GPU failure modes:
1. **Fake Process I Runaway Without Kerr Horizon Sink:** At $\epsilon = 0.06, \alpha = 0.10, a_* = 0.95$, a pure Schrödinger–Poisson PDE (missing $\Gamma_{100}^{\rm abs}$) produces an **unphysical exponential runaway** of $|100\rangle$ at rate $+1.629\times 10^{-5}\,\alpha^2\mu$, whereas including the exact Kerr sink ($\tilde{\Gamma}_{100}^{\rm abs} = 0.02769$) **kills it instantly** at $-2.767\times 10^{-2}\,\alpha^2\mu$ (a factor of $1,700\times$ opposite-sign error!).
2. **Process III Continuum Wavelength ($\lambda = 12\pi a_0 = 37.7\,a_0$) Box-Reflection Swing:** Shrinking $R_{\rm max}$ to typical 3D GPU box half-widths causes massive fake rate swings purely from boundary reflections:

| Box / Sponge Configuration | $R_{\rm max}\,(a_0)$ | $w_{\rm sponge}\,(a_0)$ | PDE / Exact FGR Ratio | Rate Error |
| :--- | :---: | :---: | :---: | :---: |
| `HardWall_R30_no_sponge` | 30.0 | 0.0 | $+0.1585$ | **$-84.1\%$** |
| `Small_GPU_R25_thin_sponge` | 25.0 | 5.0 | $+1.9047$ | **$+90.5\%$** |
| `Small_GPU_R30_thin_sponge` | 30.0 | 5.0 | $+0.3068$ | **$-69.3\%$** |
| **`Medium_GPU_R35_thin_sponge`** | **35.0** | **5.0** | **$+2.6498$** | **$+165.0\%$** |
| `Medium_GPU_R45_sponge8` | 45.0 | 8.0 | $+1.2200$ | $+22.0\%$ |
| `Large_GPU_R60_sponge15` | 60.0 | 15.0 | $+0.9220$ | $-7.8\%$ |
| `Matched_Reference_R180_w60` | 180.0 | 60.0 | **$+0.9957$** | **$-0.4\%$** |

Moving $R_{\rm max}$ by just $5\,a_0$ (from $30\,a_0$ to $35\,a_0$) flips the measured Process III Auger rate by **$8.6\times$**!

### 3.2 Trap 3B — 3D Poisson Kernel Audit ($48^3$, $L = 32\,a_0$, Pure $|211\rangle$)
Testing a pure axisymmetric $|211\rangle$ cloud (exact $J_{211,211} = 0.18515625$, exact $m=4$ anisotropy $= 0$) with uniform cubic-spline circular sampling at $r=4\,a_0$ and $r=10\,a_0$:

| 3D Poisson Kernel Method | $J_{211,211}$ Error | Spurious $m=4$ Anisotropy ($r=4\,a_0$) | Spurious $m=4$ Anisotropy ($r=10\,a_0$) |
| :--- | :---: | :---: | :---: |
| `Periodic_FFT_unpadded` | **$-45.80\%$** | $6.29 \times 10^{-5}$ | **$1.37 \times 10^{-2}$** |
| **`Truncated_R_eq_L_unpadded`** *(Codex R3 bug)* | **$+50.70\%$** | $4.50 \times 10^{-5}$ | **$1.66 \times 10^{-2}$** |
| `Truncated_R_eq_L_over_2_unpadded` | $-0.22\%$ | $1.06 \times 10^{-5}$ | $4.04 \times 10^{-3}$ |
| **`Exact_Hockney_Eastwood_2N_padded`** | **$-0.09\%$** | **$1.68 \times 10^{-6}$** | **$9.26 \times 10^{-7}$** |

Exact $2N$-padded Hockney–Eastwood beats unpadded $R_{\rm trunc}=L$ by **$560\times$** in self-gravity energy accuracy and **$18,000\times$** in azimuthal symmetry preservation!

### 3.3 Trap 3C — 3D Cartesian Pixelation Near $r=0$ & Dynamic-Range Impossibility
At $\alpha = 0.10$, $\lambda(|k33\rangle)/r_+ = 37.7\,a_0 / 0.013\,a_0 \approx \mathbf{2,900}$, making simultaneous direct resolution of $r_+$ and outgoing continuum waves impossible on any uniform Cartesian 3D GPU grid ($> 10^{12}$ voxels). Even resolving $|100\rangle$ ($\text{FWHM} = 1.386\,a_0$) suffers severe pixelation blunting of $|\psi_{100}(0)|^2$ (which sets $\Gamma_{100}^{\rm abs} = A_H |\psi_{100}(0)|^2$):

| Grid Spacing $\Delta x / a_0$ | Cells per $\|100\rangle$ FWHM | $E_{100}$ Error | $\langle -1/r \rangle_{100}$ Error | Peak $\|\psi_{100}(0)\|^2$ Error |
| :---: | :---: | :---: | :---: | :---: |
| 1.000 | 1.4 | $-17.0\%$ | $-19.5\%$ | **$-81.7\%$** |
| 0.500 | 2.8 | $-5.5\%$ | $-5.9\%$ | **$-57.8\%$** |
| 0.250 | 5.5 | $-1.5\%$ | $-1.6\%$ | **$-35.1\%$** |
| 0.125 | 11.1 | $-0.4\%$ | $-0.4\%$ | $-19.5\%$ |

### 3.4 Pre-Armed Wave-2 Mandatory GPU Survival Gates (6 Rejection Criteria)
Any Wave-2 3D GPU claim of nonlinear Gravitational Auger dynamics MUST pass ALL SIX gates or be rejected as numerical artifact:
1. **Gate G1 (Free-Space Poisson):** Must use exact $2N$-padded Hockney–Eastwood (NEVER unpadded periodic or $R_{\rm trunc}=L$), verified to $|J_{211,211} - 0.185156| < 1\%$ and $m=4$ anisotropy $< 10^{-4}$ at $r = 10\,a_0$.
2. **Gate G2 (Symmetry Null Test):** Evolving pure $|211\rangle$ (zero seed) must preserve $N_{m\neq 1}/N_{\rm tot} < 10^{-10}$ over the full run; any growth of $m=0,2$ from pure $|211\rangle$ proves lattice/aliasing seeding.
3. **Gate G3 (Kerr Horizon Accounting):** Any Process I ($|100\rangle$) run MUST explicitly inject the exact Kerr Leaver damping $\Gamma_{100}^{\rm abs}(\alpha, a_*)$ and verify that realistic $\epsilon \le 0.1$ decays rather than runs away; any Process II claim MUST verify that the subgrid $r=0$ horizon sink reproduces the exact Whittaker/relativistic $s$-wave absorption flux rather than an uncalibrated grid-cell sponge.
4. **Gate G4 (Continuum Box/Sponge Convergence):** For Process III ($\lambda = 37.7\,a_0$), must run at least two box sizes with $R_{\rm max} \ge 60\,a_0$ and $w_{\rm sponge} \ge 15\,a_0$ (or spherical/radial spectral hybrid) and verify $< 10\%$ rate shift between box sizes!
5. **Gate G5 (Near-Origin Resolution Convergence):** Must demonstrate $< 2\%$ convergence in $E_{100}$ ($\Delta x \le 0.25\,a_0$ if $|100\rangle$ is active) and $< 1\%$ convergence in $E_{211}, E_{322}$ across two resolutions.
6. **Gate G6 (Signed Conservation Audit):** Track signed total mass $\Delta M + M_{\rm escaped} + M_{\rm hor} = 0$, signed angular momentum $\Delta L_z + L_{z,\rm escaped} + L_{z,\rm hor} = 0$, and signed energy balance to $< 10^{-3}$ relative error.

---

## 4. Front 4 — Regge-Plane Evolution & Real Observational BH Confounders

### 4.1 Coupled 2-Level Evolution: Regge Spin-Down Is Nearly Unchanged; CW GW Strain Is Crushed
Integrating the stiff log-time coupled ODEs for $(a_*(t), \epsilon_{211}(t), \epsilon_{322}(t))$ ($M = 15\,M_\odot$, $a_{*,0} = 0.95$, vacuum seed $N_0 = 1$, including exact Process II + III + GW annihilation) yields:

| $\alpha$ | $a_{\rm fin}$ (OFF, $10^8\,\text{yr}$) | $a_{\rm fin}$ (ON, $10^8\,\text{yr}$) | $\Delta a_*^{\rm Auger}$ | $\epsilon_{211}$ (OFF) | $\epsilon_{211}$ (ON) | CW Strain Ratio $h_{\rm ON}/h_{\rm OFF}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **0.06** | 0.2366 | 0.2366 | **$0.0000$** | $4.24 \times 10^{-2}$ | $1.55 \times 10^{-5}$ | **$3.64 \times 10^{-4}$** |
| **0.10** | 0.3846 | 0.3555 | **$-0.0292$** | $2.25 \times 10^{-3}$ | $1.13 \times 10^{-10}$ | **$5.02 \times 10^{-8}$** |
| 0.15 | 0.2934 | 0.2934 | $0.0000$ | absorbed ($<10^{-70}$) | absorbed ($<10^{-70}$) | (both on $\|322\rangle$ line) |
| 0.20 | 0.3846 | 0.3846 | $0.0000$ | absorbed | absorbed | (both on $\|322\rangle$ line) |
| 0.30 | 0.5505 | 0.5505 | $0.0000$ | absorbed | absorbed | (both on $\|322\rangle$ line) |

*(Identical $\Delta a_*^{\rm Auger} = 0.0000$ at $t = 10^{10}\,\text{yr}$ for $\alpha \in [0.15, 0.30]$!)*  
**Crucial First-Principles Result:**
- Because Process II returns $m=0$ bosons to the BH while Process III ejects $m=+3$ to infinity, Gravitational Auger **never reverses BH spin-down**. On the $|211\rangle$ Regge line it leaves $a_{\rm fin}$ unchanged to $< 0.03$ (actually *accelerating* $|322\rangle$ onset slightly at $\alpha=0.10$ via pre-seeding, giving $\Delta a_* = -0.0292$!).
- Even on the $|322\rangle$ Regge line at $\alpha \ge 0.15$ for stellar-mass BHs, the Auger-capped mass $\epsilon_2^{\rm cap} \sim 1.6\sqrt{2\tilde{r}_+\alpha - a_*}\alpha^3$ still spins the BH all the way down to $a_{*,322}$ in $\ll 10^8\,\text{yr}$!
- What Gravitational Auger **genuinely crushes** is the **post-saturation $|211\rangle$ cloud mass and continuous GW strain** ($h_{\rm ON}/h_{\rm OFF} = 3.6\times 10^{-4}$ at $\alpha=0.06$ and $5.0\times 10^{-8}$ at $\alpha=0.10$!).

### 4.2 Quantitative Astrophysical Confounder & Mimic Budget

| Confounder / Mimic | Quantitative Magnitude | Assumptions Satisfied | Conclusion Refuted / Masked | Survival Condition |
| :--- | :--- | :--- | :--- | :--- |
| **X-ray CF vs Fe-K$\alpha$ spin discrepancy** | GRO J1655-40: $\Delta a_* \ge 0.20$; 4U 1543-47: $\Delta a_* = 0.50$; $f_{\rm col} \in [1.4,1.9]$: $\Delta a_* \sim 0.20$ | Real published X-ray binary BH spins | Completely swamps $\|\Delta a_*^{\rm Auger}\| \le 0.03$ by **$7\times$–$17\times$**! | Regge-plane BH spins cannot test Auger ON vs OFF. |
| **Distance / BH mass revisions** | Cyg X-1 ($14.8 \to 21.2\,M_\odot$, $+43\%$ shift in $\alpha$); M33 X-7 ($15.65 \to 11.4\,M_\odot$, $-27\%$) | Gaia/VLBI parallax & stellar-wind modeling | Shifts inferred exclusion band in $\mu$ by $30\text{–}43\%$, dwarfing any subtle Regge edge shift. | Requires Gaia/VLBI-anchored BH masses + joint hierarchical systematics marginalization. |
| **Eddington / Salpeter accretion spin-up** ($t_{\rm Sal} = 45\,\text{Myr}$) | Beats $\|211\rangle$ SR for $\alpha < 0.018$ ($10\,M_\odot$) or $\alpha < 0.106$ ($10^8\,M_\odot$); beats $\|322\rangle$ SR for $\alpha < 0.111$ ($10\,M_\odot$) or $\alpha < 0.383$ ($10^8\,M_\odot$) | Standard thin-disk radiative efficiency $\eta=0.1$ | Mimics a cutoff of $\|322\rangle$ Regge spin-down for SMBHs ($M \ge 10^6\,M_\odot$) and low-$\alpha$ stellar BHs **without** Gravitational Auger! | Must restrict Regge tests to low-accretion / isolated / dormant BHs (e.g. Gaia BH1–BH3, EHT M87\*). |
| **GWTC-3/4 BBH spin priors & 2G hierarchical mergers** | Single-event $\sigma(\chi_1) \sim 0.30\text{–}0.50$; 2G merger remnants born at $a_* \approx 0.69$ | Standard LVK parameter estimation & dense-cluster dynamics | Re-populates the Regge exclusion zone with young spinning BHs regardless of superradiance or Auger. | Only population-level upper-envelope spin bounds with 2G mixture modeling + independent CW GW searches can probe cloud survival. |
| **Binary companion tidal disruption** ($\eta_{\rm tid} = q(4a_0/R_{\rm bin})^3$) | Wide/X-ray binaries (Cyg X-1, M33 X-7, Gaia BH1/3): $\eta_{\rm tid} \sim 10^{-16}\text{–}5\times 10^{-9}$ at $\alpha \ge 0.05$ (safe off-resonance); **LVK $30+30\,M_\odot$ BBH at $f_{\rm GW}=1\,\text{Hz}$:** $\eta_{\rm tid} = 0.61$ ($\alpha=0.15$) to $441$ ($\alpha=0.05$) | Newtonian quadrupole tidal field | **In late LVK BBH inspirals**, tidal ionization destroys clouds ($r_c/R_{\rm bin} \sim 0.8\text{–}7.6$) independently of Auger, mimicking Auger cloud-depletion null results! | To isolate Gravitational Auger cloud depletion from binary tidal ionization, target **isolated** galactic BHs in all-sky CW GW searches (not late-stage compact inspirals). |
