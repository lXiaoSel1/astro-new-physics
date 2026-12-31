# Paper A-I Theory Suite (Round 5 — Zero-Counterexample Closure): Identifiability, Non-Identifiability Obstructions, and Exact Diagnostics for Non-Monotonic Dark Lenses in Unresolved Microlensing

- **Track / Seat**: Track A (`track-A-hollow-gaia`) — Seat A3 (Paper A-I: Mathematical Microlensing Identifiability Theory, target venue: MNRAS / PRD)
- **Date (UTC)**: `2026-12-30`
- **Verification Script & Live JSON**: `round5_theorem_verify.py` $\to$ `round5_theorem_verify_results.json` (CPU-only, $\le 2$ threads; all Wave 1–4 files preserved untouched)
- **Scope Separation**: This standalone theoretical paper establishes the exact mathematical identifiability theorems, non-identifiability counterexamples, radial fold topology, finite-source/grazing-occultation polarity laws, and domain-bounded confusion maps for unresolved photometric–astrometric microlensing. Real Gaia DR4 observational profiling and exclusions belong strictly to the companion observational manuscript (Paper A-II); no observational detection or Gaia exclusion bound is claimed here.

---

## Executive Summary of Round 5 Zero-Counterexample Closure

Following Codex Round 2 (`codex_audit_round2_gpt63_astra_max_20261230.md`, §§A.1–A.5, A.10 & §4.2 Priority 2), we absorb every mathematical counterexample directly into the theorem architecture — transforming local Area Closure from an overclaimed single-image certificate into a sharper, deeper **Fundamental Identifiability Theory of Unresolved Microlensing**:

1. **Theorem 1A (Forward Single-Image Laws & Repaired Regularity)**: Establishes $\mathcal{N}(u) \equiv A - (1+g)^2 = u(1+g)g' = \frac{2(\kappa-\bar\kappa)}{(1-\bar\kappa)^2\lambda_r}$ and exact algebraic tomography $\kappa = \frac{1}{2}[1 + \frac{g}{1+g} - \frac{1+g}{A}]$ on any transparent, unblended, dark, axisymmetric single-image positive-parity branch; explicitly demotes subinterval Area Closure $\sup_{[u_1,u_2]}|\mathcal{I}_{\rm 1-img}(u_1,u_2)| = \sup F - \inf F = 0$ to a **strictly necessary consistency condition**; and repairs the monotonicity lemma to require global monotonicity (or local absolute continuity with $\kappa' \le 0$ a.e., excluding upward jump discontinuities).
2. **Theorem 1B (Fundamental Local Non-Identifiability Obstructions — Absorbing Counterexamples A1 & A2) & Corollary 1C (Global Wing-Continuation Sufficiency)**:
   - Reproduces and verifies to $8.9\times 10^{-16}\text{--}1.2\times 10^{-14}$ an **exact transparent, dark, axisymmetric, nonnegative-$\kappa$ 3-image lens** satisfying $\mathcal{I}_{\rm 1-img}(u_1, u_2) \equiv 0$ on every subinterval of $[0.49, 0.51]$ with fake $\mathcal{N} = +20/9 > 0$ — and explicitly constructs its **global $C^1$ nonnegative finite-mass completion** on $x \in [0, \infty)$ ($\inf_{x\ge 0}\kappa(x) = 0$, rescaled to $M_{\rm tot} = 1$).
   - Incorporates the **single-trajectory non-axisymmetric jet invariance** $\delta\psi(x,y) = \epsilon[y-Y(x)]^3 h(x,y)$ (reducing to $\epsilon(y-b)^3 h$ on straight lines $y=b \neq 0$) and **affine uniform-core finite-source invariance**.
   - **Proves Corollary 1C**: Under finite-mass axisymmetric regularity **$u \in C^1(\mathbb{R})$ across $x = 0$** (equivalently $\kappa \in C^0([0,\infty))$ with $m(0^+) = \lim_{x\to 0^+} m(x)/x = 0$), continuous caustic-free and jump-free continuation from the weak-field asymptotic single-image wing $u \to \infty$ down to $u_0 > 0$ **does** rigorously certify $N_{\rm img}(u) \equiv 1$ with positive parity ($\lambda_t > 0, \lambda_r > 0$) — explaining why the 3-image mimic of Theorem 1B is topologically forced to cross an outer radial fold caustic at $\tilde{u}_{\rm outer} = +0.20197 > 0.16128$ upon exiting to $u \to \infty$ (with explicit origin-singularity counterexamples and discrete-cadence caveat).
3. **Theorem 2 (Generic Isolated Radial Fold Criterion)**: Explicitly requires $u'(x_r) = 0$, **$u''(x_r) \neq 0$** (excluding cubic inflections such as $u(x) = 0.5 + 0.2(x-1)^3$), $\lambda_t(x_r) \neq 0$, an isolated fold, consistent signed source-direction convention ($x_r/u_r > 0$ vs. $< 0$), and explicit pre-existing image multiplicity $N_{\rm pre}$ for centroid-jump ordering.
4. **Theorem 3A (Strict Transparency) & Theorem 3B (Exact Grazing-Occultation Sign Reversal & Limb-Darkening Law)**:
   - Tightens universal negative polarity $g_{\rm FS}(0; I) < 0$ strictly to **$R_{\rm occ} < R_{\rm crit}(\rho_*) \equiv \frac{\sqrt{4+\rho_*^2}-\rho_*}{2}$**.
   - Derives the exact grazing susceptibility at $R_{\rm occ} = R_{\rm crit}(\rho_*)$ for arbitrary circular profiles $I(r)$, specializing to $g_{\rm grazing}^{\rm unif}(\rho_*) = -s^{-2} + \frac{R_{\rm crit}[A_{\rm PSPL}(\rho_*)-1]}{4s}$ ($+0.823892$ at $\rho_*=0.10$, $-0.123301$ at $\rho_*=0.50$), solves the exact sign-reversal radius $\rho_{*,\rm flip}(\Gamma)$ to 12 digits ($\rho_{*,\rm flip}(0) = 0.313171217313$), and proves that **any limb-vanishing profile ($I(\rho_*) = 0$, e.g. $\Gamma = 1$) eliminates the first-order grazing sign reversal completely** (leaving a vanishing $O(\sqrt{u_0/\rho_*})$ boundary layer).
5. **Domain-Bounded Confusion Map, Full-Domain Repaired Spline ($\le 1.04\times 10^{-5}$), Caveated 3-Tier SNR Ladder & Verified 9-Paper Bibliography**: Restricts the $\ge 0.504$ Area-Closure benchmark strictly to $\rho_* \in [0.25, 2.0]$ while tabulating exact decay at $\rho_* = 3.0$ (`0.20186 / 0.40331`) and $\rho_* = 4.0$ (`0.01799 / 0.03589`); repairs the FSPL spline with a log-limb `72x280` bicubic grid over $z \in [0.002, 160]$ audited at Codex's probe points ($\le 4.8\times 10^{-7}$) and 5,000 adversarial full-domain points (true worst case $|dA| = 1.04\times 10^{-5}$, $|dg| = 7.88\times 10^{-7}$); and cites all 9 primary references accurately.

---

## 1. Setup & Repaired Monotonicity Regularity Lemma

Let an axisymmetric dark ($f_L = 0$) gravitational lens of total mass $M$ have nonnegative locally integrable dimensionless convergence $\kappa: [0, \infty) \to [0, \infty)$ with finite normalized total mass $\int_0^\infty 2 x \kappa(x)\,dx = 1$, enclosed cylindrical mass fraction $m(x) = \int_0^x 2 x'\kappa(x')\,dx'$, and mean interior convergence $\bar{\kappa}(x) = m(x)/x^2$. The odd radial lens mapping $u(x) = -u(-x)$ and Jacobian eigenvalues are:
$$u(x) = x\big(1 - \bar{\kappa}(x)\big), \qquad \lambda_t(x) = \frac{u(x)}{x} = 1 - \bar{\kappa}(x), \qquad \lambda_r(x) = u'(x) = 1 + \bar{\kappa}(x) - 2\kappa(x), \tag{1}$$
with $\bar{\kappa}'(x) = \frac{2}{x}[\kappa(x) - \bar{\kappa}(x)]$ wherever $\kappa$ is continuous (and a.e. in general). For an unresolved point source at $\vec{u}(t)$ ($u = |\vec{u}| > 0$) with flux-weighted centroid shift $\Delta\vec{\theta}(t) = \theta_{\rm E}[\bar{\vec{x}}(t) - \vec{u}(t)]$, define:
$$g(u) \equiv \frac{\Delta\vec{\theta}(t)\cdot\hat{u}(t)}{\theta_{\rm E}\,u(t)}, \qquad \mathcal{C}(t) \equiv \Delta\vec{\theta}(t) \times \hat{u}(t), \qquad F(u) \equiv u^2\big(1 + g(u)\big)^2 - 2\int_{u_a}^u v\,A(v)\,dv. \tag{2}$$

### Lemma 1 (Sharp Regularity for Shell Excess $\Rightarrow$ Mass-Profile Non-Monotonicity)
1. **Projected 2D Non-Monotonicity**: If $\kappa: [0, \infty) \to [0, \infty)$ is **monotonically non-increasing** ($\kappa(x_1) \ge \kappa(x_2)$ for all $0 \le x_1 \le x_2$; equivalently, if $\kappa$ is locally absolutely continuous on $(0,\infty)$ with $\kappa'(x) \le 0$ a.e. — **explicitly excluding upward jump discontinuities**), then for all $x > 0$,
   $$\bar{\kappa}(x) = \frac{2}{x^2}\int_0^x x'\kappa(x')\,dx' \ge \frac{2}{x^2}\int_0^x x'\kappa(x)\,dx' = \kappa(x) \quad \Longrightarrow \quad \kappa(x) - \bar{\kappa}(x) \le 0.$$
   *(Counterexample demonstrating why $\kappa' \le 0$ a.e. alone is insufficient: the upward step profile $\kappa(x) = 0.2$ on $[0,1)$, $0.6$ on $[1,2]$, $0$ on $(2,\infty)$ satisfies $\kappa'(x) = 0 \le 0$ a.e., yet at $x = 1.5$ has $\kappa(1.5) = 0.6000 > \bar{\kappa}(1.5) = 0.422222$, verified in `round5_theorem_verify.py`.)*
2. **Spherical 3D Non-Monotonicity (No Differentiability Needed)**: If a spherically symmetric 3D density $\rho: [0, \infty) \to [0, \infty)$ is monotonically non-increasing, then for any $0 \le x_1 < x_2$ and every $z \ge 0$, $\rho(\sqrt{x_1^2+z^2}) \ge \rho(\sqrt{x_2^2+z^2})$, so integrating $\Sigma(x) = 2\int_0^\infty \rho(\sqrt{x^2+z^2})\,dz$ yields $\Sigma(x_1) \ge \Sigma(x_2)$ directly.
3. **Strict Hierarchy & Local Unidentifiability**:
   $$\underbrace{\exists\,x>0:\;\kappa(x) > \bar{\kappa}(x)}_{\text{(S) Shell Excess}} \;\Longrightarrow\; \underbrace{\kappa\text{ is NOT monotonically non-increasing}}_{\text{(M2)}} \;\Longrightarrow\; \underbrace{\rho\text{ is NOT monotonically non-increasing}}_{\text{(M3, if spherical)}}.$$
   A weak local outer ring bump where $\kappa$ increases on a short interval while keeping $\kappa(x) \le \bar{\kappa}(x)$ everywhere does not trigger (S) and remains unidentifiable by the sign criteria below.

---

## 2. Theorem 1A, Theorem 1B & Corollary 1C — Single-Image Diagnostics vs. Fundamental Identifiability Limits

### Theorem 1A (Exact Forward Laws on a Single-Image Positive-Parity Branch)
*Let a transparent ($R_{\rm occ}=0$), unblended ($f_S = 1, f_L = 0$), dark, axisymmetric point-source lens map an open source interval $I_u = (u_a, u_b) \subset (0, \infty)$ diffeomorphically onto a single positive-parity image branch $x: I_u \to (x_a, x_b)$ ($N_{\rm img}(u) \equiv 1$, $\lambda_t(x) = 1 - \bar{\kappa}(x) > 0$, $\lambda_r(x) = u'(x) > 0$). Then:*
1. **Strictly Necessary Consistency Conditions**:
   $$\mathcal{C}(t) \equiv 0, \qquad 1 + g(u) > 0, \qquad \sup_{[u_1, u_2] \subset I_u}\big|\mathcal{I}_{\rm 1-img}(u_1, u_2)\big| = \sup_{I_u} F - \inf_{I_u} F \equiv 0, \tag{3}$$
   *where $\mathcal{I}_{\rm 1-img}(u_1, u_2) \equiv F(u_2) - F(u_1) = \big[u^2(1+g(u))^2\big]_{u_1}^{u_2} - 2\int_{u_1}^{u_2} u\,A(u)\,du$. Taking the subinterval supremum $\sup F - \inf F$ eliminates accidental sign-cancellation zeros such as $\mathcal{I}_{\rm 1-img}^{\rm BH}(0.25, 1.31679) = +2.22\times 10^{-16}$.*
2. **Exact Differentiation-Free Shell-Excess Equivalence**: Defining $\mathcal{N}(u) \equiv A(u) - (1 + g(u))^2$,
   $$\boxed{\mathcal{N}(u) = u\big(1 + g(u)\big)\,g'(u) = \frac{2\big[\kappa(x) - \bar{\kappa}(x)\big]}{\big[1 - \bar{\kappa}(x)\big]^2\,\lambda_r(x)} \quad \Longrightarrow \quad \operatorname{sgn}\mathcal{N}(u) = \operatorname{sgn}g'(u) = \operatorname{sgn}\big[\kappa(x) - \bar{\kappa}(x)\big].} \tag{4}$$
3. **Conditional Algebraic Inverse Tomography**: Conditioned on independent knowledge that $N_{\rm img} \equiv 1$ on $I_u$,
   $$\boxed{x(u) = u\big(1 + g(u)\big), \qquad \bar{\kappa}(x) = \frac{g(u)}{1 + g(u)}, \qquad \kappa(x) = \frac{1}{2}\!\left[1 + \frac{g(u)}{1 + g(u)} - \frac{1 + g(u)}{A(u)}\right].} \tag{5}$$

*Crucial Warning*: Eq. (3) is **strictly a necessary consistency condition**, NEVER a sufficient certificate for $N_{\rm img} = 1$, axisymmetry, or point-source validity. Applying Eq. (5) blindly to a 2-image BH at $u = 0.30$ yields fake $\kappa_{\rm rec} = +0.4472 > \bar{\kappa}_{\rm rec} = +0.3236$ despite true $\kappa \equiv 0$; conversely, unsubtracted background blending $f_S < 1$ breaks Eq. (3) even on a genuine thick hollow shell ($\max|\mathcal{I}(0,3)| = 0.3742$ at $f_S = 0.85$; $0.7827$ at $f_S = 0.70$).

---

### Theorem 1B (Fundamental Local Non-Identifiability Obstructions of Unresolved Microlensing)
*On any bounded open observation window $I_u \subset (0, \infty)$ along a single trajectory (even non-radial, $u_0 > 0$), exact unresolved photometry $A(u)$ and astrometry $\Delta\vec{\theta}(u)$ satisfying $\mathcal{C}(t) \equiv 0$, $1+g(u) > 0$, and $\sup_{[u_1,u_2]\subset I_u}|\mathcal{I}_{\rm 1-img}(u_1, u_2)| \equiv 0$ CANNOT locally certify image multiplicity $N_{\rm img} = 1$, global circular symmetry, or point-source size $\rho_* = 0$. Specifically:*

1. **Exact Three-Image Area-Closure Mimic & Global Nonnegative Finite-Mass Realization**:
   For three same-side positive-radius images $0 < x_1(u) < x_2(u) < x_3(u)$ with alternating parities $(+, -, +)$ ($x_1' > 0, x_2' < 0, x_3' > 0$), the unresolved magnification and flux-weighted centroid obey:
   $$A(u) = \frac{1}{2u}\frac{d}{du}\!\left(x_1^2 - x_2^2 + x_3^2\right), \qquad A(u)\,\bar{x}(u) = \frac{1}{3u}\frac{d}{du}\!\left(x_1^3 - x_2^3 + x_3^3\right). \tag{6}$$
   Hence imposing the two algebraic conservation laws
   $$x_1^2 - x_2^2 + x_3^2 = X(u)^2 + C_2, \qquad x_1^3 - x_2^3 + x_3^3 = X(u)^3 + C_3 \tag{7}$$
   for any smooth strictly increasing pseudo-image function $X(u)$ forces $A(u) \equiv X(u) X'(u)/u$ and $\bar{x}(u) \equiv X(u)$ identically — hence **$\mathcal{I}_{\rm 1-img}(u_1, u_2) \equiv 0$ on every subinterval $[u_1, u_2] \subset I_u$** — despite $N_{\rm img}(u) = 3$!
   - **Verified Explicit Construction (`round5_theorem_verify.py`, Test 1B; following Codex Counterexample A1)**: Choosing $X(u) = \frac{7}{3} + \frac{36}{7}(u - \frac{1}{2})$, $x_1(u) = 2u$, $C_2 = \frac{5}{9}$, $C_3 = \frac{197}{27}$ on $u \in [0.49, 0.51]$ (2,001 points) yields at $u = \frac{1}{2}$: $(x_1, x_2, x_3) = (1, 2, 3)$, $(x_1', x_2', x_3') = (2, -2, 2)$, $A = 24$, $1+g = \frac{14}{3}$, **$\mathcal{N} = +\frac{20}{9} > 0$**, with strictly positive convergence on all three branches:
     $$\min\kappa_1 = 0.5000, \qquad \min\kappa_2 = 1.1053, \qquad \min\kappa_3 = 0.6373,$$
     and numerical residuals $|A - X X'/u| \le 1.07\times 10^{-14}$, $|\bar{x} - X| \le 8.88\times 10^{-16}$, $\sup|\mathcal{I}_{\rm 1-img}| = 1.24\times 10^{-14}$.
   - **Explicit Global $C^1$ Nonnegative Finite-Mass Completion**: Connecting the three branches on $[0, \infty)$ via $m(x) = \frac{1}{2}x^2$ on $[0, 1.02]$, $C^1$ Hermite cubics on the gaps $[1.02, x_2(0.51)]$ and $[x_2(0.49), x_3(0.49)]$, and smooth exponential exterior saturation $m(x) = M_{\rm tot} - (M_{\rm tot} - m_3)e^{-\alpha(x-x_3)}$ ($M_{\rm tot} = 10.0$), then rescaling lengths by $M_{\rm tot}^{-1/2}$ to unit total mass $M = 1$, gives a **globally valid transparent, dark, axisymmetric $C^1$ lens with $\kappa(x) > 0$ for all finite $x \ge 0$ and $\inf_{x\ge 0}\kappa(x) = 0$**, whose rescaled 3-image mimic window is $\tilde{u} \in [0.15495, 0.16128]$. *(Note: In this construction, $\kappa_2 \ge 1.1053 > \bar{\kappa}$ already implies the underlying 3-image lens IS itself non-monotonic — yet its inverse-tomography reconstruction Eq. (5) recovers a completely spurious single-image profile $X(u)$ instead of the true 3-branch density!)*
2. **Single-Trajectory Non-Axisymmetric Jet Invariance (Following Codex Counterexample A2)**:
   Given any smooth axisymmetric lens with $\kappa > 0$ along a smooth non-radial image curve $y = Y(x)$ (specializing to straight lines $y = b \neq 0$ inside a uniform core), adding the compactly supported potential perturbation
   $$\delta\psi(x, y) = \epsilon\,\big[y - Y(x)\big]^3\,h(x, y), \qquad h \in C_c^\infty(\{\kappa > 0\}), \tag{8}$$
   satisfies $\nabla(\delta\psi) = 0$ and $\nabla\nabla(\delta\psi) = 0$ identically along the entire curve $y = Y(x)$! Verified numerically for $Y(x) \equiv b = 0.5, \epsilon = 0.05, w = 0.4$: on-trajectory $|\delta\kappa| = 0.00\times 10^0$ identically, while off-trajectory $\max|\delta\kappa| = 0.0250 < 0.5$ preserves $\kappa_{\rm tot} > 0$ globally and breaks circular symmetry without altering a single photometric or astrometric measurement along the trajectory.
3. **Affine Uniform-Core Finite-Source Invariance**: A circular finite source of radius $\rho_* > 0$ lying wholly within a locally uniform subcritical core ($\kappa \equiv \kappa_0 < 1$) experiences an affine map $\vec{x}(\vec{u}) = (1-\kappa_0)^{-1}\vec{u}$, so finite-source averaging preserves $A = (1-\kappa_0)^{-2}$, $g = \kappa_0/(1-\kappa_0)$, and exact Area Closure $\mathcal{I}_{\rm 1-img} \equiv 0$ identically (here $\mathcal{N} \equiv 0$).

---

### Corollary 1C (Global Asymptotic Wing-Continuation Sufficiency — What *Does* Certify $N_{\rm img} = 1$)
*Let a transparent, dark, unblended, finite-mass axisymmetric lens ($m(x) \to 1, \kappa(x) \to 0$ as $x \to \infty$) satisfy **origin regularity $u \in C^1(\mathbb{R})$ across $x = 0$** (equivalently continuous convergence $\kappa \in C^0([0, \infty))$ with $m(0^+) = 0$ and $\lim_{x\to 0^+} m(x)/x = 0$, so $u(0) = 0$ and $u'(0) = 1 - \kappa(0)$). Suppose the lens is observed continuously across $[u_0, \infty)$ ($u_0 > 0$) down from the asymptotic weak-field wing ($u \gg 1$, where $u(x) = x - 1/x + o(x^{-1})$ is strictly monotone with $N_{\rm img}(u) = 1$). If $(A(u), g(u))$ remain finite and continuous (zero fold caustics $A(u) < \infty$ and zero jump discontinuities) on $[u_0, \infty)$, then necessarily **$N_{\rm img}(u) \equiv 1$ with strictly positive parity ($\lambda_t > 0, \lambda_r > 0$) on $[u_0, \infty)$**, certifying Theorem 1A (Eqs. 4–5) globally on $[u_0, \infty)$.*

*Proof.* Because $u \in C^1(\mathbb{R})$ is odd, proper ($|u(x)| \to \infty$ as $|x| \to \infty$), and satisfies $u(0) = 0$, the preimage count $N_{\rm img}(u)$ on regular values is locally constant and starts at $N_{\rm img}(u) = 1$ for all $u > U_{\max}$ (with unique image $x(u) > 0$ satisfying $\lambda_t = u/x > 0$ and $\lambda_r = u'(x) > 0$). By the implicit function theorem, $N_{\rm img}(u)$ can change only upon crossing a critical value $u_c = u(x_c)$ ($u'(x_c) = 0$), where $A(u) = \sum_i |\lambda_t(x_i)\lambda_r(x_i)|^{-1}$ diverges as $u \to u_c$ (even at a monotone inflection). Hence finiteness of $A(u)$ on $[u_0, \infty)$ forbids any critical value in $[u_0, \infty)$, keeping $N_{\rm img}(u) \equiv 1$ throughout $[u_0, \infty)$. Moreover, since $u(x(u)) = u \ge u_0 > 0$ and $x(u)$ varies continuously from $x \to +\infty$, $x(u)$ cannot cross $0$ (where $u(0)=0$), so $\lambda_t = u/x > 0$ and $\lambda_r = u'(x) > 0$ persist by continuity on all of $[u_0, \infty)$, certifying the exact positive-parity branch hypotheses of Theorem 1A. $\square$

- **Sharpness of Origin Regularity $u \in C^1(\mathbb{R})$ (Two Explicit Counterexamples if Relaxed)**:
  1. *Central Point Mass + Smooth Halo*: $m(x) = 0.5 + 0.5\frac{x^2}{x^2+1.5^2}$ is $C^\infty$ on $(0, \infty)$ with $\min_{x>0} u'(x) > 1$ and smooth jump-free $(A, g)$ on $[u_0, \infty)$, yet $m(0^+) = 0.5 \neq 0$ forces $N_{\rm img} \equiv 2$ everywhere!
  2. *Fold-Free, Jump-Free $1/x$ Cusp ($m(0) = 0$ yet $\lim_{x\to 0^+} m(x)/x \neq 0$)*: $m(x) = 1 - e^{-x}$ ($\kappa(x) = \frac{1}{2x}e^{-x}$, verified in Test 1B) has $m(0) = 0$, $M = 1$, $\min_{x>0} u'(x) = +1.0025 > 0$ (zero folds!), and **continuous, jump-free** $A(u)$ and $g(u)$ across its pseudo-caustic $u = 1$ ($A(1^-) = A(1^+) = 1.2679$ because the vanishing image $x_- \to 0^-$ carries $\mu_- = |x_-|/(u u') \to 0$ continuously!) — yet at $u = 0.50$ it produces **$N_{\rm img} = 2$ images** ($x_+ = +1.1052, x_- = -0.3455$). Thus $u \in C^1(\mathbb{R})$ across $x = 0$ (ruling out both central point masses and $1/x$ cusps) is sharp and indispensable!

- **Concrete Demonstration on the Global Completion of Theorem 1B**: In our explicit global $C^1$ completion of Codex's 3-image mimic (Test 1B), exiting the rescaled mimic window $[0.15495, 0.16128]$ toward the weak-field wing $\tilde{u} \to \infty$ is **topologically forced** to cross an **outer radial fold caustic at $\tilde{u}_{\rm outer} = +0.20197 > 0.16128$** (at $\tilde{x}_{\rm outer} = 0.47785$) and, moving inward, an **inner radial fold caustic at $\tilde{u}_{\rm inner} = +0.11559 < 0.15495$** (at $\tilde{x}_{\rm inner} = 0.79851$).
- **Observational Caveat**: Real surveys sample $u(t)$ at discrete epochs $\{t_i\}$ with finite source size $\rho_* > 0$; a narrow caustic spike falling entirely inside a cadence gap (or heavily blurred by large $\rho_*$) could evade visual caustic detection, so practical certification requires upper bounds on missed caustic widths relative to cadence.
- **Note on Exterior Major-Image Photometry & Multi-Ring Alignment (Codex §A.10)**: A sole exterior major image has $A_+(u) = \frac{1}{2}[1 + A_{\rm PSPL}(u)]$, which is photometrically indistinguishable from a 50%-blended PSPL light curve ($f_S = 0.5$) without astrometry or baseline flux constraints; similarly, in a thin spherical shell's 5-image double-Einstein-ring regime ($\frac{1}{\sqrt{2}} < x_s < 1$), the central-image formula $(1 - \kappa_0)^{-2}$ represents only the central image and **not** the total aligned magnification (which diverges along both Einstein rings).

---

## 3. Theorem 2 — Generic Isolated Radial Fold Criterion & Jump Polarity

**Theorem 2 (Generic Isolated Radial Fold Criterion).**
*Let $u(x) = x[1 - \bar{\kappa}(|x|)]$ be $C^2$ near a radial critical radius $x_r \in \mathbb{R}\setminus\{0\}$ mapping to a source position $u_r = u(x_r) > 0$ (signed convention: source along $+\hat{e}_x$, so $x_r/u_r > 0$ denotes a **same-side** image and $x_r/u_r < 0$ denotes an **opposite-side** image). Assume $x_r$ is a **generic isolated radial fold**:*
$$u'(x_r) = 0, \qquad u''(x_r) \neq 0, \qquad \lambda_t(x_r) \equiv \frac{u_r}{x_r} \neq 0, \qquad \{x \neq x_r : u(x) = u_r\text{ and }u'(x)=0\} = \emptyset. \tag{9}$$
*(Requiring $u''(x_r) \neq 0$ explicitly excludes non-fold cubic inflections such as $u(x) = 0.5 + 0.2(x - 1)^3$, which has $u'(1)=0, \lambda_t(1)=+0.5, \min\kappa=0.6197 > 0$ yet remains strictly 1-to-1 with zero pair creation — verified in Test 2.)*

*Then $\lambda_t(x_r) = 1 - \bar{\kappa}(|x_r|) = 2[\kappa(|x_r|) - \bar{\kappa}(|x_r|)]$, and:*
1. **Same-Side vs. Opposite-Side Exact Equivalence**: The diverging fold-caustic image pair forms on the **same side** as the source ($x_r/u_r > 0 \iff \lambda_t(x_r) > 0$, yielding strictly positive caustic-dominated susceptibility $g_{\rm caust} = \frac{x_r - u_r}{u_r} = \frac{\bar{\kappa}(|x_r|)}{1 - \bar{\kappa}(|x_r|)} > 0$) **if and only if** $\kappa(|x_r|) > \bar{\kappa}(|x_r|)$. Every monotonically non-increasing lens ($\kappa \le \bar{\kappa}$) can only produce **opposite-side** folds ($x_r/u_r < 0$, $g_{\rm caust} = -1 - |x_r|/u_r < -1 < 0$).
2. **Centroid Jump Polarity Given Pre-Existing Image Multiplicity $N_{\rm pre}$**: Assume $u$ is globally continuous on $(0, \infty)$ with $u(0^+) \le 0$ and $u(+\infty) = +\infty$. Let $\bar{x}_{\rm pre}$ be the flux-weighted centroid of the $N_{\rm pre}$ non-caustic images on the lower-multiplicity side of $u_r$; then crossing into the caustic side shifts the centroid toward $x_r$ with sign $\operatorname{sgn}(x_r - \bar{x}_{\rm pre})$. In particular, when **$N_{\rm pre} = 1$** on a same-side fold ($x_r > 0, u_r > 0$), the intermediate value theorem forces:
   - **Outer radial fold ($u''(x_r) < 0$)**: the single pre-existing image sits outside $x_r$ ($x_{\rm pre} > x_r$), producing an **inward drop** $g(u_r^-) = g_{\rm caust} < g(u_r^+)$ while remaining strictly positive (e.g., thick shell $x_s = 1.50, \delta = 0.02$: $+0.6728 \to +0.4997$).
   - **Inner radial fold ($u''(x_r) > 0$)**: the single pre-existing image sits inside $x_r$ ($0 < x_{\rm pre} < x_r$), producing an **outward jump** $g(u_r^+) = g_{\rm caust} > g(u_r^-)$ (e.g., $x_s = 1.50, \delta = 0.02$: $+0.3778 \to +0.7715$).
   - Thick shells above $\delta_{\rm crit}(1.5) = 0.2273622379$ (verified in Test 2; e.g., $\delta = 0.35$ has $\min u'(x) = 0.2407696798 > 0$) possess zero folds and operate purely in Theorem 1A's caustic-free regime.

---

## 4. Theorems 3A & 3B — Strict Transparency vs. Exact Grazing-Occultation Sign Reversal

### Theorem 3A (Strict-Transparency Universal Negative-Polarity Law — Generalizing Mao & Witt 1998)
*Let a dark Schwarzschild point-mass lens ($f_L = 0$) with opaque occulter radius $R_{\rm occ}$ satisfy the **strict** transparency inequality:*
$$\boxed{R_{\rm occ} \;<\; R_{\rm crit}(\rho_*) \equiv \frac{\sqrt{4 + \rho_*^2} - \rho_*}{2} < 1,} \tag{10}$$
*so that all rays from a circularly symmetric source $I(\vec{s}) = I(|\vec{s}|) \ge 0$ supported on $[0, \rho_*]$ (finite nonzero lensed flux $D_I > 0$) remain unobstructed in an open neighborhood of $u_0 = 0$. Then:*
$$g_{\rm FS}^{\rm transp}(0;\,I) \equiv \lim_{u_0 \to 0} \frac{\bar{x}(u_0) - u_0}{u_0} = \frac{-2\displaystyle\int_0^{\rho_*} \frac{I(r)}{(r^2 + 4)^{3/2}}\,dr}{\displaystyle\int_0^{\rho_*} I(r)\frac{r^2 + 2}{\sqrt{r^2 + 4}}\,dr} < 0, \qquad \lim_{\rho_*\to 0} g_{\rm FS}^{\rm transp}(0;\,I) = -\frac{1}{4}\;\;(\text{independent of }\Gamma). \tag{11}$$
*Breaking circular source symmetry (e.g., an asymmetric cool starspot) or violating Eq. (10) flips polarity positive.*

### Theorem 3B (Exact Grazing-Occultation Formula & Limb-Darkening Sign-Reversal Criterion — Absorbing Counterexample A3)
*At exact grazing equality **$R_{\rm occ} = R_{\rm crit}(\rho_*)$**, the outermost aligned minor-image ray sits precisely on the occulter rim $|x_-(\rho_*)| = R_{\rm crit}(\rho_*)$. An infinitesimal source displacement $u_0 > 0$ occults a minor-image crescent of width $\Delta r(\theta) = u_0\cos\theta$ ($\theta \in (-\frac{\pi}{2}, \frac{\pi}{2})$) at the extreme source limb $r_s = \rho_*$, where the surface brightness is $I(\rho_*)$, minor-image magnification is $\mu_-(\rho_*) = \frac{1}{2}[A_{\rm PSPL}(\rho_*) - 1]$, and minor-image position is $x_{-,x} = -R_{\rm crit}\cos\theta$. Subtracting the occulted crescent's first-order weighted centroid $\Delta N_{\rm occ} = -\frac{\pi}{2}\rho_* R_{\rm crit} I(\rho_*)\mu_-(\rho_*) u_0$ (while $\Delta D_{\rm occ} = O(u_0)$ enters $\bar{x} = N/D$ only at $O(u_0^2)$) yields the **exact grazing susceptibility for arbitrary circular profiles $I(r)$**:*
$$\boxed{g_{\rm grazing}(I) = g_{\rm FS}^{\rm transp}(0;\,I) + \frac{\pi\,\rho_*\,R_{\rm crit}(\rho_*)\,I(\rho_*)\,\big[A_{\rm PSPL}(\rho_*) - 1\big]}{4\,D_I}, \qquad D_I = 2\pi\int_0^{\rho_*} I(r)\frac{r^2 + 2}{\sqrt{r^2 + 4}}\,dr.} \tag{12}$$
*Two sharp consequences follow immediately:*
1. **Uniform Circular Disk ($\Gamma = 0$, $I(\rho_*) = (\pi\rho_*^2)^{-1}$, $D_I = s/\rho_*$, $s = \sqrt{4 + \rho_*^2}$)**: Eq. (12) reduces identically to Codex's exact grazing formula:
   $$\boxed{g_{\rm grazing}^{\rm unif}(\rho_*) = -\frac{1}{s^2} + \frac{R_{\rm crit}(\rho_*)\,\big[A_{\rm PSPL}(\rho_*) - 1\big]}{4 s}.} \tag{13}$$
   Since $g_{\rm grazing}^{\rm unif} \sim +\frac{1}{8\rho_*} \to +\infty$ as $\rho_* \to 0$ and $\sim -\rho_*^{-2} < 0$ as $\rho_* \to \infty$, there exists a **unique critical sign-reversal radius $\rho_{*,\rm flip}(\Gamma = 0) = 0.313171217313$** ($R_{\rm crit} = 0.8555996772$) below which exact grazing occultation reverses $g$ strictly positive!
2. **Limb-Intensity Criterion for Arbitrary Linear Limb Darkening $\Gamma \in [0, 1]$ ($I(\rho_*) = \frac{1-\Gamma}{\pi\rho_*^2}$)**:
   - For every step-edge limb ($I(\rho_*) > 0$, i.e. $\Gamma < 1$), there is a unique $\rho_{*,\rm flip}(\Gamma) > 0$ below which grazing occultation flips $g_{\rm grazing} > 0$.
   - **If the source surface brightness vanishes continuously at the limb ($I(\rho_*) = 0$, e.g. fully limb-darkened $\Gamma = 1$)**, the first-order crescent term vanishes identically ($\Delta g_{\rm grazing} \equiv 0$, leaving a vanishing non-analytic $+C_{1/2}(\rho_*, \Gamma)\sqrt{u_0/\rho_*}$ boundary layer as $u_0 \to 0^+$), so **$g_{\rm grazing} = g_{\rm FS}^{\rm transp} < 0$ survives at exact grazing equality $R_{\rm occ} = R_{\rm crit}(\rho_*)$ pointwise at any fixed $\rho_* > 0$ as $u_0 \to 0^+$!** *(Non-uniformity caveat: because $C_{1/2}(\rho_*, 1) \propto \rho_*^{-1}$ diverges as $\rho_* \to 0$, the limits $u_0/\rho_* \to 0$ and $\rho_* \to 0$ do not commute; for tiny sources such as $\rho_* = 10^{-3}$, $g(u_0)$ remains positive across a shrinking finite-$u_0$ boundary layer and crosses negative only once $u_0 \lesssim O(\rho_*^3)$.)*

#### Numerical Verification of Theorem 3B (`round5_theorem_verify.py`, Test 3 — Cancellation-Free Direct Quadrature)

| $\Gamma$ | $\rho_*$ | $g_{\rm transp}$ (Eq. 11) | $+\Delta g_{\rm cresc}$ | $g_{\rm grazing}$ (Eq. 12) | Direct 2D Err ($u_0/\rho_*=10^{-5} \to 10^{-9}$; ratio) | Critical Sign-Reversal $\rho_{*,\rm flip}(\Gamma)$ |
|---:|---:|---:|---:|---:|---|---:|
| $0.0$ | $0.10$ | $-0.249377$ | $+1.073269$ | **$+0.823892$** | $3.51\times 10^{-7} \to 3.51\times 10^{-11}$ ($9999\times$, $O(u_0)$) | **$0.313171217313$** ($R_{\rm crit}=0.8555996772$) |
| $0.0$ | $0.50$ | $-0.235294$ | $+0.111993$ | **$-0.123301$** | $1.89\times 10^{-7} \to 1.89\times 10^{-11}$ ($10000\times$, $O(u_0)$) | (same $\Gamma=0.0$ curve) |
| $0.3$ | — | — | — | — | — | $0.233963277786$ ($R_{\rm crit}=0.8898374630$) |
| $0.5$ | $0.10$ | $-0.249461$ | $+0.492838$ | **$+0.243378$** | $2.02\times 10^{-3} \to 2.02\times 10^{-5}$ ($100.0\times$, $O(\sqrt{u_0})$) | $0.176207710394$ ($R_{\rm crit}=0.9157697869$) |
| $0.5$ | $0.50$ | $-0.237202$ | $+0.051625$ | **$-0.185577$** | $2.11\times 10^{-4} \to 2.11\times 10^{-6}$ ($100.0\times$, $O(\sqrt{u_0})$) | (same $\Gamma=0.5$ curve) |
| $0.7$ | — | — | — | — | — | $0.112619727090$ ($R_{\rm crit}=0.9452742821$) |
| $0.9$ | — | — | — | — | — | $0.040548150540$ ($R_{\rm crit}=0.9799314227$) |
| $0.99$ | — | — | — | — | — | $0.004223710663$ ($R_{\rm crit}=0.9978903746$) |
| **$1.0$** | $0.10$ | $-0.249532$ | **$0.000000$** | **$-0.249532$** | $3.73\times 10^{-3} \to 3.73\times 10^{-5}$ ($100.0\times$, $O(\sqrt{u_0})$) | **$0$ (Pointwise $<0$ $\forall\,\rho_* > 0$ as $u_0\to 0^+$!)** |
| **$1.0$** | $0.50$ | $-0.238833$ | **$0.000000$** | **$-0.238833$** | $3.92\times 10^{-4} \to 3.92\times 10^{-6}$ ($100.0\times$, $O(\sqrt{u_0})$) | **$0$ (Pointwise $<0$ $\forall\,\rho_* > 0$ as $u_0\to 0^+$!)** |

---

## 5. Domain-Bounded Confusion Map, Full-Domain Repaired Spline & Caveated SNR Ladder

### 5.1 Extended Luminous-Lens + FSPL Confusion Map ($\rho_* \in [0.25, 4.00]$; Test 4)

For a luminous point-mass lens ($f_L \in [0, 1)$) lensing a uniform source of radius $\rho_*$, the positive central susceptibility ($g_{\rm obs}(0) > 0$) lower bound is exact: $f_{L,\min}(\rho_*) = \frac{1}{4}[1 + \rho_*/\sqrt{\rho_*^2+4}] \in (\frac{1}{4}, \frac{1}{2})$. Crucially, **there is NO universal Area-Closure lower bound over all $\rho_* \in (0, \infty)$**: while the anchored maximum stays $\ge 0.50386$ (subinterval supremum $\ge 0.72453$) across the **compact-to-moderate benchmark domain $\rho_* \in [0.25, 2.00]$** on $u \in [0, 3]$, giant sources ($\rho_* \ge 3$) rapidly shrink the Area-Closure residual toward zero!

| $\rho_*$ | $f_{L,\min}$ (exact) | $f_{L,\max}$ ($>2\%$ dip) | Min Anchored $\max_{u\le 3}|\mathcal{I}(0,u)|$ | Min Subinterval $\sup_{u_1,u_2\le 3}|\mathcal{I}(u_1,u_2)|$ | Domain Classification |
|---:|---:|---:|---:|---:|---|
| $0.25$ | $0.2810$ | $0.9141$ | $0.50386$ | $0.72453$ | Benchmark domain ($\rho_* \le 2$) |
| $0.50$ | $0.3106$ | $0.8591$ | $0.56190$ | $0.88421$ | Benchmark domain ($\rho_* \le 2$) |
| $0.80$ | $0.3428$ | $0.8285$ | $0.61871$ | $0.99156$ | Benchmark domain ($\rho_* \le 2$) |
| $1.00$ | $0.3618$ | $0.8191$ | $0.64714$ | $1.03508$ | Benchmark domain ($\rho_* \le 2$) |
| $1.50$ | $0.4000$ | $0.8225$ | $0.67894$ | $1.08082$ | Benchmark domain ($\rho_* \le 2$) |
| $2.00$ | $0.4268$ | $0.8371$ | $0.63998$ | $1.04033$ | Benchmark domain ($\rho_* \le 2$) |
| **$3.00$** | $0.4580$ | $0.8694$ | **$0.20348$** *(Codex $f_L=0.538113$: $0.20186$)* | **$0.37414$** *(Codex: $0.40331$)* | **Giant-source decay** |
| **$4.00$** | $0.4736$ | $0.8917$ | **$0.01799$** *(Codex $f_L=0.632207$: $0.01799$)* | **$0.02802$** *(Codex: $0.03589$)* | **Giant-source decay** |

*(In addition, soft extended monotonic cores such as Plummer $x_c=1.40$ + $\rho_*=0.30\text{--}0.50$ + $f_L = 0.00\text{--}0.04$ achieve $\max|\mathcal{I}| = 0.0564\text{--}0.1009$, and wing ratio $\mathcal{W}_\infty = (A-1)/g^2$ is downgraded due to $f_L=0.5/f_S=0.5$ degeneracy and $u>3$ noise burial. Annual parallax fake-dip threshold remains $\pi_{E,\rm crit}(u_0, t_{\rm E}) = \frac{2 u_0}{|2-u_0^2|(\omega_\oplus t_{\rm E})^2}$.)*

### 5.2 Repaired Full-Domain Bicubic FSPL Spline (`72x280` Log-Limb Grid) & 5,000-Point Adversarial Audit

To eliminate both the logarithmic limb-derivative error near $z = u/\rho_* \to 1^+$ and the premature outer transition at $z = 20$ identified by Codex (§A.5), we construct a split-limb `72x280` bicubic spline in $(\ln\rho_*,\; t_{\rm in} = \ln(1 - z + 10^{-4}))$ for $z \in [0.002, 1]$ and $(\ln\rho_*,\; t_{\rm ex} = \ln(z - 1 + 10^{-4}))$ extending out to **$z_{\max} = 160.0$** (ensuring $u_{\max} \ge 8.0$ even at $\rho_{\min} = 0.05$), evaluated against exact 64-pt cosine-substituted GL (verified against adaptive `quad` to $3.3\times 10^{-12}$ in $A$ and $1.5\times 10^{-13}$ in $g$ at $\rho_* = 0.06, z = 1.001$):

| Audit Probe / Full-Domain Set | Max $|A_{\rm spl} - A_{\rm exact}|$ | Max $|g_{\rm spl} - g_{\rm exact}|$ |
|---|---:|---:|
| Codex Probe 1 ($\rho_* = 0.06, z = 1.001$; previously $8.43\times 10^{-4}$) | **$4.78\times 10^{-7}$** | **$4.02\times 10^{-10}$** |
| Codex Probe 2 ($\rho_* = 0.06, z = 20.0001$; previously $4.57\times 10^{-4}$) | **$3.02\times 10^{-8}$** | **$1.33\times 10^{-7}$** |
| Codex Probe 3 ($\rho_* = 0.05, z = 20.0001$) | **$2.67\times 10^{-8}$** | **$1.98\times 10^{-7}$** |
| Outer Transition ($\rho_* = 0.06, z = 160.001$) | **$1.67\times 10^{-8}$** | **$1.72\times 10^{-8}$** |
| **5,000-pt Adversarial Full-Domain Audit** ($\rho_* \in [0.06, 2.45], u \in [0.005, 12.0], z = u/\rho_* \ge 0.002$, incl. boundaries & $z \in [0.998, 1.002]$) | **$1.04\times 10^{-5}$** *(at $\rho_*=0.097, z=1.00000$)* | **$7.88\times 10^{-7}$** *(at $\rho_*=0.097, z=1.00000$)* |

### 5.3 Caveated Conditional 3-Tier SNR Ladder (Exact QR 5-Param Astrometric Marginalization)

Using the repaired `72x280` bicubic spline and exact QR baseline marginalization over $(\Delta\alpha_0, \Delta\delta_0, \Delta\mu_\alpha, \Delta\mu_\delta, \Delta\varpi)$, conditional Asimov fitting statistics against a 6-parameter twin-color blended FS-BH ($u_0 = 0.55$, 66-month baseline) give:

| Synthetic SNR Tier (5p-Marginalized) | Lens Profile | Phot-Only $\Delta\chi^2$ | Astro-Only $\Delta\chi^2$ | Joint $\Delta\chi^2$ | Cross-Channel Improvement |
|---|---|---:|---:|---:|---:|
| **Tier 1 (Roman / Gaia DR5, $G=14, \theta_{\rm E}=5.53\text{ mas}, t_{\rm E}=400\text{ d}, \sigma_{\rm AL}=0.10\text{ mas}, 1\%$ phot, 80 ep)** | Smooth Boson ($n=1, r_0=1.30$) | $149.2$ | $1.3$ | $531.4$ | **$+381.0$** |
| | Thick Shell ($x_s=1.50, \delta=0.35$) | $26,332.8$ | $1.9$ | $28,811.8$ | **$+2,477.1$** |
| **Tier 2 (Bright Gaia DR4, $G=15.6, \theta_{\rm E}=2.0\text{ mas}, t_{\rm E}=110\text{ d}, \sigma_{\rm AL}=0.25\text{ mas}, 1.5\%$ phot, 70 ep)** | Smooth Boson ($n=1, r_0=1.30$) | $28.1$ | $0.0$ | $51.5$ | **$+23.4$** |
| | Thick Shell ($x_s=1.50, \delta=0.35$) | $5,873.4$ | $0.1$ | $5,960.5$ | **$+87.1$** |
| **Tier 3 (Faint `ULENS-0323`-like DR4, $G=17.2, \theta_{\rm E}=1.6\text{ mas}, t_{\rm E}=119\text{ d}, \sigma_{\rm AL}=0.55\text{ mas}, 2.5\%$ phot, 70 ep)** | Smooth Boson ($n=1, r_0=1.30$) | $10.9$ | $0.0$ | $15.5$ | **$+4.6$** *(5-seed mean $4.15\pm 0.39$)* |

**Explicit Limitations of Synthetic SNR Benchmarks (Codex §A.5)**: (1) These benchmarks use synthetic uniform-random scan times/angles and a simplified equal-weight parallax factor; (2) the 6-parameter mimic fit omits additional physical nuisance freedoms including lens trajectory orientation angle $\phi_\mu$, full orbital microlensing parallax $\vec{\pi}_E$, and unlensed background flux $F_B$; and (3) the reported $\Delta\chi^2$ improvements are conditional fitting statistics whose exact null distributions and detection significances require dedicated simulation calibration under real survey scanning laws.

---

## 6. Verified Literature & Priority Attribution (All 9 Primary References)

1. **Mao, S., & Witt, H. J. (1998)**, *"Extended Source Effects in Astrometric Gravitational Microlensing"*, MNRAS 300, 1041 (`astro-ph/9804045`) — foundational treatment of finite-source astrometric deflection reversal; Theorem 3A generalizes their central limit to arbitrary circular limb-darkened profiles $I(r)$.
2. **Takahashi, R. (2003)**, *"Astrometric Microlensing by Finite-Size Lenses"*, ApJ 595, 418 (`10.1086/377151`) — opaque finite-size lenses and minor-image occultation; directly motivates the strict transparency bound $R_{\rm occ} < R_{\rm crit}(\rho_*)$ in Theorem 3A and grazing occultation law in Theorem 3B.
3. **Lee, C.-H., Seitz, S., Riffeser, A., & Bender, R. (2010)**, *"Finite-source and finite-lens effects in astrometric microlensing"*, MNRAS 407, 1597–1608 (`DOI: 10.1111/j.1365-2966.2010.17049.x`, `arXiv:1005.3021`) — unified treatment of finite-source, finite-lens, and luminous-lens astrometric microlensing (including Eqs. 11 and 14).
4. **Lake, E., & Zheng, Z. (2017)**, *"Gravitational Lensing by Ring-Like Structures"*, MNRAS 465, 2018–2032 (`DOI: 10.1093/mnras/stw2840`, `arXiv:1601.03051`) — analyzes inclined planar rings/belts including **formal caustics, inclination effects, smoothing, and edge pseudo-caustics**; Abel-projected 3D hollow shells differ physically via front/back-cap interior convergence $\kappa(0) > 0$, caustic-free thick-shell regimes ($\delta > \delta_{\rm crit}$), and Theorem 1A/2 diagnostics.
5. **Wyrzykowski, Ł., et al. (2020)**, A&A 633, A98 (`arXiv:1901.07281`) — Gaia16aye binary-lens microlensing (primary astrophysical non-axisymmetric confounder).
6. **Bhandari, L. S., Rentala, V., Thalapillil, A. M., & Verma, H. (2025)**, *"Probing Exotic Astrophysical Dark Objects through Astrometric Microlensing from Gaia"* (`arXiv:2511.21823v1`) — astrometric microlensing signatures and caustic jumps for extended dark objects (boson stars and Q-balls) with Gaia.
7. **Wyrzykowski, Ł., et al. (2026)**, *"Gaia Data Release 4. Microlensing events from all over the sky with photometry, astrometry, and lens masses"* (`arXiv:2612.04044v1`) — primary Gaia DR4 catalog context (1,360 events).
8. **Kaczmarek, Z., et al. (2026)**, *"Microlensing black holes from Gaia Data Release 4"* (`arXiv:2612.06217v1`) — Gaia DR4 dark-lens follow-up, noting model-dependent classifications (e.g., ULENS-0826 / Izanamisia, silver-sample Anubysia, and ellipsoidal variability in ULENS-0323).
9. **Qi, S., et al. (2026)**, *"Mapping the Gaia DR4 Black Hole Candidates with LAMOST Spectroscopic Observations"* (`arXiv:2612.09854v1`) — spectroscopic vetting of Gaia DR4 binary dark-companion candidates (motivating retirement of Gaia-BHOI-027).
