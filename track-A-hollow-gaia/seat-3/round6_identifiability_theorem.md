# Paper A-I (Round 6 Final Closeout): Identifiability, Non-Identifiability Obstructions, and Exact Diagnostics for Non-Monotonic Dark Lenses in Unresolved Microlensing

- **Track / Seat**: Track A (`track-A-hollow-gaia`) — Seat A3 (Paper A-I: Mathematical Microlensing Identifiability Theory; target venue: MNRAS / PRD)
- **Date (UTC)**: `2026-12-30`
- **Verification Script & Live JSON**: `round6_theorem_verify.py` $\to$ `round6_theorem_verify_results.json` (CPU-only, $\le 2$ threads, `mpmath` 50-digit arithmetic; all Wave 1–5 files preserved untouched)
- **Scope Boundary**: This standalone theoretical paper develops exact mathematical identifiability conditions, non-identifiability constructions, radial-fold geometry, finite-source/occultation polarity laws, and numerically optimized confusion maps for unresolved photometric–astrometric microlensing. Real Gaia DR4 observational profiling and exclusions belong strictly to the companion observational study (Paper A-II); no observational detection or Gaia exclusion bound is claimed here.

---

## Summary of Round 6 Mathematical & Numerical Closeout

This revision closes all five submission blockers identified in Codex Round 3 (`codex_audit_round3_gpt63_astra_max_20261230.md`, §§3.2 & 4, Rank 1):

1. **Analytic Shell-Edge No-Fold Threshold & Root Isolation (Blocker A8)**: Proves analytically that $u''(x) \le -\frac{4}{3}\kappa'(x) < 0$ on $(0, i)$ for every uniform hollow spherical shell and $u''(x) > 0$ on $(i, o)$ whenever $\delta \le 2/3$ and $P(s) = 3 o^2 i^2 - 2 s(D - s^3) > 0$, establishing $\min_{x\ge 0} u'(x) = u'(i) = 1 + \frac{1 - s^3/D}{i^2} - \frac{3s}{D}$. Fifty-digit `mpmath` root isolation gives $\delta_{\rm crit}(1.5) = 0.2273648700269328509576072176\dots$, confirms the two simple folds at $\delta = 0.227363$ ($x_1 = 1.3294777499941310025$, $x_2 = 1.329480056267428686$, caustic separation $5.9109\times 10^{-12}$), verifies zero folds for $\delta > \delta_{\rm crit}(1.5)$, and refines $\min u'(x)|_{\delta=0.35} = 0.24076271363508101378\dots$
2. **Sufficient-Only Corollary 1C & Repaired Lemma 1 (Blocker A7)**: Retains Corollary 1C strictly as a sufficient criterion under origin continuity $u(0) = 0$ ($u \in C^0(\mathbb{R}) \cap C^1(\mathbb{R}\setminus\{0\})$), withdraws the unsupported claim that $C^1$ regularity at $x = 0$ is necessary, and includes the continuous non-$C^1$ lens $m(r) = (r/(1+r))^{3/2}$ alongside origin-discontinuity counterexamples ($m(x)=1-e^{-x}$, central point mass). Separates direct integral monotonicity in Lemma 1 from its locally absolutely continuous special case.
3. **Partial-Occultation Polarity, Interior Limb Trace $I(\rho_*^-)$, & Analytic Uniqueness Proof (Blocker A9)**: Retracts the false universal claim that $R_{\rm occ} > R_{\rm crit}(\rho_*)$ always gives $g > 0$, deriving the exact partial-occultation formula $g_{\rm partial}(\rho_*, R_{\rm occ}) = \frac{\rho_* x_+ \mu_+}{x_+^2 - R_{\rm occ}^2} - 1$ (confirming $g_{\rm partial}(1, 0.8) = -0.0422676244 < 0$ and sign flip at $R_{\rm occ,0}(1) = 0.8506508084$). Restates Equation (12) using the interior left-hand trace $I(\rho_*^-)$ under piecewise-$C^1$ / left-continuous limb regularity, displays the linear limb-darkening formula explicitly, and proves analytic uniqueness of $\rho_{*,\rm flip}(\Gamma)$ for all $\Gamma \in [0, 1)$ via strict monotonicity of the ratio $\Phi_\Gamma(\rho_*)$.
4. **Open-Domain Confusion Optimization & Limb-Refined Spline Audit (Blockers A10 & A11)**: Removes the artificial $f_{L,\min} + 10^{-4}$ grid cutoff, optimizing continuously over $f_L \in (f_{L,\min}, 1)$ with 12,001-point $u$-grid verification (confirming $\rho_*=0.25$ at $f_L=0.28105 \to 0.50356609$, right-hand limit $0.50347598$, and $\rho_*=3.0$ optimum $0.20162670$ at $f_L = 0.53804798$), reported transparently as empirically optimized numerical minima. Upgrades the bicubic FSPL spline to a `96x360` log-limb grid ($\varepsilon = 10^{-8}$, $z \in [0.002, 160]$), reducing the $\rho_*=0.06, z=0.999998$ error to $|\Delta A| = 1.32\times 10^{-6}, |\Delta g| = 6.85\times 10^{-8}$, with observed test-grid maxima $|\Delta A| = 2.64\times 10^{-6}$ and $|\Delta g| = 6.72\times 10^{-7}$ across a 10,000-point limb-adversarial suite (reported strictly as empirical test-grid maxima, not an unproved analytic uniform bound).
5. **Complete-Support Hypothesis for Affine Finite-Source Invariance (Blocker 5 / Thm 1B(3))**: Explicitly requires the complete lensed image support of the finite source disk to lie strictly within the affine mapping region with no additional contributing image branches outside it.

---

## 1. Setup & Repaired Monotonicity Regularity Lemma

Let an axisymmetric dark ($f_L = 0$) gravitational lens of total mass $M$ have nonnegative locally integrable dimensionless convergence $\kappa: [0, \infty) \to [0, \infty)$ with finite normalized total mass $\int_0^\infty 2 x \kappa(x)\,dx = 1$, enclosed cylindrical mass fraction $m(x) = \int_0^x 2 x'\kappa(x')\,dx'$, and mean interior convergence $\bar{\kappa}(x) = m(x)/x^2$. The odd radial lens map $u(x) = -u(-x)$ and Jacobian eigenvalues on $x > 0$ are:
$$u(x) = x\big(1 - \bar{\kappa}(x)\big), \qquad \lambda_t(x) = \frac{u(x)}{x} = 1 - \bar{\kappa}(x), \qquad \lambda_r(x) = u'(x) = 1 + \bar{\kappa}(x) - 2\kappa(x), \tag{1}$$
with $\bar{\kappa}'(x) = \frac{2}{x}[\kappa(x) - \bar{\kappa}(x)]$ wherever $\kappa$ is continuous (and a.e. in general). For an unresolved point source at $\vec{u}(t)$ ($u = |\vec{u}| > 0$) with flux-weighted centroid shift $\Delta\vec{\theta}(t) = \theta_{\rm E}[\bar{\vec{x}}(t) - \vec{u}(t)]$, define:
$$g(u) \equiv \frac{\Delta\vec{\theta}(t)\cdot\hat{u}(t)}{\theta_{\rm E}\,u(t)}, \qquad \mathcal{C}(t) \equiv \Delta\vec{\theta}(t) \times \hat{u}(t), \qquad F(u) \equiv u^2\big(1 + g(u)\big)^2 - 2\int_{u_a}^u v\,A(v)\,dv. \tag{2}$$

### Lemma 1 (Shell Excess $\Rightarrow$ Failure of Monotonic Non-Increase)
1. **Direct Integral Monotonicity (No Differentiability or Absolute Continuity Required)**: Suppose $\kappa: [0, \infty) \to [0, \infty)$ is **monotonically non-increasing** ($\kappa(x_1) \ge \kappa(x_2)$ for all $0 \le x_1 \le x_2$, permitting arbitrary downward jump discontinuities). Then for every $x > 0$,
   $$\bar{\kappa}(x) = \frac{2}{x^2}\int_0^x x'\kappa(x')\,dx' \ge \frac{2}{x^2}\int_0^x x'\kappa(x)\,dx' = \kappa(x) \quad \Longrightarrow \quad \kappa(x) - \bar{\kappa}(x) \le 0.$$
   *(Note: monotone non-increasing $\kappa$ is strictly broader than local absolute continuity — e.g. the downward step $\kappa = 0.8$ on $[0,1]$, $0.2$ on $(1,2]$, $0$ on $(2,\infty)$ is not locally absolutely continuous yet satisfies $\max(\kappa - \bar{\kappa}) \le 0$ everywhere, verified in Test 2.)*
2. **Locally Absolutely Continuous Special Case**: If $\kappa$ is locally absolutely continuous on $(0, \infty)$ with $\kappa'(x) \le 0$ a.e. (excluding upward jump discontinuities and positive singular parts), then $\kappa$ is monotonically non-increasing and therefore satisfies $\kappa(x) \le \bar{\kappa}(x)$ for all $x > 0$. *(Without absolute continuity, $\kappa' \le 0$ a.e. alone is insufficient: the upward step $\kappa = 0.2$ on $[0,1)$, $0.6$ on $[1,2]$, $0$ on $(2,\infty)$ has $\kappa' = 0$ a.e. yet $\kappa(1.5) = 0.6 > \bar{\kappa}(1.5) = 0.422222$.)*
3. **Spherical 3D Monotonicity**: If a spherically symmetric 3D density $\rho: [0, \infty) \to [0, \infty)$ is monotonically non-increasing, then for any $0 \le x_1 < x_2$ and every $z \ge 0$, $\rho(\sqrt{x_1^2+z^2}) \ge \rho(\sqrt{x_2^2+z^2})$, so $\Sigma(x) = 2\int_0^\infty \rho(\sqrt{x^2+z^2})\,dz$ is monotonically non-increasing without any differentiability assumption.
4. **Strict Logical Hierarchy**:
   $$\underbrace{\exists\,x>0:\;\kappa(x) > \bar{\kappa}(x)}_{\text{(S) Shell Excess}} \;\Longrightarrow\; \underbrace{\kappa\text{ is NOT monotonically non-increasing}}_{\text{(M2)}} \;\Longrightarrow\; \underbrace{\rho\text{ is NOT monotonically non-increasing}}_{\text{(M3, if spherical)}}.$$
   A weak local outer bump that increases $\kappa$ over a short interval while keeping $\kappa(x) \le \bar{\kappa}(x)$ everywhere does not satisfy (S) and is not detected by the sign criteria below.

---

## 2. Theorem 1A, Theorem 1B & Corollary 1C — Forward Diagnostics vs. Fundamental Identifiability Limits

### Theorem 1A (Exact Forward Laws on a Single-Image Positive-Parity Branch)
*Let a transparent ($R_{\rm occ}=0$), unblended ($f_S = 1, f_L = 0$), dark, axisymmetric point-source lens map an open source interval $I_u = (u_a, u_b) \subset (0, \infty)$ diffeomorphically onto a single positive-parity image branch $x: I_u \to (x_a, x_b)$ ($N_{\rm img}(u) \equiv 1$, $\lambda_t(x) = 1 - \bar{\kappa}(x) > 0$, $\lambda_r(x) = u'(x) > 0$). Then:*
1. **Strictly Necessary Consistency Conditions**:
   $$\mathcal{C}(t) \equiv 0, \qquad 1 + g(u) > 0, \qquad \sup_{[u_1, u_2] \subset I_u}\big|\mathcal{I}_{\rm 1-img}(u_1, u_2)\big| = \sup_{I_u} F - \inf_{I_u} F \equiv 0, \tag{3}$$
   *where $\mathcal{I}_{\rm 1-img}(u_1, u_2) \equiv F(u_2) - F(u_1) = \big[u^2(1+g(u))^2\big]_{u_1}^{u_2} - 2\int_{u_1}^{u_2} u\,A(u)\,du$. Checking the subinterval supremum $\sup F - \inf F$ prevents accidental sign-cancellation zeros such as $\mathcal{I}_{\rm 1-img}^{\rm BH}(0.25, 1.31679) = +2.22\times 10^{-16}$.*
2. **Exact Differentiation-Free Shell-Excess Equivalence**: Defining $\mathcal{N}(u) \equiv A(u) - (1 + g(u))^2$,
   $$\boxed{\mathcal{N}(u) = u\big(1 + g(u)\big)\,g'(u) = \frac{2\big[\kappa(x) - \bar{\kappa}(x)\big]}{\big[1 - \bar{\kappa}(x)\big]^2\,\lambda_r(x)} \quad \Longrightarrow \quad \operatorname{sgn}\mathcal{N}(u) = \operatorname{sgn}g'(u) = \operatorname{sgn}\big[\kappa(x) - \bar{\kappa}(x)\big].} \tag{4}$$
3. **Conditional Algebraic Inverse Tomography**: Given independent confirmation that $N_{\rm img} \equiv 1$ on $I_u$,
   $$\boxed{x(u) = u\big(1 + g(u)\big), \qquad \bar{\kappa}(x) = \frac{g(u)}{1 + g(u)}, \qquad \kappa(x) = \frac{1}{2}\!\left[1 + \frac{g(u)}{1 + g(u)} - \frac{1 + g(u)}{A(u)}\right].} \tag{5}$$

*Operational Caveat*: Eq. (3) is strictly a **necessary consistency condition**, not an operational certificate of $N_{\rm img} = 1$, axisymmetry, or $\rho_* = 0$. Blind application of Eq. (5) to a pure Schwarzschild BH at $u = 0.30$ yields spurious $\kappa_{\rm rec} = +0.4472 > \bar{\kappa}_{\rm rec} = +0.3236$ despite $\kappa \equiv 0$; conversely, unsubtracted background blending $f_S < 1$ breaks Eq. (3) even on a genuine thick hollow shell ($\max|\mathcal{I}(0,3)| = 0.3742$ at $f_S = 0.85$; $0.7827$ at $f_S = 0.70$).

---

### Theorem 1B (Fundamental Local Non-Identifiability Obstructions)
*On any bounded open window $I_u \subset (0, \infty)$ along a single trajectory (including non-radial $u_0 > 0$), unresolved $(A(u), \Delta\vec{\theta}(u))$ satisfying $\mathcal{C}(t) \equiv 0$, $1+g > 0$, and $\sup_{[u_1,u_2]\subset I_u}|\mathcal{I}_{\rm 1-img}(u_1,u_2)| \equiv 0$ cannot locally certify $N_{\rm img} = 1$, global circular symmetry, or $\rho_* = 0$:*

1. **Exact Three-Image Area-Closure Mimic & Global $C^1$ Nonnegative Finite-Mass Realization**:
   For three same-side positive images $0 < x_1(u) < x_2(u) < x_3(u)$ of parities $(+, -, +)$ ($x_1' > 0, x_2' < 0, x_3' > 0$),
   $$A(u) = \frac{1}{2u}\frac{d}{du}\!\left(x_1^2 - x_2^2 + x_3^2\right), \qquad A(u)\,\bar{x}(u) = \frac{1}{3u}\frac{d}{du}\!\left(x_1^3 - x_2^3 + x_3^3\right). \tag{6}$$
   Imposing the algebraic conservation laws
   $$x_1^2 - x_2^2 + x_3^2 = X(u)^2 + C_2, \qquad x_1^3 - x_2^3 + x_3^3 = X(u)^3 + C_3 \tag{7}$$
   for a strictly increasing target curve $X(u)$ forces $A(u) \equiv X X'/u$, $\bar{x}(u) \equiv X(u)$, and **$\mathcal{I}_{\rm 1-img}(u_1, u_2) \equiv 0$ on every subinterval $[u_1, u_2] \subset I_u$** despite $N_{\rm img}(u) = 3$. With $X(u) = \frac{7}{3} + \frac{36}{7}(u - \frac{1}{2})$, $x_1(u) = 2u$, $C_2 = \frac{5}{9}$, $C_3 = \frac{197}{27}$ on $u \in [0.49, 0.51]$ (Codex Counterexample A1), at $u = \frac{1}{2}$ we have $(x_1, x_2, x_3) = (1, 2, 3)$, $(x_1', x_2', x_3') = (2, -2, 2)$, $A = 24$, $1+g = \frac{14}{3}$, $\mathcal{N} = +\frac{20}{9} > 0$, strictly positive branch convergences ($\min\kappa_1 = 0.5000, \min\kappa_2 = 1.1053, \min\kappa_3 = 0.6373$), and $\sup|\mathcal{I}_{\rm 1-img}| = 1.24\times 10^{-14}$.
   - **Global $C^1$ Nonnegative Finite-Mass Completion**: Stitching $m(x) = \frac{1}{2}x^2$ on $[0, 1.02]$, $C^1$ Hermite cubics across the two radial gaps (independently confirmed to have strictly positive mass derivatives $\min m'_{\rm g1} = 1.0200$ and $\min m'_{\rm g2} = 3.7999$), and smooth exponential saturation to $M_{\rm tot} = 10.0$ (rescaled by $M_{\rm tot}^{-1/2}$ to unit total mass) yields a globally valid transparent, dark, axisymmetric $C^1$ lens with $\kappa(x) > 0$ for all finite $x \ge 0$ and $\inf_{x\ge 0}\kappa(x) = 0$. Its rescaled mimic window is $\tilde{u} \in [0.15495, 0.16128]$, bracketed by an outer radial fold at $\tilde{u}_{\rm outer} = 0.2019733322$ ($\tilde{x}_{\rm outer} = 0.47786005$) and an inner radial fold at $\tilde{u}_{\rm inner} = 0.1155892074$ ($\tilde{x}_{\rm inner} = 0.79833118$). *(Although the underlying 3-image lens is itself non-monotonic because $\kappa_2 > 1$, applying Eq. (5) recovers a spurious single-image density instead of the true 3-branch profile.)*
2. **Single-Trajectory Non-Axisymmetric Jet Invariance (Codex Counterexample A2)**:
   Given any smooth axisymmetric lens with $\kappa > 0$ along a smooth non-radial image curve $y = Y(x)$ (e.g., $y = b \neq 0$ inside a uniform core), the compactly supported perturbation
   $$\delta\psi(x, y) = \epsilon\,\big[y - Y(x)\big]^3\,h(x, y), \qquad h \in C_c^\infty(\{\kappa > 0\}), \tag{8}$$
   satisfies $\nabla(\delta\psi) = 0$ and $\nabla\nabla(\delta\psi) = 0$ identically along $y = Y(x)$, leaving both $A(t)$ and $\Delta\vec{\theta}(t)$ unchanged while breaking circular symmetry and preserving $\kappa_{\rm tot} > 0$ for small $|\epsilon|$.
3. **Affine Uniform-Core Finite-Source Invariance (Complete-Support Hypothesis)**:
   *If a circular finite source of radius $\rho_* > 0$ has its **complete lensed image support** lying strictly inside a region where the lens mapping is affine ($\vec{x}(\vec{u}) = (1 - \kappa_0)^{-1}\vec{u}$ for uniform $\kappa \equiv \kappa_0 < 1$), **with no additional contributing image branches outside that affine region**, then finite-source averaging preserves $A = (1 - \kappa_0)^{-2}$, $g = \kappa_0/(1 - \kappa_0)$, and exact Area Closure $\mathcal{I}_{\rm 1-img} \equiv 0$ identically (here $\mathcal{N} \equiv 0$).* *(Note: if additional non-affine image branches contribute to the source disk, affine invariance fails.)*

---

### Corollary 1C (Sufficient Global Wing-Continuation Condition for $N_{\rm img} \equiv 1$)
*Let a transparent, dark, unblended, finite-mass axisymmetric lens ($m(x) \to 1, \kappa(x) \to 0$ as $x \to \infty$) possess an odd radial lens map $u \in C^0(\mathbb{R}) \cap C^1(\mathbb{R}\setminus\{0\})$ that is **continuous at the origin with $u(0) = 0$** (equivalently $\lim_{x\to 0^+} m(x)/x = 0$, which is automatically satisfied by $u \in C^1(\mathbb{R})$ as well as softer integrable cusps). Suppose the lens is observed continuously across $[u_0, \infty)$ ($u_0 > 0$) down from the weak-field asymptotic wing ($u \gg 1$, where $N_{\rm img}(u) = 1$). If $(A(u), g(u))$ remain finite and continuous (zero fold caustics $A(u) < \infty$ and zero jump discontinuities) on $[u_0, \infty)$, then **sufficiently**, $N_{\rm img}(u) \equiv 1$ with strictly positive parity ($\lambda_t > 0, \lambda_r > 0$) on $[u_0, \infty)$, certifying Theorem 1A on $[u_0, \infty)$.*

*Proof.* Because $u \in C^0(\mathbb{R})$ is odd, proper ($|u(x)| \to \infty$ as $|x| \to \infty$), and satisfies $u(0) = 0$, no preimage of any $u \ge u_0 > 0$ can lie at $x = 0$. The preimage set $u^{-1}([u_0, \infty))$ therefore lies strictly inside $\mathbb{R}\setminus\{0\}$, where $u$ is $C^1$. For $u > U_{\max}$, $N_{\rm img}(u) = 1$ with unique image $x(u) > 0$ satisfying $\lambda_t = u/x > 0$ and $\lambda_r = u'(x) > 0$. By the implicit function theorem on $\mathbb{R}\setminus\{0\}$, $N_{\rm img}(u)$ is locally constant on regular values and can change only upon crossing a critical value $u_c = u(x_c)$ ($x_c \neq 0, u'(x_c) = 0$), where $A(u)$ diverges. Finiteness of $A(u)$ on $[u_0, \infty)$ forbids any critical value in $[u_0, \infty)$, forcing $N_{\rm img}(u) \equiv 1$; continuity of $x(u)$ without crossing $0$ preserves $\lambda_t > 0$ and $\lambda_r > 0$ throughout $[u_0, \infty)$. $\square$

- **Role of Origin Continuity vs. Full $C^1$ Regularity (Test 2)**:
  - **Non-necessity of $C^1$ at $x = 0$ (Codex Counterexample A7)**: Consider $m(r) = \big(\frac{r}{1+r}\big)^{3/2}$ ($\kappa(r) = \frac{3}{4}r^{-1/2}(1+r)^{-5/2} \sim \frac{3}{4}r^{-1/2}$). Although $u$ fails to be differentiable at $r = 0$, it extends continuously with $u(0) = 0$ ($m(r)/r \to 0$). Its radial critical point sits at $r_c = 0.099665$ ($u(r_c) = -0.174102$, Einstein ring $r_E = 0.380278$), and on any positive regular wing $[u_0, \infty)$ with $u_0 > |u(r_c)| = 0.174102$, wing continuation still holds and yields $N_{\rm img} \equiv 1$ with positive parity! Thus $u \in C^1(\mathbb{R})$ at $0$ is **NOT** necessary; origin continuity $u(0) = 0$ suffices.
  - **Failure when origin continuity $u(0) = 0$ is lost**: Both a central point mass + smooth halo ($m(0^+) > 0$) and the $1/r$ cusp $m(x) = 1 - e^{-x}$ ($\kappa = e^{-x}/(2x)$, $m(0) = 0$ yet $\lim_{x\to 0^+} m(x)/x = 1 \neq 0$, $\min_{x>0} u' = 1.0025 > 0$, continuous jump-free $A(1) = 1.2679$ as $\mu_- \to 0$, yet $N_{\rm img}(0.5) = 2$ at $x_+ = +1.1052, x_- = -0.3455$) violate $u(0^+) = 0$ and break wing-continuation sufficiency.
  - **Global Consequence for Theorem 1B & Practical Caveats**: Continuing the 3-image completion of Theorem 1B to $\tilde{u} \to \infty$ must cross its outer fold caustic $\tilde{u}_{\rm outer} = 0.2019733322$. In discrete-cadence surveys with finite $\rho_*$, missed narrow caustics remain a practical caveat. Additionally, a sole exterior major image obeys $A_+(u) = \frac{1}{2}[1 + A_{\rm PSPL}(u)]$ (photometrically degenerate with a 50%-blended PSPL event), and in multi-Einstein-ring thin shells ($\frac{1}{\sqrt{2}} < x_s < 1$) the central-image formula $(1-\kappa_0)^{-2}$ does not give total aligned magnification.

---

## 3. Theorem 2 — Generic Isolated Radial Fold & Exact Analytic Shell-Edge No-Fold Threshold

### Theorem 2 (Generic Isolated Radial Fold Criterion)
*Let $u(x) = x[1 - \bar{\kappa}(|x|)]$ be $C^2$ near a radial critical radius $x_r \in \mathbb{R}\setminus\{0\}$ mapping to $u_r = u(x_r) > 0$ (signed convention: source along $+\hat{e}_x$, so $x_r/u_r > 0$ is a **same-side** image and $x_r/u_r < 0$ is an **opposite-side** image). Assume $x_r$ is a **generic isolated radial fold**:*
$$u'(x_r) = 0, \qquad u''(x_r) \neq 0, \qquad \lambda_t(x_r) \equiv \frac{u_r}{x_r} \neq 0, \qquad \{x \neq x_r : u(x) = u_r\text{ and }u'(x)=0\} = \emptyset. \tag{9}$$
*(Requiring $u''(x_r) \neq 0$ excludes non-fold cubic inflections such as $u(x) = 0.5 + 0.2(x-1)^3$, which has $u'(1)=0, \lambda_t(1)=+0.5, \min\kappa = 0.6197 > 0$ yet remains strictly 1-to-1 with zero pair creation.)*

*Then $\lambda_t(x_r) = 1 - \bar{\kappa}(|x_r|) = 2[\kappa(|x_r|) - \bar{\kappa}(|x_r|)]$, and:*
1. **Same-Side vs. Opposite-Side Exact Equivalence**: The fold-caustic image pair forms on the **same side** as the source ($x_r/u_r > 0 \iff \lambda_t(x_r) > 0$, $g_{\rm caust} = (x_r - u_r)/u_r = \bar{\kappa}/(1-\bar{\kappa}) > 0$) **if and only if** $\kappa(|x_r|) > \bar{\kappa}(|x_r|)$. Monotonically non-increasing lenses ($\kappa \le \bar{\kappa}$) can only produce opposite-side folds ($x_r/u_r < 0$, $g_{\rm caust} < -1 < 0$).
2. **Centroid Jump Ordering**: Assume $u$ is globally continuous on $(0, \infty)$ with $u(0^+) \le 0$ and $u(+\infty) = +\infty$. Crossing from the lower-multiplicity side ($N_{\rm pre}$ non-caustic images with centroid $\bar{x}_{\rm pre}$) into the caustic side shifts the centroid toward $x_r$ with sign $\operatorname{sgn}(x_r - \bar{x}_{\rm pre})$. For **$N_{\rm pre} = 1$** on a same-side fold ($x_r > 0, u_r > 0$), the intermediate value theorem guarantees:
   - **Outer radial fold ($u''(x_r) < 0$)**: $x_{\rm pre} > x_r$, producing an **inward drop** $g(u_r^-) = g_{\rm caust} < g(u_r^+)$ while remaining strictly positive (e.g., $x_s = 1.50, \delta = 0.02$: $+0.6728 \to +0.4997$).
   - **Inner radial fold ($u''(x_r) > 0$)**: $0 < x_{\rm pre} < x_r$, producing an **outward jump** $g(u_r^+) = g_{\rm caust} > g(u_r^-)$ (e.g., $x_s = 1.50, \delta = 0.02$: $+0.3778 \to +0.7715$).

### Proposition 2A (Exact Analytic Inner-Edge No-Fold Threshold for Uniform Hollow Spherical Shells — Closing Blocker A8)
*For a uniform-density hollow spherical shell of mean radius $\xi > 0$, thickness $\delta \in (0, 2)$, inner radius $i = \xi(1 - \delta/2)$, outer radius $o = \xi(1 + \delta/2)$, $D = o^3 - i^3$, and $s = \sqrt{o^2 - i^2}$:*
1. **Strict Decrease Inside the Cavity ($x \in (0, i)$)**: On $(0, i)$, $\kappa(x) = \frac{3}{2D}(\sqrt{o^2-x^2} - \sqrt{i^2-x^2})$ satisfies $\kappa'(x) = \frac{3x}{2D}(q_i^{-1} - q_o^{-1}) > 0$ and $\kappa''(x) = \frac{3}{2D}(i^2 q_i^{-3} - o^2 q_o^{-3}) > 0$ (strictly increasing and strictly convex). By convexity, $\kappa(x) - \bar{\kappa}(x) = \frac{2}{x^2}\int_0^x t[\kappa(x)-\kappa(t)]\,dt \le \frac{2}{x^2}\kappa'(x)\int_0^x t(x-t)\,dt = \frac{1}{3}x\kappa'(x)$, hence **unconditionally for all $\xi > 0$ and $\delta \in (0, 2)$**:
   $$u''(x) = \frac{2}{x}\big[\kappa(x) - \bar{\kappa}(x)\big] - 2\kappa'(x) \;\le\; -\frac{4}{3}\kappa'(x) \;<\; 0 \qquad \forall\,x \in (0, i), \tag{10}$$
   with an asymmetric V-cusp approaching $i^-$ ($u''(x) \to -\infty$).
2. **Strict Increase Across the Wall ($x \in (i, o)$)**: Setting $q = \sqrt{o^2 - x^2} \in (0, s)$, exact differentiation yields $u''(x) = \frac{P(q)}{D x^3 q}$ where $P(q) \equiv 3 o^2(o^2 - q^2) - 2 q(D - q^3)$. Since $P'(q) = 2q(4q^2 - 3o^2) - 2D < 0$ whenever $q \le \frac{\sqrt{3}}{2} o$, **whenever $\delta \le \frac{2}{3}$ ($s \le \frac{\sqrt{3}}{2} o$) and $P(s) = 3 o^2 i^2 - 2 s(D - s^3) > 0$**, we have $u''(x) > 0$ strictly on $(i, o)$ (and $u'(x) = 1 + x^{-2} > 1$ on $(o, \infty)$).
3. **Exact Global Minimum & No-Fold Criterion**: Under $\delta \le 2/3$ and $P(s) > 0$, the unique global minimum of $u'(x)$ on $[0, \infty)$ is attained **exactly at the inner shell edge $x = i$**:
   $$\boxed{\min_{x \ge 0} u'(x) = u'(i) = 1 + \frac{1 - s^3/D}{i^2} - \frac{3s}{D}.} \tag{11}$$
   - **50-Digit `mpmath` Verification at $\xi = 1.5$ (`round6_theorem_verify.py`, Test 1)**:
     - Exact critical threshold $u'(i) = 0$: **$\delta_{\rm crit}(1.5) = 0.2273648700269328509576072176\dots$** (with $P(s) = 12.21394758 > 0$, $s/(\frac{\sqrt{3}}{2}o) = 0.699173 < 1$).
     - At Codex's counterexample $\delta = 0.227363 < \delta_{\rm crit}(1.5)$: $u'(i) = -5.12596900522\times 10^{-6} < 0$, yielding **exactly two simple folds** bracketing $i = 1.32947775$: $x_1 = 1.3294777499941310025$ ($i - x_1 = 5.869\times 10^{-12}$) and $x_2 = 1.329480056267428686$ ($x_2 - i = 2.306\times 10^{-6}$), with source caustic separation $u(x_1) - u(x_2) = 5.910938779\times 10^{-12}$ (explaining why naive uniform grids miss them!).
     - Above threshold ($\delta = 0.227365$): $u'(i) = +3.562694\times 10^{-7} > 0, P(s) = 12.213945 > 0 \implies$ **zero folds proved**.
     - Designated thick-shell benchmark ($\delta = 0.35$): exact minimum **$\min_{x\ge 0} u'(x) = u'(i) = 0.24076271363508101378\dots > 0$** ($P(s) = 10.247217 > 0, s/(\frac{\sqrt{3}}{2}o) = 0.822206 < 1$).

---

## 4. Theorems 3A & 3B — Strict Transparency, Partial Occultation, Interior Limb Trace & Uniqueness

### Theorem 3A (Strict-Transparency Sufficient Negative-Polarity Law — Generalizing Mao & Witt 1998)
*Let a dark Schwarzschild point-mass lens ($f_L = 0$) with opaque occulter radius $R_{\rm occ}$ satisfy the **strict** transparency inequality:*
$$\boxed{R_{\rm occ} \;<\; R_{\rm crit}(\rho_*) \equiv \frac{\sqrt{4 + \rho_*^2} - \rho_*}{2} < 1,} \tag{12}$$
*so all rays from a circularly symmetric source $I(\vec{s}) = I(|\vec{s}|) \ge 0$ supported on $[0, \rho_*]$ ($I \in L^1([0,\rho_*], r\,dr)$, $D_I > 0$) remain unobstructed in an open neighborhood of $u_0 = 0$. Then:*
$$g_{\rm FS}^{\rm transp}(0;\,I) \equiv \lim_{u_0 \to 0} \frac{\bar{x}(u_0) - u_0}{u_0} = \frac{-2\displaystyle\int_0^{\rho_*} \frac{I(r)}{(r^2 + 4)^{3/2}}\,dr}{\displaystyle\int_0^{\rho_*} I(r)\frac{r^2 + 2}{\sqrt{r^2 + 4}}\,dr} < 0, \qquad \lim_{\rho_*\to 0} g_{\rm FS}^{\rm transp}(0;\,I) = -\frac{1}{4}. \tag{13}$$

- **Strict Partial Occultation ($R_{\rm crit}(\rho_*) < R_{\rm occ} < 1$) Need NOT Flip Polarity Positive (Closing Blocker A9)**:
  Condition (12) is **sufficient**, not necessary, for negative central polarity. For a uniform disk of radius $\rho_*$ and an opaque occulter $R_{\rm occ} \in (R_{\rm crit}(\rho_*), 1)$, minor-image rays are blocked for $r > r_{\rm cut} = R_{\rm occ}^{-1} - R_{\rm occ} < \rho_*$. For infinitesimal $u_0 \ll \rho_* - r_{\rm cut}$, the occulter boundary $r = r_{\rm cut}$ stays fixed in the lens plane and contributes zero first-order centroid shift, while the moving outer source limb $r = \rho_*$ carries only the positive image $x_+(\rho_*) = (\rho_* + \sqrt{4 + \rho_*^2})/2$ with total aligned image area $\pi[x_+(\rho_*)^2 - R_{\rm occ}^2]$, giving the exact closed-form partial-occultation susceptibility:
  $$\boxed{g_{\rm partial}(\rho_*, R_{\rm occ}) = \frac{\rho_*\,x_+(\rho_*)\,\mu_+(\rho_*)}{x_+(\rho_*)^2 - R_{\rm occ}^2} - 1, \qquad R_{\rm crit}(\rho_*) < R_{\rm occ} < 1.} \tag{14}$$
  At $\rho_* = 1$ ($R_{\rm crit}(1) = 0.618034$), **Codex's counterexample $R_{\rm occ} = 0.80 > R_{\rm crit}(1)$** gives **$g_{\rm partial}(1, 0.8) = -0.0422676244 < 0$** (verified by direct 2D `quad` to $9.0\times 10^{-12}$ in Test 3). Polarity remains strictly negative across the entire interval $R_{\rm occ} \in (R_{\rm crit}(1),\; R_{\rm occ,0}(1))$ up to the exact zero-crossing radius $R_{\rm occ,0}(1) = \sqrt{x_+(1)[x_+(1) - \mu_+(1)]} = 0.8506508084$, turning positive only for $R_{\rm occ} > 0.8506508084$.

### Theorem 3B (Exact Grazing-Occultation Formula, Interior Limb Trace $I(\rho_*^-)$, & Analytic Uniqueness Proof)
*Let $I: [0, \rho_*) \to [0, \infty)$ be integrable ($D_I > 0$) and admit a well-defined **interior left-hand limb trace** $I(\rho_*^-) \equiv \lim_{r \to \rho_*^-} I(r)$ (e.g., piecewise $C^1$ or left-continuous near $\rho_*^-$ on $[0, \rho_*)$, invariant under measure-zero point redefinitions at $r = \rho_*$). At exact grazing equality **$R_{\rm occ} = R_{\rm crit}(\rho_*)$**, subtracting the first-order occulted minor-image crescent of width $\Delta r(\theta) = u_0\cos\theta$ ($\theta \in (-\frac{\pi}{2}, \frac{\pi}{2})$) yields:*
$$\boxed{g_{\rm grazing}(I) = g_{\rm FS}^{\rm transp}(0;\,I) + \frac{\pi\,\rho_*\,R_{\rm crit}(\rho_*)\,I(\rho_*^-)\,\big[A_{\rm PSPL}(\rho_*) - 1\big]}{4\,D_I}, \qquad D_I = 2\pi\int_0^{\rho_*} I(r)\frac{r^2 + 2}{\sqrt{r^2 + 4}}\,dr.} \tag{15}$$
*For the standard linear limb-darkening family (Albrow et al. / Yoo et al. / Mao & Witt 1998),*
$$I_\Gamma(r) = \frac{1}{\pi\rho_*^2}\,w_\Gamma\!\left(\frac{r}{\rho_*}\right), \qquad w_\Gamma(t) \equiv 1 - \Gamma\!\left(1 - \frac{3}{2}\sqrt{1 - t^2}\right), \qquad \Gamma \in [0, 1], \qquad I_\Gamma(\rho_*^-) = \frac{1 - \Gamma}{\pi\rho_*^2}: \tag{16}$$
1. **Uniform Circular Disk ($\Gamma = 0$, $s = \sqrt{4 + \rho_*^2}$)**: Eq. (15) reduces identically to $g_{\rm grazing}^{\rm unif}(\rho_*) = -s^{-2} + \frac{R_{\rm crit}(\rho_*)[A_{\rm PSPL}(\rho_*)-1]}{4s}$ ($+0.823892$ at $\rho_* = 0.10$, $-0.123301$ at $\rho_* = 0.50$).
2. **Analytic Proof of Existence & Uniqueness of $\rho_{*,\rm flip}(\Gamma)$ for All $\Gamma \in [0, 1)$**:
   Using $R_{\rm crit}[A_{\rm PSPL} - 1] = \frac{(s - \rho_*)^3}{4\rho_* s} = \frac{16}{\rho_* s(s + \rho_*)^3}$, writing $g_{\rm grazing}(\rho_*; \Gamma) = \frac{T_\Gamma(\rho_*)}{D_\Gamma(\rho_*)}[\Phi_\Gamma(\rho_*) - 1]$ with $T_\Gamma, D_\Gamma > 0$ gives the dimensionless ratio:
   $$\boxed{\Phi_\Gamma(\rho_*) = \frac{(1 - \Gamma)\,N(\rho_*)}{J_\Gamma(\rho_*)}, \qquad N(\rho_*) \equiv \frac{s^2}{\rho_*(s + \rho_*)^3}, \qquad J_\Gamma(\rho_*) \equiv \int_0^1 w_\Gamma(t)\!\left(\frac{4 + \rho_*^2}{4 + \rho_*^2 t^2}\right)^{3/2}\!dt.} \tag{17}$$
   - *Numerator strictly decreasing*: Since $\frac{d}{d\rho_*}\ln(s + \rho_*) = 1/s$,
     $$\frac{d}{d\rho_*}\ln N(\rho_*) = \frac{2\rho_*}{s^2} - \frac{1}{\rho_*} - \frac{3}{s} = \frac{\rho_*^2 - 4 - 3\rho_*\sqrt{4 + \rho_*^2}}{\rho_* s^2} < \frac{-2\rho_*^2 - 4}{\rho_* s^2} < 0 \qquad \forall\,\rho_* > 0.$$
   - *Denominator strictly increasing*: For every $t \in [0, 1)$, $\frac{4 + \rho_*^2}{4 + \rho_*^2 t^2} = 1 + \frac{\rho_*^2(1-t^2)}{4 + \rho_*^2 t^2}$ is strictly increasing in $\rho_* > 0$, and $w_\Gamma(t) > 0$ on $(0, 1)$, hence $J_\Gamma'(\rho_*) > 0$ on $(0, \infty)$.
   - *Conclusion*: For every $\Gamma \in [0, 1)$ (indeed for **any** scale-self-similar nonnegative profile $I(r) = \rho_*^{-2} w(r/\rho_*)$ with $w(1^-) > 0$), $\Phi_\Gamma(\rho_*)$ is **strictly monotonically decreasing** from $+\infty$ (as $\rho_* \to 0^+$) to $0$ (as $\rho_* \to \infty$), proving **existence and uniqueness** of the critical sign-reversal radius $\rho_{*,\rm flip}(\Gamma) \in (0, \infty)$ solving $\Phi_\Gamma(\rho_{*,\rm flip}) = 1$! $\square$
3. **Vanishing Interior Limb Trace ($I(\rho_*^-) = 0$, e.g. $\Gamma = 1$)**: The first-order crescent term vanishes identically ($\Delta g_{\rm grazing} \equiv 0$, leaving a $+C_{1/2}(\rho_*, \Gamma)\sqrt{u_0/\rho_*}$ boundary layer), so $g_{\rm grazing} = g_{\rm FS}^{\rm transp} < 0$ survives **pointwise at fixed $\rho_* > 0$ as $u_0 \to 0^+$**. *(Non-uniformity note: because $C_{1/2}(\rho_*, 1) \propto \rho_*^{-1}$ diverges as $\rho_* \to 0$, $u_0/\rho_* \to 0$ and $\rho_* \to 0$ do not commute; at tiny $\rho_* = 10^{-3}$, $g(u_0)$ turns negative only once $u_0 \lesssim O(\rho_*^3)$.)*

#### 25-Digit Verified Critical Grazing Roots (`round6_theorem_verify.py`, Test 3)

| $\Gamma$ | $\rho_{*,\rm flip}(\Gamma)$ (25-digit root of $\Phi_\Gamma = 1$) | $R_{\rm crit}(\rho_{*,\rm flip})$ | $d\Phi_\Gamma/d\rho_*$ at root |
|---:|---:|---:|---:|
| $0.00$ | `0.3131712173130154` | `0.855599677167` | $-4.6751$ ($< 0$) |
| $0.30$ | `0.2339632777855439` | `0.889837462951` | $-5.7688$ ($< 0$) |
| $0.50$ | `0.1762077103937668` | `0.915769786902` | $-7.1752$ ($< 0$) |
| $0.70$ | `0.1126197270897045` | `0.945274282063` | $-10.3822$ ($< 0$) |
| $0.90$ | `0.0405481505404935` | `0.979931422679` | $-26.1640$ ($< 0$) |
| $0.99$ | `0.0042237106631696` | `0.997890374632` | $-238.2589$ ($< 0$) |
| $1.00$ | None ($I(\rho_*^-)=0$: pointwise $g_{\rm grazing} = g_{\rm transp} < 0$ $\forall\,\rho_* > 0$) | — | — |

---

## 5. Open-Domain Optimized Confusion Map, Upgraded `96x360` Spline & Caveated SNR Ladder

### 5.1 Continuously Optimized Luminous-Lens + FSPL Confusion Table (Closing Blocker A11)

For a luminous point-mass lens ($f_L \in [0, 1)$) lensing a uniform disk of radius $\rho_*$, positivity $g_{\rm obs}(0) > 0$ requires $f_L > f_{L,\min}(\rho_*) = \frac{1}{4}[1 + \rho_*/\sqrt{\rho_*^2+4}]$. Removing any artificial $+10^{-4}$ grid offset, we minimize continuously over the full open admissible domain $f_L \in (f_{L,\min}, f_{L,\max})$ (including explicit evaluation of the right-hand limit $f_L \to f_{L,\min}^+$) and re-evaluate every optimum on a dense 12,001-point $u$-grid on $[0, 3]$ with exact $u = 0$ anchoring (`round6_theorem_verify.py`, Test 4). **All minima below are reported strictly as empirically optimized numerical values on the stated domain $u \in [0, 3]$ (not as an unproved analytic universal lower bound):**

| $\rho_*$ | Exact $f_{L,\min}$ | $f_L$ at Anchored Min | **Optimized Anchored $\max_{u\le 3}|\mathcal{I}(0,u)|$ (12,001 pts)** | $f_L$ at Subint. Sup Min | **Optimized Subint. $\sup_{u_1,u_2\le 3}|\mathcal{I}|$ (12,001 pts)** |
|---:|---:|---:|---:|---:|---:|
| $0.25$ | $0.28100868$ | $\to f_{L,\min}^+$ | **$0.50347598$** *(at $f_L=0.28105$: $0.50356609$)* | $\to f_{L,\min}^+$ | **$0.72658956$** |
| $0.50$ | $0.31063391$ | $\to f_{L,\min}^+$ | $0.56167268$ | $\to f_{L,\min}^+$ | $0.88432995$ |
| $0.80$ | $0.34284767$ | $\to f_{L,\min}^+$ | $0.61847961$ | $\to f_{L,\min}^+$ | $0.99165372$ |
| $1.00$ | $0.36180340$ | $\to f_{L,\min}^+$ | $0.64687385$ | $\to f_{L,\min}^+$ | $1.03502398$ |
| $1.50$ | $0.40000000$ | $\to f_{L,\min}^+$ | $0.67870717$ | $0.42947807$ | $1.08086533$ |
| $2.00$ | $0.42677670$ | $\to f_{L,\min}^+$ | $0.63971905$ | $0.50340953$ | $1.04033394$ |
| **$3.00$** | $0.45801257$ | $0.53804798$ | **$0.20162670$** *(giant-source decay)* | $0.47758549$ | **$0.37389315$** |
| **$4.00$** | $0.47360680$ | $0.63218584$ | **$0.01793159$** *(giant-source decay)* | $0.62602320$ | **$0.02798831$** |

*(Soft extended monotonic cores such as Plummer $x_c=1.40$ with $\rho_*=0.30\text{--}0.50$ and $f_L=0.00\text{--}0.04$ yield smaller residuals $\max|\mathcal{I}| = 0.0564\text{--}0.1009$; wing ratio $\mathcal{W}_\infty$ is not used as a primary gate due to $f_L=0.5/f_S=0.5$ degeneracy and $u>3$ noise; annual parallax fake-dip threshold remains $\pi_{E,\rm crit}(u_0, t_{\rm E}) = \frac{2 u_0}{|2-u_0^2|(\omega_\oplus t_{\rm E})^2}$.)*

### 5.2 Upgraded `96x360` Log-Limb Bicubic FSPL Spline & Empirical Test-Grid Audit (Closing Blocker A10)

Refining the split-limb bicubic spline to **`96x360`** with logarithmic limb clustering **`eps_l = 1e-8`** ($180$ interior nodes in $t_{\rm in} = \ln(1 - z + 10^{-8})$ for $z \in [0.002, 1]$ and $180$ exterior nodes in $t_{\rm ex} = \ln(z - 1 + 10^{-8})$ for $z \in [1, 160]$) and benchmarking against 256-pt cosine-substituted GL quadrature gives:

| Probe / Empirical Test Suite | Reference $A_{\rm ref}$ | Observed $|\Delta A|$ | Observed $|\Delta g|$ |
|---|---:|---:|---:|
| Codex R3 Adversarial Limb Probe ($\rho_*=0.06, z=0.999998$) | $21.2464068971$ | **$1.32\times 10^{-6}$** | **$6.85\times 10^{-8}$** |
| Symmetric Limb Probe+ ($\rho_*=0.06, z=1.000002$) | $21.2458042300$ | $1.60\times 10^{-6}$ | $6.85\times 10^{-8}$ |
| Ultra-Limb Probes ($\rho_*=0.06, z = 1 \pm 10^{-7}$) | $21.2461238 / 21.2460873$ | $2.85\times 10^{-7} / 5.66\times 10^{-7}$ | $2.00\times 10^{-8}$ |
| Codex R2 Probes ($\rho_*=0.06, z=1.001$ / $z=20.0001$) | $21.1613950 / 1.2293654$ | $1.21\times 10^{-7} / 6.40\times 10^{-8}$ | $7.07\times 10^{-10} / 2.63\times 10^{-7}$ |
| Outer Transition ($\rho_*=0.06, z=160.001$) | $1.0002256657$ | $1.67\times 10^{-8}$ | $1.72\times 10^{-8}$ |
| **10,000-pt Limb-Adversarial + Full-Domain Suite** ($\rho_*\in[0.06, 2.45], z\ge 0.002, |z-1|\ge 10^{-7}$) | — | **$2.64\times 10^{-6}$** *(observed test max)* | **$6.72\times 10^{-7}$** *(observed test max)* |

*(The 10,000-point values are reported honestly as **observed maximum errors on the stated test grid**, not as a proved uniform analytic error bound.)*

### 5.3 Conditional 5p-Marginalized 3-Tier SNR Ladder (Re-Verified on `96x360` Spline)

| Synthetic SNR Tier (Exact QR 5p-Marginalized, 66 mo, $u_0=0.55$) | Lens Profile | Phot-Only $\Delta\chi^2$ | Astro-Only $\Delta\chi^2$ | Joint $\Delta\chi^2$ | Cross-Channel Gain |
|---|---|---:|---:|---:|---:|
| **Tier 1 (Roman / Gaia DR5, $G=14, \theta_{\rm E}=5.53\text{ mas}, t_{\rm E}=400\text{ d}, \sigma_{\rm AL}=0.10\text{ mas}, 1\%$ phot, 80 ep)** | Smooth Boson ($n=1, r_0=1.30$) | $149.2$ | $1.3$ | $531.4$ | **$+381.0$** |
| | Thick Shell ($x_s=1.50, \delta=0.35$) | $26,332.8$ | $1.9$ | $28,811.8$ | **$+2,477.1$** |
| **Tier 2 (Bright Gaia DR4, $G=15.6, \theta_{\rm E}=2.0\text{ mas}, t_{\rm E}=110\text{ d}, \sigma_{\rm AL}=0.25\text{ mas}, 1.5\%$ phot, 70 ep)** | Smooth Boson ($n=1, r_0=1.30$) | $28.1$ | $0.0$ | $51.5$ | **$+23.4$** |
| | Thick Shell ($x_s=1.50, \delta=0.35$) | $5,873.4$ | $0.1$ | $5,960.5$ | **$+87.1$** |
| **Tier 3 (Faint `ULENS-0323`-like DR4, $G=17.2, \theta_{\rm E}=1.6\text{ mas}, t_{\rm E}=119\text{ d}, \sigma_{\rm AL}=0.55\text{ mas}, 2.5\%$ phot, 70 ep)** | Smooth Boson ($n=1, r_0=1.30$) | $10.9$ | $0.0$ | $15.5$ | **$+4.6$** |

*(Limitations: synthetic uniform scan times/angles with simplified equal-weight parallax factor; omitted trajectory orientation $\phi_\mu$, orbital microlensing parallax $\vec{\pi}_E$, and background blend $F_B$; conditional fitting statistics requiring survey-specific null calibration.)*

---

## 6. Verified Primary Literature & Priority Attribution

1. **Mao, S., & Witt, H. J. (1998)**, *"Extended Source Effects in Astrometric Gravitational Microlensing"*, MNRAS 300, 1041 (`astro-ph/9804045`).
2. **Takahashi, R. (2003)**, *"Astrometric Microlensing by Finite-Size Lenses"*, ApJ 595, 418 (`10.1086/377151`).
3. **Lee, C.-H., Seitz, S., Riffeser, A., & Bender, R. (2010)**, *"Finite-source and finite-lens effects in astrometric microlensing"*, MNRAS 407, 1597–1608 (`DOI: 10.1111/j.1365-2966.2010.17049.x`, `arXiv:1005.3021`).
4. **Lake, E., & Zheng, Z. (2017)**, *"Gravitational Lensing by Ring-Like Structures"*, MNRAS 465, 2018–2032 (`DOI: 10.1093/mnras/stw2840`, `arXiv:1601.03051`) — analyzes inclined planar rings/belts including formal caustics, inclination effects, smoothing, and edge pseudo-caustics; Abel-projected 3D hollow shells differ via front/back-cap interior convergence $\kappa(0)>0$, caustic-free thick-shell regimes ($\delta > \delta_{\rm crit}$), and Theorem 1A/2 diagnostics.
5. **Wyrzykowski, Ł., et al. (2020)**, A&A 633, A98 (`arXiv:1901.07281`) — Gaia16aye binary-lens microlensing.
6. **Bhandari, L. S., Rentala, V., Thalapillil, A. M., & Verma, H. (2025)**, *"Probing Exotic Astrophysical Dark Objects through Astrometric Microlensing from Gaia"* (`arXiv:2511.21823v1`).
7. **Wyrzykowski, Ł., et al. (2026)**, *"Gaia Data Release 4. Microlensing events from all over the sky with photometry, astrometry, and lens masses"* (`arXiv:2612.04044v1`).
8. **Kaczmarek, Z., et al. (2026)**, *"Microlensing black holes from Gaia Data Release 4"* (`arXiv:2612.06217v1`).
9. **Qi, S., et al. (2026)**, *"Mapping the Gaia DR4 Black Hole Candidates with LAMOST Spectroscopic Observations"* (`arXiv:2612.09854v1`).
