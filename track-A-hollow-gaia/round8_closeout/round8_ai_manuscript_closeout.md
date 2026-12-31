# Paper A-I (Round 8 Final Closeout): Identifiability, Non-Identifiability Obstructions, and Exact Diagnostics for Non-Monotonic Dark Lenses in Unresolved Microlensing

- **Track / Venue Target**: Track A (`track-A-hollow-gaia/round8_closeout`) — Paper A-I (Mathematical Microlensing Identifiability Theory; target venue: MNRAS / PRD)
- **Date (UTC)**: `2026-12-31T04:25:41Z`
- **Programmatic Provenance**: Every numeric datum and test verdict below is rendered directly from `round8_ai_results.json` produced by `round8_ai_verify.py` (CPU-only, $\le 2$ threads, `python -W error`, runtime `47.87 s`; all `round7_closeout/` and Wave 1–6 files preserved byte-for-byte untouched).
  - `round8_ai_verify.py` SHA-256: `f6d4450571fcb20ba2ca662f95f89d73967091e5a6532c62d8845fcae159e6b1`
  - `round8_ai_results.json` SHA-256: `aec5be95072c1a2a4f339e36c782063ef2a39fd09949340ef190aabc245f7507`
- **Live Verification Summary (`overall = PASSED`, `all_checks_ok = True`)**: Test 1 (`A8`): `PASSED` | Test 2 (`A7/Lemma 1/A19`): `PASSED` | Test 3 (`Thm 1B/A20`): `PASSED` | Test 4 (`A9/A18`): `PASSED` | Test 5 (`A10`): `PASSED` | Test 6 (`A11/A4`): `PASSED`.
- **Scope Boundary**: This standalone theoretical paper develops exact identifiability criteria, non-identifiability constructions, radial-fold geometry, finite-source/occultation polarity laws, and dense-grid numerically optimized confusion maps for unresolved photometric–astrometric microlensing. Observational Gaia DR4 profiling and exclusions belong strictly to Paper A-II; no observational detection or Gaia exclusion bound is claimed here.

---

## Summary of Round 8 Surgical Closeout (1 Blocker + 3 Minors from Codex Round 5)

This revision closes the single remaining blocker (`A8`) and all three minor disclosures (`A10`, `A18`/`A20`/`A11`, plus Mao & Witt 1998 attribution on `A4`) from `codex_audit_legacy_all3_final_gpt63_astra_max_20261231.md` (§2):

1. **Blocker `A8` Repaired (`Test 1: PASSED`) — Complete Global Critical-Radius Dichotomy & Fold Nondegeneracy in Proposition 2A**:
   - Retains the global polynomial factorization $P(q) = (o-q)^2(2q^2+4oq+3o^2)+2qi^3 > 0$, inner-edge global minimum $u'(i)$, and unique no-fold threshold $\delta_{\rm crit}(\xi)$, while repairing the overbroad two-fold implication via the exact central convergence $\kappa(0) = \frac{6}{\xi^2(12+\delta^2)}$ and closed-form origin-criticality boundary $\delta_0(\xi) = \sqrt{6/\xi^2 - 12}$ (on $\sqrt{3/8} < \xi < 1/\sqrt{2}$, with $\delta_0 = 0$ for $\xi \ge 1/\sqrt{2}$ and $\delta_0 = \delta_{\rm crit} = 2$ for $\xi \le \sqrt{3/8}$).
   - Proves the exact subcritical dichotomy: **Regime II-A** ($\kappa(0) < 1 \iff u'(0^+) > 0$ and $u'(i) < 0$) has **exactly two** simple positive radial critical radii ($x_1 \in (0, i)$, $x_2 \in (i, o)$), whereas **Regime II-B** ($\kappa(0) \ge 1 \iff u'(0^+) \le 0$ and $u'(i) < 0$) has **exactly one** simple positive radial critical radius ($x_r \in (i, o)$). Explicitly states nondegeneracy ($u''(x_r) \neq 0$, tangential $\lambda_t(x_r) \neq 0$, caustic isolation) required for 2D generic fold interpretation.
   - Verifies the referee's exact counterexample ($\xi = 2/3, \delta = 1/2$: $\kappa(0) = 54/49 = 1.1020408163$, $u'(0^+) = -5/49 = -0.1020408163$, $u'(i) = -99/49 = -2.0204081633$, $u'(o) = 61/25 = 2.44$, $\delta_{\rm crit}(2/3) = 1.749651543437096574$, `0` cavity roots, `1` wall root at $x_r = 0.734365990065654665$, $u(x_r) = -0.443932652122401574$), the origin-critical boundary $\delta = \delta_0(2/3) = \sqrt{3/2}$, the codimension-1 tangential–radial coincidence locus $u(x_2) = u'(x_2) = 0$ at $\delta = 0.5$ ($\xi_{\rm deg} = 0.85121556514712$), and a **`1200`-shell stratified audit** (`class_violations = 0`, `nondeg_violations = 0`, `min_violations = 0`).
2. **Minor `A10` Closed (`Test 5: PASSED`) — Accurate Hybrid Quadrature Disclosure & Dual-Branch Refinement Self-Audit**:
   - Explicitly describes the benchmark reference as **hybrid analytical-radial-primitive angular quadrature** (ordinary GL256 for $|u/\rho_* - 1| \ge 0.05$ + composite GL64 on 12-level graded split panels for $0 < |u/\rho_* - 1| < 0.05$ + exact closed forms at $u = 0, \rho_*$), disclosing that **`5045/10,000`** seeded samples execute the composite-GL64 limb branch and `4955/10,000` execute the ordinary-GL256 non-limb branch.
   - Replaces the single-parameter self-audit with a genuine **dual-branch refinement self-audit** comparing `(GL256, limb GL64)` against `(GL512, limb GL128)` (max diffs `6.39e-14` in $A$, `3.41e-15` in $g$) and adaptive `scipy.integrate.quad` (`1.02e-14`, `3.20e-13`), ensuring all 6 probes test distinct quadrature orders.
3. **Minors `A18`, `A20`, `A11`, & `A4` Closed (`Tests 3, 4, 6: PASSED, PASSED, PASSED`)**:
   - **`A18`**: Restricts the $C_{1/2}(\rho_*) \propto \rho_*^{-1}$ small-radius scaling explicitly to **fixed-shape limb-darkening families** $I_{\rho_*}(r) = \Phi(r/\rho_*)$ (or $\rho_*^{-2} w(r/\rho_*)$), and verifies the referee's varying-shape counterexample $I_\rho(r) = 1 - r/\rho + \rho\sqrt{1 - r/\rho}$ whose leading grazing coefficient converges to the finite constant $\frac{\Gamma(7/4)}{3\sqrt{\pi}\,\Gamma(9/4)} = 0.15255195$ (numerical $\rho = 10^{-4}$: `0.15251955`).
   - **`A20`**: Explicitly specifies the **global Hessian Euclidean operator norm** $\|\nabla\nabla\varphi\|_{L^\infty(\mathbb{R}^2),\,\mathrm{op}}$ in Eq. (8), reports the **true closed-ball minima** ($\min_{\overline{B}} \kappa_{\rm tot} = 0.11872$, $\min_{\overline{B}} \det D\vec{\alpha}_\epsilon = 0.16720$) alongside the conservative enclosing-square bounds (`0.10920`, `0.10694`), and verifies invariance over `601` track points (`max |dA| = 0.00e+00`, `max |dtheta| = 0.00e+00`).
   - **`A11` & `A4`**: Consistently labels all 16 dense-grid solutions as **numerical infima** (explicitly documenting the `2.08e-13` sub-precision boundary-stop margin at $\rho_* = 0.25$ from stopping at $f_{L,\min} + 10^{-13}$), and credits **Mao & Witt (1998), Eqs. (14)–(15)** alongside our radial-primitive proof of the limb zero-shift identity.

---

## 1. Setup, Canonical Convergence Representative, & Repaired Monotonicity Lemma

Let an axisymmetric dark ($f_L = 0$) gravitational lens of total mass $M$ have nonnegative locally integrable dimensionless convergence $\kappa \in L^1_{\rm loc}([0, \infty))$ with finite normalized mass $\int_0^\infty 2 x\kappa(x)\,dx = 1$, enclosed cylindrical mass fraction $m(x) = \int_0^x 2 x'\kappa(x')\,dx'$ (locally absolutely continuous on $[0, \infty)$), and mean interior convergence $\bar{\kappa}(x) = m(x)/x^2$. Because $m(x)$, $\bar{\kappa}(x)$, the odd radial lens map $u(x) = x(1 - \bar{\kappa}(x))$, and all lensing observables depend solely on the $L^1$ equivalence class of $\kappa$, **pointwise** identities are stated for the **canonical derivative representative**:
$$\kappa_{\rm can}(x) \equiv \frac{m'(x)}{2x} \qquad \text{(defined wherever } m \text{ is differentiable; agreeing with } \kappa \text{ at continuity points and a.e.).} \tag{1a}$$
On any open interval $(x_a, x_b) \subset (0, \infty)$ where $u$ is $C^1$, $m(x) = x[x - u(x)]$ is $C^1$ everywhere on $(x_a, x_b)$, so $\kappa_{\rm can} \in C^0((x_a, x_b))$ is uniquely defined everywhere on $(x_a, x_b)$ and satisfies pointwise:
$$u(x) = x\big(1 - \bar{\kappa}(x)\big), \qquad \lambda_t(x) = \frac{u(x)}{x} = 1 - \bar{\kappa}(x), \qquad \lambda_r(x) = u'(x) = 1 + \bar{\kappa}(x) - 2\kappa_{\rm can}(x), \tag{1b}$$
with $\bar{\kappa}'(x) = \frac{2}{x}[\kappa_{\rm can}(x) - \bar{\kappa}(x)]$ everywhere on $(x_a, x_b)$. For an unresolved point source at $\vec{u}(t)$ ($u = |\vec{u}| > 0$) with flux-weighted centroid shift $\Delta\vec{\theta}(t) = \theta_{\rm E}[\bar{\vec{x}}(t) - \vec{u}(t)]$, define:
$$g(u) \equiv \frac{\Delta\vec{\theta}(t)\cdot\hat{u}(t)}{\theta_{\rm E}\,u(t)}, \qquad \mathcal{C}(t) \equiv \Delta\vec{\theta}(t) \times \hat{u}(t), \qquad F(u) \equiv u^2\big(1 + g(u)\big)^2 - 2\int_{u_a}^u v\,A(v)\,dv. \tag{2}$$

### Lemma 1 (Shell Excess $\Rightarrow$ Failure of Monotonic Non-Increase)
1. **Direct Integral Monotonicity**: If $\kappa$ admits a monotonically non-increasing representative $\tilde{\kappa}: [0, \infty) \to [0, \infty)$, then for every $x > 0$, $\bar{\kappa}(x) = \frac{2}{x^2}\int_0^x x'\tilde{\kappa}(x')\,dx' \ge \tilde{\kappa}(x)$ (hence $\kappa_{\rm can}(x) \le \bar{\kappa}(x)$ wherever $m'$ exists, and $\tilde{\kappa}(x^+) \le \tilde{\kappa}(x^-) \le \bar{\kappa}(x)$ at jumps). Contrapositively, $\kappa_{\rm can}(x) > \bar{\kappa}(x)$ at any differentiability point of $m$ implies that no representative of $\kappa$ is monotonically non-increasing. *(Test 2 downward step: $\bar{\kappa}(1.5) = 0.46666667$, $\max(\tilde{\kappa} - \bar{\kappa}) = +1.11e-16$ [zero within float64 roundoff]; upward step: $\kappa_{\rm can}(1.5) = 0.6 > \bar{\kappa}(1.5) = 0.42222222$.)*
2. **Locally Absolutely Continuous Special Case & Spherical 3D Hierarchy**: If $\tilde{\kappa}$ is locally AC with $\tilde{\kappa}' \le 0$ a.e., monotonicity follows. For spherical 3D density $\rho \ge 0$, monotonic non-increase of $\rho$ implies monotonic non-increase of its Abel projection $\Sigma(x)$ without differentiability assumptions.

---

## 2. Theorem 1A, Theorem 1B & Corollary 1C — Pointwise Diagnostics & Non-Identifiability Obstructions

### Theorem 1A (Exact Forward Laws on a Single-Image Positive-Parity Branch — `A19`)
*Let a transparent ($R_{\rm occ} = 0$), unblended ($f_S = 1, f_L = 0$), dark, axisymmetric point-source lens map an open interval $I_u = (u_a, u_b) \subset (0, \infty)$ $C^1$-diffeomorphically onto a single positive-parity image branch $x: I_u \to (x_a, x_b)$ ($N_{\rm img}(u) \equiv 1, \lambda_t > 0, \lambda_r > 0$), with unique continuous canonical representative $\kappa_{\rm can}(x) \equiv \frac{m'(x)}{2x} \in C^0((x_a, x_b))$. Then:*
1. **Strictly Necessary Consistency Conditions**:
   $$\mathcal{C}(t) \equiv 0, \qquad 1 + g(u) > 0, \qquad \sup_{[u_1, u_2] \subset I_u}\big|\mathcal{I}_{\rm 1-img}(u_1, u_2)\big| = \sup_{I_u} F - \inf_{I_u} F \equiv 0. \tag{3}$$
2. **Exact Pointwise Shell-Excess Equivalence**: With $\mathcal{N}(u) \equiv A(u) - (1 + g(u))^2$, for every $u \in I_u$ ($x = x(u)$),
   $$\boxed{\mathcal{N}(u) = u\big(1 + g(u)\big)\,g'(u) = \frac{2\big[\kappa_{\rm can}(x) - \bar{\kappa}(x)\big]}{\big[1 - \bar{\kappa}(x)\big]^2\,\lambda_r(x)} \quad \Longrightarrow \quad \operatorname{sgn}\mathcal{N}(u) = \operatorname{sgn}g'(u) = \operatorname{sgn}\big[\kappa_{\rm can}(x) - \bar{\kappa}(x)\big].} \tag{4}$$
3. **Conditional Algebraic Inverse Tomography**: Given independent confirmation that $N_{\rm img} \equiv 1$ on $I_u$,
   $$\boxed{x(u) = u\big(1 + g(u)\big), \qquad \bar{\kappa}(x) = \frac{g(u)}{1 + g(u)}, \qquad \kappa_{\rm can}(x) = \frac{1}{2}\!\left[1 + \frac{g(u)}{1 + g(u)} - \frac{1 + g(u)}{A(u)}\right].} \tag{5}$$
*(Ref. Counterexample A19, Test 2: $\kappa = \frac{1}{2}\mathbf{1}_{[0, \sqrt{2}]}$ modified at $x = 2$ to $\kappa_{\rm mod}(2) = 1$ gives $\bar{\kappa}(2) = 0.2500$, $\mathcal{N}(3/2) = -32/45 = -0.7111111111 < 0$; $\kappa_{\rm mod}(2) - \bar{\kappa}(2) = +0.7500 > 0$ fails, while $\kappa_{\rm can}(2) = 0.0000$ gives $\kappa_{\rm can}(2) - \bar{\kappa}(2) = -0.2500 < 0$ and Eq. (5) recovers $+0.00e+00$.)*

---

### Theorem 1B (Fundamental Local Non-Identifiability Obstructions — `A20` Repaired)
*On any bounded open window $I_u \subset (0, \infty)$ along a single trajectory (including non-radial tracks $u_0 > 0$), unresolved $(A(u), \Delta\vec{\theta}(u))$ satisfying Eq. (3) cannot locally certify $N_{\rm img} = 1$, global circular symmetry, or $\rho_* = 0$:*

1. **Exact Three-Image Area-Closure Mimic & Global $C^1$ Realization**: Three same-side positive images $0 < x_1 < x_2 < x_3$ of parities $(+, -, +)$ satisfying
   $$x_1^2 - x_2^2 + x_3^2 = X(u)^2 + C_2, \qquad x_1^3 - x_2^3 + x_3^3 = X(u)^3 + C_3, \tag{6}$$
   enforce $A(u) \equiv X X'/u$, $\bar{x}(u) \equiv X(u)$, and $\mathcal{I}_{\rm 1-img} \equiv 0$ on every subinterval despite $N_{\rm img} = 3$ (Test 3: $\sup|\mathcal{I}_{\rm 1-img}| = 1.421e-14$, $\min\kappa_j = (0.5000, 1.1053, 0.6373)$), completing to a global $C^1$ positive-convergence finite-mass axisymmetric lens bracketed by radial folds at $\tilde{u}_{\rm inner} = 0.1155892074$ and $\tilde{u}_{\rm outer} = 0.2019733322$.
2. **All-Branch-Protected Non-Axisymmetric Jet Invariance (`A20`)**:
   *Let $\vec{\alpha}_0(\vec{x}) = \vec{x} - \nabla\psi_0(\vec{x})$ be a smooth proper axisymmetric lens map ($\kappa_0 = \frac{1}{2}\nabla^2\psi_0$) and $\Gamma_u = \{\vec{u}(t) : t \in [t_1, t_2]\}$ a compact caustic-free embedded track arc with complete preimage $\vec{\alpha}_0^{-1}(\Gamma_u) = \bigsqcup_{j=1}^K \gamma_j$ ($K = N_{\rm img} \ge 1$). Let $U \subset \mathbb{R}^2$ be bounded open with $\inf_U \kappa_0 > 0$, and let $\varphi \in C_c^\infty(U)$ be non-axisymmetric such that **every** contributing branch $\gamma_1, \dots, \gamma_K$ is protected to third order:*
   $$\forall\,j \in \{1, \dots, K\},\;\forall\,\vec{x} \in \gamma_j:\qquad \nabla\varphi(\vec{x}) = \mathbf{0} \quad\text{and}\quad \nabla\nabla\varphi(\vec{x}) = \mathbf{0}. \tag{7}$$
   *Let $V = \bigsqcup_{j=1}^K V_j$ be disjoint open neighborhoods on which each $\vec{\alpha}_0|_{\overline{V_j}}$ is injective with lower Lipschitz constant $c_j > 0$, let $d_{\rm out} \equiv \inf_{\vec{x} \in \mathbb{R}^2 \setminus V} \operatorname{dist}(\vec{\alpha}_0(\vec{x}), \Gamma_u) > 0$, and let $\|\nabla\nabla\varphi\|_{L^\infty(\mathbb{R}^2),\,\mathrm{op}} \equiv \sup_{\vec{x} \in \mathbb{R}^2} \|\nabla\nabla\varphi(\vec{x})\|_{\mathrm{op}}$ denote the **global Euclidean operator norm** of the Hessian matrix. Then for every nonzero $\epsilon$ satisfying*
   $$|\epsilon| \;\lt\; \min\!\left(\frac{2\inf_{\operatorname{supp}\varphi} \kappa_0}{\|\nabla^2\varphi\|_{L^\infty(\mathbb{R}^2)}},\; \frac{\min_{1\le j\le K} c_j}{\|\nabla\nabla\varphi\|_{L^\infty(\mathbb{R}^2),\,\mathrm{op}}},\; \frac{d_{\rm out}}{\|\nabla\varphi\|_{L^\infty(\mathbb{R}^2)}}\right), \tag{8}$$
   *the perturbed potential $\psi_\epsilon = \psi_0 + \epsilon\varphi$ breaks circular symmetry, maintains $\kappa_{\rm tot} = \kappa_0 + \frac{1}{2}\epsilon\nabla^2\varphi > 0$ on $U$ (unchanged outside $U$), creates zero new image branches (destroying none), and preserves $A(t)$ and $\Delta\vec{\theta}(t)$ identically on $[t_1, t_2]$.*

   - **Verification of Single-Branch Failure & Repaired All-Branch Construction (Test 3)**:
     For Plummer $m(r) = r^2/(r^2 + 1/4)$ at $u = 0.2$ (images `1.000000`, `-0.7316624790`, `-0.0683375210`), perturbing image 2 by $\delta\psi_{xx}(x_2, 0) = +0.002$ shifts $|\mu_2|: 2.501171 \to 2.504596$ ($A: 6.002342 \to 6.005767$) even though $\gamma_1$ is untouched. Conversely, on the curved-image track $\vec{u}(t) = (t, 0.10)$, $t \in [0.15, 0.25]$ ($K = 3$), our repaired perturbation $\delta\psi = \epsilon[S(x, y)]^3 h(x, y)$ supported on the closed ball $\overline{B}((0.9087, 0.4544), 0.08)$ (disjoint from $\gamma_2, \gamma_3$ by margins `1.6183` and `0.9968`) with $\epsilon = 0.138667$ and $\|\nabla\nabla\varphi\|_{L^\infty,\mathrm{op}} = 1.2928e-01$ yields $\max|\delta\kappa| = 4.1443e-04 > 0$, **true closed-ball minima** $\min_{\overline{B}} \kappa_{\rm tot} = 0.11872 > 0$ and $\min_{\overline{B}} \det D\vec{\alpha}_\epsilon = 0.16720 > 0$ (conservative enclosing-square bounds: `0.10920` and `0.10694`), and preserves $A(t)$ and $\Delta\vec{\theta}(t)$ across all `601` track points to `0.00e+00` and `0.00e+00`.
3. **Affine Uniform-Core Finite-Source Invariance (Complete-Support Hypothesis)**: If a circular source disk of radius $\rho_* > 0$ has its complete lensed image support inside an affine region ($\kappa \equiv \kappa_0 < 1$) with no additional contributing branches outside, finite-source averaging preserves $A = (1-\kappa_0)^{-2}$, $g = \kappa_0/(1-\kappa_0)$, and $\mathcal{I}_{\rm 1-img} \equiv 0$ (Test 3 residual `1.11e-16`).

### Corollary 1C (Sufficient Global Wing-Continuation Condition for $N_{\rm img} \equiv 1$ — `A7`)
*For a transparent, dark, unblended, finite-mass axisymmetric lens with $u \in C^0(\mathbb{R}) \cap C^1(\mathbb{R}\setminus\{0\})$ and **origin continuity $u(0) = 0$**, finiteness and continuity of $(A(u), g(u))$ across $[u_0, \infty)$ ($u_0 > 0$) down from $u \gg 1$ sufficiently certifies $N_{\rm img}(u) \equiv 1$ with positive parity on $[u_0, \infty)$.*
*(Test 2: non-$C^1$ continuous $m(r) = (r/(1+r))^{3/2}$ has $r_c = 0.099665286685$, $u_c = -0.174101769754$, $r_E = 0.380277569098$ and satisfies wing continuation for $u_0 > |u_c|$; origin-discontinuous $m(x) = 1 - e^{-x}$ has $u'(x) = 1 + [1 - (1+x)e^{-x}]/x^2 > 1$ with $\lim_{x\to 0^+} u'(x) = 3/2$ (`1.49999967` at $x = 10^{-6}$) and exact $\inf_{x>0} u'(x) = 1$ ($u'(100) = 1.000100$, $u'(1000) = 1.00000100$), yet produces $N_{\rm img}(0.5) = 2$ at $x_+ = 1.105192$, $x_- = -0.345528$.)*

---

## 3. Theorem 2 & Proposition 2A — Exact Global Critical-Radius Classification for Hollow Spherical Shells (`A8` Repaired)

### Theorem 2 (Generic Isolated Radial Fold Criterion)
*Let $u(x) = x[1 - \bar{\kappa}(|x|)]$ be $C^2$ near a radial critical radius $x_r \in \mathbb{R}\setminus\{0\}$ mapping to $u_r = u(x_r) > 0$, satisfying the generic isolated fold nondegeneracy conditions $u'(x_r) = 0$, $u''(x_r) \neq 0$, $\lambda_t(x_r) = u_r/x_r \neq 0$, and $\{x \neq x_r : u(x) = u_r, u'(x) = 0\} = \emptyset$. Then $\lambda_t(x_r) = 1 - \bar{\kappa}(|x_r|) = 2[\kappa_{\rm can}(|x_r|) - \bar{\kappa}(|x_r|)]$, so the fold pair forms on the same side ($x_r/u_r > 0, g_{\rm caust} = \bar{\kappa}/(1-\bar{\kappa}) > 0$) iff $\kappa_{\rm can}(|x_r|) > \bar{\kappa}(|x_r|)$.*

### Proposition 2A (Complete Global Critical-Radius Dichotomy & Fold Nondegeneracy for Uniform Hollow Spherical Shells)
*For **every** uniform-density hollow spherical shell of mean radius $\xi > 0$ and relative thickness $\delta \in (0, 2)$ ($i = \xi(1 - \delta/2)$, $o = \xi(1 + \delta/2)$, $D = o^3 - i^3$, $s = \sqrt{o^2 - i^2}$, $t = \sqrt{\delta/2} \in (0, 1)$):*

1. **Global Curvature Signs & Inner-Edge Minimum**:
   - Inside the cavity ($x \in (0, i)$): strict convexity $\kappa''(x) > 0$ yields unconditionally
     $$u''(x) = \frac{2}{x}\big[\kappa(x) - \bar{\kappa}(x)\big] - 2\kappa'(x) \;\le\; -\frac{4}{3}\kappa'(x) \;<\; 0 \qquad \forall\,x \in (0, i). \tag{9}$$
   - Across the wall ($x \in (i, o)$, $q = \sqrt{o^2 - x^2} \in (0, s)$): exact differentiation and the Round 4 referee's global factorization yield unconditionally
     $$u''(x) = \frac{P(q)}{D x^3 q} > 0, \qquad P(q) = (o - q)^2\big(2q^2 + 4oq + 3o^2\big) + 2q\,i^3 > 0 \qquad \forall\,x \in (i, o), \tag{10}$$
     while $u'(x) = 1 + x^{-2} > 1$ on $[o, \infty)$.
   - Consequently, the unique global minimum of $u'(x)$ on $(0, \infty)$ is attained **exactly at $x = i$**:
     $$\boxed{\min_{x > 0} u'(x) = u'(i) = 1 + \frac{1 - s^3/D}{i^2} - \frac{3s}{D} = 1 - \frac{3/t - 1 - 2/(1+t)^2}{\xi^2(3 + t^4)} < 1,} \tag{11}$$
     which increases strictly with $\delta \in (0, 2)$ from $-\infty$ to $1 - \frac{3}{8\xi^2}$. Thus for $\xi > \sqrt{3/8} = 0.6123724357$, there exists a **unique** no-fold threshold $\delta_{\rm crit}(\xi) \in (0, 2)$ solving $u'(i) = 0$ (for $0 < \xi \le \sqrt{3/8}$, $u'(i) < 0$ for all $\delta \in (0, 2)$ and we set $\delta_{\rm crit}(\xi) \equiv 2$).
2. **Exact Central-Convergence Boundary $\delta_0(\xi)$**:
   The central convergence and origin radial eigenvalue are exact closed forms:
   $$\boxed{\kappa(0) = \frac{3(o - i)}{2(o^3 - i^3)} = \frac{6}{\xi^2(12 + \delta^2)}, \qquad u'(0^+) = 1 - \kappa(0) = 1 - \frac{6}{\xi^2(12 + \delta^2)}.} \tag{12}$$
   Define the closed-form origin-criticality boundary:
   $$\delta_0(\xi) \equiv \begin{cases} 0, & \xi \ge 1/\sqrt{2} \;(0.7071067812), \\ \sqrt{\dfrac{6}{\xi^2} - 12}, & \sqrt{3/8} < \xi < 1/\sqrt{2}, \\ 2, & 0 < \xi \le \sqrt{3/8}. \end{cases} \tag{13}$$
   Whenever $\sqrt{3/8} < \xi < 1/\sqrt{2}$, evaluating Eq. (9) at $\delta = \delta_0(\xi)$ gives $u'(i) < u'(0^+) = 0$, proving unconditionally that **$0 < \delta_0(\xi) < \delta_{\rm crit}(\xi) < 2$**. Moreover, $\kappa(0) < 1 \iff u'(0^+) > 0 \iff \delta > \delta_0(\xi)$, and $\kappa(0) \ge 1 \iff u'(0^+) \le 0 \iff \delta \le \delta_0(\xi)$.
3. **Complete Global Classification of Positive Radial Critical Radii on $(0, \infty)$**:
   Since $u'$ decreases strictly on $(0, i)$ from $u'(0^+)$ to $u'(i)$, increases strictly on $(i, o)$ from $u'(i)$ to $u'(o) = 1 + o^{-2} > 1$, and exceeds $1$ on $[o, \infty)$, the **exact** number and location of positive roots of $u'(x) = 0$ is:
   - **Regime I (Globally Caustic-Free: $\xi > \sqrt{3/8}$ and $\delta_{\rm crit}(\xi) < \delta < 2$)**: $u'(x) > 0$ on $(0, \infty)$ $\implies$ **zero** positive radial critical radii.
   - **Threshold Boundary ($\xi > \sqrt{3/8}$ and $\delta = \delta_{\rm crit}(\xi)$)**: $u'(i) = 0$ and $u'(x) > 0$ for all $x \neq i$ $\implies$ **unique** non-smooth V-cusp critical radius $x = i$ ($u''(i^-) = -\infty$, $u''(i^+) > 0$; $u$ remains strictly increasing with zero image pair creation).
   - **Regime II-A (Subcritical, Subcritical Core: $\delta_0(\xi) < \delta < \delta_{\rm crit}(\xi)$, equivalently $u'(0^+) > 0$ and $u'(i) < 0$)**: **EXACTLY TWO** simple positive radial critical radii: one cavity root $x_1 \in (0, i)$ (with $u''(x_1) < 0$ and $\lambda_t(x_1) = 2[\kappa(x_1) - \bar{\kappa}(x_1)] > 0$ unconditionally) and one wall root $x_2 \in (i, o)$ (with $u''(x_2) > 0$).
   - **Regime II-B (Subcritical, Critical/Supercritical Core: $0 < \delta \le \delta_0(\xi)$, equivalently $u'(0^+) \le 0$ and $u'(i) < 0$)**: $u'(x) < 0$ strictly throughout $(0, i]$ $\implies$ **zero** cavity roots and **EXACTLY ONE** simple positive radial critical radius, located in the wall $x_r \in (i, o)$ with $u''(x_r) > 0$. (At the boundary $\delta = \delta_0(\xi)$ for $\sqrt{3/8} < \xi < 1/\sqrt{2}$, $u'(0^+) = 0$ is an additional boundary origin critical point at $x = 0$, not a positive critical radius.)
4. **Explicit Nondegeneracy Conditions for 2D Generic Isolated Fold Interpretation (Theorem 2)**:
   Every interior root $x_1 \in (0, i)$ or $x_2, x_r \in (i, o)$ lies in a $C^\infty$ region with $u''(x_r) \neq 0$. Interpreting a wall root $x_2 \in (i, o)$ as a generic 2D radial fold additionally requires **tangential nondegeneracy $\lambda_t(x_2) = u(x_2)/x_2 \neq 0$** (excluding the codimension-1 radial–tangential coincidence locus $u(x_2) = u'(x_2) = 0$) and caustic isolation ($u(x_2) \neq -u(x_1)$ in Regime II-A). When $u(x_2) > 0$, $x_2$ is a same-side inner fold; when $u(x_2) < 0$, $-x_2$ maps to $|u(x_2)| > 0$ as an opposite-side fold.

- **Exact Numerical Verification of All Four Regimes & 1,200-Shell Stratified Audit (Test 1)**:
  - **80-digit $\xi = 1.5$ threshold (Regime I / II-A, $\delta_0(1.5) = 0$)**: $\delta_{\rm crit}(1.5) = 0.22736487002693285095760721759966332050612779742676$; at $\delta = 0.227363$ (II-A), $u'(i) = -5.12596900522077e-06 < 0$ yields two same-side simple folds $x_1 = 1.32947774999413100249643452$ ($u'' = -436697.746$) and $x_2 = 1.32948005626742868595271188$ ($u'' = +2.222627$), caustic gap `5.910938779320965e-12`; at $\delta = 0.227365$ (I), $u'(i) = +3.562694395249e-07 > 0$; at $\delta = 0.35$ (I), $\min u' = 0.24076271363508101377543088$.
  - **Round 5 Referee Counterexample ($\xi = 2/3, \delta = 1/2$, Regime II-B)**: $i = 0.5000$, $o = 0.833333$, $\delta_0(2/3) = \sqrt{3/2} = 1.22474487139158905$, $\delta_{\rm crit}(2/3) = 1.749651543437096574$; $\kappa(0) = 54/49 = 1.102040816327$, $u'(0^+) = -5/49 = -0.102040816327$, $u'(i) = -99/49 = -2.020408163265$, $u'(o) = 61/25 = 2.44$ $\implies$ **`0`** cavity roots and **`1`** unique simple wall root $x_r = 0.734365990065654665$ ($u(x_r) = -0.443932652122401574 < 0$, $u''(x_r) = +11.504585 > 0$, opposite-side fold).
  - **Origin-Critical Boundary ($\xi = 2/3, \delta = \delta_0(2/3) = \sqrt{3/2}$)**: $\kappa(0) = 1.000000000000$, $u'(i) = -0.46948297 < 0$, unique positive wall root $x_r = 0.611292259130$ ($u(x_r) = -0.1013372965$, $u''(x_r) = +1.422317$).
  - **Regime II-A at $\xi = 2/3, \delta = 1.50 \in (\delta_0, \delta_{\rm crit})$**: $u'(0^+) = +0.05263158 > 0$, $u'(i) = -0.19351208 < 0$ $\implies$ two simple positive roots $x_1 = 0.110154263490$ ($u'' = -1.1592 < 0$, $u = +0.0040022957 > 0$) and $x_2 = 0.436028368840$ ($u'' = +0.6480 > 0$, $u = -0.0219490046$).
  - **Tangential–Radial Degeneracy Locus ($\delta = 0.5$)**: At $\xi_{\rm deg} = 0.85121556514712$ ($u'(0^+) = 0.324017 > 0$, Regime II-A), $x_1 = 0.516494519340$ has $u(x_1) = +0.1223889199 > 0$, whereas the wall root $x_2 = 0.857744246649$ satisfies $u(x_2) = +1.86e-17 = 0$ and $u'(x_2) = 0$ simultaneously, demonstrating why $\lambda_t(x_2) \neq 0$ must be stated explicitly.
  - **`1200`-Shell Stratified Classification Audit**: Across `300` Regime I, `450` Regime II-A, and `450` Regime II-B randomized shells spanning $\xi \in [0.25, 4.0]$ and $\delta \in (0, 2)$: classification violations = `0/1200`, nondegeneracy violations = `0/1200`, inner-edge global-min violations = `0/1200`, $P(q)$ max relative error = `1.78e-15`, $t$-form `mpmath` error = `0.00e+00`.

---

## 4. Theorems 3A & 3B — Central Regularity, Partial Occultation, Limb Trace & Fixed-Shape Scaling (`A9`, `A18`)

### Theorem 3A (Strict-Transparency Negative-Polarity Law with Central Regularity)
*Let a dark Schwarzschild point-mass lens ($f_L = 0$) with opaque occulter radius $R_{\rm occ} < R_{\rm crit}(\rho_*) \equiv (\sqrt{4+\rho_*^2} - \rho_*)/2 < 1$ lens a circularly symmetric source $I: [0, \rho_*] \to [0, \infty)$ satisfying:*
- *(H1) $I \in L^1([0, \rho_*], r\,dr)$ with $D_I \equiv 2\pi\int_0^{\rho_*} I(r)\frac{r^2+2}{\sqrt{r^2+4}}\,dr > 0$;*
- *(H2) Central boundedness $I \in L^\infty([0, r_0])$ for some $r_0 \in (0, \rho_*]$ (or, via Hölder's inequality on $s K_A(s, u_0) \le C_{\rho_*}[1 + \ln\frac{s+u_0}{|s-u_0|}]$, any $I \in L^p([0, r_0], dr)$ with $p > 1$).*

*Then dominated convergence on both $F_{\rm tot}(u_0) \to D_I$ and $X_{\rm tot}(u_0)/u_0$ yields rigorously:*
$$\boxed{g_{\rm FS}^{\rm transp}(0;\,I) \equiv \lim_{u_0 \to 0^+} \frac{\bar{x}(u_0) - u_0}{u_0} = \frac{-2\displaystyle\int_0^{\rho_*} \frac{I(r)}{(r^2 + 4)^{3/2}}\,dr}{\displaystyle\int_0^{\rho_*} I(r)\frac{r^2 + 2}{\sqrt{r^2 + 4}}\,dr} < 0, \qquad \lim_{\rho_*\to 0} g_{\rm FS}^{\rm transp}(0;\,I) = -\frac{1}{4}.} \tag{14}$$
- **Sharpness Verification (Test 4)**: For the $L^{3/2}$ cusp $I(r) = r^{-1/2}$, Eq. (14) gives `-0.21842965` while direct evaluation gives $g(10^{-3}) = -0.21594666$, $g(10^{-4}) = -0.21765174$, $g(10^{-6}) = -0.21835216$ (err `7.75e-05`). Conversely, at $p = 1$ (Ref. Counterexample A18: $I_{\rm A18}(r) = 1 + \sum_{k=2}^\infty \frac{r_k}{h_k}\mathbf{1}_{[r_k, r_k+h_k]}(r)$, $r_k = 2^{-k}, h_k = r_k e^{-4^k}$), formal Eq. (14) yields $D_I = 10.20823748$, $g_{\rm formal} = -0.21355545$, while along $u_n = 2^{-n}$ resonant flux blowup drives $g(u_n) \to -1$:

| $n$ | Offset $u_n$ | Resonant Flux $F_{\rm res}(u_n)$ | Total Flux $F_{\rm tot}(u_n)$ | Actual $X_{\rm tot}(u_n)/u_n$ | Actual $g(u_n)$ (vs Eq. (14) `-0.213555`) |
|---:|---|---:|---:|---:|---:|
| `2` | `2^-2` (`0.250000`) | `9.5858` | `17.1058` | `7.905427` | `-0.53785215` |
| `3` | `2^-3` (`0.125000`) | `16.7757` | `25.7860` | `8.010432` | `-0.68934986` |
| `4` | `2^-4` (`0.062500`) | `32.3857` | `42.0259` | `8.029399` | `-0.80894172` |
| `5` | `2^-5` (`0.031250`) | `64.1926` | `74.1241` | `8.031279` | `-0.89165089` |
| `6` | `2^-6` (`0.015625`) | `128.0962` | `138.1679` | `8.030362` | `-0.94187969` |
| `7` | `2^-7` (`0.007812`) | `256.0481` | `266.1885` | `8.029441` | `-0.96983551` |
| `8` | `2^-8` (`0.003906`) | `512.0241` | `522.1985` | `8.028865` | `-0.98462488` |

- **Partial Occultation ($R_{\rm crit}(\rho_*) < R_{\rm occ} < 1$)**: For a uniform disk, $g_{\rm partial}(\rho_*, R_{\rm occ}) = \frac{\rho_* x_+ \mu_+}{x_+^2 - R_{\rm occ}^2} - 1$. At $\rho_* = 1$ ($R_{\rm crit}(1) = 0.618034$), $R_{\rm occ} = 0.80$ gives $g_{\rm partial}(1, 0.8) = -0.0422676244318824596 < 0$ (2D quad err `1.10e-11`), flipping positive only above $R_{\rm occ,0}(1) = 0.850650808352039932$.

### Theorem 3B (Grazing Occultation, Interior Limb Trace $I(\rho_*^-)$, Uniqueness, & Fixed-Shape Small-$\rho_*$ Scaling)
*Under (H1)–(H2) (or $L^p([0, r_0], dr), p > 1$) and existence of a finite interior left-hand limb trace $I(\rho_*^-) \equiv \lim_{r\to\rho_*^-} I(r) \in [0, \infty)$, exact grazing $R_{\rm occ} = R_{\rm crit}(\rho_*)$ gives:*
$$\boxed{g_{\rm grazing}(I) = g_{\rm FS}^{\rm transp}(0;\,I) + \frac{\pi\,\rho_*\,R_{\rm crit}(\rho_*)\,I(\rho_*^-)\,\big[A_{\rm PSPL}(\rho_*) - 1\big]}{4\,D_I}.} \tag{15}$$
1. **Existence & Uniqueness of $\rho_{*,\rm flip}(\Gamma)$ for Linear Limb Darkening ($\Gamma \in [0, 1)$)**: Strict decrease of $N(\rho_*) = s^2/[\rho_*(s+\rho_*)^3]$ and strict increase of $J_\Gamma(\rho_*)$ prove uniqueness of $\Phi_\Gamma(\rho_{*,\rm flip}) = 1$ (Test 4: `all_dPhi_negative = True`):

| $\Gamma$ | $\rho_{*,\rm flip}(\Gamma)$ (20-digit root of $\Phi_\Gamma = 1$) | $R_{\rm crit}(\rho_{*,\rm flip})$ | $d\Phi_\Gamma/d\rho_*$ at root |
|---:|---:|---:|---:|
| `0.00` | `0.3131712173130154378` | `0.855599677167` | `-4.675084` |
| `0.30` | `0.23396327778554386532` | `0.889837462951` | `-5.768836` |
| `0.50` | `0.17620771039376675014` | `0.915769786902` | `-7.175229` |
| `0.70` | `0.11261972708970446932` | `0.945274282063` | `-10.382206` |
| `0.90` | `0.040548150540493473905` | `0.979931422679` | `-26.164044` |
| `0.99` | `0.0042237106631695570867` | `0.997890374632` | `-238.258900` |
| `1.00` | None ($I(\rho_*^-)=0$: pointwise $g_{\rm grazing}=g_{\rm transp}<0\ \forall\,\rho_*>0$) | — | — |

2. **Vanishing Limb Trace ($I(\rho_*^-) = 0$) & Family-Dependent Small-$\rho_*$ Scaling (`A18` Minor Closed)**:
   For any profile satisfying (H1)–(H2) with $I(\rho_*^-) = 0$, $\Delta g_{\rm grazing}(u_0) \to 0$ pointwise at fixed $\rho_* > 0$. Specifically for square-root limb behavior $I(r) \sim c_{\rm limb}\sqrt{1 - r/\rho_*}$, $\Delta g_{\rm grazing}(u_0) = +C_{1/2}(\rho_*)\sqrt{u_0/\rho_*} + o(\sqrt{u_0/\rho_*})$ (measured log-log slope `0.5000` for $\Gamma = 1$ vs `2.0000` for quadratic vanishing limb $6(1-t)^2$). **Important family qualification**: the divergence $C_{1/2}(\rho_*) \propto \rho_*^{-1}$ as $\rho_* \to 0^+$ holds specifically for a **fixed-shape scale-self-similar limb-darkening family** $I_{\rho_*}(r) = \Phi(r/\rho_*)$ (equivalently $\rho_*^{-2} w(r/\rho_*)$ with fixed nonzero square-root limb amplitude, such as $\Gamma = 1$, where $\rho_* C_{1/2}(\rho_*) \to \frac{2\sqrt{2}\,\Gamma(7/4)}{3\pi^{3/2}\,\Gamma(9/4)} = 0.13734501$). If the profile shape varies with $\rho_*$, $C_{1/2}(\rho_*)$ need not diverge: for the Round 5 referee's counterexample $I_{\rho_*}(r) = 1 - r/\rho_* + \rho_*\sqrt{1 - r/\rho_*}$, the limb coefficient scales as $\rho_*$ while $D_I \sim \pi\rho_*$, yielding the finite limit $\lim_{\rho_* \to 0^+} C_{1/2}(\rho_*; I_{\rho_*}) = \frac{\Gamma(7/4)}{3\sqrt{\pi}\,\Gamma(9/4)} = 0.15255195$ (evaluated below in the true inner boundary layer $u_0/\rho_* = 10^{-8}\rho_*^2 \ll \rho_*^2$, where the $\rho_*\sqrt{1-r/\rho_*}$ term dominates the linear $1-r/\rho_*$ term):

| $\rho_*$ | Fixed-Shape $\Gamma=1$: $C_{1/2}(\rho_*)$ | $\rho_* \cdot C_{1/2}(\rho_*; \Gamma=1)$ (exact limit `0.13734501`) | Varying-Shape $I_{\rho_*}(r)$: $C_{1/2}(\rho_*)$ (exact limit `0.15255195`) |
|---:|---:|---:|---:|
| `0.1` | `1.180` | `0.117963` | `0.11565078` |
| `0.01` | `13.530` | `0.135297` | `0.14831111` |
| `0.001` | `137.139` | `0.137139` | `0.15213123` |
| `0.0001` | `1373.246` | `0.137325` | `0.15251955` |

---

## 5. Corrected Numerical Benchmarks: Endpoint Reconciliation (`A4`), Dense-Grid Infima (`A11`), & Hybrid-Quadrature Spline Audit (`A10`)

### 5.1 Reconciliation of the Round 6 Seat A4 Endpoint Failure & Exact Limb Zero-Shift Identity
From lens-centered polar integration with exact analytical radial primitives $P_A(r) = \frac{1}{2}r\sqrt{r^2+4}$ and $P_X(r) = \frac{1}{3}(r^2+1)\sqrt{r^2+4} - \frac{2}{3}$, at exact limb crossing $u = \rho_*$ one obtains the elementary endpoint identity (recovering **Mao & Witt 1998, Eqs. 14–15**):
$$\boxed{A_{\rm FS}^{\rm unif}(\rho_*, \rho_*) = \frac{2}{\pi\rho_*}\!\left(1 + \frac{1 + \rho_*^2}{\rho_*}\arctan\rho_*\right), \qquad g_{\rm FS}^{\rm unif}(\rho_*, \rho_*) \equiv 0 \qquad \forall\,\rho_* > 0.} \tag{16}$$
- **Root Cause & Verification (Test 6)**: Substituting $u = 3 + 10^{-11}$ into Seat A4's archived contour rule (finest panel ending at $\pi - 10^{-8}$) produced spurious $g_{\rm FS} = +1.02788016e-03$, inflating A4's $\rho_* = 3.0$ residuals to `0.21073227` / `0.39192390`. Our 12-level singularity-split quadrature matches 35-digit `mpmath` to `0.00e+00` / `0.00e+00` at $u = 3.0$ (`A = 1.095725741123489945859403`) and gives $g_{\rm FS}(3 + 10^{-11}) = 1.674497577629e-11$ vs `mpmath` `1.674504987427e-11` (errors `2.22e-16` in $A$, `7.41e-17` in $g$).

### 5.2 Direct 48,001- & 12,001-Node Open-Domain Dense-Grid Numerical Infima (`A11`)
We evaluate $(A_{\rm FS}, g_{\rm FS})$ using our independent hybrid analytical-radial-primitive quadrature directly on both 12,001-node and 48,001-node positive grids on $[0, 3]$, solve the exact 2% dip upper boundary $f_{L,\max}$ via `brentq` (`xtol=1e-14`), and minimize directly over $f_L \in (f_{L,\min}, f_{L,\max})$ via global multi-start scanning, 85-iteration pure golden-section search, and exact $\max F + \min F = 0$ root-finding (`admissible_all_48k = True`). **All 16 entries below are reported strictly as empirically computed numerical infima on $u \in [0, 3]$** (for boundary-attained rows where $f_L \to f_{L,\min}^+$, stopping the numerical right-hand probe at $f_{L,\min} + 10^{-13}$ leaves a negligible sub-precision margin of `2.08e-13` at $\rho_* = 0.25$ below the 11-decimal published precision):

| $\rho_*$ | Exact $f_{L,\min}$ | Exact $f_{L,\max}$ (2% dip) | $f_L$ at Anch. Inf. (48k) | **Anchored Infimum $\max_{u\le 3}|\mathcal{I}(0,u)|$ — 48,001 pts (12,001 pts)** | $f_L$ at Sup. Inf. (48k) | **Subint. Infimum $\sup|\mathcal{I}|$ — 48,001 pts (12,001 pts)** |
|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `0.28100868` | `0.91516333618` | $\to f_{L,\min}^+$ | `0.50347590551` (`0.50347597530`) | $\to f_{L,\min}^+$ | `0.72658958980` (`0.72658955895`) |
| `0.50` | `0.31063391` | `0.86110515290` | $\to f_{L,\min}^+$ | `0.56167264673` (`0.56167267912`) | $\to f_{L,\min}^+$ | `0.88433018388` (`0.88432995060`) |
| `0.80` | `0.34284767` | `0.82867116134` | $\to f_{L,\min}^+$ | `0.61847959332` (`0.61847961218`) | $\to f_{L,\min}^+$ | `0.99165372733` (`0.99165371829`) |
| `1.00` | `0.36180340` | `0.82033413669` | $\to f_{L,\min}^+$ | `0.64687383872` (`0.64687385342`) | $\to f_{L,\min}^+$ | `1.03502399408` (`1.03502398281`) |
| `1.50` | `0.40000000` | `0.82310555741` | $\to f_{L,\min}^+$ | `0.67870716385` (`0.67870717352`) | `0.42981996486` | `1.08086523795` (`1.08086522272`) |
| `2.00` | `0.42677670` | `0.83838960148` | $\to f_{L,\min}^+$ | `0.63971904187` (`0.63971904840`) | `0.50372129552` | `1.04033371280` (`1.04033371258`) |
| `3.00` | `0.45801257` | `0.86624974187` | `0.53804819270` | `0.20162612662` (`0.20162613130`) | `0.47758581840` | `0.37389217577` (`0.37389218618`) |
| `4.00` | `0.47360680` | `0.84618269975` | `0.63218585473` | `0.01793157015` (`0.01793157020`) | `0.62602320062` | `0.02798830090` (`0.02798830096`) |

*(Pointwise checks: $\rho_* = 0.25, f_L = 0.28105$ gives anchored `0.50356608654` (12k) / `0.50356601676` (48k); at $\rho_* = 3.00$, 48k anchored infimum `0.20162612662` at $f_L = 0.53804819270$ has $g_{\rm obs}(0) = 0.01477731 > 0$, $\mathrm{dip} = 70.0403\%$, and 48k subinterval infimum is `0.37389217577` at $f_L = 0.47758581840$.)*

### 5.3 Hybrid-Quadrature `96x360` Log-Limb Bicubic Spline Audit (`A10` Closed)
The split-limb bicubic spline (`96x360`, $\varepsilon_l = 10^{-8}$, $z \in [0.002, 160]$, built with 64-pt radial cosine-GL) is audited throughout all probes and both 10,000-point loops against an independently implemented **hybrid analytical-radial-primitive angular quadrature**: ordinary 256-node Gauss–Legendre for $|u/\rho_* - 1| \ge 0.05$, composite 64-node Gauss–Legendre across 12-level graded split limb panels for $0 < |u/\rho_* - 1| < 0.05$, and exact closed forms at $u = 0$ and $u = \rho_*$.

#### Dual-Branch Reference Refinement Self-Audit (`GL256/limb-GL64` vs `GL512/limb-GL128` vs `scipy.integrate.quad`)
Every probe below tests a genuinely distinct higher-order rule on its active branch (max refinement differences `6.39e-14` in $A$, `3.41e-15` in $g$; max vs `quad` `1.02e-14` in $A$, `3.20e-13` in $g$):

| Self-Audit Probe | $\rho_*$ | $z = u/\rho_*$ | Active Branch Refinement Tested | $|\Delta A|$ (Refined) | $|\Delta g|$ (Refined) | $|\Delta A|$ (`quad`) | $|\Delta g|$ (`quad`) |
|---|---:|---:|---|---:|---:|---:|---:|
| `nonlimb_interior` | `0.06` | `0.01269042316` | ordinary_nonlimb (GL256->GL512) | `7.11e-15` | `3.41e-15` | `7.11e-15` | `2.41e-15` |
| `limb_R3_probe` | `0.06` | `0.999998` | composite_limb (GL64->GL128) | `6.39e-14` | `3.12e-15` | `7.11e-15` | `3.20e-13` |
| `limb_R6_worst` | `0.06` | `1.0000007859413187` | composite_limb (GL64->GL128) | `2.13e-14` | `5.78e-16` | `7.11e-15` | `2.31e-16` |
| `nonlimb_exterior` | `0.06` | `152.82158401` | ordinary_nonlimb (GL256->GL512) | `1.33e-15` | `1.93e-16` | `9.77e-15` | `1.93e-16` |
| `limb_ultra_050` | `0.5` | `0.9999999` | composite_limb (GL64->GL128) | `4.44e-15` | `2.44e-15` | `1.02e-14` | `2.11e-15` |
| `nonlimb_far_245` | `2.45` | `160.001` | ordinary_nonlimb (GL256->GL512) | `2.66e-15` | `0.00e+00` | `2.44e-15` | `0.00e+00` |

#### Dedicated & Adversarial Probes (Evaluated Against Hybrid GL256 / Composite-GL64 Reference)

| Probe / Benchmark Point | Reference Branch | Reference $A_{\rm ref}$ | Observed $|\Delta A|$ | Observed $|\Delta g|$ |
|---|---|---:|---:|---:|
| Codex R3 Limb Probe (rho=0.06, z=0.999998) | composite-GL64 limb | `21.246406897063` | `1.315771e-06` | `6.854617e-08` |
| Symm Limb Probe+ (rho=0.06, z=1.000002) | composite-GL64 limb | `21.245804229999` | `1.596836e-06` | `6.854383e-08` |
| Ultra-Limb- (rho=0.06, z=0.9999999) | composite-GL64 limb | `21.246123808644` | `2.848501e-07` | `2.002491e-08` |
| Ultra-Limb+ (rho=0.06, z=1.0000001) | composite-GL64 limb | `21.246087318149` | `5.660556e-07` | `2.002513e-08` |
| R6 Seeded Worst Pt (rho=0.06, z=1.000000785941) | composite-GL64 limb | `21.245979359296` | `2.686041e-06` | `1.198090e-07` |
| Codex R4 Adv Interior (rho=0.06, z=0.01269042316) | GL256 non-limb | `33.346989672046` | `3.163547e-06` | `4.404695e-08` |
| Codex R4 Adv Exterior (rho=0.06, z=152.82158401) | GL256 non-limb | `1.000270070487` | `6.255499e-07` | `1.072269e-06` |
| Codex R2 Pt1 (rho=0.06, z=1.001) | composite-GL64 limb | `21.161395035994` | `1.211542e-07` | `7.067873e-10` |
| Codex R2 Pt2 (rho=0.06, z=20.0001) | GL256 non-limb | `1.229365420709` | `6.403614e-08` | `2.630205e-07` |
| Outer Transition (rho=0.06, z=160.001) | GL256 non-limb | `1.000225665740` | `1.672245e-08` | `1.716543e-08` |

#### Full-Loop Empirical Test-Grid Audit (Disclosing Both Legacy $u = 12$ Clipping & Hybrid Branch Split)
- **Round 6 Seeded 10,000-Point Sample (`seed=20261231`, `1142/10,000` clipped at $u = 12$; hybrid split: `5045/10,000` composite-GL64 limb + `4955/10,000` GL256 non-limb)**:
  - Observed empirical maxima: $|\Delta A| = 2.6860410e-06$ at $(\rho_* = 0.060000, z = 1.000000785941)$, $|\Delta g| = 6.7240043e-07$ at $(\rho_* = 0.095695, z = 24.846574141232)$.
- **Exact Same 10,000-Point Sample UNCLIPPED ($u$ up to `393.06`, $z$ up to $170$; hybrid split: `5045/10,000` composite-GL64 limb + `4955/10,000` GL256 non-limb)**:
  - Full-sample empirical maxima: $|\Delta A| = 2.6860410e-06$, $|\Delta g| = 6.7240043e-07$.
  - Previously clipped subset $u > 12$ (`1142` pts): $|\Delta A| = 6.182e-08$, $|\Delta g| = 4.016e-07$.
- **Fresh 2,000-Point Corner-Dense Adversarial Scan ($\rho_* \in \{0.06, 0.0605, 0.08, 0.50, 2.45\}, z \in [0.002, 170]$)**:
  - Observed empirical maxima: $|\Delta A| = 3.1628700e-06$ at $(\rho_* = 0.0600, z = 0.01246929)$, $|\Delta g| = 1.0611690e-06$ at $(\rho_* = 0.0600, z = 151.60134501)$.
- *(All spline accuracies are reported strictly as observed empirical maxima on the stated test grids, not as a proved uniform analytic error bound.)*

### 5.4 Conditional 5p-Marginalized 3-Tier SNR Ladder (Re-Verified on `96x360` Spline)

| Synthetic SNR Tier (Exact QR 5p-Marginalized, 66 mo, $u_0=0.55$) | Lens Profile | Phot-Only $\Delta\chi^2$ | Astro-Only $\Delta\chi^2$ | Joint $\Delta\chi^2$ | Cross-Channel Gain |
|---|---|---:|---:|---:|---:|
| Tier 1 (Roman / Gaia DR5, $G=14, \theta_{\rm E}=5.53\text{ mas}, t_{\rm E}=400\text{ d}, \sigma_{\rm AL}=0.10\text{ mas}, 1\%$ phot, 80 ep) | Smooth Boson ($n=1, r_0=1.30$) | `149.2` | `1.3` | `531.4` | `+381.0` |
|  | Thick Shell ($x_s=1.50, \delta=0.35$) | `26332.8` | `1.9` | `28811.8` | `+2477.1` |
| Tier 2 (Bright Gaia DR4, $G=15.6, \theta_{\rm E}=2.0\text{ mas}, t_{\rm E}=110\text{ d}, \sigma_{\rm AL}=0.25\text{ mas}, 1.5\%$ phot, 70 ep) | Smooth Boson ($n=1, r_0=1.30$) | `28.1` | `0.0` | `51.5` | `+23.4` |
|  | Thick Shell ($x_s=1.50, \delta=0.35$) | `5873.4` | `0.1` | `5960.5` | `+87.1` |
| Tier 3 (Faint `ULENS-0323`-like DR4, $G=17.2, \theta_{\rm E}=1.6\text{ mas}, t_{\rm E}=119\text{ d}, \sigma_{\rm AL}=0.55\text{ mas}, 2.5\%$ phot, 70 ep) | Smooth Boson ($n=1, r_0=1.30$) | `10.9` | `0.0` | `15.5` | `+4.6` |

*(Limitations: synthetic uniform scan times/angles with simplified equal-weight parallax factor; omitted trajectory orientation $\phi_\mu$, orbital microlensing parallax $\vec{\pi}_E$, and background blend $F_B$; conditional fitting statistics requiring survey-specific null calibration.)*

---

## 6. Verified Primary Literature & Priority Attribution

1. **Mao, S., & Witt, H. J. (1998)**, *"Extended Source Effects in Astrometric Gravitational Microlensing"*, MNRAS 300, 1041 (`astro-ph/9804045`) — Eqs. (14)–(15) give the exact uniform-disk limb zero-shift identity recovered via analytical radial primitives in §5.1.
2. **Takahashi, R. (2003)**, *"Astrometric Microlensing by Finite-Size Lenses"*, ApJ 595, 418 (`10.1086/377151`).
3. **Lee, C.-H., Seitz, S., Riffeser, A., & Bender, R. (2010)**, *"Finite-source and finite-lens effects in astrometric microlensing"*, MNRAS 407, 1597–1608 (`DOI: 10.1111/j.1365-2966.2010.17049.x`, `arXiv:1005.3021`).
4. **Lake, E., & Zheng, Z. (2017)**, *"Gravitational Lensing by Ring-Like Structures"*, MNRAS 465, 2018–2032 (`DOI: 10.1093/mnras/stw2840`, `arXiv:1601.03051`).
5. **Wyrzykowski, Ł., et al. (2020)**, A&A 633, A98 (`arXiv:1901.07281`).
6. **Bhandari, L. S., Rentala, V., Thalapillil, A. M., & Verma, H. (2025)**, *"Probing Exotic Astrophysical Dark Objects through Astrometric Microlensing from Gaia"* (`arXiv:2511.21823v1`).
7. **Wyrzykowski, Ł., et al. (2026)**, *"Gaia Data Release 4. Microlensing events from all over the sky with photometry, astrometry, and lens masses"* (`arXiv:2612.04044v1`).
8. **Kaczmarek, Z., et al. (2026)**, *"Microlensing black holes from Gaia Data Release 4"* (`arXiv:2612.06217v1`).
9. **Qi, S., et al. (2026)**, *"Mapping the Gaia DR4 Black Hole Candidates with LAMOST Spectroscopic Observations"* (`arXiv:2612.09854v1`).
