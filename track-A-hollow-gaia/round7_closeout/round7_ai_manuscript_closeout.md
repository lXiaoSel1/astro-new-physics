# Paper A-I (Round 7 Final Closeout): Identifiability, Non-Identifiability Obstructions, and Exact Diagnostics for Non-Monotonic Dark Lenses in Unresolved Microlensing

- **Track / Venue Target**: Track A (`track-A-hollow-gaia/round7_closeout`) — Paper A-I (Mathematical Microlensing Identifiability Theory; target venue: MNRAS / PRD)
- **Date (UTC)**: `2026-12-31T01:12:00Z`
- **Zero-Drift Programmatic Provenance**: Every numerical figure in this document is programmatically rendered directly from `round7_ai_results.json` produced by `round7_ai_verify.py` (CPU-only, $\le 2$ threads, runtime `34.45 s`; all Wave 1–6 files preserved byte-for-byte untouched).
  - `round7_ai_verify.py` SHA-256: `03da439d59ee8479256e006fa0ac101e57d751b1f84d476760bbd08d36e6ad39`
  - `round7_ai_results.json` SHA-256: `19140b97b2178c0d4b6a05d0ca4919d12e4be2399eff84ec466c6ee24d0a4449`
- **Live Verification Summary (`all_checks_ok = True`)**: Test 1 (`A8`): `True` | Test 2 (`A7/Lemma 1/A19`): `True` | Test 3 (`Thm 1B/A20`): `True` | Test 4 (`A9/A18`): `True` | Test 5 (`A10`): `True` | Test 6 (`A11/A4`): `True`.
- **Scope Boundary**: This standalone theoretical manuscript establishes exact mathematical identifiability laws, non-identifiability obstructions, radial-fold geometry, finite-source/occultation polarity criteria, and dense-grid numerically optimized confusion maps for unresolved photometric–astrometric microlensing. Observational Gaia DR4 profiling and exclusion constraints belong strictly to the companion study (Paper A-II); no observational detection or Gaia exclusion bound is claimed here.

---

## Summary of Round 7 Closeout (All Three Codex Round-4 Revision Packages)

This revision closes all three substantive revision packages identified in the Round 4 independent referee report (`codex_audit_round4_ai_bmain_gpt63_astra_max_20261230.md`, §§2.1, 3.1, and 4), while preserving every closed Round 6 result (`A8`, `A7`, `Lemma 1`, `Thm 1B(3)`) and incorporating the referee's stronger global shell-curvature factorization:

1. **Package 1 — Complete Repair of Remaining Mathematical Hypotheses (`A18`, `A19`, `A20`, plus `A7` & `A8` refinements)**:
   - **Theorems 3A–3B (`A18` Central Regularity & Sharpness)**: Adds the explicit sufficient central boundedness hypothesis $I \in L^\infty([0, r_0])$ for some $r_0 \in (0, \rho_*]$ (together with $I \in L^1([0, \rho_*], r\,dr)$, $D_I > 0$, noting the sharp Hölder extension to $L^p([0, r_0], dr)$ for any $p > 1$), gives the complete dominated-convergence interchange proof for both flux and first moment, restricts the $+C_{1/2}\sqrt{u_0/\rho_*}$ boundary-layer scaling specifically to square-root limb profiles (e.g. $\Gamma = 1$), and verifies the referee's $L^1([0,1], dr)$ counterexample A18 numerically ($g(u_n) = -0.537852 \to -0.984625$ as $n = 2 \to 8$, approaching $-1$ while Eq. (13) predicts `-0.213555`).
   - **Pointwise Convergence Representative (`A19`)**: Specifies the unique continuous canonical derivative representative $\kappa_{\rm can}(x) \equiv \frac{m'(x)}{2x}$ on open $C^1$-diffeomorphic image intervals $(x_a, x_b)$ (and at every point of differentiability of $m$, agreeing with $\kappa$ at continuity points and a.e.), verifying the referee's point-modification counterexample at $x = 2$ ($\bar\kappa = 1/4$, $\mathcal{N} = -32/45 = -0.7111111111$, $\kappa_{\rm mod}(2) - \bar\kappa = +3/4$, $\kappa_{\rm can}(2) - \bar\kappa = -1/4$).
   - **Theorem 1B(2) All-Branch Non-Axisymmetric Protection (`A20`)**: Protects **every** contributing image curve $\gamma_1, \dots, \gamma_K$ (3rd-order vanishing on $\bigcup_{j=1}^K \gamma_j$ or off-branch disjoint support) together with explicit quantitative small-$|\epsilon|$ bounds that preserve $\kappa_{\rm tot} > 0$ and exclude newly created image branches. Numerically verifies both the referee's 3-image Plummer counterexample ($|\mu_2|: 2.501171 \to 2.504596$) and our repaired all-branch protected non-axisymmetric perturbation (`max |dA| = 0.00e+00`, `max |dtheta| = 0.00e+00`).
   - **`A8` & `A7` Refinements**: Incorporates (with transparent attribution to the independent referee) the exact global wall-curvature factorization $P(q) = (o-q)^2(2q^2+4oq+3o^2)+2qi^3 > 0$ removing $\delta \le 2/3$ and $P(s) > 0$ for all $\delta \in (0, 2)$, plus strict thickness monotonicity via $t = \sqrt{\delta/2}$, and corrects the Round 6 finite-grid infimum of $m(x) = 1 - e^{-x}$ to the exact $\inf_{x>0} u'(x) = 1$.
2. **Package 2 — Corrected Numerical Benchmarks (`A10` Zero-Mismatch Spline Audit & `A11` Direct Dense-Grid Confusion Optimization)**:
   - **`A10` Zero Reference Mismatch & $u = 12$ Clip Disclosure**: Replaces the 64-pt radial quadrature inside the actual 10,000-point seeded spline loop with a genuinely independent 256-node lens-centered angular quadrature using exact analytical radial primitives and 12-level limb panel splitting (self-audited against 512-node quadrature to `7.11e-15` and `scipy.integrate.quad` to `1.02e-14`). Replaying the exact Round 6 seeded sample (`seed=20261231`, explicitly disclosing that `1142/10,000` points were clipped at $u = 12$) gives observed maxima $|\Delta A| = 2.6860410e-06$ at $(\rho_* = 0.0600, z = 1.000000785941)$ and $|\Delta g| = 6.7240043e-07$. Evaluating the exact same sample **unclipped** (up to $u = 393.06$) confirms clean behavior above $u = 12$ (`max |dA| = 6.182e-08`, `max |dg| = 4.016e-07` on the `1142` points with $u > 12$). On the fresh 2,000-pt corner scan and the referee's two fresh in-domain points, empirical maxima are $|\Delta A| = 3.163547e-06$ and $|\Delta g| = 1.072269e-06$.
   - **`A11` Direct 12,001- & 48,001-Node Dense-Grid Optimization**: Minimizes the actual dense-grid confusion objective directly over the exact open domain $(f_{L,\min}, f_{L,\max})$ (solving the exact 2% dip boundary $f_{L,\max}$ by `brentq`, confirming $f_{L,\max}(3.0) = 0.86624974187$) using global multi-start + 85-step pure golden-section polish (exact on non-smooth minimax V-kinks) + exact $\max F + \min F = 0$ root-finding. On 12,001 positive nodes at $\rho_* = 3.0$, this recovers the exact admissible minima `0.20162613130` ($f_L = 0.53804819075$) and `0.37389218618` ($f_L = 0.47758581458$); on 48,001 positive nodes, these refine strictly to `0.20162612662` ($f_L = 0.53804819270$, $g_{\rm obs}(0) = 0.01477731 > 0$, $\mathrm{dip} = 70.0403\%$) and `0.37389217577` ($f_L = 0.47758581840$).
3. **Package 3 — Reconciliation of the Round 6 Seat A4 Endpoint Integration Failure**:
   - Proves the exact elementary uniform-disk limb zero-shift identity $A_{\rm FS}^{\rm unif}(\rho_*, \rho_*) = \frac{2}{\pi\rho_*}(1 + \frac{1+\rho_*^2}{\rho_*}\arctan\rho_*)$ and $g_{\rm FS}^{\rm unif}(\rho_*, \rho_*) \equiv 0$ for every $\rho_* > 0$.
   - Reproduces Seat A4's Round 6 endpoint bug (substituting $u = 3 + 10^{-11}$ into a contour quadrature whose finest panel ended at $\pi - 10^{-8}$ yielded spurious $g_{\rm FS} = +1.02788016e-03$, inflating anchored/subinterval residuals to `0.21073227` / `0.39192390`), and verifies our singularity-split endpoint quadrature to error `0.00e+00` / `0.00e+00` at $u = 3.0$ and `2.22e-16` / `7.41e-17` at $u = 3.0 + 10^{-11}$ (where $g_{\rm FS} = 1.67450498743e-11$, matching 35-digit `mpmath` far below $10^{-12}$).

---

## 1. Setup, Canonical Convergence Representative, & Repaired Monotonicity Lemma

Let an axisymmetric dark ($f_L = 0$) gravitational lens of total mass $M$ have nonnegative locally integrable dimensionless convergence $\kappa \in L^1_{\rm loc}([0, \infty))$ with finite normalized mass $\int_0^\infty 2 x\kappa(x)\,dx = 1$, enclosed cylindrical mass fraction $m(x) = \int_0^x 2 x'\kappa(x')\,dx'$ (locally absolutely continuous on $[0, \infty)$), and mean interior convergence $\bar{\kappa}(x) = m(x)/x^2$. Because $m(x)$, $\bar{\kappa}(x)$, the odd radial lens map $u(x) = x(1 - \bar{\kappa}(x))$, and every lensing observable depend solely on the $L^1$ equivalence class of $\kappa$, **pointwise** identities must be stated for the **canonical derivative representative**:
$$\kappa_{\rm can}(x) \equiv \frac{m'(x)}{2x} \qquad \text{(defined at every point } x > 0 \text{ where } m \text{ is differentiable; agreeing with } \kappa \text{ at continuity points and a.e.).} \tag{1a}$$
On any open interval $(x_a, x_b) \subset (0, \infty)$ where $u$ is $C^1$, $m(x) = x[x - u(x)]$ is $C^1$ everywhere on $(x_a, x_b)$, so $\kappa_{\rm can} \in C^0((x_a, x_b))$ is uniquely defined everywhere on $(x_a, x_b)$ and satisfies pointwise:
$$u(x) = x\big(1 - \bar{\kappa}(x)\big), \qquad \lambda_t(x) = \frac{u(x)}{x} = 1 - \bar{\kappa}(x), \qquad \lambda_r(x) = u'(x) = 1 + \bar{\kappa}(x) - 2\kappa_{\rm can}(x), \tag{1b}$$
with $\bar{\kappa}'(x) = \frac{2}{x}[\kappa_{\rm can}(x) - \bar{\kappa}(x)]$ everywhere on $(x_a, x_b)$. (At an isolated jump discontinuity $x_0$ of $\kappa$ where one-sided limits $\kappa(x_0^\pm)$ differ, $u'(x_0)$ does not exist two-sidedly; the relations above hold on each open continuity interval with one-sided traces $\kappa(x_0^\pm) = m'(x_0^\pm)/(2x_0)$.)

For an unresolved point source at $\vec{u}(t)$ ($u = |\vec{u}| > 0$) with flux-weighted centroid shift $\Delta\vec{\theta}(t) = \theta_{\rm E}[\bar{\vec{x}}(t) - \vec{u}(t)]$, define:
$$g(u) \equiv \frac{\Delta\vec{\theta}(t)\cdot\hat{u}(t)}{\theta_{\rm E}\,u(t)}, \qquad \mathcal{C}(t) \equiv \Delta\vec{\theta}(t) \times \hat{u}(t), \qquad F(u) \equiv u^2\big(1 + g(u)\big)^2 - 2\int_{u_a}^u v\,A(v)\,dv. \tag{2}$$

### Lemma 1 (Shell Excess $\Rightarrow$ Failure of Monotonic Non-Increase)
1. **Direct Integral Monotonicity (No Differentiability or Absolute Continuity Required)**: Suppose $\kappa$ admits a **monotonically non-increasing** representative $\tilde{\kappa}: [0, \infty) \to [0, \infty)$ ($\tilde{\kappa}(x_1) \ge \tilde{\kappa}(x_2)$ for all $0 \le x_1 \le x_2$, permitting arbitrary downward jump discontinuities). Then for every $x > 0$,
   $$\bar{\kappa}(x) = \frac{2}{x^2}\int_0^x x'\tilde{\kappa}(x')\,dx' \ge \frac{2}{x^2}\int_0^x x'\tilde{\kappa}(x)\,dx' = \tilde{\kappa}(x) \quad \Longrightarrow \quad \tilde{\kappa}(x) - \bar{\kappa}(x) \le 0$$
   (in particular $\kappa_{\rm can}(x) \le \bar{\kappa}(x)$ at every point of differentiability of $m$, and both one-sided limits satisfy $\tilde{\kappa}(x^+) \le \tilde{\kappa}(x^-) \le \bar{\kappa}(x)$). Contrapositively, $\kappa_{\rm can}(x) > \bar{\kappa}(x)$ at any point of differentiability of $m$ implies that **no** representative of $\kappa$ is monotonically non-increasing.
   *(Verified in Test 2: downward step $\kappa = 0.8$ on $[0, 1]$, $0.2$ on $(1, 2]$, $0$ on $(2, \infty)$ is not locally AC yet gives $\bar{\kappa}(1.5) = 0.46666667$ and $\max(\tilde{\kappa} - \bar{\kappa}) = +1.11e-16 \le 0$.)*
2. **Locally Absolutely Continuous Special Case**: If $\tilde{\kappa}$ is locally absolutely continuous on $(0, \infty)$ with $\tilde{\kappa}'(x) \le 0$ a.e., then $\tilde{\kappa}$ is monotonically non-increasing and satisfies $\tilde{\kappa}(x) \le \bar{\kappa}(x)$ everywhere. *(Without absolute continuity, $\kappa' \le 0$ a.e. fails: the upward step $0.2$ on $[0, 1)$, $0.6$ on $[1, 2]$, $0$ on $(2, \infty)$ has $\kappa' = 0$ a.e. yet $\kappa_{\rm can}(1.5) = 0.6 > \bar{\kappa}(1.5) = 0.42222222$.)*
3. **Spherical 3D Monotonicity & Strict Logical Hierarchy**: If a spherical 3D density $\rho \ge 0$ is monotonically non-increasing, its Abel projection $\Sigma(x) = 2\int_0^\infty \rho(\sqrt{x^2+z^2})\,dz$ is monotonically non-increasing without differentiability assumptions. Hence:
   $$\exists\,x > 0\text{ (diff. pt. of }m\text{)}:\;\kappa_{\rm can}(x) > \bar{\kappa}(x) \;\Longrightarrow\; \text{no representative of }\kappa\text{ is non-increasing} \;\Longrightarrow\; \rho\text{ is not non-increasing (if spherical).}$$

---

## 2. Theorem 1A, Theorem 1B & Corollary 1C — Pointwise Diagnostics & Fundamental Obstructions

### Theorem 1A (Exact Forward Laws on a Single-Image Positive-Parity Branch — Closing A19)
*Let a transparent ($R_{\rm occ} = 0$), unblended ($f_S = 1, f_L = 0$), dark, axisymmetric point-source lens map an open source interval $I_u = (u_a, u_b) \subset (0, \infty)$ $C^1$-diffeomorphically onto a single positive-parity image branch $x: I_u \to (x_a, x_b)$ ($N_{\rm img}(u) \equiv 1$, $\lambda_t(x) = 1 - \bar{\kappa}(x) > 0$, $\lambda_r(x) = u'(x) > 0$). Let $\kappa_{\rm can}(x) \equiv \frac{m'(x)}{2x} \in C^0((x_a, x_b))$ denote the unique continuous canonical convergence representative on $(x_a, x_b)$ (agreeing with $\kappa(x)$ at every continuity point and a.e.). Then:*
1. **Strictly Necessary Consistency Conditions**:
   $$\mathcal{C}(t) \equiv 0, \qquad 1 + g(u) > 0, \qquad \sup_{[u_1, u_2] \subset I_u}\big|\mathcal{I}_{\rm 1-img}(u_1, u_2)\big| = \sup_{I_u} F - \inf_{I_u} F \equiv 0, \tag{3}$$
   *where $\mathcal{I}_{\rm 1-img}(u_1, u_2) \equiv F(u_2) - F(u_1) = \big[u^2(1+g(u))^2\big]_{u_1}^{u_2} - 2\int_{u_1}^{u_2} u\,A(u)\,du$.*
2. **Exact Pointwise Differentiation-Free Shell-Excess Equivalence**: Defining $\mathcal{N}(u) \equiv A(u) - (1 + g(u))^2$, for every $u \in I_u$ with $x = x(u) \in (x_a, x_b)$,
   $$\boxed{\mathcal{N}(u) = u\big(1 + g(u)\big)\,g'(u) = \frac{2\big[\kappa_{\rm can}(x) - \bar{\kappa}(x)\big]}{\big[1 - \bar{\kappa}(x)\big]^2\,\lambda_r(x)} \quad \Longrightarrow \quad \operatorname{sgn}\mathcal{N}(u) = \operatorname{sgn}g'(u) = \operatorname{sgn}\big[\kappa_{\rm can}(x) - \bar{\kappa}(x)\big].} \tag{4}$$
3. **Conditional Algebraic Inverse Tomography**: Given independent confirmation that $N_{\rm img} \equiv 1$ on $I_u$, for every $u \in I_u$,
   $$\boxed{x(u) = u\big(1 + g(u)\big), \qquad \bar{\kappa}(x) = \frac{g(u)}{1 + g(u)}, \qquad \kappa_{\rm can}(x) = \frac{1}{2}\!\left[1 + \frac{g(u)}{1 + g(u)} - \frac{1 + g(u)}{A(u)}\right].} \tag{5}$$

- **Why the Canonical Representative $\kappa_{\rm can}$ Is Essential (Ref. Counterexample A19, Test 2)**:
  For $\kappa(r) = \frac{1}{2}\mathbf{1}_{[0, \sqrt{2}]}(r)$ modified at a single point to $\kappa_{\rm mod}(2) = 1$, the mass profile $m(x)$ and all lensing observables are unchanged: at $x = 2$, $\bar{\kappa}(2) = 0.2500$, $u(2) = 1.5000$, $A(3/2) = 16/15 = 1.0666666667$, $1 + g(3/2) = 4/3$, and $\mathcal{N}(3/2) = -32/45 = -0.7111111111 < 0$. The point-modified value gives $\kappa_{\rm mod}(2) - \bar{\kappa}(2) = +0.7500 > 0$ (contradicting $\operatorname{sgn}\mathcal{N} = -1$), whereas the canonical representative $\kappa_{\rm can}(2) = m'(2)/4 = 0.0000$ gives $\kappa_{\rm can}(2) - \bar{\kappa}(2) = -0.2500 < 0$ and Eq. (5) recovers $\kappa_{\rm rec} = +0.00e+00 = \kappa_{\rm can}(2)$ identically.

---

### Theorem 1B (Fundamental Local Non-Identifiability Obstructions — Closing A20)
*On any bounded open window $I_u \subset (0, \infty)$ along a single trajectory (including non-radial tracks $u_0 > 0$), unresolved $(A(u), \Delta\vec{\theta}(u))$ satisfying $\mathcal{C}(t) \equiv 0$, $1+g > 0$, and $\sup_{[u_1,u_2]\subset I_u}|\mathcal{I}_{\rm 1-img}(u_1,u_2)| \equiv 0$ cannot locally certify $N_{\rm img} = 1$, global circular symmetry, or $\rho_* = 0$:*

1. **Exact Three-Image Area-Closure Mimic & Global $C^1$ Nonnegative Finite-Mass Realization**:
   For three same-side positive images $0 < x_1(u) < x_2(u) < x_3(u)$ of parities $(+, -, +)$ satisfying
   $$x_1^2 - x_2^2 + x_3^2 = X(u)^2 + C_2, \qquad x_1^3 - x_2^3 + x_3^3 = X(u)^3 + C_3, \tag{6}$$
   we have $A(u) \equiv X X'/u$, $\bar{x}(u) \equiv X(u)$, and $\mathcal{I}_{\rm 1-img}(u_1, u_2) \equiv 0$ on every subinterval $[u_1, u_2] \subset I_u$ despite $N_{\rm img}(u) = 3$. With $X(u) = \frac{7}{3} + \frac{36}{7}(u - \frac{1}{2})$, $x_1(u) = 2u$, $C_2 = \frac{5}{9}$, $C_3 = \frac{197}{27}$ on $u \in [0.49, 0.51]$ (Test 3: $\sup|\mathcal{I}_{\rm 1-img}| = 1.421e-14$, strictly positive branch convergences $\min\kappa_j = (0.5000, 1.1053, 0.6373)$), $C^1$ Hermite-cubic gap stitching and smooth exponential saturation to unit mass produce a globally valid transparent dark axisymmetric $C^1$ lens with $\kappa > 0$ everywhere finite, whose rescaled mimic window $\tilde{u} \in [0.15495, 0.16128]$ is bracketed by radial folds at $\tilde{u}_{\rm inner} = 0.1155892074$ and $\tilde{u}_{\rm outer} = 0.2019733322$.
2. **All-Branch-Protected Non-Axisymmetric Jet Invariance (Closing A20)**:
   *Let $\vec{\alpha}_0(\vec{x}) = \vec{x} - \nabla\psi_0(\vec{x})$ be a smooth proper axisymmetric lens map ($\kappa_0 = \frac{1}{2}\nabla^2\psi_0$) and let $\Gamma_u = \{\vec{u}(t) : t \in [t_1, t_2]\}$ be a compact embedded source-track arc free of caustics, so its complete preimage is a finite disjoint union of $K = N_{\rm img} \ge 1$ compact smooth regular image curves $\vec{\alpha}_0^{-1}(\Gamma_u) = \bigsqcup_{j=1}^K \gamma_j$. Let $U \subset \mathbb{R}^2$ be a bounded open set with $\inf_{U} \kappa_0 > 0$, and let $\varphi \in C_c^\infty(U)$ be non-axisymmetric such that **every** contributing branch $\gamma_1, \dots, \gamma_K$ is protected to third order:*
   $$\forall\,j \in \{1, \dots, K\},\;\forall\,\vec{x} \in \gamma_j:\qquad \nabla\varphi(\vec{x}) = \mathbf{0} \quad\text{and}\quad \nabla\nabla\varphi(\vec{x}) = \mathbf{0} \tag{7}$$
   *(for instance, $\operatorname{supp}(\varphi) \subset B \subset U$ where the compact ball $B$ is strictly disjoint from $\gamma_2, \dots, \gamma_K$ and $\varphi(x, y) = [y - Y_1(x)]^3 h(x, y)$ in local graph coordinates along $\gamma_1$, or equivalently $[S(x, y)]^3 h(x, y)$ for a smooth local defining function $S|_{\gamma_1} = 0$). Let $V = \bigsqcup_{j=1}^K V_j$ be disjoint open neighborhoods on which each $\vec{\alpha}_0|_{\overline{V_j}}$ is injective with lower Lipschitz constant $c_j > 0$, and let $d_{\rm out} \equiv \inf_{\vec{x} \in \mathbb{R}^2 \setminus V} \operatorname{dist}(\vec{\alpha}_0(\vec{x}), \Gamma_u) > 0$. Then for every nonzero $\epsilon$ satisfying*
   $$|\epsilon| \;\lt\; \min\!\left(\frac{2\inf_{\operatorname{supp}\varphi} \kappa_0}{\|\nabla^2\varphi\|_{L^\infty}},\; \frac{\min_{1\le j\le K} c_j}{\|\nabla\nabla\varphi\|_{L^\infty}},\; \frac{d_{\rm out}}{\|\nabla\varphi\|_{L^\infty}}\right), \tag{8}$$
   *the perturbed potential $\psi_\epsilon = \psi_0 + \epsilon\varphi$ breaks circular symmetry, maintains $\kappa_{\rm tot} = \kappa_0 + \frac{1}{2}\epsilon\nabla^2\varphi > 0$ on $U$ (and unchanged outside $U$), creates **zero new image branches** (and destroys none), and preserves both $A(t)$ and $\Delta\vec{\theta}(t)$ identically for all $t \in [t_1, t_2]$.*

   *Proof.* Outside $V$, $|\vec{\alpha}_\epsilon(\vec{x}) - \vec{\alpha}_0(\vec{x})| \le |\epsilon|\|\nabla\varphi\|_{L^\infty} < d_{\rm out}$, so $\vec{\alpha}_\epsilon(\vec{x}) \notin \Gamma_u$ for every $\vec{x} \notin V$. Inside each $\overline{V_j}$, for any $\vec{x} \neq \vec{y}$, $|\vec{\alpha}_\epsilon(\vec{x}) - \vec{\alpha}_\epsilon(\vec{y})| \ge (c_j - |\epsilon|\|\nabla\nabla\varphi\|_{L^\infty})|\vec{x} - \vec{y}| > 0$, so $\vec{\alpha}_\epsilon|_{\overline{V_j}}$ is strictly injective. Since $\nabla\varphi|_{\gamma_j} = \mathbf{0}$ gives $\vec{\alpha}_\epsilon(\vec{x}_j(t)) = \vec{u}(t)$, $\vec{x}_j(t)$ is the unique preimage in $\overline{V_j}$. Hence $\vec{\alpha}_\epsilon^{-1}(\vec{u}(t)) = \{\vec{x}_1(t), \dots, \vec{x}_K(t)\}$ identically. Finally, $\nabla\nabla\varphi|_{\gamma_j} = \mathbf{0}$ implies $D\vec{\alpha}_\epsilon(\vec{x}_j(t)) = D\vec{\alpha}_0(\vec{x}_j(t))$ for every $j = 1, \dots, K$, preserving every image position, every individual magnification, $A(t)$, and $\Delta\vec{\theta}(t)$. $\square$

   - **Why Single-Branch Protection Fails When $K \ge 2$ & Verification of Repaired Construction (Test 3)**:
     For the smooth Plummer lens $m(r) = r^2 / (r^2 + 1/4)$ at $u = 0.2$ (Ref. Counterexample A20), the three signed images sit at $x_1 = 1.000000$, $x_2 = -0.7316624790$, and $x_3 = -0.0683375210$ with unperturbed $|\mu_2| = 2.501171$ and $A = 6.002342$. A compact perturbation supported near $x_2$ with radial Hessian shift $\delta\psi_{xx}(x_2, 0) = +0.002$ leaves $\gamma_1$ untouched yet shifts $|\mu_2| \to 2.504596$ and $A \to 6.005767$. Conversely, along the non-radial curved-image track $\vec{u}(t) = (t, 0.10)$ ($t \in [0.15, 0.25]$, $K = 3$), our repaired perturbation $\delta\psi = \epsilon[S(x, y)]^3 h(x, y)$ supported on the compact ball $B((0.9087, 0.4544), 0.08)$ around $\gamma_1$ (disjoint from $\gamma_2, \gamma_3$ by margins `1.6183` and `0.9968`) with $\epsilon = 1.3867e-01$ breaks axisymmetry ($\max|\delta\kappa| = 4.1443e-04 > 0$), preserves $\min_B \kappa_{\rm tot} = 0.10920 > 0$ and $\min_B \det D\vec{\alpha}_\epsilon = 0.10694 > 0$ (injective on $B$, identically $\vec{\alpha}_0$ outside $B$, zero new branches), and preserves $A(t)$ and $\Delta\vec{\theta}(t)$ across all 41 track points to `0.00e+00` and `0.00e+00`.
3. **Affine Uniform-Core Finite-Source Invariance (Complete-Support Hypothesis)**:
   *If a circular finite source of radius $\rho_* > 0$ has its **complete lensed image support** lying strictly inside a region where the lens mapping is affine ($\vec{x}(\vec{u}) = (1 - \kappa_0)^{-1}\vec{u}$, $\kappa \equiv \kappa_0 < 1$), **with no additional contributing image branches outside that affine region**, then finite-source averaging preserves $A = (1 - \kappa_0)^{-2}$, $g = \kappa_0 / (1 - \kappa_0)$, and exact Area Closure $\mathcal{I}_{\rm 1-img} \equiv 0$ (Test 3 residual `1.11e-16`).*

---

### Corollary 1C (Sufficient Global Wing-Continuation Condition for $N_{\rm img} \equiv 1$)
*Let a transparent, dark, unblended, finite-mass axisymmetric lens ($m(x) \to 1, \kappa(x) \to 0$ as $x \to \infty$) possess an odd radial lens map $u \in C^0(\mathbb{R}) \cap C^1(\mathbb{R}\setminus\{0\})$ that is **continuous at the origin with $u(0) = 0$** ($\lim_{x\to 0^+} m(x)/x = 0$). If $(A(u), g(u))$ remain finite and continuous on $[u_0, \infty)$ ($u_0 > 0$) down from the weak-field asymptotic wing ($u \gg 1$, where $N_{\rm img}(u) = 1$), then **sufficiently**, $N_{\rm img}(u) \equiv 1$ with strictly positive parity ($\lambda_t > 0, \lambda_r > 0$) on $[u_0, \infty)$, certifying Theorem 1A on $[u_0, \infty)$.*

- **Role of Origin Continuity vs. Full $C^1$ Regularity (Test 2)**:
  - **Non-necessity of $C^1$ at $x = 0$ (`A7`)**: For $m(r) = (r/(1+r))^{3/2}$ ($\kappa \sim \frac{3}{4}r^{-1/2}$, non-$C^1$ at $0$ yet $u(0) = 0$), radial criticality sits at $r_c = 0.099665286685$ ($u_c = -0.174101769754$, Einstein ring $r_E = 0.380277569098$), and wing continuation succeeds on every positive wing $[u_0, \infty)$ with $u_0 > |u_c|$.
  - **Failure when origin continuity $u(0) = 0$ is lost**: Both a central point mass ($m(0^+) > 0$) and the $1/r$ cusp $m(x) = 1 - e^{-x}$ ($\lim_{x\to 0^+} m(x)/x = 1 \neq 0$) break Corollary 1C. For $m(x) = 1 - e^{-x}$, $u'(x) = 1 + \frac{1 - (1+x)e^{-x}}{x^2} > 1$ for all $x > 0$ with exact $\lim_{x\to 0^+} u'(x) = 3/2$ (`1.49999967` at $x=10^{-6}$) and exact **$\inf_{x>0} u'(x) = \lim_{x\to\infty} u'(x) = 1$** ($u'(20) = 1.002500$, $u'(100) = 1.000100$, $u'(1000) = 1.00000100$; correcting the finite-grid $1.0025$ typo in Round 6). Despite continuous, jump-free $A(1) = 1.267944$ as $\mu_- \to 0$, $u = 0.5$ has $N_{\rm img}(0.5) = 2$ at $x_+ = 1.105192$, $x_- = -0.345528$.

---

## 3. Theorem 2 & Proposition 2A — Radial Folds & Global Analytic Shell-Edge No-Fold Threshold

### Theorem 2 (Generic Isolated Radial Fold Criterion)
*Let $u(x) = x[1 - \bar{\kappa}(|x|)]$ be $C^2$ near a radial critical radius $x_r \in \mathbb{R}\setminus\{0\}$ mapping to $u_r = u(x_r) > 0$, satisfying the generic isolated fold conditions $u'(x_r) = 0$, $u''(x_r) \neq 0$, $\lambda_t(x_r) = u_r/x_r \neq 0$, and $\{x \neq x_r : u(x) = u_r, u'(x) = 0\} = \emptyset$. Then $\lambda_t(x_r) = 1 - \bar{\kappa}(|x_r|) = 2[\kappa_{\rm can}(|x_r|) - \bar{\kappa}(|x_r|)]$, so the fold image pair forms on the **same side** ($x_r/u_r > 0$, $g_{\rm caust} = \bar{\kappa}/(1 - \bar{\kappa}) > 0$) **if and only if** $\kappa_{\rm can}(|x_r|) > \bar{\kappa}(|x_r|)$ (monotonically non-increasing lenses only yield opposite-side folds $g_{\rm caust} < -1$). Under global continuity on $(0, \infty)$ with $u(0^+) \le 0, u(+\infty) = +\infty$ and $N_{\rm pre} = 1$, an outer same-side fold ($u''(x_r) < 0$) produces an inward centroid drop $g(u_r^-) < g(u_r^+)$ while an inner same-side fold ($u''(x_r) > 0$) produces an outward jump $g(u_r^+) > g(u_r^-)$.*

### Proposition 2A (Unrestricted Global Inner-Edge No-Fold Threshold for Uniform Hollow Spherical Shells — `A8` Strengthened)
*For **every** uniform-density hollow spherical shell of mean radius $\xi > 0$ and thickness $\delta \in (0, 2)$ ($i = \xi(1 - \delta/2)$, $o = \xi(1 + \delta/2)$, $D = o^3 - i^3$, $s = \sqrt{o^2 - i^2}$):*
1. **Strict Decrease Inside the Cavity ($x \in (0, i)$)**: Strict convexity $\kappa''(x) = \frac{3}{2D}(i^2 q_i^{-3} - o^2 q_o^{-3}) > 0$ yields $\kappa(x) - \bar{\kappa}(x) \le \frac{1}{3}x\kappa'(x)$, hence unconditionally for all $\xi > 0$ and $\delta \in (0, 2)$:
   $$u''(x) = \frac{2}{x}\big[\kappa(x) - \bar{\kappa}(x)\big] - 2\kappa'(x) \;\le\; -\frac{4}{3}\kappa'(x) \;<\; 0 \qquad \forall\,x \in (0, i). \tag{9}$$
2. **Global Strict Increase Across the Wall ($x \in (i, o)$ for ALL $\delta \in (0, 2)$)**: Setting $q = \sqrt{o^2 - x^2} \in (0, s)$, exact differentiation gives $u''(x) = \frac{P(q)}{D x^3 q}$ with $P(q) \equiv 3o^2(o^2 - q^2) - 2q(D - q^3)$. Incorporating the exact global factorization pointed out by the independent Round 4 referee (removing the Round 6 restrictions $\delta \le 2/3$ and $P(s) > 0$),
   $$\boxed{P(q) = (o - q)^2\big(2q^2 + 4oq + 3o^2\big) + 2 q\,i^3 \;>\; 0 \qquad \forall\,q \in (0, s),\; 0 < i < o,} \tag{10}$$
   we have $u''(x) > 0$ strictly across $(i, o)$ for **every** hollow shell with $0 < \delta < 2$ (and $u'(x) = 1 + x^{-2} > 1$ on $(o, \infty)$).
3. **Unrestricted Global Minimum & Strict Monotonicity in Thickness**: Setting $t \equiv \sqrt{\delta/2} \in (0, 1)$ (also following the referee's reduction), the unique global minimum of $u'(x)$ on $[0, \infty)$ is attained **exactly at the inner shell edge $x = i$** and satisfies
   $$\boxed{\min_{x \ge 0} u'(x) = u'(i) = 1 + \frac{1 - s^3/D}{i^2} - \frac{3s}{D} = 1 - \frac{3/t - 1 - 2/(1+t)^2}{\xi^2(3 + t^4)} < 1.} \tag{11}$$
   Because the numerator $N(t) = 3/t - 1 - 2/(1+t)^2$ is strictly positive on $(0, 1)$ with $N'(t) = -(3 + 9t + 5t^2 + 3t^3)/[t^2(1+t)^3] < 0$ while $\xi^2(3 + t^4)$ is strictly increasing, $u'(i)$ increases **strictly** with $\delta \in (0, 2)$ from $-\infty$ as $\delta \to 0^+$ to $1 - \frac{3}{8\xi^2}$ as $\delta \to 2^-$. Thus, for every $\xi > \sqrt{3/8} = 0.6123724357$, there exists a **unique** critical thickness $\delta_{\rm crit}(\xi) \in (0, 2)$ separating the two-fold regime ($0 < \delta < \delta_{\rm crit}$) from the globally caustic-free regime ($\delta_{\rm crit} < \delta < 2$), ruling out any second fold-producing thickness interval.

- **80-Digit `mpmath` & Global Random-Shell Verification (Test 1)**:
  - Exact critical threshold at $\xi = 1.5$: **$\delta_{\rm crit}(1.5) = 0.22736487002693285095760721759966332050612779742676$**.
  - Below threshold ($\delta = 0.227363$): $u'(i) = -5.12596900522077e-06 < 0$; **exactly two simple folds** at $x_1 = 1.32947774999413100249643452$ ($u''(x_1) = -436697.746$) and $x_2 = 1.32948005626742868595271188$ ($u''(x_2) = +2.222627$), with source caustic separation $u(x_1) - u(x_2) = 5.910938779320965e-12$.
  - Above threshold ($\delta = 0.227365$): $u'(i) = +3.562694395249e-07 > 0 \implies$ zero folds proved.
  - Thick-shell benchmark ($\delta = 0.35$): $\min_{x\ge 0} u'(x) = u'(i) = 0.24076271363508101377543088 > 0$.
  - Across `300` random shells spanning $\xi \in [0.25, 5.0]$ and the full range $\delta \in (0.001, 1.995)$: algebraic factorization error $\le 1.37e-15$, $t$-form identity error $\le 5.41e-78$, $\min P/o^4 = 4.246e-07 > 0$, and **`0/300`** global-minimum violations.

---

## 4. Theorems 3A & 3B — Central Regularity, Partial Occultation, Limb Trace & Uniqueness

### Theorem 3A (Strict-Transparency Negative-Polarity Law with Central Regularity — Closing A18)
*Let a dark Schwarzschild point-mass lens ($f_L = 0$) with opaque occulter radius $R_{\rm occ}$ satisfy the **strict** transparency inequality*
$$\boxed{R_{\rm occ} \;<\; R_{\rm crit}(\rho_*) \equiv \frac{\sqrt{4 + \rho_*^2} - \rho_*}{2} < 1.} \tag{12}$$
*Let the circularly symmetric source brightness profile $I: [0, \rho_*] \to [0, \infty)$ satisfy:*
- *(H1) **Global Integrability & Non-Triviality**: $I \in L^1([0, \rho_*], r\,dr)$ with $D_I \equiv 2\pi\int_0^{\rho_*} I(r)\frac{r^2+2}{\sqrt{r^2+4}}\,dr > 0$;*
- *(H2) **Central Boundedness**: there exists $r_0 \in (0, \rho_*]$ such that $I \in L^\infty([0, r_0])$ (i.e., $0 \le I(r) \le M_0 < \infty$ a.e. on $[0, r_0]$; note that (H1)–(H2) together imply $I \in L^1([0, \rho_*], dr)$).*

*Then the $u_0 \to 0^+$ limit interchanges rigorously with integration and yields:*
$$\boxed{g_{\rm FS}^{\rm transp}(0;\,I) \equiv \lim_{u_0 \to 0^+} \frac{\bar{x}(u_0) - u_0}{u_0} = \frac{-2\displaystyle\int_0^{\rho_*} \frac{I(r)}{(r^2 + 4)^{3/2}}\,dr}{\displaystyle\int_0^{\rho_*} I(r)\frac{r^2 + 2}{\sqrt{r^2 + 4}}\,dr} < 0, \qquad \lim_{\rho_*\to 0} g_{\rm FS}^{\rm transp}(0;\,I) = -\frac{1}{4}.} \tag{13}$$

*Proof of Limiting Interchange.* Write source-centered polar coordinates $\vec{u} = \vec{u}_0 + \vec{s}$ ($s = |\vec{s}| \in [0, \rho_*]$, $r = |\vec{u}_0 + \vec{s}|$), so $F_{\rm tot}(u_0) = 2\pi\int_0^{\rho_*} s\,I(s)\,K_A(s, u_0)\,ds$ with $K_A(s, u_0) = \frac{1}{2\pi}\int_0^{2\pi} \frac{r^2+2}{r\sqrt{r^2+4}}\,d\phi$, and $X_{\rm tot}(u_0) = 2\pi\int_0^{\rho_*} s\,I(s)\,K_X(s, u_0)\,ds$ with $K_X(s, u_0) = \frac{1}{2\pi}\int_0^{2\pi} \frac{r^2+3}{\sqrt{r^2+4}}\frac{u_0+s\cos\phi}{r}\,d\phi$.
1. *Flux denominator*: Fix any $\delta \in (0, r_0]$ and let $0 < u_0 \le \delta/2$. On $[\delta, \rho_*]$, $r \ge s - u_0 \ge s/2$, so $s\,K_A(s, u_0) \le 2\sqrt{(3\rho_*/2)^2 + 4}$ uniformly; since $I \in L^1([\delta, \rho_*], dr)$ and $s\,K_A(s, u_0) \to (s^2+2)/\sqrt{s^2+4}$ pointwise, Dominated Convergence gives $\lim_{u_0\to 0^+} 2\pi\int_\delta^{\rho_*} s I(s) K_A\,ds = 2\pi\int_\delta^{\rho_*} I(s)\frac{s^2+2}{\sqrt{s^2+4}}\,ds$. On $[0, \delta]$, (H2) and $\{|\vec{s}| \le \delta\} \subset \{|\vec{u}| \le \frac{3}{2}\delta\}$ give the uniform bound $0 \le 2\pi\int_0^\delta s I(s) K_A(s, u_0)\,ds \le M_0 \iint_{|\vec{u}|\le \frac{3}{2}\delta} A_{\rm PSPL}(|\vec{u}|)\,d^2\vec{u} = \pi M_0 (\frac{3}{2}\delta)\sqrt{(\frac{3}{2}\delta)^2 + 4} \to 0$ as $\delta \to 0^+$. Hence $\lim_{u_0\to 0^+} F_{\rm tot}(u_0) = D_I$.
2. *First-moment numerator*: Decompose $\frac{r^2+3}{\sqrt{r^2+4}}\frac{u_0+s\cos\phi}{r} = \frac{3}{2}\frac{u_0+s\cos\phi}{r} + R_x(\vec{u}_0 + \vec{s})$ where $R_x(\vec{u}) = (\frac{r^2+3}{\sqrt{r^2+4}} - \frac{3}{2})\frac{u_x}{r}$ has uniformly bounded derivative $|\partial_{u_x} R_x| \le C_1(\rho_*)$ on $|\vec{u}| \le \rho_* + 1$. By exact elliptic-integral evaluation of the first term ($\frac{s}{2\pi u_0}\int_0^{2\pi} \frac{u_0+s\cos\phi}{r}\,d\phi = \frac{2}{\pi}\int_0^{\pi/2}\frac{\cos^2\theta}{\sqrt{1-(u_0/s)^2\sin^2\theta}}\,d\theta \in [\frac{1}{2}, \frac{2}{\pi}]$ for $u_0 < s$, and $\frac{2s}{\pi u_0}E(s/u_0) \in [0, 1]$ for $s \le u_0$) and antisymmetry $\int_0^{2\pi} R_x(\vec{s})\,d\phi = 0$ plus the mean-value theorem on the second term, $|s K_X(s, u_0) / u_0| \le \frac{3}{2} + C_1(\rho_*)\rho_*$ **uniformly** for all $s \in (0, \rho_*]$ and $u_0 \in (0, 1]$. Since $I \in L^1([0, \rho_*], dr)$ and $s K_X(s, u_0)/u_0 \to (s^4 + 6s^2 + 6)/(s^2+4)^{3/2}$ pointwise for $s > 0$, Dominated Convergence yields $\lim_{u_0\to 0^+} X_{\rm tot}(u_0)/u_0 = 2\pi\int_0^{\rho_*} I(s)\frac{s^4+6s^2+6}{(s^2+4)^{3/2}}\,ds$.
3. *Quotient*: Computing $\lim_{u_0\to 0^+}[X_{\rm tot}(u_0)/(u_0 F_{\rm tot}(u_0)) - 1]$ using $(s^4+6s^2+6) - (s^2+2)(s^2+4) = -2$ recovers Eq. (13) identically. $\square$

- **Sharpness of Central Regularity (Remark & Verification of Ref. Counterexample A18, Test 4)**:
  1. *Sharp $L^p$ extension*: Since $s K_A(s, u_0) \le C(\rho_*)[1 + \ln\frac{s+u_0}{|s-u_0|}]$, Hölder's inequality immediately extends Step 1 from $I \in L^\infty([0, r_0])$ to any $I \in L^p([0, r_0], dr)$ with $p > 1$ (confirmed in Test 4 for the $L^{3/2}$ cusp $I(r) = r^{-1/2}$: Eq. (13) gives `-0.21842965`, while direct evaluation yields $g(10^{-3}) = -0.21594666$, $g(10^{-4}) = -0.21765174$, and $g(10^{-6}) = -0.21835216$, error `7.75e-05`, matching the theoretical $O(u_0^{1/2})$ rate).
  2. *Failure at $p = 1$ (Counterexample A18)*: $I \in L^1(r\,dr)$ alone allows $I(r) = 1/r$ (divergent $D_I$). Even with $I \in L^1([0, 1], dr)$, finite $D_I$, and smooth limb $I(1^-) = 1$, the referee's profile $I_{\rm A18}(r) = 1 + \sum_{k=2}^\infty \frac{r_k}{h_k}\mathbf{1}_{[r_k, r_k+h_k]}(r)$ ($r_k = 2^{-k}, h_k = r_k e^{-4^k}, \rho_* = 1$) satisfies Eq. (13)'s formal evaluation $D_I = 10.20823748$, $g_{\rm Eq.(13)} = -0.21355545 \in (-\frac{1}{4}, 0)$, and unconditional first-moment limit $X_{\rm lim}/u_0 = 8.02821278$, yet along $u_n = 2^{-n}$ the logarithmic flux kernel resonance drives $F_{\rm res}(u_n) \sim 2^{n+1} \to \infty$ and **$g(u_n) \to -1$** (Test 4):

| $n$ | Offset $u_n$ | Resonant Flux $F_{\rm res}(u_n)$ | Total Flux $F_{\rm tot}(u_n)$ | Actual $X_{\rm tot}(u_n)/u_n$ | Actual $g(u_n)$ (vs Eq. (13) `-0.213555`) |
|---:|---|---:|---:|---:|---:|
| `2` | `2^-2` (`0.250000`) | `9.5858` | `17.1058` | `7.905427` | `-0.53785215` |
| `3` | `2^-3` (`0.125000`) | `16.7757` | `25.7860` | `8.010432` | `-0.68934986` |
| `4` | `2^-4` (`0.062500`) | `32.3857` | `42.0259` | `8.029399` | `-0.80894172` |
| `5` | `2^-5` (`0.031250`) | `64.1926` | `74.1241` | `8.031279` | `-0.89165089` |
| `6` | `2^-6` (`0.015625`) | `128.0962` | `138.1679` | `8.030362` | `-0.94187969` |
| `7` | `2^-7` (`0.007812`) | `256.0481` | `266.1885` | `8.029441` | `-0.96983551` |
| `8` | `2^-8` (`0.003906`) | `512.0241` | `522.1985` | `8.028865` | `-0.98462488` |

- **Strict Partial Occultation ($R_{\rm crit}(\rho_*) < R_{\rm occ} < 1$) Need NOT Flip Polarity Positive (`A9`)**:
  For a uniform disk of radius $\rho_*$ and $R_{\rm occ} \in (R_{\rm crit}(\rho_*), 1)$, the exact closed-form partial-occultation susceptibility is
  $$\boxed{g_{\rm partial}(\rho_*, R_{\rm occ}) = \frac{\rho_*\,x_+(\rho_*)\,\mu_+(\rho_*)}{x_+(\rho_*)^2 - R_{\rm occ}^2} - 1, \qquad R_{\rm crit}(\rho_*) < R_{\rm occ} < 1.} \tag{14}$$
  At $\rho_* = 1$ ($R_{\rm crit}(1) = 0.618034$), $R_{\rm occ} = 0.80$ gives $g_{\rm partial}(1, 0.8) = -0.0422676244318824596 < 0$ (direct 2D boundary quadrature `-0.042267624421`, error `1.10e-11`), turning positive only above the exact zero-crossing radius $R_{\rm occ,0}(1) = 0.850650808352039932$.

### Theorem 3B (Exact Grazing-Occultation Formula, Interior Limb Trace $I(\rho_*^-)$, & Analytic Uniqueness Proof)
*Let $I: [0, \rho_*) \to [0, \infty)$ satisfy the central-regularity hypotheses (H1)–(H2) of Theorem 3A (or $I \in L^p([0, r_0], dr)$ with $p > 1$) AND admit a finite **interior left-hand limb trace** $I(\rho_*^-) \equiv \lim_{r \to \rho_*^-} I(r) \in [0, \infty)$ (invariant under measure-zero point redefinitions at $r = \rho_*$). At exact grazing equality $R_{\rm occ} = R_{\rm crit}(\rho_*)$, every point inside the occulted minor-image crescent satisfies $s = |\vec{u} - \vec{u}_0| \in [\rho_* - u_0, \rho_*)$, so $I(s) \to I(\rho_*^-)$ uniformly on the crescent as $u_0 \to 0^+$ (leaving $\Delta F_{\rm occ}(u_0) = O(u_0) \to 0$), yielding:*
$$\boxed{g_{\rm grazing}(I) = g_{\rm FS}^{\rm transp}(0;\,I) + \frac{\pi\,\rho_*\,R_{\rm crit}(\rho_*)\,I(\rho_*^-)\,\big[A_{\rm PSPL}(\rho_*) - 1\big]}{4\,D_I}.} \tag{15}$$
*For the standard linear limb-darkening family $I_\Gamma(r) = (\pi\rho_*^2)^{-1} w_\Gamma(r/\rho_*)$, $w_\Gamma(t) = 1 - \Gamma(1 - \frac{3}{2}\sqrt{1 - t^2})$, $\Gamma \in [0, 1]$, $I_\Gamma(\rho_*^-) = (1 - \Gamma)/(\pi\rho_*^2)$:*
1. **Analytic Proof of Existence & Uniqueness of $\rho_{*,\rm flip}(\Gamma)$ for All $\Gamma \in [0, 1)$**:
   Writing $g_{\rm grazing}(\rho_*; \Gamma) = \frac{T_\Gamma}{D_\Gamma}[\Phi_\Gamma(\rho_*) - 1]$ with $\Phi_\Gamma(\rho_*) = (1 - \Gamma) N(\rho_*)/J_\Gamma(\rho_*)$, $N(\rho_*) = s^2/[\rho_*(s+\rho_*)^3]$ strictly decreasing ($\frac{d}{d\rho_*}\ln N < \frac{-2\rho_*^2-4}{\rho_* s^2} < 0$) and $J_\Gamma(\rho_*) = \int_0^1 w_\Gamma(t)(\frac{4+\rho_*^2}{4+\rho_*^2 t^2})^{3/2}\,dt$ strictly increasing on $(0, \infty)$, $\Phi_\Gamma(\rho_*)$ decreases strictly from $+\infty$ to $0$, establishing existence and uniqueness of $\rho_{*,\rm flip}(\Gamma)$ solving $\Phi_\Gamma = 1$. $\square$
2. **Vanishing Interior Limb Trace ($I(\rho_*^-) = 0$) & Specific Limb-Law Boundary Layer**:
   For any profile satisfying (H1)–(H2) with $I(\rho_*^-) = 0$, the first-order crescent term vanishes ($\Delta g_{\rm grazing}(u_0) = o(1) \to 0$ as $u_0 \to 0^+$), so $g_{\rm grazing}(I) = g_{\rm FS}^{\rm transp}(0; I) < 0$ holds pointwise at fixed $\rho_* > 0$. The subleading boundary-layer scaling depends explicitly on the local limb asymptotics: for **square-root limb behavior** $I(r) \sim c_{\rm limb}\sqrt{1 - r/\rho_*}$ (such as linear limb darkening $\Gamma = 1$), $\Delta g_{\rm grazing}(u_0) = +C_{1/2}(\rho_*)\sqrt{u_0/\rho_*}$ (Test 4 measured log-log slope `0.5000` between $u_0 = 10^{-4}$ and $10^{-6}$, with non-uniformity $C_{1/2} \propto \rho_*^{-1}$ as $\rho_* \to 0$), whereas a quadratic vanishing limb $w(t) = 6(1 - t)^2$ produces an $O((u_0/\rho_*)^2)$ boundary layer (measured slope `2.0000`).

#### 30-Digit Verified Critical Grazing Roots (Test 4)

| $\Gamma$ | $\rho_{*,\rm flip}(\Gamma)$ (20-digit root of $\Phi_\Gamma = 1$) | $R_{\rm crit}(\rho_{*,\rm flip})$ | $d\Phi_\Gamma/d\rho_*$ at root |
|---:|---:|---:|---:|
| `0.00` | `0.3131712173130154378` | `0.855599677167` | `-4.675084` |
| `0.30` | `0.23396327778554386532` | `0.889837462951` | `-5.768836` |
| `0.50` | `0.17620771039376675014` | `0.915769786902` | `-7.175229` |
| `0.70` | `0.11261972708970446932` | `0.945274282063` | `-10.382206` |
| `0.90` | `0.040548150540493473905` | `0.979931422679` | `-26.164044` |
| `0.99` | `0.0042237106631695570867` | `0.997890374632` | `-238.258900` |
| `1.00` | None ($I(\rho_*^-)=0$: pointwise $g_{\rm grazing}=g_{\rm transp}<0\ \forall\,\rho_*>0$) | — | — |

---

## 5. Corrected Numerical Benchmarks: Dense-Grid Confusion Optimization (`A11`), Endpoint Reconciliation (`A4`), & Zero-Mismatch Spline Audit (`A10`)

### 5.1 Reconciliation of the Round 6 Seat A4 Endpoint Failure & Exact Limb Zero-Shift Identity

For a uniform circular source disk of radius $\rho_* > 0$ lensed by a point mass, lens-centered polar integration with exact analytical radial primitives $P_A(r) = \frac{1}{2}r\sqrt{r^2+4}$ and $P_X(r) = \frac{1}{3}(r^2+1)\sqrt{r^2+4} - \frac{2}{3}$ yields at exact limb crossing $u = \rho_*$ ($r_-(\theta) = 0, r_+(\theta) = 2\rho_*\cos\theta, \theta \in [0, \pi/2]$, substituting $t = \sin\theta$ and applying $\frac{d}{dt}[t(1+\rho_*^2(1-t^2))^{3/2}] = [1 + 4\rho_*^2(1-t^2) - 3\rho_*^2]\sqrt{1+\rho_*^2(1-t^2)}$) the exact elementary endpoint identity:
$$\boxed{A_{\rm FS}^{\rm unif}(\rho_*, \rho_*) = \frac{2}{\pi\rho_*}\!\left(1 + \frac{1 + \rho_*^2}{\rho_*}\arctan\rho_*\right), \qquad g_{\rm FS}^{\rm unif}(\rho_*, \rho_*) \equiv 0 \qquad \forall\,\rho_* > 0.} \tag{16}$$
- **Root Cause of Round 6 Seat A4 Discrepancy (Test 6)**: At $\rho_* = 3.0$, Seat A4's archived contour integrator replaced the grid endpoint $u = 3.0$ with $u = 3.0 + 10^{-11}$ inside a panel schedule whose finest panel ended at $\pi - 10^{-8}$ ($3,000\times$ wider than the $\sim 3.3\times 10^{-12}$ cusp width), producing a spurious $g_{\rm FS}(3 + 10^{-11}) = +1.02788016e-03$ and inflating A4's archived $\rho_* = 3.0$ residuals to `0.21073227` (anchored) and `0.39192390` (subinterval).
- **Singularity-Split Endpoint Verification (Test 6)**: Our 12-level singularity-split analytical-radial-primitive quadrature matches 35-digit `mpmath` to error **`0.00e+00`** in $A$ (`1.095725741123489945859403`) and **`0.00e+00`** in $g$ at exact $u = 3.0$, and gives $g_{\rm FS}(3 + 10^{-11}) = 1.674497577629e-11$ (vs 35-digit `mpmath` `1.674504987427e-11`, errors **`2.22e-16`** in $A$ and **`7.41e-17`** in $g$, far below $10^{-12}$).

### 5.2 Direct 48,001- & 12,001-Node Open-Domain Dense-Grid Confusion Optimization (`A11`)

Unlike Round 6 (which minimized on 1,201 points before evaluating on 12,001 points), we now precompute $(A_{\rm FS}, g_{\rm FS})$ using our independent 256-node analytical-radial-primitive quadrature directly on **both** the 12,001-node positive grid $u \in \{0\} \cup \operatorname{linspace}(10^{-4}, 3, 12001)$ and the $4\times$-refined **48,001-node positive grid** $u \in \{0\} \cup \operatorname{linspace}(10^{-4}, 3, 48001)$. For every radius $\rho_*$, we solve the exact 2% dip upper boundary $f_{L,\max}$ via `brentq` (`xtol=1e-14`) and minimize the **actual dense-grid objective directly** over the open admissible domain $f_L \in (f_{L,\min}, f_{L,\max})$ using global multi-start scanning (345 nodes), 85-iteration pure golden-section search (exact on non-smooth minimax V-kinks), and exact $\max F + \min F = 0$ root-finding (`admissible_all_48k = True`). **All table entries are reported strictly as empirically optimized numerical minima on $u \in [0, 3]$, not as an unproved analytic universal lower bound:**

| $\rho_*$ | Exact $f_{L,\min}$ | Exact $f_{L,\max}$ (2% dip) | $f_L$ at Anch. Min (48k) | **Anchored $\max_{u\le 3}|\mathcal{I}(0,u)|$ — 48,001 pts (12,001 pts)** | $f_L$ at Sup. Min (48k) | **Subint. $\sup|\mathcal{I}|$ — 48,001 pts (12,001 pts)** |
|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `0.28100868` | `0.91516333618` | $\to f_{L,\min}^+$ | `0.50347590551` (`0.50347597530`) | $\to f_{L,\min}^+$ | `0.72658958980` (`0.72658955895`) |
| `0.50` | `0.31063391` | `0.86110515290` | $\to f_{L,\min}^+$ | `0.56167264673` (`0.56167267912`) | $\to f_{L,\min}^+$ | `0.88433018388` (`0.88432995060`) |
| `0.80` | `0.34284767` | `0.82867116134` | $\to f_{L,\min}^+$ | `0.61847959332` (`0.61847961218`) | $\to f_{L,\min}^+$ | `0.99165372733` (`0.99165371829`) |
| `1.00` | `0.36180340` | `0.82033413669` | $\to f_{L,\min}^+$ | `0.64687383872` (`0.64687385342`) | $\to f_{L,\min}^+$ | `1.03502399408` (`1.03502398281`) |
| `1.50` | `0.40000000` | `0.82310555741` | $\to f_{L,\min}^+$ | `0.67870716385` (`0.67870717352`) | `0.42981996486` | `1.08086523795` (`1.08086522272`) |
| `2.00` | `0.42677670` | `0.83838960148` | $\to f_{L,\min}^+$ | `0.63971904187` (`0.63971904840`) | `0.50372129552` | `1.04033371280` (`1.04033371258`) |
| `3.00` | `0.45801257` | `0.86624974187` | `0.53804819270` | `0.20162612662` (`0.20162613130`) | `0.47758581840` | `0.37389217577` (`0.37389218618`) |
| `4.00` | `0.47360680` | `0.84618269975` | `0.63218585473` | `0.01793157015` (`0.01793157020`) | `0.62602320062` | `0.02798830090` (`0.02798830096`) |

- **Direct Pointwise Check vs Round 4 Independent Referee Values (Test 6)**:
  - $\rho_* = 0.25, f_L = 0.28105$: anchored residual = `0.50356608654` (12,001 pts) / `0.50356601676` (48,001 pts); right-hand limit anchored = `0.50347597530` (12k) / `0.50347590551` (48k); subinterval = `0.72658955895` (12k) / `0.72658958980` (48k).
  - $\rho_* = 3.00$: exact 2% dip boundary $f_{L,\max} = 0.86624974187$; on 12,001 positive nodes, direct minimization recovers anchored `0.20162613130` ($f_L = 0.53804819075$) and subinterval `0.37389218618` ($f_L = 0.47758581458$); on 48,001 positive nodes, anchored refines strictly to **`0.20162612662`** ($f_L = 0.53804819270$, $g_{\rm obs}(0) = 0.01477731 > 0$, $\mathrm{dip} = 70.0403\%$) and subinterval refines strictly to **`0.37389217577`** ($f_L = 0.47758581840$).

### 5.3 Zero-Mismatch `96x360` Log-Limb Bicubic FSPL Spline Audit (`A10`) & $u = 12$ Clipping Disclosure

The split-limb bicubic spline (`96x360`, $\varepsilon_l = 10^{-8}$, $z \in [0.002, 160]$, built using 64-pt radial cosine-GL quadrature) is audited **throughout every single probe and every single point of the 10,000-point loops** against a **genuinely independent reference quadrature**: 256-node lens-centered angular Gauss–Legendre quadrature with exact analytical radial primitives and 12-level limb panel splitting. Independent self-audit of this reference against 512-node quadrature yields maximum differences `7.11e-15` ($A$) and `3.41e-15` ($g$), and against adaptive `scipy.integrate.quad` yields `1.02e-14` ($A$) and `3.20e-13` ($g$).

| Probe / Benchmark Point (Evaluated Against Independent 256-Node Analytical-Primitive Reference) | Reference $A_{\rm ref}$ | Observed $|\Delta A|$ | Observed $|\Delta g|$ |
|---|---:|---:|---:|
| Codex R3 Limb Probe (rho=0.06, z=0.999998) | `21.246406897063` | `1.315771e-06` | `6.854617e-08` |
| Symm Limb Probe+ (rho=0.06, z=1.000002) | `21.245804229999` | `1.596836e-06` | `6.854383e-08` |
| Ultra-Limb- (rho=0.06, z=0.9999999) | `21.246123808644` | `2.848501e-07` | `2.002491e-08` |
| Ultra-Limb+ (rho=0.06, z=1.0000001) | `21.246087318149` | `5.660556e-07` | `2.002513e-08` |
| R6 Seeded Worst Pt (rho=0.06, z=1.000000785941) | `21.245979359296` | `2.686041e-06` | `1.198090e-07` |
| Codex R4 Adv Interior (rho=0.06, z=0.01269042316) | `33.346989672046` | `3.163547e-06` | `4.404695e-08` |
| Codex R4 Adv Exterior (rho=0.06, z=152.82158401) | `1.000270070487` | `6.255499e-07` | `1.072269e-06` |
| Codex R2 Pt1 (rho=0.06, z=1.001) | `21.161395035994` | `1.211542e-07` | `7.067873e-10` |
| Codex R2 Pt2 (rho=0.06, z=20.0001) | `1.229365420709` | `6.403614e-08` | `2.630205e-07` |
| Outer Transition (rho=0.06, z=160.001) | `1.000225665740` | `1.672245e-08` | `1.716543e-08` |

#### Full-Loop Empirical Test-Grid Audit (Explicitly Disclosing Legacy $u = 12$ Clipping)

- **Exact Replay of Round 6 Seeded 10,000-Point Sample (`seed=20261231`, legacy `u <= 12` clip explicitly disclosed: `1142/10,000` points clipped to `u = 12`)**:
  Evaluated inside the full 10,000-point loop with the independent 256-node analytical-primitive reference:
  - Observed empirical maximum $|\Delta A| = 2.6860410e-06$ at $(\rho_* = 0.060000, z = 1.000000785941, u = 0.060000)$.
  - Observed empirical maximum $|\Delta g| = 6.7240043e-07$ at $(\rho_* = 0.095695, z = 24.846574141232, u = 2.377694)$.
- **Exact Same 10,000-Point Sample UNCLIPPED (no $u = 12$ cap; $u$ extends up to `393.06` and $z$ up to $170$)**:
  - Full-sample empirical maxima: $|\Delta A| = 2.6860410e-06$, $|\Delta g| = 6.7240043e-07$.
  - On the `1142` previously clipped points with $u > 12$: observed maxima are $|\Delta A| = 6.182e-08$ and $|\Delta g| = 4.016e-07$, verifying clean far-field and $z = 160$ PSPL handoff behavior above $u = 12$.
- **Fresh 2,000-Point Corner-Dense Adversarial Scan ($\rho_* \in \{0.06, 0.0605, 0.08, 0.50, 2.45\}, z \in [0.002, 170]$)**:
  - Observed empirical maximum $|\Delta A| = 3.1628700e-06$ at $(\rho_* = 0.0600, z = 0.01246929)$.
  - Observed empirical maximum $|\Delta g| = 1.0611690e-06$ at $(\rho_* = 0.0600, z = 151.60134501)$.
- *(All spline accuracies above are reported strictly as **observed empirical maxima on the stated test suites**, not as a proved uniform analytic error bound.)*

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

1. **Mao, S., & Witt, H. J. (1998)**, *"Extended Source Effects in Astrometric Gravitational Microlensing"*, MNRAS 300, 1041 (`astro-ph/9804045`).
2. **Takahashi, R. (2003)**, *"Astrometric Microlensing by Finite-Size Lenses"*, ApJ 595, 418 (`10.1086/377151`).
3. **Lee, C.-H., Seitz, S., Riffeser, A., & Bender, R. (2010)**, *"Finite-source and finite-lens effects in astrometric microlensing"*, MNRAS 407, 1597–1608 (`DOI: 10.1111/j.1365-2966.2010.17049.x`, `arXiv:1005.3021`).
4. **Lake, E., & Zheng, Z. (2017)**, *"Gravitational Lensing by Ring-Like Structures"*, MNRAS 465, 2018–2032 (`DOI: 10.1093/mnras/stw2840`, `arXiv:1601.03051`).
5. **Wyrzykowski, Ł., et al. (2020)**, A&A 633, A98 (`arXiv:1901.07281`).
6. **Bhandari, L. S., Rentala, V., Thalapillil, A. M., & Verma, H. (2025)**, *"Probing Exotic Astrophysical Dark Objects through Astrometric Microlensing from Gaia"* (`arXiv:2511.21823v1`).
7. **Wyrzykowski, Ł., et al. (2026)**, *"Gaia Data Release 4. Microlensing events from all over the sky with photometry, astrometry, and lens masses"* (`arXiv:2612.04044v1`).
8. **Kaczmarek, Z., et al. (2026)**, *"Microlensing black holes from Gaia Data Release 4"* (`arXiv:2612.06217v1`).
9. **Qi, S., et al. (2026)**, *"Mapping the Gaia DR4 Black Hole Candidates with LAMOST Spectroscopic Observations"* (`arXiv:2612.09854v1`).
