# Imaginary-Time Rigidity for Newtonian $N$-Body Motions and Applications to Saari's Four-Body Problem

---

## Abstract

We prove a dimension-independent imaginary-time rigidity theorem for the Newtonian $N$-body problem and apply it alongside geometric, algebraic, and interval-analytic methods to Saari's constant-inertia conjecture for four bodies in $\mathbb{R}^3$ with arbitrary positive masses. Theorem 3.1 establishes that for every $N \ge 2$, every dimension $d \ge 1$, and all positive masses, no collision-free Newtonian solution with constant polar moment of inertia $I(t) \equiv I_0$, zero total angular momentum, and pointwise time-reversibility $q_i(t_0 - t) = R q_i(t_0 + t)$ ($R \in O(d)$) exists. The proof continues the motion globally along the imaginary time axis and pits hyperbolic singular-value growth and Loewner monotonicity of the matrix quotient $H = \Phi_1^{-1}\Phi_2$ against uniform boundedness of the signed Jacobi Gram matrix.

For four bodies in $\mathbb{R}^3$, we further prove: (i) an exact determinant-curvature identity whose zero-angular-momentum coplanarity bound is at most $3^{-1/4}$ times Montgomery's inertia-derived diameter bound (Theorem 4.1); (ii) complete rigidity in the equal-mass $V_4$-disphenoid subspace without assuming time-reversibility (Theorem 5.1); (iii) complete rigidity of spatial antipodal parallelograms for arbitrary pair masses and arbitrary angular momentum (Theorem 6.1); and (iv) interval-certified non-coplanar, locally collision-free, $\mathbf{L} \neq 0$ motions with $I^{(1)}(0) = \dots = I^{(15)}(0) = 0$ and $I^{(16)}(0) \neq 0$ for masses $(1,1,1,1)$ and $(1,1,2,2)$ (Theorem 7.1). The full spatial four-body Saari conjecture remains open.

---

## 1. Introduction and Precise Relation to Saari's Conjecture

In 1970, D. G. Saari [1] (see also [2, 3]) conjectured that every collision-free solution of the Newtonian $N$-body problem with constant polar moment of inertia $I(t) = \sum_{i=1}^N m_i \|q_i(t)\|^2 \equiv I_0$ (which by the Lagrange–Jacobi identity implies constant Newtonian potential $U(t) \equiv U_0$; conversely, $U(t) \equiv U_0$ yields $I'' = 2U_0 + 4E = \mathrm{const}$, and Saari's bounded-solutions theorem [1], cf. [7], excludes nonconstant polynomial inertia growth in the Newtonian problem) is a relative equilibrium—in Euclidean dimensions $d \le 3$, a rigid uniform rotation of a central configuration (whereas in higher dimensions $d \ge 4$, balanced configurations permit additional rigid motions [6, 24]). While the conjecture is completely settled for $N = 3$ in the plane (McCord [4] for equal masses; Moeckel [5, Theorem 1] for arbitrary positive masses, with extensions to nonzero masses under additional nonvanishing hypotheses on total mass and inertia) and in arbitrary Euclidean dimension $\mathbb{R}^d$ (Moeckel [6, Theorem 1]), as well as for permanently collinear motions (Diacu, Pérez-Chavela, and Santoprete [7, Theorem 1 & Corollary 1]; Diacu, Fujiwara, Pérez-Chavela, and Santoprete [8, Theorems 1–4]), elliptical-type ansätze and planar minimizers (Yu and Zhang [17, Theorems 3.1–3.4]), the amended-potential analogue of Saari's conjecture for the planar circular restricted $N$-body problem (Zhou [46, Theorem 1.2]), and generic vector fields (Schmah and Stoica [15]), **the spatial four-body Saari conjecture in $\mathbb{R}^3$ for arbitrary strictly positive masses—both for general angular momentum $\mathbf{L} \in \mathbb{R}^3$ and for $\mathbf{L} = 0$—remains open.** No verified resolution was identified in the literature surveyed through 1 January 2027 UTC. (A previously circulated general claim by Tibboel [18] was withdrawn on 14 October 2026 as incomplete.)

### 1.1 Main Results

The central contribution of this article is a general-$N$, general-$\mathbb{R}^d$ rigidity mechanism operating along the imaginary time axis, complemented by four results targeting distinct obstructions in the spatial four-body problem:

1. **General-$N$, General-$\mathbb{R}^d$ Imaginary-Time Rigidity (Theorem 3.1).** For arbitrary $N \ge 2$, arbitrary $d \ge 1$, and arbitrary strictly positive masses $m_1, \dots, m_N > 0$, no collision-free constant-inertia Newtonian solution with zero total angular momentum can be pointwise time-reversible under any orthogonal map $R \in O(d)$ at a single instant $t_0$. Unlike earlier special-configuration arguments, Theorem 3.1 requires neither non-planarity nor any persistent all-time geometric constraint.
2. **Determinant Curvature and Uniform Coplanarity Refinement (Theorem 4.1 & Propositions 4.2–4.6).** In mass-orthonormal Jacobi coordinates ($J = X X^T$), the right velocity-gradient matrix $A = X^{-1}\dot X$ satisfies $\mathbf{L} = 0 \iff A = A^T$, yielding an exact curvature identity for $\log\det J$ and $|\det X|^{1/3}$ at arbitrary $\mathbf{L} \in \mathbb{R}^3$. At $\mathbf{L} = 0$, Hölder's inequality on $\operatorname{tr}\mathcal{B}$ produces a potential-dependent coplanarity return-time bound $\Delta t_{\mathrm{H}} = \pi\sqrt{3}\,C_m / U_0^{3/2}$ that is at most $3^{-1/4}$ times Montgomery's inertia-derived diameter bound $T_{\mathrm{Mont}}(c_0)$ for all positive masses. We also derive regular-tetrahedron exclusion, inertia-tensor non-stationarity, a global volume-spin ceiling, principal-axis alignment coplanarity, and regular-stratum geodesic curvature.
3. **Equal-Mass $V_4$-Disphenoid Rigidity (Theorem 5.1).** Inside the equal-mass $V_4$-disphenoid invariant subspace in $\mathbb{R}^3$, no non-planar constant-inertia solution exists, without assuming time-reversibility: Sturm oscillation forces a coplanar crossing, where distinct axes force pointwise reversibility (eliminated by Theorem 3.1) and a square crossing yields an exact fourth-order obstruction in $\mathbb{Q}(\sqrt{2})$.
4. **Spatial Antipodal Parallelogram Rigidity (Theorem 6.1).** For arbitrary pair masses $(m_a, m_a, m_b, m_b) \in \mathbb{R}_{>0}^4$ and arbitrary $\mathbf{L} \in \mathbb{R}^3$, every collision-free constant-inertia antipodal parallelogram motion ($q_2 = -q_1, q_4 = -q_3$) is a planar relative equilibrium, ruling out all non-rigid and genuinely three-dimensional tumbling solutions via a transcendence-degree-one signed-length algebraic curve, Little Picard's theorem, completeness of a meromorphic time differential, and Laurent–Puiseux exclusion of finite punctures.
5. **Rigorous Order-15 Finite-Jet Lower Bound (Theorem 7.1).** Using zero-float exact-integer outward-rounded interval arithmetic and the Banach/Krawczyk contraction theorem across two independent ODE recurrences, we certify genuine non-coplanar, locally collision-free, $\mathbf{L} \neq 0$ spatial four-body solutions satisfying $I^{(1)}(0) = \dots = I^{(15)}(0) = 0$ and $I^{(16)}(0) \neq 0$ for both $m = (1,1,1,1)$ and $m = (1,1,2,2)$. Thus no universal implication $I^{(1)}(0) = \dots = I^{(k)}(0) = 0 \implies \text{relative equilibrium}$ holds for $k \le 15$.

### 1.2 Relation to Contemporaneous Work and Planar Predecessors

Four recent or neighboring developments merit precise differentiation:

- **Imaginary-time continuation and Jandhyala [51].** In an unrefereed preprint dated 27 December 2026 [51, §5, Lemma 5.1 & Theorem 2], V. Jandhyala likewise continues a constant-inertia orbit along the imaginary time axis at a planar reflection-reversible collinear crossing ($d = 2$, $R = \operatorname{diag}(1, -1)$) and uses the $(I, U)$ bounds to establish global imaginary-time existence. We do **not** claim priority for imaginary-time continuation itself. The two theorems are logically incomparable: Jandhyala permits arbitrary planar angular momentum $H \in \mathbb{R}$ but requires $d = 2$, $N \ge 5$, and the persistent all-time shape constraint that $N - 1$ bodies remain collinear (reducing the contradiction to a moving-line scalar determinant), whereas Theorem 3.1 requires $\mathbf{L} = 0$ but removes every persistent shape constraint and operates for arbitrary $N \ge 2$ and arbitrary $d \ge 1$ via Loewner monotonicity of the $(N-1)\times(N-1)$ matrix quotient $H = \Phi_1^{-1}\Phi_2$ and the signed Jacobi Gram matrix.
- **Local flatness exponents and Zhang–Cui [50].** Zhang and Cui [50, §2, Theorems A–C] establish both **spatial and planar** local flatness exponents near the four equal-mass planar central configurations, measuring the oscillation of $I(t)$ over a finite time interval as a power of the distance to relative equilibria. By contrast, Theorem 7.1 addresses a different observation question: whether the instantaneous vanishing of finitely many derivatives $I^{(1)}(0) = \dots = I^{(k)}(0) = 0$ at a single collision-free instant forces a relative equilibrium.
- **Locked-inertia and partially rigid frameworks.** Lawson and Stoica [14, §4.2] (cf. [16, 27]) study spatial four-body motions under strictly stronger tensor hypotheses—constancy of the reduced locked inertia tensor together with constancy of the locked inertia tensor applied to the initial generator of rotation. Moeckel [40, 41] proves rigidity when individual mutual distances are fixed (unhinged three- and four-body problems in $\mathbb{R}^d$ and equal-mass planar three-body partially rigid motions).
- **Relation to planar results.** Two recent unrefereed public sources address planar constant-inertia four-body motions: Mitra and Cao [47] (`arXiv:2612.01111v2` for four equal masses in the plane, and repository `am610/SAARI`, commit `eb04d1b`, `main.tex`, which presents a proposed extension to arbitrary positive planar masses—including opposite-pair planar parallelograms at lines 1068–1205—whose unequal-mass part contains arguments and computational exclusions outside its Lean formalization and has not completed peer review) and `truth-mines` PR #740 [48] (merge commit `65a5f44a`, `TruthMines.Saari.saari_planar_rank_two`, establishing Saari's conjecture for arbitrary-positive-mass planar motions whose global complex position span has dimension at most two). We have not independently verified the proposed unequal-mass planar extension in [47], and none of the proofs in this article depend upon these unrefereed planar sources. Where Theorem 6.1 specializes to a fixed plane, both [47] and [48] have direct prior overlap; the new mathematical contribution of Theorem 6.1 is the genuinely three-dimensional tumbling case ($\dot n(t) \neq 0$, non-abelian $SO(3)$ evolution), which lies outside the planar complex-rank-two setting.

### 1.3 Organization and Companion Supplement

Section 2 reviews Newtonian preliminaries, global real continuation, and rigid-motion classification. Section 3 proves the general-$N, d$ imaginary-time rigidity theorem (Theorem 3.1). Section 4 develops the determinant-curvature law, the uniform refinement of Montgomery's coplanarity bound (Theorem 4.1), and geometric corollaries. Section 5 proves equal-mass $V_4$-disphenoid rigidity (Theorem 5.1). Section 6 proves spatial antipodal parallelogram rigidity (Theorem 6.1). Section 7 presents the rigorous order-15 interval witnesses (Theorem 7.1). Section 8 summarizes the remaining open cases. Appendices A–C collect explicit antipodal elimination calculations, interval certification data, and formal verification scope and replay commands. Local complex-null resonance calculations, exceptional-star elimination, generic modular prolongation ranks, and exploratory $M_2$ diagnostics are placed in a separate companion research supplement (*Complex-Null Resonance Obstructions, Generic Prolongation Ranks, and Exploratory Diagnostics for the Spatial Four-Body Problem*).

---

## 2. Newtonian Preliminaries and Real Continuation

### 2.1 Notation, Mass Space, and Force Laplacian

We consider $N$ point masses ($N \ge 2$ in Section 3; $N = 4$ in Sections 4–8) with **strictly positive masses** $m = (m_1, \dots, m_N) \in \mathbb{R}_{>0}^N$ (equivalently, after mass normalization, on the open positive mass simplex $\Delta_{N-1}^\circ = \{m \in \mathbb{R}_{>0}^N : \sum_{i=1}^N m_i = 1\}$, excluding boundary points where any mass vanishes). We reserve the letter $M$ exclusively for the **total mass**:
$$M := \sum_{i=1}^N m_i > 0.$$
Normalizing the gravitational constant to $G = 1$ (restoring $G$ explicitly only when citing Montgomery [35]), positions $q_i(t) \in \mathbb{R}^d$ ($i = 1, \dots, N$) satisfy Newton's equations
$$\ddot q_i = \sum_{\substack{1 \le j \le N \\ j \neq i}} \frac{m_j (q_j - q_i)}{r_{ij}^3}, \qquad r_{ij} := \|q_i - q_j\|, \quad s_{ij} := r_{ij}^2,$$
on any open time interval $J \subset \mathbb{R}$ where $r_{ij}(t) > 0$ for all $1 \le i < j \le N$. In the center-of-mass (COM) frame, $\sum_{i=1}^N m_i q_i(t) \equiv 0$ and $\sum_{i=1}^N m_i \dot q_i(t) \equiv 0$. The scalar polar moment of inertia, kinetic energy, Newtonian potential, total energy, and angular momentum bivector are
$$I := \sum_{i=1}^N m_i \|q_i\|^2 = \frac{1}{M}\sum_{1 \le i < j \le N} m_i m_j s_{ij}, \qquad T := \frac{1}{2}\sum_{i=1}^N m_i \|\dot q_i\|^2,$$
$$U := \sum_{1 \le i < j \le N} \frac{m_i m_j}{r_{ij}}, \qquad E := T - U, \qquad \mathbf{L}_{\mathrm{mat}} := \sum_{i=1}^N m_i \big(q_i \dot q_i^T - \dot q_i q_i^T\big) \in \mathfrak{so}(d).$$
In dimension $d = 3$, $\mathbf{L}_{\mathrm{mat}}$ corresponds to the axial vector $\mathbf{L} = \sum_{i=1}^N m_i (q_i \times \dot q_i) \in \mathbb{R}^3$ via $(\mathbf{L}_{\mathrm{mat}})_{yz} = L_x$, $(\mathbf{L}_{\mathrm{mat}})_{zx} = L_y$, $(\mathbf{L}_{\mathrm{mat}})_{xy} = L_z$ (so $\mathbf{L}_{\mathrm{mat}} v = v \times \mathbf{L}$).

**Derivative vs. Series Convention.** Real-time derivatives of order $k$ are written with superscript parentheses: $I^{(k)}(t) := d^k I / dt^k$, $U^{(k)}(t) := d^k U / dt^k$, with dot/prime notation for first and second derivatives. Taylor or Laurent–Puiseux series coefficients are written via explicit bracket extraction $[t^n] U$ or $[\tau^\alpha] f$.

**Mass-Orthonormal Jacobi Coordinates and Force Laplacian.** Let $\mathcal{H}_0 := \{u \in \mathbb{R}^N : \sum_{i=1}^N m_i u_i = 0\}$ denote the $(N-1)$-dimensional COM-zero subspace equipped with the mass inner product $\langle u, v \rangle_m = \sum_{i=1}^N m_i u_i v_i$. Choosing any $\langle\cdot,\cdot\rangle_m$-orthonormal basis of $\mathcal{H}_0$ yields a fixed $(N-1)\times N$ matrix $P$ satisfying $P\,\mathbf{1}_N = 0$ and $P\,\mathrm{diag}(m)^{-1} P^T = I_{N-1}$. In the mass-orthonormal Jacobi coordinate matrix $Q(t) := P q(t) \in \mathbb{R}^{(N-1)\times d}$ (whose rows are the $N - 1$ Jacobi vectors in $\mathbb{R}^d$), we have $I = \|Q\|_F^2 = \operatorname{tr}(Q^T Q)$, $2T = \|\dot Q\|_F^2$, $\mathbf{L}_{\mathrm{mat}} = Q^T \dot Q - \dot Q^T Q$, and Newton's equations become
$$\ddot Q(t) = -\mathcal{B}(t)\, Q(t),$$
where $\mathcal{B}(t) \in \mathbb{R}^{(N-1)\times(N-1)}$ is the real symmetric **force Laplacian** on $\mathcal{H}_0 \cong \mathbb{R}^{N-1}$ with quadratic form
$$u^T \mathcal{B}(t)\, u = \sum_{1 \le i < j \le N} \frac{m_i m_j}{r_{ij}(t)^3}(u_i - u_j)^2 \qquad (u \in \mathcal{H}_0).$$
Because $m_i > 0$ and $r_{ij}(t) > 0$, $\mathcal{B}(t)$ is **strictly positive definite on $\mathcal{H}_0$** (the translation kernel $\mathbb{R}\,\mathbf{1}_N$ having been factored out by restriction to $\mathcal{H}_0$). By Lagrange's identity $\sum_{i<j} m_i m_j (u_i - u_j)^2 = M \sum_{i=1}^N m_i u_i^2$ for $u \in \mathcal{H}_0$, its spectrum satisfies
$$\frac{M}{r_{\max}(t)^3} I_{N-1} \preceq \mathcal{B}(t) \preceq \frac{M}{r_{\min}(t)^3} I_{N-1}, \qquad \operatorname{tr}\mathcal{B}(t) = \sum_{1 \le i < j \le N} \frac{m_i + m_j}{r_{ij}(t)^3},$$
where $r_{\min}(t) := \min_{i<j} r_{ij}(t)$ and $r_{\max}(t) := \max_{i<j} r_{ij}(t)$.

### 2.2 Global Real Continuation and Rigid Motions

**Proposition 2.1 (Global Collision-Free Real Continuation).** *Let $q(t)$ be a collision-free Newtonian solution for $N \ge 2$ bodies with strictly positive masses in $\mathbb{R}^d$, ordered $m_{(1)} \le m_{(2)} \le \dots \le m_{(N)}$, defined on a nonempty open interval $J \subset \mathbb{R}$ with constant polar moment of inertia $I(t) \equiv I_0 > 0$ on $J$. Then:*
1. *$U(t) \equiv U_0 > 0$ and $2T(t) \equiv U_0$ on $J$ (with total energy $E = -U_0/2 < 0$).*
2. *Every mutual distance and velocity satisfies the uniform global bounds*
   $$r_{\min} := \frac{\min_{i<j} m_i m_j}{U_0} \le r_{ij}(t) \le R_{\max} := \min\!\left(\sqrt{\frac{M I_0}{\min_{i<j} m_i m_j}},\; \sqrt{I_0\big(m_{(1)}^{-1} + m_{(2)}^{-1}\big)}\right), \qquad \|\dot q_i(t)\| \le \sqrt{\frac{U_0}{m_i}}. \tag{2.1}$$
3. *$q(t)$ extends uniquely to a real-analytic, collision-free solution on all of $\mathbb{R}$ satisfying $I(t) \equiv I_0$ and $U(t) \equiv U_0$.*

*Proof.* Differentiating $I$ twice yields the Lagrange–Jacobi identity $I'' = 4T - 2U = 2U + 4E$. Constant $I \equiv I_0$ on $J$ forces $U \equiv -2E =: U_0 > 0$ and $2T \equiv U_0$. Since every summand of $U = \sum_{i<j} m_i m_j / r_{ij}$ and $I = M^{-1}\sum_{i<j} m_i m_j r_{ij}^2$ is strictly positive, $m_i m_j / r_{ij} \le U_0$ gives $r_{ij} \ge r_{\min}$, while $m_i m_j r_{ij}^2 \le M I_0$ and Cauchy–Schwarz $r_{ij} = \|q_i - q_j\| \le (\sqrt{m_i}\|q_i\|) m_i^{-1/2} + (\sqrt{m_j}\|q_j\|) m_j^{-1/2} \le \sqrt{I_0(m_i^{-1} + m_j^{-1})} \le \sqrt{I_0(m_{(1)}^{-1} + m_{(2)}^{-1})}$ give $r_{ij} \le R_{\max}$. Finally, $m_i \|\dot q_i\|^2 \le 2T = U_0$. The trajectory therefore stays in a compact subset of the collision-free phase space, where the real-analytic Newtonian vector field is uniformly bounded and locally Lipschitz; standard maximal-interval ODE continuation extends $q(t)$ to all $t \in \mathbb{R}$, and real analyticity preserves $I \equiv I_0$ and $U \equiv U_0$. $\square$

**Proposition 2.2 (Rigid Motions in $\mathbb{R}^3$; Albouy–Chenciner [24], Chenciner [33]).** *Let $q(t) \in (\mathbb{R}^3)^4$ be a collision-free Newtonian four-body solution with strictly positive masses whose mutual distances $r_{ij}(t)$ are all constant. Then $q(t)$ is a planar relative equilibrium: all four bodies remain in a fixed plane orthogonal to a nonzero constant angular velocity $\Omega \in \mathbb{R}^3$, rotating rigidly with $q_i(t) = \exp(t\,\Omega_\times) q_i(0)$ and $\mathbf{L} \neq 0$.*

*Proof sketch.* Constant mutual distances imply rigid motion $q_i(t) = R(t) q_i(0)$ with $R(t) \in SO(3)$ and body-frame angular velocity $\omega(t)$. For any instantaneous unit axis $u$ parallel to $\omega(t)$, the axial virial identity (Dziobek [19], Wintner [22]) gives $\sum_{i=1}^4 m_i (q_i \cdot u)(\ddot q_i \cdot u) = -\sum_{i<j} m_i m_j ((q_i - q_j)\cdot u)^2 / r_{ij}^3 \le 0$. In steady rigid rotation ($\dot\omega = 0$), $\ddot q_i \cdot u = 0$ forces $(q_i - q_j)\cdot u = 0$ for all pairs (planarity orthogonal to $\omega$), and $\omega = 0$ is excluded by $U > 0$. Unsteady rigid tumbling ($\dot\omega \neq 0$) is ruled out in $\mathbb{R}^3$ by the Albouy–Chenciner classification of rigid motions and balanced configurations in odd-dimensional Euclidean spaces (Albouy–Chenciner [24]; Chenciner [33, §4.1, Propositions 10 and 12 in the `arXiv:1111.1334` numbering]). $\square$

---

## 3. General-$N, d$ Imaginary-Time Rigidity

We now prove our main general-dimensional rigidity theorem.

**Theorem 3.1 (General-$N$, General-$\mathbb{R}^d$ Imaginary-Time Rigidity).** *Let $N \ge 2$ bodies have arbitrary strictly positive masses $m_1, \dots, m_N > 0$ moving in arbitrary Euclidean dimension $\mathbb{R}^d$ ($d \ge 1$). Then no collision-free Newtonian solution with center of mass at the origin satisfies all three of the following conditions:*
1. *constant scalar polar moment of inertia $I(t) \equiv I_0 > 0$ on a nonempty open interval $J \subset \mathbb{R}$,*
2. *zero total angular momentum bivector $\mathbf{L}_{\mathrm{mat}} = \sum_{i=1}^N m_i (q_i \dot q_i^T - \dot q_i q_i^T) = 0$, and*
3. *pointwise time-reversibility at some instant $t_0 \in J$: there exists an orthogonal transformation $R \in O(d)$ such that $q_i(t_0 - s) = R q_i(t_0 + s)$ for all $i = 1, \dots, N$ and all $s$ near $0$.*

*Remark (Reduction to an orthogonal involution).* Even without assuming $R^2 = I_d$ a priori, applying $q_i(t_0 - s) = R q_i(t_0 + s)$ twice yields $q_i(t_0 + s) = R^2 q_i(t_0 + s)$ for every $i = 1, \dots, N$ and every $s$ near $0$, and hence by real analyticity for all $s \in \mathbb{R}$. Thus $R^2$ acts as the identity on the effective spatial span $V_{\mathrm{eff}} := \operatorname{span}\{q_i(t) : 1 \le i \le N,\; t \in \mathbb{R}\} \subset \mathbb{R}^d$, which is invariant under $R$ and the Newtonian flow. Restricting the ambient space to $V_{\mathrm{eff}}$ reduces immediately to the case where $R$ is an orthogonal involution ($R^2 = I$, $R^T = R$), equivalently $q_i(t_0) \in E_+ := \ker(R - I)$ and $\dot q_i(t_0) \in E_- := \ker(R + I)$ for all $i = 1, \dots, N$. Notice that Theorem 3.1 assumes neither non-planarity nor any rank or global shape condition.

*Proof.* Translate time so that $t_0 = 0$, and replace $\mathbb{R}^d$ by $V_{\mathrm{eff}}$ so that $R^2 = I_d$ and $R^T = R$. By Proposition 2.1, $q(t)$ extends to a real-analytic collision-free solution on $\mathbb{R}$ with $U(t) \equiv U_0 > 0$ and $2T(t) \equiv U_0 > 0$.

**Step 1 (Eigenspace decomposition and $Y^T Z = 0$).** Since $R \in O(d)$ is symmetric with $R^2 = I_d$, $\mathbb{R}^d$ splits orthogonally as $E_+ \oplus E_-$ with $d_+ := \dim E_+$, $d_- := \dim E_-$, $d_+ + d_- = d$. Choosing an orthonormal basis adapted to $E_+ \oplus E_-$, write the mass-orthonormal Jacobi matrix $Q(t) \in \mathbb{R}^{(N-1)\times d}$ in block form
$$Q(t) = \big[\,U_{\mathrm{pos}}(t),\; V_{\mathrm{pos}}(t)\,\big], \qquad U_{\mathrm{pos}}(t) \in \mathbb{R}^{(N-1)\times d_+},\quad V_{\mathrm{pos}}(t) \in \mathbb{R}^{(N-1)\times d_-}.$$
The reversibility $q_i(-t) = R q_i(t)$ makes $U_{\mathrm{pos}}(t)$ even and $V_{\mathrm{pos}}(t)$ odd. Setting $Y := U_{\mathrm{pos}}(0) \in \mathbb{R}^{(N-1)\times d_+}$ and $Z := \dot V_{\mathrm{pos}}(0) \in \mathbb{R}^{(N-1)\times d_-}$, we have $Q(0) = [Y, 0]$ and $\dot Q(0) = [0, Z]$. Since $\|Y\|_F^2 = I_0 > 0$ and $\|Z\|_F^2 = 2T(0) = U_0 > 0$ (ruling out brake points and collapse), both $d_+ \ge 1$ and $d_- \ge 1$ hold, with $Y \neq 0$ and $Z \neq 0$. Zero angular momentum $\mathbf{L}_{\mathrm{mat}} = Q(0)^T \dot Q(0) - \dot Q(0)^T Q(0) = 0$ reads in block form
$$\begin{pmatrix} 0 & Y^T Z \\ -Z^T Y & 0 \end{pmatrix} = 0 \implies Y^T Z = 0. \tag{3.1}$$

**Step 2 (Global continuation along imaginary time $t = iy$).** Because $Q(t)$ is real-analytic near $t = 0$ with $U_{\mathrm{pos}}$ even and $V_{\mathrm{pos}}$ odd, the functions
$$u(y) := U_{\mathrm{pos}}(iy) \in \mathbb{R}^{(N-1)\times d_+}, \qquad v(y) := -i\, V_{\mathrm{pos}}(iy) \in \mathbb{R}^{(N-1)\times d_-}$$
are real-valued and real-analytic for real $y$ near $0$, satisfying $u(0) = Y, u'(0) = 0, v(0) = 0, v'(0) = Z$. In particle coordinates $(u_j(y), i v_j(y)) \in \mathbb{R}^{d_+} \times i\mathbb{R}^{d_-}$, the complexified Euclidean bilinear squared distances are real:
$$s_{jk}(iy) = \|u_j(y) - u_k(y)\|^2 - \|v_j(y) - v_k(y)\|^2 \in \mathbb{R} \qquad (1 \le j < k \le N).$$
At $y = 0$, $s_{jk}(0) = \|u_j(0) - u_k(0)\|^2 > 0$. Let $[0, Y_{\max})$ be the maximal half-open interval on which $(u(y), v(y))$ continues real-analytically with $s_{jk}(iy) > 0$ for every pair $1 \le j < k \le N$, taking the positive square root $r_{jk}(iy) := \sqrt{s_{jk}(iy)} > 0$. By analytic continuation of $I(t) \equiv I_0$ and $U(t) \equiv U_0$,
$$\frac{1}{M}\sum_{1 \le j < k \le N} m_j m_k s_{jk}(iy) = I_0, \qquad \sum_{1 \le j < k \le N} \frac{m_j m_k}{r_{jk}(iy)} = U_0 \qquad (y \in [0, Y_{\max})).$$
Positivity of every summand gives the exact two-sided uniform bounds
$$r_{\min} := \frac{\min_{j<k} m_j m_k}{U_0} \le r_{jk}(iy) \le \sqrt{\frac{M I_0}{\min_{j<k} m_j m_k}} =: R_{\mathrm{im}} \qquad (y \in [0, Y_{\max})). \tag{3.2}$$
Under $t = iy$, $d^2/dt^2 = -d^2/dy^2$, so $\ddot Q = -\mathcal{B} Q$ becomes the real linear-form repulsive system
$$u''(y) = \mathcal{B}(y)\, u(y), \qquad v''(y) = \mathcal{B}(y)\, v(y) \qquad (y \in [0, Y_{\max})), \tag{3.3}$$
where $\mathcal{B}(y) \in \mathbb{R}^{(N-1)\times(N-1)}$ is the real symmetric force Laplacian with positive weights $r_{jk}(iy)^{-3}$. By (3.2) and $\sum_{j<k} m_j m_k (w_j - w_k)^2 = M \sum_{j=1}^N m_j w_j^2$ on $\mathcal{H}_0$,
$$\kappa^2 I_{N-1} \preceq \mathcal{B}(y) \preceq \frac{M}{r_{\min}^3} I_{N-1}, \qquad \kappa := \sqrt{\frac{M}{R_{\mathrm{im}}^3}} > 0. \tag{3.4}$$
Since $\|\mathcal{B}(y)\|_{\mathrm{op}} \le M / r_{\min}^3$ is uniformly bounded on $[0, Y_{\max})$, Grönwall's inequality applied to the linear-growth first-order system for $(u, u', v, v')$ yields at most exponential growth on every finite interval, preventing blow-up as $y \to Y_{\max}^-$ if $Y_{\max} < \infty$. Thus the limits $(u, u', v, v')(Y_{\max})$ exist and satisfy $s_{jk}(i Y_{\max}) \ge r_{\min}^2 > 0$; the Newtonian vector field remains real-analytic near that state, and ordinary analytic ODE continuation extends $(u, v)$ strictly past $Y_{\max}$, contradicting maximality. Hence **$Y_{\max} = +\infty$**.

**Step 3 (Hyperbolic singular-value growth of $\Phi_1$).** Let $\Phi_1(y), \Phi_2(y) \in \mathbb{R}^{(N-1)\times(N-1)}$ be the fundamental matrix solutions of $\Phi''(y) = \mathcal{B}(y)\Phi(y)$ on $[0, \infty)$ with $\Phi_1(0) = I_{N-1}, \Phi_1'(0) = 0$ and $\Phi_2(0) = 0, \Phi_2'(0) = I_{N-1}$, so $u(y) = \Phi_1(y) Y$ and $v(y) = \Phi_2(y) Z$. For any unit vector $e \in \mathbb{R}^{N-1}$, put $w(y) := \Phi_1(y) e$ and $r(y) := \|w(y)\|_2$. Then $r(0) = 1$, $r'(0) = 0$, and wherever $r > 0$, Cauchy–Schwarz and (3.4) give
$$r'' = \frac{\|w'\|_2^2\, r^2 - (w\cdot w')^2}{r^3} + \frac{w^T \mathcal{B}(y) w}{r} \ge \kappa^2 r.$$
With $\psi(y) := r'(y)\cosh(\kappa y) - \kappa r(y)\sinh(\kappa y)$, we have $\psi(0) = 0$ and $\psi'(y) = (r'' - \kappa^2 r)\cosh(\kappa y) \ge 0$ while $r > 0$, so $(r/\cosh(\kappa y))' = \psi/\cosh^2(\kappa y) \ge 0$, preventing any first zero and forcing $r(y) \ge \cosh(\kappa y) \ge 1$ for all $y \ge 0$. Every singular value of $\Phi_1(y)$ is therefore at least $\cosh(\kappa y)$, so $\Phi_1(y)$ is invertible for all $y \ge 0$ with
$$\|\Phi_1(y)^{-1}\|_{\mathrm{op}} \le \operatorname{sech}(\kappa y) \qquad (y \ge 0). \tag{3.5}$$

**Step 4 (Loewner monotonicity of the matrix quotient $H = \Phi_1^{-1}\Phi_2$).** Because $\mathcal{B}(y)$ is symmetric, both matrix Wronskians $\Phi_1^T \Phi_1' - (\Phi_1')^T \Phi_1$ and $\Phi_1^T \Phi_2' - (\Phi_1')^T \Phi_2$ are constant; evaluating at $y = 0$ gives $\Phi_1^T \Phi_1' = (\Phi_1')^T \Phi_1$ and $\Phi_1^T \Phi_2' - (\Phi_1')^T \Phi_2 = I_{N-1}$. Define $H(y) := \Phi_1(y)^{-1}\Phi_2(y)$ (so $\Phi_2 = \Phi_1 H$ and $H(0) = 0$). Differentiating $\Phi_2 = \Phi_1 H$ and left-multiplying by $\Phi_1^T$ yields
$$\Phi_1^T \Phi_1 H' = \Phi_1^T(\Phi_2' - \Phi_1' H) = \Phi_1^T \Phi_2' - (\Phi_1')^T \Phi_1 H = \Phi_1^T \Phi_2' - (\Phi_1')^T \Phi_2 = I_{N-1}.$$
Thus $H'(y) = (\Phi_1(y)^T \Phi_1(y))^{-1} \succ 0$ is real symmetric positive definite for all $y \ge 0$ (no commutativity of $\mathcal{B}(y)$ at different values of $y$ is required). Integrating from $0$ to $y$ shows that $H(y)$ is symmetric, positive definite for $y > 0$, and monotone in the Loewner order:
$$H(y) \succeq H(1) \succ 0 \qquad (y \ge 1). \tag{3.6}$$

**Step 5 (Five-line signed Jacobi Gram-matrix contradiction).** Form the $(N-1)\times(N-1)$ signed Jacobi Gram matrix along the imaginary axis:
$$G(y) := u(y) u(y)^T - v(y) v(y)^T = \Phi_1(y)\big(Y Y^T - H(y) Z Z^T H(y)^T\big)\Phi_1(y)^T.$$
The complexified particle inner products $g_{jk}(y) := u_j(y)\cdot u_k(y) - v_j(y)\cdot v_k(y)$ satisfy $\sum_{\ell=1}^N m_\ell s_{j\ell}(iy) = M g_{jj}(y) + I_0$, hence
$$g_{jj}(y) = \frac{1}{M}\sum_{\ell=1}^N m_\ell s_{j\ell}(iy) - \frac{I_0}{M}, \qquad g_{jk}(y) = \frac{1}{2}\big(g_{jj}(y) + g_{kk}(y) - s_{jk}(iy)\big).$$
By (3.2), every entry of $(g_{jk}(y))$ is uniformly bounded on $[0, \infty)$, so $G(y) = P (g_{jk}(y)) P^T$ satisfies $\|G(y)\|_{\mathrm{op}} \le C_G < \infty$ uniformly for all $y \ge 0$. Applying (3.5) gives
$$Y Y^T - H(y) Z Z^T H(y)^T = \Phi_1(y)^{-1} G(y) \Phi_1(y)^{-T} \longrightarrow 0 \qquad (y \to +\infty), \tag{3.7}$$
with operator norm at most $C_G \operatorname{sech}^2(\kappa y)$. Choose any nonzero column $z \in \mathbb{R}^{N-1}$ of $Z$. By (3.1), $Y^T z = 0$, so $z^T Y Y^T z = 0$. On the other hand, since $H(y) = H(y)^T$ and $z$ is a column of $Z$, $z^T H(y) z$ is a coordinate of $Z^T H(y) z \in \mathbb{R}^{d_-}$, giving for every $y \ge 1$
$$z^T H(y) Z Z^T H(y)^T z = \|Z^T H(y) z\|_2^2 \ge \big(z^T H(y) z\big)^2 \ge \lambda_{\min}(H(1))^2 \|z\|_2^4 > 0 \tag{3.8}$$
by (3.6). Evaluating the quadratic form of (3.7) on $z$ and sending $y \to +\infty$ contradicts (3.8). $\square$

**Corollary 3.2 (Three-Dimensional Crossing Specializations and Compression Variant).**
1. *For $N = 4$ in $\mathbb{R}^3$, Theorem 3.1 excludes every constant-inertia, zero-angular-momentum solution passing through a pure-vertical coplanar crossing ($q_i(t_0)$ coplanar, $\dot q_i(t_0)$ orthogonal to the plane; $R = \operatorname{diag}(1, 1, -1)$) or a **pointwise-reversible longitudinally stationary collinear crossing** ($q_i(t_0)$ on a line, $\dot q_i(t_0)$ orthogonal to that line; $R = \operatorname{diag}(1, -1, -1)$). Collinear crossings with nonzero longitudinal velocities along the line lie outside Theorem 3.1.*
2. *Remark on the non-planar four-body determinant variant.* For $N = 4, d = 3$ under an explicit non-planarity assumption, an alternative end-game bounds $|\mathrm{CM}_4(s(iy))| \le 24 R_{\mathrm{im}}^6$ against $\det\Phi_1(y) \ge \cosh^3(\kappa y)$, using $|\det[x_0, y_0, H w_0]| = (\|x_0\times y_0\|/\|w_0\|)(w_0^T H w_0)$ in signature $(2,1)$ and the two-dimensional compression determinant $\det_E(P_E H|_E) \ge \lambda_{\min}(H(1))^2$ on $E = x_0^\perp$ in signature $(1,2)$: here the two initial velocity columns in $x_0^\perp$ are necessarily linearly independent, because any linear dependence between them would give a fixed spatial linear combination of coordinates vanishing in both position and velocity at $t = 0$, forcing permanent planarity by ODE uniqueness. Theorem 3.1 eliminates both signatures and all planar/degenerate cases simultaneously.

**Remark 3.3 (Boundary of the Method: Permutation Reversibility).** Theorem 3.1 does not directly extend to permutation time-reversibility $q_{\pi(i)}(-t) = R q_i(t)$ with a nontrivial particle permutation $\pi \neq \mathrm{id}$: when $\pi$ exchanges distinct bodies, complexified squared distances $s_{jk}(iy)$ need not stay real positive and $\mathcal{B}(iy)$ becomes complex-symmetric rather than real-symmetric positive definite, obstructing both real global continuation and Loewner monotonicity.

---

## 4. Determinant Curvature and Quantitative Coplanarity

### 4.1 Determinant Curvature Law and Uniform Refinement of Montgomery's Bound

For $N = 4$ bodies in $\mathbb{R}^3$ in the COM frame, write $X(t) := Q(t)^T \in \mathbb{R}^{3\times 3}$, so that
$$J(t) := X(t) X(t)^T = \sum_{i=1}^4 m_i q_i(t) q_i(t)^T, \qquad K(t) := \dot X(t)\dot X(t)^T = \sum_{i=1}^4 m_i \dot q_i(t)\dot q_i(t)^T,$$
$$\mathbf{L}_{\mathrm{mat}} = X(t)\dot X(t)^T - \dot X(t) X(t)^T, \qquad \ddot X(t) = -X(t)\mathcal{B}(t).$$
The signed volume $\mathrm{Vol}(t) := \frac{1}{6}\det[q_2 - q_1, q_3 - q_1, q_4 - q_1]$ satisfies $\det X(t) = \pm 6\sqrt{m_1 m_2 m_3 m_4 / M}\,\mathrm{Vol}(t)$ and $\det J(t) = (\det X(t))^2$. Whenever $X(t)$ is invertible (which extends identically to $(d+1)$ bodies in $\mathbb{R}^d$), $\dot J \pm \mathbf{L}_{\mathrm{mat}} = 2 X\dot X^T, 2\dot X X^T$ gives the Schur-complement closure
$$K = \frac{1}{4}(\dot J - \mathbf{L}_{\mathrm{mat}}) J^{-1} (\dot J + \mathbf{L}_{\mathrm{mat}}). \tag{4.1}$$
Define the **right velocity-gradient matrix**
$$A(t) := X(t)^{-1}\dot X(t) \in \mathbb{R}^{3\times 3}, \tag{4.2}$$
with orthogonal trace decomposition $A = \frac{1}{3}(\operatorname{tr} A) I_3 + \operatorname{sym}_0(A) + \operatorname{skew}(A)$. Then
$$\mathbf{L}_{\mathrm{mat}} = X(A^T - A) X^T, \tag{4.3}$$
so on any non-coplanar interval ($\det X \neq 0$), $\mathbf{L} = 0 \iff A = A^T \iff \operatorname{skew}(A) = 0$. (By contrast, the left gradient $\dot X X^{-1} = X A X^{-1}$ need not be symmetric when $\mathbf{L} = 0$, as illustrated by $X = \operatorname{diag}(2, 1, 1)$ and $\dot X = X\begin{pmatrix}0&1&0\\1&0&0\\0&0&0\end{pmatrix}$.)

**Theorem 4.1 (Determinant Curvature Law and Potential-Dependent Coplanarity Bound).** *Let $q(t) \in (\mathbb{R}^3)^4$ be a collision-free Newtonian four-body solution with strictly positive masses $m_1, m_2, m_3, m_4 > 0$.*
1. *(Exact Curvature Identities.) On every non-coplanar interval ($\det X(t) \neq 0$), $A = X^{-1}\dot X$ obeys the matrix Riccati equation $\dot A = -\mathcal{B} - A^2$, the inertia determinant satisfies*
   $$(\log\det J)'' = -\frac{1}{2}\operatorname{tr}\!\big((J^{-1}\dot J)^2\big) + \frac{\mathbf{L}^T J \mathbf{L}}{\det J} - 2\operatorname{tr}\mathcal{B}, \tag{4.4}$$
   *and $g(t) := |\det X(t)|^{1/3} = (\det J(t))^{1/6}$ satisfies*
   $$\frac{g''}{g} = -\frac{1}{3}\operatorname{tr}\mathcal{B} - \frac{1}{3}\|\operatorname{sym}_0(A)\|_F^2 + \frac{1}{3}\|\operatorname{skew}(A)\|_F^2. \tag{4.5}$$
2. *(Potential-Dependent Coplanarity Bound at $\mathbf{L} = 0$.) Suppose $\mathbf{L} = 0$ and $I(t) \equiv I_0 > 0$ (so $U(t) \equiv U_0 > 0$). Put*
   $$C_m := \sum_{1 \le i < j \le 4} \frac{(m_i m_j)^{3/2}}{\sqrt{m_i + m_j}}, \qquad \omega_{\mathrm{H}}^2 := \frac{U_0^3}{3 C_m^2}. \tag{4.6}$$
   *Then $\operatorname{tr}\mathcal{B}(t) \ge U_0^3 / C_m^2$ for all $t \in \mathbb{R}$, $g'' + \omega_{\mathrm{H}}^2 g \le 0$ on every non-coplanar interval, and every non-planar solution passes through a coplanar configuration ($\mathrm{Vol}(t_*) = 0$) in every real time interval of length*
   $$\Delta t_{\mathrm{H}} := \frac{\pi}{\omega_{\mathrm{H}}} = \frac{\pi\sqrt{3}\, C_m}{U_0^{3/2}}. \tag{4.7}$$

*Proof.*
1. Differentiating $A = X^{-1}\dot X$ with $\ddot X = -X\mathcal{B}$ gives $\dot A = -A^2 - \mathcal{B}$, so $(\log|\det X|)'' = \operatorname{tr}(\dot A) = -\operatorname{tr}\mathcal{B} - \operatorname{tr}(A^2)$. For $g = |\det X|^{1/3}$, $g''/g = (\log g)'' + ((\log g)')^2 = -\frac{1}{3}\operatorname{tr}\mathcal{B} - \frac{1}{3}(\operatorname{tr}(A^2) - \frac{1}{3}(\operatorname{tr} A)^2)$. Using trace orthogonality of symmetric and skew-symmetric parts and $\operatorname{tr}((\operatorname{skew} A)^2) = -\|\operatorname{skew} A\|_F^2$ proves (4.5). For (4.4), $\ddot J = 2K - 2 X\mathcal{B} X^T$ together with (4.1) and $\operatorname{tr}(J^{-1}\dot J J^{-1}\mathbf{L}_{\mathrm{mat}}) = 0$ yields $(\log\det J)'' = \operatorname{tr}(J^{-1}\ddot J - (J^{-1}\dot J)^2) = -\frac{1}{2}\operatorname{tr}((J^{-1}\dot J)^2) - \frac{1}{2}\operatorname{tr}((J^{-1}\mathbf{L}_{\mathrm{mat}})^2) - 2\operatorname{tr}\mathcal{B}$; in a principal-axis basis for $J$, $-\frac{1}{2}\operatorname{tr}((J^{-1}\mathbf{L}_{\mathrm{mat}})^2) = (\mathbf{L}^T J \mathbf{L}) / \det J$, giving (4.4).
2. With $W := \operatorname{tr}\mathcal{B} = \sum_{i<j}(m_i+m_j)/r_{ij}^3$, Hölder's inequality with exponents $(3, 3/2)$ gives
   $$U_0 = \sum_{1 \le i < j \le 4} \left(\frac{m_i + m_j}{r_{ij}^3}\right)^{1/3} \left(\frac{m_i^3 m_j^3}{m_i + m_j}\right)^{1/3} \le W^{1/3} C_m^{2/3} \implies W \ge \frac{U_0^3}{C_m^2}.$$
   When $\mathbf{L} = 0$, (4.3) forces $\operatorname{skew}(A) = 0$, so (4.5) yields $g'' + \omega_{\mathrm{H}}^2 g \le 0$. If $g > 0$ on $[a, a + \pi/\omega_{\mathrm{H}}]$, multiplying by $\sin(\omega_{\mathrm{H}}(t - a)) \ge 0$ and integrating by parts twice yields $0 \ge \omega_{\mathrm{H}}(g(a) + g(a + \pi/\omega_{\mathrm{H}})) > 0$, contradiction. $\square$

**Remark 4.1 (Algebraic Sharpness and Uniform Improvement over Montgomery's Inertia-Derived Bound).**
1. *Algebraic sharpness vs. dynamical optimality.* Equality $W = U_0^3 / C_m^2$ holds for arbitrary $m \in \mathbb{R}_{>0}^4$ precisely when $r_{ij}^2 = \lambda(m_i^{-1} + m_j^{-1})$ ($\lambda > 0$), realized in $\mathbb{R}^3$ as the affine three-dimensional span of the four scaled coordinate vectors $p_i = \sqrt{\lambda/m_i}\,e_i \in \mathbb{R}^4$. On the equal-mass regular tetrahedron ($m_i = m, r_{ij} = r$), $W = 12m/r^3$, $I_0 = \frac{3}{2}mr^2$, $U_0 = 6m^2/r$, and $C_m = 3\sqrt{2}\,m^{5/2}$, giving exact coincidence $U_0^3 / (3 C_m^2) = W/3 = U_0 / I_0 = 4m/r^3$. Thus the trace inequality is algebraically sharp on configurations, whereas dynamical optimality of the return-time estimate $\Delta t_{\mathrm{H}}$ remains open.
2. *Priority credit and uniform improvement over Montgomery's inertia-derived bound.* Both qualitative infinite coplanarity and a quantitative distance-bounded oscillation theorem were proved by Montgomery [35]: for any zero-angular-momentum $(d+1)$-body motion in $\mathbb{R}^d$ with $r_{ij}(t) \le c$, a hyperplane-degenerate instant occurs in every interval of length $T_{\mathrm{Mont}}(c) = \pi\sqrt{c^3/(GM)}$ (in the preprint `arXiv:1811.00608`, Theorem 1.2 on p. 2 prints a typographical $1/\pi$, Proposition 4.1 on p. 11 treats curvature and equidistant hypersurfaces, and **Proposition 5.1 on p. 12** proves the quantitative bound $\pi\sqrt{c^3/(GM)}$). Under constant inertia $I \equiv I_0$, the universal inertia-derived diameter is $c_0 := \sqrt{I_0 k}$, where $k := m_{(1)}^{-1} + m_{(2)}^{-1}$ ($m_{(1)} \le m_{(2)}$ the two smallest masses). Setting $S := \sum_{1 \le i < j \le 4} m_i m_j$ and ordering the masses as $a \le b \le c \le d$, three elementary inequalities hold for **all** $m \in \mathbb{R}_{>0}^4$:
   - *Jensen's inequality* for the convex function $s \mapsto s^{-1/2}$ with weights $m_i m_j / S$ yields $U_0 / S \ge (M I_0 / S)^{-1/2}$, i.e. $U_0 \ge S^{3/2} / \sqrt{M I_0}$.
   - *Mass-ratio bound:* For every pair $(i, j)$, $S(m_i + m_j) - M m_i m_j > 0$ (manifestly a sum of positive monomials), so $\frac{m_i m_j}{m_i + m_j} \le \frac{S}{M}$, whence $C_m = \sum_{i<j} m_i m_j \sqrt{\frac{m_i m_j}{m_i + m_j}} \le S\sqrt{\frac{S}{M}}$.
   - *Ordered-mass lower bound:* The exact identities
     $$2S - M(a+b+c) = a(d-a) + b(d-b) + c(d-c) \ge 0, \qquad (a+b)(a+b+c) - 6ab = (a-b)^2 + (a+b)(c-b) + b(b-a) \ge 0$$
     give $\frac{S}{M} \ge \frac{a+b+c}{2} \ge \frac{3ab}{a+b} = \frac{3}{k}$.

   Combining these three estimates ($G = 1$) yields
   $$\frac{\omega_{\mathrm{H}}^2}{M / c_0^3} = \frac{U_0^3 c_0^3}{3 M C_m^2} \ge \frac{1}{3}\left(\frac{k S}{M}\right)^{3/2} \ge \sqrt{3},$$
   and hence the **uniform improvement**
   $$\Delta t_{\mathrm{H}} \le 3^{-1/4}\, T_{\mathrm{Mont}}(c_0) \tag{4.8}$$
   across all strictly positive masses and all constant-inertia configurations (we make no claim that $3^{-1/4}$ is optimal). If an independently known tighter trajectory diameter $c < c_0$ is available, $\Delta t_{\mathrm{H}}$ improves on $T_{\mathrm{Mont}}(c)$ precisely when $U_0^3 c^3 > 3 M C_m^2$.

### 4.2 Geometric and Matrix Rigidity Corollaries

**Proposition 4.2 (Regular-Tetrahedron Exclusion).** *For arbitrary $m \in \mathbb{R}_{>0}^4$ and arbitrary $\mathbf{L} \in \mathbb{R}^3$, no collision-free constant-inertia four-body solution in $\mathbb{R}^3$ can pass through a regular-tetrahedron configuration.*

*Proof.* At an instant $t_0$ with $r_{ij}(t_0) = r_0$ for all six pairs, $M I'' = \sum m_i m_j s_{ij}'' = 0$ reduces $U''(t_0) = 0$ to $\frac{3}{4 r_0^5}\sum_{i<j} m_i m_j (s_{ij}'(t_0))^2 = 0$, forcing $s_{ij}'(t_0) = 0$. Similarly, $M I^{(4)} = 0$ reduces $U^{(4)}(t_0) = 0$ to $\frac{9}{4 r_0^5}\sum_{i<j} m_i m_j (s_{ij}''(t_0))^2 = 0$, forcing $s_{ij}''(t_0) = 0$. Infinitesimal rigidity with COM velocity zero yields $\dot q_i(t_0) = \Omega \times q_i(t_0)$, and $s_{ij}''(t_0) = 0$ forces $((q_i - q_j)\cdot\Omega)^2 = (\|\Omega\|^2 - M/r_0^3) r_0^2$ to be equal on all six edges; summing around any triangular face forces $\Omega = 0$, contradicting $2T = U_0 > 0$. (Globally, strict convexity of $s \mapsto s^{-1/2}$ also implies that $U$ achieves its unique minimum on $\{I = I_0\}$ at the regular tetrahedron, so hitting it once forces all distances to remain permanently equal, contradicting Proposition 2.2.) $\square$

**Proposition 4.3 (Inertia-Tensor Non-Stationarity).** *At every non-coplanar instant $t_0$ of a collision-free constant-inertia four-body solution in $\mathbb{R}^3$: if $\mathbf{L} = 0$, then $\dot J(t_0) \neq 0$; if $\mathbf{L} \neq 0$ and $\dot J(t_0) = 0$, then $\mathbf{L}^T \ddot J(t_0) \mathbf{L} < 0$.*

*Proof.* When $\det X(t_0) \neq 0$ and $\dot J(t_0) = 0$, (4.1) gives $K = -\frac{1}{4}\mathbf{L}_{\mathrm{mat}} J^{-1} \mathbf{L}_{\mathrm{mat}}$. If $\mathbf{L} = 0$, $K = 0$ contradicts $2T = U_0 > 0$. If $\mathbf{L} \neq 0$, $\mathbf{L}_{\mathrm{mat}}\mathbf{L} = 0$ yields $K\mathbf{L} = 0$, whence $\mathbf{L}^T \ddot J(t_0) \mathbf{L} = -2\|\mathcal{B}^{1/2} X^T \mathbf{L}\|^2 < 0$. $\square$

**Proposition 4.4 (Global Volume-Spin Ceiling).** *Every collision-free constant-inertia four-body solution in $\mathbb{R}^3$ satisfies*
$$\inf_{t \in \mathbb{R}} \det J(t) \le \frac{I_0 \|\mathbf{L}\|^2}{2\,\max\!\big(U_0/I_0,\; U_0^3/C_m^2\big)}. \tag{4.9}$$

*Proof.* Since $U_0 = \operatorname{tr}(X\mathcal{B} X^T) \le I_0 \operatorname{tr}\mathcal{B}$ and $\mathbf{L}^T J \mathbf{L} \le I_0 \|\mathbf{L}\|^2$, a strict violation of (4.9) would keep $\det J(t)$ uniformly bounded away from zero on $\mathbb{R}$ while (4.4) would force $(\log\det J)''(t) \le -\eta < 0$ for all $t \in \mathbb{R}$. Integrating twice sends $\log\det J(t) \to -\infty$ as $|t| \to \infty$, contradiction (no attainment of the infimum is required). $\square$

**Proposition 4.5 (Principal-Axis Alignment Coplanarity).** *If a non-planar collision-free constant-inertia four-body solution in $\mathbb{R}^3$ with $\mathbf{L} \neq 0$ has $\mathbf{L}$ as an eigenvector of $J(t)$ on a nonempty open interval $J_0$, then it crosses coplanarity in every real time interval of length $\pi\sqrt{R_{\max}^3 / M}$, where $R_{\max}$ is the global distance bound (2.1).*

*Proof.* Align the third axis with $\mathbf{L}$ and write the rows of $X(t)$ as $x, y, z \in \mathbb{R}^3$. On $J_0$, $x\cdot z = y\cdot z = 0$; differentiating and using $L_x = L_y = 0$ gives $x\cdot\dot z = y\cdot\dot z = 0$. On any non-coplanar subinterval of $J_0$, $x, y$ are independent and $z \neq 0$, so $\dot z \parallel z$, hence $z(t) = \rho(t) e$ for a fixed unit vector $e \in \mathbb{R}^3$. Real analyticity extends $z(t) = \rho(t) e$ to all $t \in \mathbb{R}$, where $\rho'' = -(e^T \mathcal{B}(t) e)\rho$ with $e^T \mathcal{B}(t) e \ge M / R_{\max}^3 > 0$; Sturm comparison yields the bound. $\square$

**Proposition 4.6 (Regular-Stratum Shape-Space Geodesic Law and Vertical-Velocity Law).**
1. *Let $\mathcal{S}^* := \{Q \in \mathbb{R}^{3\times 3} : \|Q\|_F^2 = I_0,\; \operatorname{rank}(Q) \ge 2\} / SO(3)$ denote the smooth regular stratum of the shape sphere (where $SO(3)$ acts freely, excluding the singular collinear locus $\operatorname{rank}(Q) = 1$). On any interval where a constant-inertia, $\mathbf{L} = 0$ solution projects to a curve $\gamma(t) \in \mathcal{S}^*$ avoiding collisions and critical points of $U$ ($\nabla_{\mathcal{S}} U \neq 0$), $\gamma$ is a constant-speed geodesic ($\|\dot\gamma\| = \sqrt{U_0}$) of the smooth four-dimensional regular collision-free part of the level hypersurface $\{U = U_0\} \cap \mathcal{S}^*$ satisfying $\nabla_{\dot\gamma}\dot\gamma = \nabla_{\mathcal{S}} U$ and $\operatorname{Hess}_{\mathcal{S}} U(\dot\gamma, \dot\gamma) = -\|\nabla_{\mathcal{S}} U\|^2$.*
2. *At any non-collinear coplanar instant $t_0$ ($z_i(t_0) = 0$) of an $\mathbf{L} = 0$ solution, $\sum m_i \dot z_i = L_x = L_y = 0$ forces $m_i \dot z_i(t_0) = \alpha \Delta_i$ ($i = 1, \dots, 4$), where $\Delta_i$ are the alternating signed doubled complementary triangle areas. If $\alpha = 0$, ODE uniqueness enforces permanent planarity; hence every genuinely spatial non-collinear coplanar crossing is transverse ($\alpha \neq 0$, $\dot{\mathrm{Vol}}(t_0) \neq 0$).*

*Proof.*
1. On $\mathcal{S}^*$, the $SO(3)$ action is free and the zero-angular-momentum condition $\mathbf{L} = 0$ identifies $\dot Q$ with a horizontal vector tangent to the inertia sphere $\{\|Q\|_F^2 = I_0\}$, preserving $\|\dot\gamma\|^2 = \|\dot Q\|_F^2 = 2T = U_0$. Horizontally projecting Newton's equation $\ddot Q = \nabla U(Q)$ onto $T\mathcal{S}^*$ removes the radial normal component and gives the covariant equation $\nabla_{\dot\gamma}\dot\gamma = \nabla_{\mathcal{S}} U$. Because $\nabla_{\mathcal{S}} U$ is orthogonal to the regular level hypersurface $\{U = U_0\} \cap \mathcal{S}^*$, the component of $\nabla_{\dot\gamma}\dot\gamma$ tangent to $\{U = U_0\} \cap \mathcal{S}^*$ vanishes identically, so $\gamma$ is a constant-speed geodesic of $\{U = U_0\} \cap \mathcal{S}^*$. Differentiating $0 = \frac{d}{dt} U(\gamma(t)) = \langle \nabla_{\mathcal{S}} U, \dot\gamma \rangle$ along $\gamma$ gives $0 = \operatorname{Hess}_{\mathcal{S}} U(\dot\gamma, \dot\gamma) + \langle \nabla_{\mathcal{S}} U, \nabla_{\dot\gamma}\dot\gamma \rangle = \operatorname{Hess}_{\mathcal{S}} U(\dot\gamma, \dot\gamma) + \|\nabla_{\mathcal{S}} U\|^2$.
2. At a non-collinear coplanar instant $z_i(t_0) = 0$, the three rows $(1, 1, 1, 1)$, $(x_1, x_2, x_3, x_4)$, and $(y_1, y_2, y_3, y_4)$ have rank $3$, so the linear system $\sum_{i=1}^4 (m_i \dot z_i) = 0$, $L_y = -\sum_{i=1}^4 x_i (m_i \dot z_i) = 0$, $L_x = \sum_{i=1}^4 y_i (m_i \dot z_i) = 0$ has a one-dimensional kernel spanned by the alternating signed doubled complementary triangle areas $\Delta = (\Delta_1, \Delta_2, \Delta_3, \Delta_4)$ (the cofactor vector of the third row in $\det[q_2 - q_1, q_3 - q_1, q_4 - q_1]$). Thus $m_i \dot z_i(t_0) = \alpha \Delta_i$ for some $\alpha \in \mathbb{R}$, and differentiating $6\operatorname{Vol}(t)$ at $z_i(t_0) = 0$ gives $6\dot{\operatorname{Vol}}(t_0) = \pm \sum_{i=1}^4 \Delta_i \dot z_i(t_0) = \pm \alpha \sum_{i=1}^4 \Delta_i^2 / m_i$ (with $\sum \Delta_i^2 / m_i > 0$). If $\alpha = 0$, then $z_i(t_0) = \dot z_i(t_0) = 0$ for all $i$, so ODE uniqueness forces $z_i(t) \equiv 0$; otherwise $\dot{\operatorname{Vol}}(t_0) \neq 0$. $\square$

---

## 5. Equal-Mass Disphenoid Rigidity

Inside the equal-mass spatial four-body problem, the Klein four-group $V_4 = \{\mathrm{id}, R_x, R_y, R_z\} \subset SO(3)$ preserves the **disphenoid invariant subspace**
$$q_1 = (x, y, z),\quad q_2 = (-x, -y, z),\quad q_3 = (-x, y, -z),\quad q_4 = (x, -y, -z), \tag{5.1}$$
parametrized by $(x(t), y(t), z(t)) \in \mathbb{R}^3$. No time-reversibility is assumed below.

**Theorem 5.1 (Equal-Mass $V_4$-Disphenoid Rigidity).** *Let $m_1 = m_2 = m_3 = m_4 = m > 0$. No collision-free Newtonian solution inside the $V_4$-disphenoid subspace (5.1) (non-planar or permanently planar) has constant polar moment of inertia $I(t) \equiv I_0$.*

*Proof.* Rescale mass, length, and time so that $m_i = 1$, $G = 1$, and $I_0 = 4$. Then
$$x^2 + y^2 + z^2 \equiv 1, \qquad U = \frac{1}{\sqrt{x^2 + y^2}} + \frac{1}{\sqrt{x^2 + z^2}} + \frac{1}{\sqrt{y^2 + z^2}} \equiv U_0, \tag{5.2}$$
with equations of motion
$$x'' = -\frac{x}{4}\!\left(\frac{1}{(x^2+y^2)^{3/2}} + \frac{1}{(x^2+z^2)^{3/2}}\right), \quad y'' = -\frac{y}{4}\!\left(\frac{1}{(x^2+y^2)^{3/2}} + \frac{1}{(y^2+z^2)^{3/2}}\right),$$
$$z'' = -\frac{z}{4}\!\left(\frac{1}{(x^2+z^2)^{3/2}} + \frac{1}{(y^2+z^2)^{3/2}}\right), \tag{5.3}$$
virial relation $4((x')^2 + (y')^2 + (z')^2) \equiv U_0$, and $\mathbf{L} = \sum_{i=1}^4 q_i \times \dot q_i \equiv 0$.

First, a permanently planar solution in (5.1) has one coordinate identically zero, say $z \equiv 0$ (up to coordinate permutation), so $x^2 + y^2 \equiv 1$ and (5.3) gives $x'' = -\frac{x}{4}(1 + |x|^{-3}) \le -\frac{1}{2} x$ when $x > 0$ (and $x'' \ge -\frac{1}{2} x$ when $x < 0$). By Sturm comparison, $x(t)$ must vanish in finite time, producing simultaneous pairwise collisions $q_1 = q_3$ and $q_2 = q_4$ within (5.1) (alternatively, any planar motion in (5.1) is a zero-angular-momentum antipodal parallelogram, contradicting Theorem 6.1 and Proposition 2.2).

Assume now that the solution is non-planar ($z \not\equiv 0$). Since $x^2 + z^2 \le 1$ and $y^2 + z^2 \le 1$, (5.3) gives $z'' \le -\frac{1}{2} z$ whenever $z > 0$ (and $z'' \ge -\frac{1}{2} z$ when $z < 0$). By Sturm comparison (or Theorem 4.1), $z$ must cross $0$ at some instant; translate time so $z(0) = 0$. Collision-freeness gives $x(0) \neq 0, y(0) \neq 0$, and the sign symmetries of (5.2)–(5.3) allow $x(0) > 0, y(0) > 0$ with $x(0)^2 + y(0)^2 = 1$. Differentiating $I \equiv 4$ and $U \equiv U_0$ at $t = 0$ yields
$$x(0) x'(0) + y(0) y'(0) = 0, \qquad -\frac{x'(0)}{x(0)^2} - \frac{y'(0)}{y(0)^2} = 0 \implies x'(0)\,\frac{x(0)^3 - y(0)^3}{x(0)^2 y(0)^3} = 0.$$
This splits exhaustively into two cases:

- **Case 1 ($x(0) \neq y(0)$).** Then $x'(0) = y'(0) = 0$. Combined with $z(0) = 0$, the state at $t = 0$ has $q_i(0) \in \{z = 0\}$ and $\dot q_i(0) \in \mathbb{R} e_z$, so ODE uniqueness forces pointwise time-reversibility under $R = \operatorname{diag}(1, 1, -1) \in O(3)$ with $\mathbf{L} = 0$, contradicting Theorem 3.1.
- **Case 2 ($x(0) = y(0) = 1/\sqrt{2}$, square crossing).** Then $x'(0) = v$, $y'(0) = -v$, $z'(0) = w$ ($v, w \in \mathbb{R}$), with $U_0 = 1 + 2\sqrt{2}$ and virial relation $4(2v^2 + w^2) = 1 + 2\sqrt{2}$. Propagating the exact Taylor series of (5.3) through order $t^4$ over $\mathbb{Q}(\sqrt{2})$ yields
  $$U''(0) = \frac{(64\sqrt{2} - 8) v^2 - 7}{4}.$$
  Setting $U''(0) = 0$ uniquely fixes
  $$v^2 = \frac{7 + 56\sqrt{2}}{1016} > 0, \qquad w^2 = \frac{60 + 99\sqrt{2}}{254} > 0,$$
  and substituting these exact algebraic values into the fourth derivative yields
  $$U^{(4)}(0) = -\frac{661524 + 59919\sqrt{2}}{129032} \approx -5.7835441010 \neq 0,$$
  contradicting $U \equiv U_0$. $\square$

---

## 6. Spatial Antipodal Parallelogram Rigidity

### 6.1 Main Theorem and Tumbling-Coplanar Identities

When $\mathbf{L} \neq 0$, genuinely tumbling coplanar Newtonian motions exist in the **antipodal parallelogram invariant subspace**
$$m_1 = m_2 = m_a > 0, \quad m_3 = m_4 = m_b > 0, \quad q_2(t) = -q_1(t), \quad q_4(t) = -q_3(t). \tag{6.1}$$
Setting $q_a := q_1$ and $q_b := q_3 \in \mathbb{R}^3$, the instantaneous plane $\operatorname{span}\{q_a, q_b\}$ tumbles in $\mathbb{R}^3$ whenever $q_a \times \dot q_a$ and $q_b \times \dot q_b$ are non-parallel.

**Theorem 6.1 (Spatial Antipodal Parallelogram Rigidity).** *Let $m_a, m_b > 0$ be arbitrary strictly positive pair masses. Every collision-free Newtonian solution in the spatial antipodal parallelogram subspace (6.1) with constant polar moment of inertia $I(t) \equiv I_0$ and arbitrary angular momentum $\mathbf{L} \in \mathbb{R}^3$ is a planar relative equilibrium.*

*(Prior overlap: the fixed-plane subcase $\dot n \equiv 0$ overlaps with Mitra–Cao [47, `main.tex` L1068–1205] and `truth-mines` PR #740 [48]; Theorem 6.1 closes the full three-dimensional tumbling problem.)*

For general coplanar four-body motions in $\mathbb{R}^3$ with a smooth unit normal $n(t) \in S^2$ satisfying $q_i(t) \cdot n(t) \equiv 0$ ($i = 1, \dots, 4$) on an open time interval $\mathcal{I} \subset \mathbb{R}$, tumbling is already excluded whenever $\mathbf{L} = 0$:

**Lemma 6.2 (Tumbling-Coplanar Identities).** *On any open time interval $\mathcal{I} \subset \mathbb{R}$ where $q_i(t) \cdot n(t) \equiv 0$ with $\|n(t)\| \equiv 1$,*
$$n \times \mathbf{L} + J\dot n = 0, \qquad 2\dot n \cdot \dot q_i + \ddot n \cdot q_i = 0 \qquad (i = 1, 2, 3, 4), \tag{6.2}$$
*where $J(t) = \sum_{i=1}^4 m_i q_i(t) q_i(t)^T$ is the spatial inertia tensor. In particular, if $\mathbf{L} = 0$ and the configuration is not permanently collinear, then $\dot n \equiv 0$ on $\mathcal{I}$, so the plane of motion is fixed.*

*Proof.* Differentiating $q_i \cdot n \equiv 0$ gives $\dot q_i \cdot n = -q_i \cdot \dot n$, whence $n \times \mathbf{L} = \sum m_i ((n\cdot\dot q_i) q_i - (n\cdot q_i)\dot q_i) = -\sum m_i (q_i \cdot \dot n) q_i = -J\dot n$. Since $\ddot q_i \in n^\perp$, differentiating $q_i \cdot n \equiv 0$ twice gives $2\dot n \cdot \dot q_i + \ddot n \cdot q_i = 0$. When $\mathbf{L} = 0$, $0 = \dot n^T J \dot n = \sum m_i (q_i \cdot \dot n)^2$ forces $q_i(t) \cdot \dot n(t) = 0$ for all $i$. At every non-collinear instant $t \in \mathcal{I}$, $q_1(t), \dots, q_4(t)$ span the two-dimensional plane $n(t)^\perp$, so $\dot n(t) \perp n(t)$ and $\dot n(t) \perp n(t)^\perp$ force $\dot n(t) = 0$. Because the solution is real-analytic and not permanently collinear, any collinear instants in $\mathcal{I}$ are isolated; by continuity of $\dot n$ across isolated collinear instants, $\dot n \equiv 0$ throughout $\mathcal{I}$. $\square$

### 6.2 Complete Proof of Theorem 6.1

Define the six $O(3)$-invariant position and velocity scalars
$$A := \|q_a\|^2, \quad B := \|q_b\|^2, \quad C := q_a \cdot q_b, \quad V_a := \|\dot q_a\|^2, \quad V_b := \|\dot q_b\|^2, \quad V_{ab} := \dot q_a \cdot \dot q_b,$$
and the mixed invariants
$$p := q_a \cdot \dot q_a, \quad p_{bb} := q_b \cdot \dot q_b, \quad S := q_a \cdot \dot q_b + q_b \cdot \dot q_a, \quad \Delta := q_a \cdot \dot q_b - q_b \cdot \dot q_a.$$
Write the four distinct lengths as $2 R_a := 2\sqrt{A}$, $2 R_b := 2\sqrt{B}$, $r_- := \sqrt{s_-}$, and $r_+ := \sqrt{s_+}$, where $s_\pm := A + B \pm 2C$. The invariants are
$$I_0 = 2(m_a A + m_b B), \qquad U_0 = F(A, B, C) := \frac{m_a^2}{2 R_a} + \frac{m_b^2}{2 R_b} + 2 m_a m_b \left(\frac{1}{r_-} + \frac{1}{r_+}\right), \tag{6.3}$$
$2T = 2(m_a V_a + m_b V_b) = U_0$, and the three-dimensional angular-momentum identity
$$\frac{\|\mathbf{L}\|^2}{4} = m_a^2(A V_a - p^2) + m_b^2(B V_b - p_{bb}^2) + 2 m_a m_b\!\left(C V_{ab} - \frac{S^2 - \Delta^2}{4}\right). \tag{6.4}$$
Newton's equations are $\ddot q_a = \alpha_a q_a + \beta_a q_b$ and $\ddot q_b = \alpha_b q_a + \beta_b q_b$, where
$$\alpha_a = -\frac{m_a}{4 R_a^3} - m_b\!\left(\frac{1}{r_-^3} + \frac{1}{r_+^3}\right), \quad \beta_a = m_b\!\left(\frac{1}{r_-^3} - \frac{1}{r_+^3}\right),$$
$$\beta_b = -\frac{m_b}{4 R_b^3} - m_a\!\left(\frac{1}{r_-^3} + \frac{1}{r_+^3}\right), \quad \alpha_b = m_a\!\left(\frac{1}{r_-^3} - \frac{1}{r_+^3}\right),$$
satisfying $F_A = m_a \alpha_a$, $F_B = m_b \beta_b$, $F_C = 2 m_a \beta_a$, and $m_a \beta_a = m_b \alpha_b$.

Suppose for contradiction that a collision-free constant-inertia antipodal solution is **not** rigid. Then $A(t)$ is nonconstant: if $A$ were constant, $m_a A + m_b B = I_0/2$ would fix $B$, and $r_-^2 + r_+^2 = 2(A+B)$ with $r_-^{-1} + r_+^{-1} = \text{const}$ would fix $r_\pm$, forcing a planar relative equilibrium (Proposition 2.2).

#### Step 1: Signed-Length Algebraic Curve and Conceptual Velocity-Fiber Elimination

Adjoin the four signed lengths $(R_a, R_b, r_-, r_+)$ to define the affine algebraic curve $\mathcal{X} \subset \mathbb{C}^7$ (in $(A, B, C, R_a, R_b, r_-, r_+)$) via $R_a^2 = A, R_b^2 = B, r_\pm^2 = A + B \pm 2C, 2(m_a A + m_b B) = I_0$, and $F = U_0$ cleared of denominators on $\{R_a R_b r_- r_+ \neq 0\}$. Let $\mathcal{X}_0 \subset \mathcal{X}$ be the irreducible component containing our real trajectory germ, and let $\mathcal{P}_0$ be the Zariski closure of the trajectory in the full signed-length phase space $(A, B, C, R_a, R_b, r_-, r_+, p, p_{bb}, S, \Delta, V_a, V_b, V_{ab})$. Because $\alpha_a, \beta_a, \alpha_b, \beta_b$ are rational in $(R_a, R_b, r_-, r_+)$, the Newtonian phase vector field is rational on $\mathcal{P}_0$.

Put $Q := (A, B, C)$ and $W := (V_a, V_b, V_{ab})$. From $I' = U' = 0$, $p_{bb} = -(m_a/m_b) p$ and $Q' = p\, d$, where
$$e := (1, -m_a/m_b, 0), \qquad j := (0, 0, 1), \qquad d := 2e - \frac{2 F_e}{F_j}\, j$$
(note $F_j = F_C \not\equiv 0$ on $\mathcal{X}_0$, since $F_C \equiv 0 \implies r_- \equiv r_+ \implies C \equiv 0$, forcing $A, B$ constant). Direct differentiation gives $Q'' = 2 W + f(Q)$ (independent of $\Delta$) and
$$\partial_\Delta W' = T_\Delta := \left(-\beta_a,\; \alpha_b,\; \frac{\alpha_a - \beta_b}{2}\right) = \frac{-F_j e + F_e j}{2 m_a}, \qquad \partial_\Delta Q''' = 2 T_\Delta. \tag{6.5}$$
Immediately,
$$\nabla F \cdot T_\Delta = \frac{-F_j F_e + F_e F_j}{2 m_a} \equiv 0, \tag{6.6}$$
so **$\Delta$ vanishes identically from $U^{(1)}, U^{(2)}$, and $U^{(3)}$**. Since $\Delta' = \alpha_b A - \beta_a B + (\beta_b - \alpha_a) C$ depends only on $Q$, differentiating $\nabla F \cdot Q'''$ yields $\partial_\Delta(\nabla F \cdot Q^{(4)}) = -F_{Q',\,\partial_\Delta Q'''}$, whence
$$\partial_\Delta U^{(4)} = 6p\, F_{d, T_\Delta} = \frac{p}{4 m_a}\, D_V, \qquad D_V := 12\big(F_e F_{d, j} - F_j F_{d, e}\big) = -6 F_j F_{dd}, \tag{6.7}$$
where the last simplification follows directly from $d = 2e - 2(F_e / F_j) j$ (since $F_{dd} = 2 F_{d,e} - 2(F_e/F_j) F_{d,j} = -D_V / (6 F_j)$).

Now $2T = U_0$, $U^{(2)} = 0$, and $U^{(3)} = 0$ form a $3\times 3$ linear system for $W = (V_a, V_b, V_{ab})$ whose determinant is proportional to $p\, D_V$. Since $A(t)$ is nonconstant, $p = A'/2 \not\equiv 0$ on $\mathcal{P}_0$; dividing on the nonempty Zariski-open locus $\{p\, D_V \neq 0\}$ (in the function field $\mathbb{C}(\mathcal{P}_0)$) solves uniquely for $W$ as a quadratic polynomial in $p$ over $\mathbb{C}(\mathcal{X}_0)$. Define the leading $p^2$-coefficient vector of the shape acceleration $Q''$:
$$h := [p^2] Q'' = 2 [p^2] W. \tag{6.8}$$
*(Under the alternative convention $w := [p^2] W = \frac{1}{2} h$, equations (6.9)–(6.10) below read equivalently $2 F_w = -F_{dd}$, $2 F_{dw} = -\frac{1}{3} F_{ddd}$, and $c_4 = F_{dddd} + 12 F_{ddw} + 12 F_{ww}$.)* Because $Q'' = f(Q) + 2 W_0 + p^2 h$, matching the leading $p^2$-coefficient of $U^{(2)} = F_{Q',Q'} + F_{Q''} = 0$ and the leading $p^3$-coefficient of $U^{(3)} = F_{Q',Q',Q'} + 3 F_{Q',Q''} + F_{Q'''} = 0$ gives the highest-weight equations (with multilinear derivatives evaluated holding $d$ and $h$ fixed):
$$F_h = -F_{dd}, \qquad F_{dh} = -\frac{1}{3} F_{ddd}. \tag{6.9}$$
Substituting $W$ into (6.4) makes $\Delta^2$ affine in $p^2$ over $\mathbb{C}(\mathcal{X}_0)$. Substituting into $U^{(4)} = 0$ and squaring the linear-in-$\Delta$ term $\frac{p}{4m_a} D_V \Delta$ produces a degree-$8$ polynomial equation in $p$ over $\mathbb{C}(\mathcal{X}_0)$ with leading $p^8$-coefficient $c_4^2$, where the quartic coefficient $c_4 := [p^4] U^{(4)}$ satisfies
$$c_4 = F_{dddd} + 6 F_{ddh} + 3 F_{hh}. \tag{6.10}$$

#### Step 2: Nonvanishing of $D_V$ and $c_4$ at Poles of $R_a$

Normalize masses to $m_a = 1, m_b = m > 0$ (rescaling time and invariants). Because $R_a$ is a nonconstant meromorphic function on the compact normalization $\widehat{\mathcal{X}}_0$, it has at least one pole $P_\infty \in \widehat{\mathcal{X}}_0$. Put $\epsilon := 1/R_a \to 0$ at $P_\infty$, so $A = \epsilon^{-2}$, $B = -m^{-1}\epsilon^{-2} + O(1)$, and $R_b \sim s_b \epsilon^{-1}$ with $s_b^2 = -1/m$. Since $s_- + s_+ = 2(1 - 1/m)\epsilon^{-2} + O(1)$ and $r_-^{-1} + r_+^{-1} = U_0/(2m) + O(\epsilon)$, every pole of $R_a$ belongs to one of two ends (detailed calculations in Appendix A):

- **End $\infty_1$ ($m \neq 1$; one side finite, say $r_- \to r_{-,0} \in \mathbb{C}^*$, and $r_+ \sim s_p \epsilon^{-1}$ with $s_p^2 = 2(1 - 1/m)$).** With $D := \frac{1}{2} + \frac{m^2}{2 s_b} + \frac{2m}{s_p}$, direct differentiation of (6.7)–(6.10) yields $F_{dd} \sim 3 D \epsilon^5$, $h_x \sim \frac{10}{3}\epsilon^2$ (in affine coordinate $x = A$),
  $$D_V = -6 F_j F_{dd} \sim -\frac{36 m D}{r_{-,0}^3}\,\epsilon^5, \qquad c_4 \sim (105 - 150 + 25) D \epsilon^9 = -20 D \epsilon^9.$$
  For $0 < m < 1$, both $s_b$ and $s_p$ are purely imaginary so $\operatorname{Re} D = 1/2 \neq 0$; for $m > 1$, $s_p$ is real and $s_b$ is purely imaginary so $\operatorname{Im} D = \pm m^{5/2}/2 \neq 0$. Thus $D_V \not\equiv 0$ and $c_4 \not\equiv 0$.
- **End $\infty_2$ ($m = 1$; $s_b = j = \pm i$, both $r_\pm \in \mathbb{C}^*$ finite with $r_-^2 + r_+^2 = I_0$ and $r_- \neq r_+$).** Here $D = (1 - j)/2 \neq 0$ yields $c_4 \sim -10(1 - j)\epsilon^9 \neq 0$ and $D_V \sim -18(j - 1)(r_-^3 - r_+^3)/(r_-^3 r_+^3)\epsilon^5 \neq 0$, where the degenerate equal-length branch $r_-^3 = r_+^3$ is excluded by the equal-mass physical lower bound $I_0 U_0^2 \ge (2 + 4\sqrt{2})^2 = 36 + 16\sqrt{2} > 32$ (Appendix A).

*(Note on finite-$R_a$ ends.)* Because $R_a$ necessarily has a pole on $\widehat{\mathcal{X}}_0$, Step 2 requires no analysis of finite-$R_a$ ends ($\infty_3$). Independently, any **exceptional ramified** $\infty_3$ end ($R_b / R_a = t$ with $t^3 = m_b/m_a$ and $r_\pm \to \infty$) is inaccessible on $\mathcal{X}_0$ by Hölder's inequality: for real positive antipodal states, strict positivity of the side-pair potential forces
$$I_0 U_0^2 > 2(m_a R_a^2 + m_b R_b^2)\!\left(\frac{m_a^2}{2 R_a} + \frac{m_b^2}{2 R_b}\right)^2 \ge \frac{1}{2}\big(m_a^{5/3} + m_b^{5/3}\big)^3, \tag{6.11}$$
whereas at the exceptional ramified end ($t^3 = m_b/m_a$, including nonreal cube roots), $|I_0 U_0^2| = \frac{m_a^5}{2}|1 + t^5|^3 \le \frac{1}{2}(m_a^{5/3} + m_b^{5/3})^3$, contradiction. (Regular finite-$R_a$ ends need not be excluded by (6.11), and are unnecessary given the pole of $R_a$.)

Since $D_V \not\equiv 0$ and $c_4 \not\equiv 0$ on $\mathcal{X}_0$, $p$ is algebraic over $\mathbb{C}(\mathcal{X}_0)$, so the phase function field $\mathbb{C}(\mathcal{P}_0)$ is a finite algebraic extension of $\mathbb{C}(\mathcal{X}_0)$, giving
$$\operatorname{trdeg}_{\mathbb{C}} \mathbb{C}(\mathcal{P}_0) = 1. \tag{6.12}$$

#### Step 3: Little Picard Theorem and Continuation on the Maximal Zero-Free Disk

If all four lengths $(R_a, R_b, r_-, r_+)$ extended to entire zero-free functions on $\mathbb{C}$, then $h(t) := 2 m_a A(t) / I_0$ would be entire and omit both $0$ and $1$ (since $B = (I_0/2 - m_a A)/m_b \neq 0$), forcing constancy by Little Picard's theorem and contradicting nonconstancy of $A$. Hence there exists a finite maximal open disk $D(0, R_{\mathrm{sing}})$ on which all four lengths continue holomorphically without zeros, with at least one boundary point $t_* \in \partial D(0, R_{\mathrm{sing}})$ where combined holomorphic and zero-free continuation fails. Throughout $D(0, R_{\mathrm{sing}})$, the force coefficients $\alpha_a, \beta_a, \alpha_b, \beta_b$ are holomorphic functions of $t$; consequently, the Cartesian solution $(q_a(t), q_b(t))$ continues holomorphically throughout $D(0, R_{\mathrm{sing}})$ as the unique solution of the linear ODE system $\ddot q_a = \alpha_a(t) q_a + \beta_a(t) q_b$, $\ddot q_b = \alpha_b(t) q_a + \beta_b(t) q_b$.

#### Step 4: Normalization Lifting, Meromorphic Time Form, and Blow-Up Exclusion

Let $\widehat{C}$ be the smooth compact Riemann surface normalizing the irreducible algebraic curve $\mathcal{P}_0$ (from (6.12)). By the universal property of normalization of algebraic curves, the holomorphic trajectory $D(0, R_{\mathrm{sing}}) \to \mathcal{P}_0$ lifts canonically to a holomorphic map $\Gamma : D(0, R_{\mathrm{sing}}) \to \widehat{C}$, including across any isolated singular points of the affine image $\mathcal{P}_0$. On $\widehat{C}$, define the nonzero meromorphic $1$-form
$$\omega := \frac{dA}{2p}, \tag{6.13}$$
which satisfies $\Gamma^*\omega = dt$. Along the radial segment $t(\theta) = \theta t_*$ ($\theta \in [0, 1)$), the lifted path $\Gamma(\theta t_*)$ has finite $|\omega|$-length $R_{\mathrm{sing}}$. Because every pole of $\omega$ lies at infinite $|\omega|$-distance ($|\omega| \ge c |z|^{-1}|dz|$) while isolated zeros of $\omega$ yield complete finite-angle cone points, $\Gamma(\theta t_*)$ converges as $\theta \to 1^-$ to a unique point $q_* \in \widehat{C} \setminus \operatorname{Poles}(\omega)$. In a local holomorphic coordinate $z$ at $q_*$, $\omega = z^k h_0(z)\,dz$ ($k \ge 0, h_0(0) \neq 0$), so integration gives
$$t - t_* = z^{k+1}\widetilde h(z), \qquad \widetilde h(0) \neq 0, \tag{6.14}$$
and every meromorphic function on $\widehat{C}$ (lengths and velocity invariants alike) expands in a convergent **Laurent–Puiseux series** in $\tau := t - t_*$ near $t_*$.

If all four lengths stayed finite and nonzero at $q_*$, the Newtonian ODE would remain holomorphic at $q_*$ and Grönwall would bound all velocities, contradicting the singularity at $t_*$. Next, no length can diverge as $\tau \to 0$:
- *Simultaneous blow-up and vanishing is impossible:* By $2(m_a A + m_b B) = I_0$, $A \to \infty \iff B \to \infty$. If $R_a, R_b \to \infty$ while $r_- \to 0$, then $s_- + s_+ = 2(1 - m_a/m_b)A + O(1)$ keeps $r_+$ bounded away from $0$, leaving an uncancelled $2 m_a m_b / r_-$ pole in $U_0$; likewise if $R_a, R_b$ stay finite and $r_- \to \infty$, then $r_+ \to \infty$ and neither $R_a$ nor $R_b$ can vanish alone (and both cannot vanish since $I_0 \neq 0$).
- *Pure blow-up is impossible:* If no length vanishes, all four force coefficients $\alpha_a, \beta_a, \alpha_b, \beta_b$ are $O(1)$ as $\tau \to 0$, while at least one of $A, B, C$ has a pole of order $\gamma > 0$ in $\tau$. If $A \sim c_A \tau^{-\gamma}$ ($\gamma > 0$), then $B \sim -(m_a/m_b) c_A \tau^{-\gamma}$, $C = O(\tau^{-\gamma})$, and $A'' = 2 V_a + 2(\alpha_a A + \beta_a C)$ forces $V_a \sim \frac{1}{2}\gamma(\gamma+1) c_A \tau^{-\gamma-2}$, so $V_a' \sim -\frac{1}{2}\gamma(\gamma+1)(\gamma+2) c_A \tau^{-\gamma-3}$. Yet $V_a' = 2\alpha_a p + \beta_a(S - \Delta)$ has $p, S = O(\tau^{-\gamma-1})$ and $\Delta' = O(\tau^{-\gamma}) \implies \Delta = O(\tau^{1-\gamma}) + O(1)$ (no $\log\tau$ in a Laurent–Puiseux series), making the right-hand side $O(\tau^{-\gamma-1})$, contradiction. Similarly, if $A, B = O(1)$ and $C \sim c_C \tau^{-\gamma}$ ($\gamma > 0$), then $r_\pm \sim \tau^{-\gamma/2} \to \infty$, $\alpha_b, \beta_a = O(\tau^{3\gamma/2})$, $C'' = 2 V_{ab} + O(\tau^{-\gamma})$ forces $V_{ab}' \sim -\frac{1}{2}\gamma(\gamma+1)(\gamma+2) c_C \tau^{-\gamma-3}$, whereas $V_{ab}' = \alpha_b p + \beta_a p_{bb} + \frac{1}{2}\beta_b(S-\Delta) + \frac{1}{2}\alpha_a(S+\Delta) = O(\tau^{-\gamma-1}) + O(\tau^{-1})$, contradiction.

Hence at $q_*$, all four lengths stay finite and at least two distinct lengths vanish simultaneously to cancel poles in $U_0$. Since $2(m_a A + m_b B) = I_0 \neq 0$, $R_a$ and $R_b$ cannot both vanish. By $s_- + s_+ = 2(A + B)$, the only remaining finite-limit punctures are:
- **$P_4$** (up to $a \leftrightarrow b$, $r_- \leftrightarrow r_+$): $R_a \to 0, r_- \to 0$, with $B_* = I_0/(2 m_b)$ and $s_{+,*} = I_0 / m_b$, so the surviving signed lengths approach $R_b \to \pm\sqrt{I_0/(2 m_b)} \neq 0$ and $r_+ \to \pm\sqrt{I_0 / m_b} \neq 0$ (both sign choices are admitted; only their squares $B_*$ and $s_{+,*}$ enter the leading singular balances below);
- **$C_4$**: $r_- \to 0, r_+ \to 0$, forcing $A + B \to 0$, hence $m_a \neq m_b$ and $A_* = \frac{I_0}{2(m_a - m_b)}$, $B_* = -\frac{I_0}{2(m_a - m_b)}$.

#### Step 5: Laurent–Puiseux Contradictions at $P_4$ and $C_4$

Put $a := m_a > 0$, $b := m_b > 0$, let $A_*, B_*, C_*$ denote the finite limiting values of $A, B, C$ at the puncture $\tau = t - t_* = 0$, and let $\rho \in \mathbb{Q}_{>0}$ be the common leading positive exponent of the vanishing lengths. In both patterns, $A - A_*, B - B_*, C - C_* = O(\tau^{2\rho})$ implies $p, p_{bb}, S = O(\tau^{2\rho - 1})$, while $\alpha_\bullet, \beta_\bullet = O(\tau^{-3\rho})$ and $\Delta' = O(\tau^{-3\rho})$.

**Rigorous Velocity-Dominance Estimate (All $\rho \neq 1/3$).** Away from $\rho = 1/3$, integrating $\Delta' = O(\tau^{-3\rho})$ gives $\Delta = O(1) + O(\tau^{1-3\rho})$ (retaining the constant of integration). Substituting into the exact velocity ODEs $V_a' = 2\alpha_a p + \beta_a(S - \Delta)$, $V_b' = 2\beta_b p_{bb} + \alpha_b(S + \Delta)$, and $V_{ab}' = \alpha_b p + \beta_a p_{bb} + \frac{1}{2}\beta_b(S - \Delta) + \frac{1}{2}\alpha_a(S + \Delta)$ yields
$$V_\bullet' = O(\tau^{-\rho - 1}) + O(\tau^{-3\rho}) + O(\tau^{1 - 6\rho}),$$
and integrating once gives (for all three invariants $V_a, V_b, V_{ab}$)
$$V_\bullet = O(1) + O(\tau^{-\rho}) + O(\tau^{1 - 3\rho}) + O(\tau^{2 - 6\rho}). \tag{6.15}$$
- For **every $0 < \rho < 2/3$ ($\rho \neq 1/3$)**, all four exponents $0, -\rho, 1 - 3\rho, 2 - 6\rho$ are strictly larger than $-3\rho$, so **$V_\bullet = o(\tau^{-3\rho})$** is strictly subleading relative to the $\tau^{-3\rho}$ force terms!
- For **$\rho \ge 2/3$**, $2 - 6\rho \le -3\rho < 1 - 3\rho < -\rho < 0$, so the $\tau^{2-6\rho}$ term obtained by integrating the leading coefficient of $\Delta'$ strictly dominates all integration constants and $p, S$ contributions!

**Case $P_4$ ($R_a \sim c_a \tau^\rho$, $r_- \sim c_- \tau^\rho$, $c_a, c_- \in \mathbb{C}^*$).** Pole cancellation in $U_0$ forces $c_- = -(4b/a) c_a$. With $P := a^3 + a^2 b + 16 b^3 > 0$, substituting into $\Delta'$, $A''$, and $s_-''$ yields
$$\Delta' \sim \frac{I_0 a P}{256 c_a^3 b^4}\,\tau^{-3\rho}, \qquad [A'']_{\text{force}} \sim \Phi_A \tau^{-3\rho}, \quad \Phi_A := -\frac{I_0 a^3}{128 c_a^3 b^3}, \qquad [s_-'']_{\text{force}} \sim \Phi_- \tau^{-3\rho}, \quad \Phi_- := \frac{I_0 a}{8 c_a^3 b}. \tag{6.16}$$
For $\rho \ge 2/3$, the dominant velocity contributions are
$$[A'']_{\text{vel}} \sim \frac{N_A}{(1 - 3\rho)(2 - 6\rho)}\,\tau^{2 - 6\rho}, \quad N_A := \frac{I_0 a^4 P}{8192 c_a^6 b^6} \neq 0, \qquad [s_-'']_{\text{vel}} \sim \frac{N_-}{(1 - 3\rho)(2 - 6\rho)}\,\tau^{2 - 6\rho}, \quad N_- := \frac{I_0 a^2 P}{512 c_a^6 b^4} \neq 0. \tag{6.17}$$
Comparing $2\rho - 2$ (left-hand side), $-3\rho$ (force), and (6.15)/(6.17) (velocity) exhausts every $\rho > 0$:
- *$0 < \rho < 2/5$, $\rho \neq 1/3$:* $2\rho - 2 < -3\rho$ and $V_\bullet = o(\tau^{-3\rho}) = o(\tau^{2\rho-2})$, so $A'' \sim 2\rho(2\rho - 1) c_a^2 \tau^{2\rho - 2} = 0$, impossible.
- *$\rho = 1/3$:* $[\tau^{-1}]\Delta' = I_0 a P / (256 c_a^3 b^4) \neq 0$, impossible for the derivative of a Laurent–Puiseux series.
- *$\rho = 2/5$:* $2\rho - 2 = -3\rho = -6/5$ while $V_\bullet = o(\tau^{-6/5})$; the left-hand side ratio $s_-'' / A'' = c_-^2 / c_a^2 = +16 b^2 / a^2$ contradicts the force ratio $\Phi_- / \Phi_A = -16 b^2 / a^2$.
- *$2/5 < \rho < 2/3$:* $-3\rho < 2\rho - 2$ and $V_\bullet = o(\tau^{-3\rho})$, leaving $\Phi_A \neq 0$ uncancelled.
- *$\rho = 2/3$:* $-3\rho = 2 - 6\rho = -2 < 2\rho - 2 = -2/3$, and $\Phi_A + \frac{1}{2} N_A = 0$, $\Phi_- + \frac{1}{2} N_- = 0$ require opposite values of $c_a^3$ (ratio $-1$), contradiction.
- *$\rho > 2/3$:* $2 - 6\rho < -3\rho < 2\rho - 2$, leaving $N_A \neq 0$ uncancelled.

**Case $C_4$ ($r_- \sim c \tau^\rho$, $r_+ \sim -c \tau^\rho$, $c \in \mathbb{C}^*$, $a \neq b$).** Pole cancellation in $U_0$ forces $c_+ = -c_- = -c$, giving
$$\Delta' \sim \frac{I_0 (a + b)}{c^3 (a - b)}\,\tau^{-3\rho}, \qquad [s_-'']_{\text{force}} \sim -\frac{2 I_0}{c^3}\,\tau^{-3\rho}, \qquad [s_+'']_{\text{force}} \sim +\frac{2 I_0}{c^3}\,\tau^{-3\rho}, \tag{6.18}$$
and for $\rho \ge 2/3$, identical dominant velocity numerators $N_- = N_+ = \frac{4 I_0(a + b)}{c^6} \neq 0$.
- *$0 < \rho < 2/5$, $\rho \neq 1/3$:* $s_\pm'' \sim 2\rho(2\rho - 1) c^2 \tau^{2\rho - 2} \neq 0$ dominates alone ($V_\bullet = o(\tau^{-3\rho})$).
- *$\rho = 1/3$:* $[\tau^{-1}]\Delta' = I_0(a+b)/(c^3(a-b)) \neq 0$, impossible for a Laurent–Puiseux derivative.
- *$\rho = 2/5$:* $V_\bullet = o(\tau^{-6/5})$, while both $s_-''$ and $s_+''$ share the leading coefficient $2\rho(2\rho - 1) c^2 = -\frac{4}{25} c^2$ whereas their leading forces $\mp 2 I_0 / c^3$ have opposite signs; summing gives $-\frac{8}{25} c^2 = 0$, contradiction.
- *$2/5 < \rho < 2/3$:* force terms $\mp 2 I_0 / c^3 \neq 0$ dominate alone ($V_\bullet = o(\tau^{-3\rho})$).
- *$\rho = 2/3$:* summing the $\tau^{-2}$ balances of $s_-''$ and $s_+''$ cancels the opposite forces and leaves $\frac{4 I_0 (a + b)}{c^6} = 0$, contradiction.
- *$\rho > 2/3$:* $N_\pm \neq 0$ dominates alone.

Every case yields a contradiction. Therefore $A(t)$ is constant, and the motion is a planar relative equilibrium. $\square$

---

## 7. Finite-Jet Lower Bounds

A natural algebraic approach to Saari's conjecture asks whether vanishing of finitely many derivatives $I^{(1)}(0) = \dots = I^{(k)}(0) = 0$ at a single collision-free instant forces a relative equilibrium (compare [5, 6] for $N = 3$). We establish a rigorous lower bound showing that no universal cutoff $k \le 15$ can succeed in $\mathbb{R}^3$.

**Theorem 7.1 (Rigorous Order-15 Spatial Constant-Inertia Jet Witnesses).** *For both equal masses $m = (1, 1, 1, 1)$ and unequal pairwise masses $m = (1, 1, 2, 2)$, there exist non-coplanar spatial four-body Newtonian solutions in $\mathbb{R}^3$—collision-free on an open neighborhood of $t = 0$—with nonzero angular momentum ($\mathbf{L} \neq 0$) satisfying*
$$I^{(1)}(0) = I^{(2)}(0) = \dots = I^{(15)}(0) = 0 \qquad \text{and} \qquad I^{(16)}(0) \neq 0. \tag{7.1}$$
*Consequently, for both mass tuples, no implication of the form*
$$I^{(1)}(0) = \dots = I^{(k)}(0) = 0 \implies \text{relative equilibrium}$$
*holds universally for $k \le 15$.*

*(Scope note: Theorem 7.1 says nothing about sufficiency at order $16$, does not restrict proofs using global invariants or inequalities, and certifies collision-freeness only on a neighborhood of $t = 0$ rather than global real-time continuation of the resulting non-constant-inertia trajectory.)*

### 7.1 Seven-Dimensional Reversible Family and Contraction Proof

For $m = (1, 1, \mu, \mu)$ ($\mu \in \{1, 2\}$), write positions using pair-center separation $R$ and half-separations $A, B$:
$$q_1 = \frac{\mu}{1+\mu} R + A, \quad q_2 = \frac{\mu}{1+\mu} R - A, \quad q_3 = -\frac{1}{1+\mu} R + B, \quad q_4 = -\frac{1}{1+\mu} R - B.$$
At $t = 0$, parametrize initial data by the seven-dimensional parameter vector $\xi = (a, b, c, d, e, f, g) \in \mathbb{R}^7$:
$$R(0) = (1, 0, 0),\quad A(0) = (0, a, 0),\quad B(0) = (0, b, c),$$
$$R'(0) = (0, e, f),\quad A'(0) = (d, 0, 0),\quad B'(0) = (g, 0, 0). \tag{7.2}$$
Under our signed-volume convention $6\operatorname{Vol}(0) := \det[q_2 - q_1, q_3 - q_1, q_4 - q_1]$, direct evaluation of (7.2) gives
$$6\operatorname{Vol}(0) = \det\begin{pmatrix} 0 & -1 & -1 \\ -2a & b - a & -b - a \\ 0 & c & -c \end{pmatrix} = +4ac \implies \operatorname{Vol}(0) = +\frac{2}{3} ac, \tag{7.3}$$
whereas the mass-normalized Jacobi matrix $X_0 := X(0) \in \mathbb{R}^{3\times 3}$ satisfies $\det X_0 = \sqrt{(\prod m_i) / M}\cdot 6\operatorname{Vol}(0)$ with $(\det X_0)^2 = \det J_0$.

Composing the permutation $(12)(34)$ with the $\pi$-rotation $\operatorname{diag}(1, -1, -1) \in SO(3)$ and time reversal $t \mapsto -t$ leaves (7.2) invariant, making $I(t)$ and $U(t)$ even in $t$ (all odd derivatives vanish structurally). Define $F : \mathbb{R}^7 \to \mathbb{R}^7$ by
$$F(\xi) := \Big(2T(0) - U(0),\; [t^2]U,\; [t^4]U,\; [t^6]U,\; [t^8]U,\; [t^{10}]U,\; [t^{12}]U\Big). \tag{7.4}$$
By Lagrange–Jacobi $I'' = 2U + 4E$, a zero $F(\xi^*) = 0$ implies $I^{(1)}(0) = \dots = I^{(15)}(0) = 0$, while $[t^{14}]U(\xi^*) \neq 0$ implies $I^{(16)}(0) = 2\cdot 14!\,[t^{14}]U(\xi^*) \neq 0$.

For an exact rational box $B(\xi_0, r) := \xi_0 + [-r, r]^7$ ($r = 10^{-12}$) and midpoint preconditioner $C \approx DF(\xi_0)^{-1}$, set $\mathcal{T}(\xi) := \xi - C F(\xi)$. Whenever
$$\|C F(\xi_0)\|_\infty + r\,\|I_7 - C\, DF(B(\xi_0, r))\|_\infty < r, \tag{7.5}$$
$\|I_7 - C\, DF(B)\|_\infty < 1$ implies both nonsingularity of $C$ and that $\mathcal{T}$ is a strict contraction mapping $B(\xi_0, r)$ into itself; Banach's contraction theorem therefore guarantees a unique genuine zero $\xi^* \in B(\xi_0, r)$ of $F$.

### 7.2 Certified Enclosures for Four Rational Boxes

Using exact-integer outward-rounded fixed-point interval arithmetic at scale $10^{85}$ (zero floating-point operations) across two independent recurrences—reduced 9D pair-vector equations (Implementation A) and unreduced 12D Cartesian equations with direct $I^{[0..16]}$ and $\det J_0$ verification (Implementation B)—we certify four rational boxes $W_1, W_2, W_3, W_4$ (exact centers in Appendix B; canonical timing-free payload `k15_interval_w5_payload.json`). All printed enclosures below are **strictly outward-rounded** and verified by exact rational arithmetic (`Fraction`):

| Certified Quantity ($r = 10^{-12}$) | $W_1$: $(1,1,1,1)$ | $W_2$: $(1,1,2,2)$ | $W_3$: $(1,1,1,1)$ | $W_4$: $(1,1,2,2)$ |
|---|---:|---:|---:|---:|
| $\|C F(\xi_0)\|_\infty$ upper bound | $9.4527 \times 10^{-17}$ | $9.9145 \times 10^{-17}$ | $3.9655 \times 10^{-25}$ | $3.9474 \times 10^{-25}$ |
| $\|I_7 - C DF(B)\|_\infty$ upper bound | $2.6838 \times 10^{-5}$ | $1.1015 \times 10^{-5}$ | $5.9875 \times 10^{-5}$ | $7.2833 \times 10^{-5}$ |
| Krawczyk ratio ($< 1$) | $1.2137 \times 10^{-4}$ | $1.1016 \times 10^{-4}$ | $5.9875 \times 10^{-5}$ | $7.2833 \times 10^{-5}$ |
| $\operatorname{Vol}(0) = +\frac{2}{3}ac$ | $[+0.3970440252869, +0.3970440252891]$ | $[-0.0166311296419, -0.0166311296412]$ | $[+0.0522881431346, +0.0522881431355]$ | $[+0.0473533231277, +0.0473533231286]$ |
| $6\operatorname{Vol}(0)$ (raw edge det) | $[+2.382264151721, +2.382264151735]$ | $[-0.099786777851, -0.099786777847]$ | $[+0.313728858807, +0.313728858813]$ | $[+0.284119938766, +0.284119938772]$ |
| $\det X_0$ (Jacobi det) | $[+1.191132075860, +1.191132075868]$ | $[-0.081475562938, -0.081475562934]$ | $[+0.156864429403, +0.156864429407]$ | $[+0.231982958576, +0.231982958581]$ |
| $[t^{14}]U$ | $[7.6343816, 7.6344014]\times 10^{-6}$ | $[2.4655255, 2.4655339]$ | $[2.0859766, 2.0859959]\times 10^{4}$ | $[4.3276825, 4.3277087]\times 10^{4}$ |
| $I^{(16)}(0)$ | $[1.3311046, 1.3311082]\times 10^{6}$ | $[4.2988061, 4.2988205]\times 10^{11}$ | $[3.6370375, 3.6370712]\times 10^{15}$ | $[7.5455993, 7.5456450]\times 10^{15}$ |
| $\|\mathbf{L}\|$ | $[4.71210620191, 4.71210620194]$ | $[5.33887287089, 5.33887287092]$ | $[2.12240936625, 2.12240936627]$ | $[3.68640887877, 3.68640887881]$ |
| $\min_{i<j} s_{ij}(0)$ lower bound | $1.2584221767$ | $0.4210386742$ | $0.2104085097$ | $0.3409460374$ |

In all four boxes, the contraction ratio is $< 1.22 \times 10^{-4} \ll 1$, $\min s_{ij}(0) > 0$, $0 \notin \operatorname{Vol}(0)$, $0 \notin \|\mathbf{L}\|$, and $0 \notin [t^{14}]U$, completing the proof of Theorem 7.1. A separate $90$-digit zero-float interval implementation provides compatible independent certification of all four boxes (e.g., for $W_1$, $\|I_7 - C DF(B)\|_\infty$ is $2.6837 \times 10^{-5}$ in the $85$-digit implementation and $2.6786 \times 10^{-5}$ in the $90$-digit implementation; this slight difference reflects distinct interval-evaluation and preconditioning implementations rather than arithmetic precision alone). $\square$

---

## 8. Limitations and Remaining Open Cases

The full spatial four-body Saari conjecture for arbitrary strictly positive masses—for general $\mathbf{L} \in \mathbb{R}^3$ as well as for $\mathbf{L} = 0$—remains open. Five specific barriers delineate the gap between Theorems 3.1–7.1 and a complete resolution:

1. **Higher-Dimensional Complex Orbit Closure.** In Theorem 6.1, antipodal symmetry forces $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(\mathcal{P}_0) = 1$, enabling compact normalization and the meromorphic time differential $\omega = dA/(2p)$ to guarantee convergent Laurent–Puiseux expansions at finite complex singularities. Without symmetry reduction, Borel's theorem still excludes globally zero-free entire reciprocal distances, but higher-dimensional orbit closures lack an automatic Puiseux theorem.
2. **Non-Reversible Zero-Angular-Momentum Crossings.** Theorem 4.1 guarantees infinitely many coplanar crossings at $\mathbf{L} = 0$, and Theorem 3.1 rules out every crossing that is pointwise time-reversible. Ruling out generic non-reversible coplanar crossings (and permutation time-reversibility $\pi \neq \mathrm{id}$) remains open.
3. **General Non-Antipodal Tumbling Coplanar Orbits ($\mathbf{L} \neq 0$).** Lemma 6.2 eliminates tumbling coplanarity at $\mathbf{L} = 0$, and Theorem 6.1 eliminates all antipodal parallelograms for arbitrary $\mathbf{L}$. For general unequal masses with $\mathbf{L} \neq 0$, any genuinely permanently coplanar solution trivially satisfies $D(t) := \det[q_1 - q_4, q_2 - q_4, q_3 - q_4] \equiv 0$; however, testing **candidate initial jets** satisfying the zeroth-, first-, and second-order coplanarity compatibility conditions (6.2) at $t = 0$ yields $D(0) = D'(0) = D''(0) = 0$ identically together with a generically nonvanishing third-order jet obstruction $D^{(3)}(0) = 2\Omega_n\sum \Delta_i a_{i,x} + 3\alpha_y\sum \Delta_i v_{i,y}$. Imposing $D^{(3)}(0) = 0$ introduces the fourth derivative as the next necessary compatibility condition: explicit candidate jets show that this fourth-order condition can fail independently, while specific one-parameter choices can also annihilate $D^{(4)}(0)$ and defer obstruction to $D^{(5)}(0)$ (see the companion research supplement, Section S.5.1). An exhaustive global algebraic exclusion across all non-antipodal mass tuples remains open (compare Wintner's problem [22, 32, 44]).
4. **The Disjoint Double-Null Complex Singularity ($M_2$).** As documented in the companion research supplement (*Complex-Null Resonance Obstructions, Generic Prolongation Ranks, and Exploratory Diagnostics for the Spatial Four-Body Problem*), whereas $P_3, P_4, C_4$, and generic $K_{1,3}$ (plus Zariski-generic exceptional $K_{1,3}$ at $\mathbf{L} = 0$) are obstructed within the finite-limit $\rho = 2/5$ class, the disjoint double-null $\rho = 1/2$ branch $M_2$ remains analytically unobstructed.
5. **General Planar Four-Body Problem.** Mitra and Cao [47] establish the equal-mass planar result in their arXiv preprint and present a proposed extension to arbitrary positive masses in the accompanying repository. The unequal-mass extension includes arguments and computational exclusions outside its Lean formalization and has not completed peer review. We have not independently verified that general extension. The complex-span-at-most-two theorem [48] provides a separate rigorous partial result. The present spatial arguments are independent of these planar developments.

---

## Appendix A. Explicit Antipodal Elimination and Asymptotic Calculations

We record the explicit asymptotic details supporting Step 2 of Theorem 6.1 (with normalized masses $m_a = 1, m_b = m > 0$, $x = A$, $y = s_- = r_-^2$, and $h = [p^2] Q''$).

**End $\infty_1$ ($m \neq 1$, $\epsilon = 1/R_a \to 0$, $r_- \to r_{-,0} \in \mathbb{C}^*$).** Here $x = \epsilon^{-2}$, $B = (I_0/2 - x)/m = -m^{-1}\epsilon^{-2} + O(1)$, $R_b \sim s_b \epsilon^{-1}$ ($s_b^2 = -1/m$), and $r_+ \sim s_p \epsilon^{-1}$ ($s_p^2 = 2(1 - 1/m)$), so the leading potential is
$$F(x, y) = D x^{-1/2} + 2m y^{-1/2} + O(x^{-3/2}), \qquad D = \frac{1}{2} + \frac{m^2}{2 s_b} + \frac{2m}{s_p}.$$
Since $F_x \sim -\frac{1}{2} D \epsilon^3$, $F_y \sim -m r_{-,0}^{-3}$, $F_{xx} \sim \frac{3}{4} D \epsilon^5$, and $d = (2, d_y)$ in $(x, y)$ coordinates has $d_y = -2 F_x / F_y \sim -(D r_{-,0}^3 / m)\epsilon^3$, we obtain $F_{dd} \sim 4 F_{xx} = 3 D \epsilon^5$ and $F_j = -2 F_y \sim 2m r_{-,0}^{-3}$, whence (6.7) gives immediately
$$D_V = -6 F_j F_{dd} \sim -\frac{36 m D}{r_{-,0}^3}\,\epsilon^5.$$
Solving the highest-weight linear system (6.9), $F_x h_x + F_y h_y = -F_{dd}$ and $F_{dx} h_x + F_{dy} h_y = -\frac{1}{3} F_{ddd}$, yields $h_x \sim \frac{10}{3}\epsilon^2$ and $h_y = O(\epsilon^5)$. Evaluating the three summands of (6.10) at leading order gives
$$F_{dddd} \sim 16 F_{xxxx} = 105 D \epsilon^9, \qquad 6 F_{ddh} \sim 6 \cdot 4 F_{xxx} h_x = 24\!\left(-\frac{15}{8} D \epsilon^7\right)\!\left(\frac{10}{3}\epsilon^2\right) = -150 D \epsilon^9,$$
$$3 F_{hh} \sim 3 F_{xx} h_x^2 = 3\!\left(\frac{3}{4} D \epsilon^5\right)\!\left(\frac{100}{9}\epsilon^4\right) = +25 D \epsilon^9,$$
whose sum is $c_4 \sim (105 - 150 + 25) D \epsilon^9 = -20 D \epsilon^9$.

**End $\infty_2$ ($m = 1$, $s_b = j = \pm i$, $r_\pm$ finite).** Here $D = (1 - j)/2 \neq 0$, giving $c_4 \sim -10(1 - j)\epsilon^9$ and $D_V \sim -18(j - 1)(r_-^3 - r_+^3)/(r_-^3 r_+^3)\epsilon^5$. To verify $r_-^3 \neq r_+^3$ on the real-invariant curve $\mathcal{X}_0$, note that for real equal-mass antipodal configurations, $R_a^2 + R_b^2 = I_0/2$ gives $\frac{1}{2 R_a} + \frac{1}{2 R_b} \ge \frac{2}{\sqrt{I_0}}$ and $r_-^2 + r_+^2 = I_0$ gives $2(r_-^{-1} + r_+^{-1}) \ge \frac{4\sqrt{2}}{\sqrt{I_0}}$, hence
$$I_0 U_0^2 \ge (2 + 4\sqrt{2})^2 = 36 + 16\sqrt{2} \approx 58.627.$$
By contrast, $r_-^3 = r_+^3$ with $r_-^2 + r_+^2 = I_0$ and $2(r_-^{-1} + r_+^{-1}) = U_0$ allows only $r_- = r_+$ ($I_0 U_0^2 = 32$) or $r_+ = \omega^{\pm 1} r_-$ ($I_0 U_0^2 = -4$), both contradicting $I_0 U_0^2 \ge 36 + 16\sqrt{2}$.

**Supplemental Record: Exceptional Ramified $\infty_3$ End.** Although excluded from $\mathcal{X}_0$ by (6.11) and not needed for Theorem 6.1, we record the local expansion along the ramified curve $R_{a,0} = \ell, R_{b,0} = t\ell$ ($t^3 = m$), $r_- \sim \epsilon^{-1}, r_+ \sim j\epsilon^{-1}$ ($j = \pm i$), $R_a = \ell - t^4 b_1 \sqrt{\epsilon} + O(\epsilon)$, $R_b = t\ell + b_1 \sqrt{\epsilon} + O(\epsilon)$. The restricted second derivative of the diagonal potential at $A = \ell^2$ is $H_0 = 3(1 + t^{-5})/(8\ell^5)$, and the leading balance $\frac{1}{2} H_0 (2\ell t^4 b_1)^2 + 2m(1 - j) = 0$ yields the dimensionally consistent formulas
$$b_1^2 = \frac{8(j - 1)\ell^3}{3(t^5 + 1)}, \qquad D_V \sim \frac{180(t^5 + 1)}{\ell^5 t^2 (j + 1)}\,\epsilon^3, \qquad c_4 \sim -\frac{405(j + 1)(t^5 + 1)^2}{16 \ell^{10} t^{13}}\,\epsilon^{-1}.$$

---

## Appendix B. Interval Certification and Witness Data

### B.1 Exact Rational Witness Box Centers

Each certified box $B(\xi_0, 10^{-12}) \subset \mathbb{R}^7$ in Theorem 7.1 is centered at the following exact decimal rational coordinates $\xi_0 = (a, b, c, d, e, f, g)$:

| Coordinate | $W_1$: $(1,1,1,1)$ | $W_2$: $(1,1,2,2)$ | $W_3$: $(1,1,1,1)$ | $W_4$: $(1,1,2,2)$ |
|---|---:|---:|---:|---:|
| $a$ | `0.5608970887602794` | `0.3244374648049707` | `0.229351536824598799403270` | `0.357731902493848336114399` |
| $b$ | `1.5209988126329749` | `0.7433149342806159` | `-0.073824310949828788938081` | `0.214036998087289024636954` |
| $c$ | `1.0618098219200279` | `-0.0768921507795928` | `0.341973791797668575310752` | `0.198556472590388384066110` |
| $d$ | `0.6952056712566894` | `-0.8284070004037290` | `-1.285236173835555301426017` | `0.820696717293676213186542` |
| $e$ | `-0.3186064466123584` | `1.2082829259775365` | `-0.485365596171422733352213` | `-1.299763540308193687749790` |
| $f$ | `-0.0950597031359743` | `1.6611167835181985` | `1.575206396704728582521332` | `1.363593716825408645042054` |
| $g$ | `1.0039752841540947` | `-0.9526253890816502` | `-0.799998693814984491748531` | `1.539183200876098429292468` |

### B.2 Recurrence and Timing-Free Payload Separation

For Taylor series $s(t) = \sum s_n t^n$ ($s_0 > 0$), the inverse-power recurrence for $h(t) = s(t)^{-j/2} = \sum h_n t^n$ ($j \in \{1, 3\}$) is
$$h_0 = s_0^{-j/2}, \qquad h_n = -\frac{1}{2 n s_0}\sum_{\ell=1}^n \big(2n + (j - 2)\ell\big)\, s_\ell\, h_{n-\ell},$$
paired with $q_{i,n+2} = \frac{1}{(n+1)(n+2)}\sum_{j \neq i} m_j \sum_{\ell=0}^n (q_{j,\ell} - q_{i,\ell})[r_{ij}^{-3}]_{n-\ell}$ and exact first-variation propagation over the $7$ coordinates. All operations in the certifier use arbitrary-precision Python integers (`int`, `math.isqrt`, `fractions.Fraction`) with explicit outward rounding at fixed-point scale $10^{85}$.

To ensure reproducible, execution-independent verification digests, **canonical mathematical payloads** (LF-normalized, containing zero timestamps or runtime fields) are stored separately from execution receipts:
- **85-digit interval certificate payload:** `k15_interval_w5_payload.json` (`8,304` bytes, SHA-256 `e685e425f8cabeabfb478da5a19cd4a219659c7b73eb595c85d2d9604556e85b`), with runtime metadata isolated in `k15_interval_w5_exec_receipt.json`.
- **90-digit independent verification payload:** `cleanroom_w5_payload.json` (`7,712` bytes, SHA-256 `f829639bcbedb53d457e93128d4549f0bcb6b57cce6c4d29d9390d63230c07ae`), independently certifying all four boxes at scale $10^{90}$ with strictly outward-rounded distinct endpoints and compatible enclosures, alongside exact rational verification of the Montgomery, antipodal, complex-null, and exceptional-star calculations (`cleanroom_w5_exec_receipt.json` isolates execution timings).

---

## Appendix C. Lean `4.37.1` Declaration Scope and Reproducibility Commands

### C.1 Standalone Corpus Inventory and Rational-Calculus Scope Caveats

Selected algebraic, matrix, and local-jet identities underlying Theorems 3.1, 4.1, 5.1, 6.1 and Propositions 2.1–2.2 and 4.2–4.6 have been formally checked in **pure Lean `4.37.1` core** (`commit 6be762c4573d467cf3159beda61a8e74cc269a36`, zero Mathlib imports, zero `sorry`, zero custom `axiom` declarations; every checked declaration depends solely on `[propext, Classical.choice, Quot.sound]`). Across four standalone files (`Spatial4BodySaari.lean`, `Spatial4BodySaari_W2.lean`, `Spatial4BodySaari_W3.lean`, `Spatial4BodySaari_W4.lean`), the corpus comprises **63 unique checked declarations** (`12 + 17 + 19 + 15`, consisting of **62 theorems and 1 typeclass instance**; `65` total scope-map references due to $2$ cross-referenced rigid-rotation lemmas; `322,592` bytes, `6,273` lines; deterministic verification payload `lean_audit_w5_payload.json`, `15,939` bytes, SHA-256 `b7349480a8d089816cce8669580a1b100abef636950a6c051a54fc317edd7840`, and machine-readable scope map `lean_formal_scope_map_w5.json`, `23,121` bytes, SHA-256 `d37ba5653b135620bfb6445691d7918bf03bffb140e7902ee8b211923b7e56c4`).

Because the four standalone modules share no cross-file imports, each declares its own parametric ordered-field differentiation interface `RealCalculus R` comprising one predicate data field `HasDerivAt` together with its logical laws: the first module declares $7$ logical laws (including `hasDerivAt_congr_open`), the second declares $9$ logical laws (adding `hasDerivAt_inv` and `hasDerivAt_pos_sqrt`), and the third and fourth share an identical $6$-law signature (in each case in addition to the `HasDerivAt` data field). Inside the fourth module, `Spatial4BodySaariW4.instRealCalculusRat` constructs a concrete instance over `Rat` ($\mathbb{Q}$) using a genuine $\epsilon$-$\delta$ Newton–Leibniz derivative `HasDerivAtQ`, proving nontriviality ($d/dx(x) = 1$, $d/dx(x^2) = 2x$) and zero-parameter instantiation of the velocity-gradient and trace identities on `Rat`. Four explicit scope distinctions apply:
1. The rational instance establishes joint consistency and nontriviality of the `HasDerivAt` field and $6$ logical laws in `Spatial4BodySaariW4.RealCalculus` (and the identically signatured third-module interface) relative to the Lean `4.37.1` kernel.
2. The first two standalone modules declare extended interfaces (`congr_open`, `inv`, `pos_sqrt`) in separate namespaces without in-file `Rat` instances.
3. A rational $\epsilon$-$\delta$ derivative model supplies no Dedekind completeness, general intermediate/mean-value theorem, or analytic ODE existence/continuation.
4. Satisfiability of the `RealCalculus` typeclass alone does not establish simultaneous satisfiability of every additional hypothesis in every conditional theorem.

### C.2 Narrowed Theorem-by-Theorem Formal Scope Map

No global dynamical theorem in this article is formalized end-to-end in Lean. The table below (synchronized with `lean_formal_scope_map_w5.json`) separates what is machine-checked in Lean `4.37.1` from what is proved analytically or via Python scripts:

| Article Result | Machine-Checked Algebraic / Local Lemmas in Lean `4.37.1` | Analytic / Symbolic Steps Outside Lean |
|---|---|---|
| **Props. 2.1–2.2** (Preliminaries & rigid-motion lemmas) | 15 declarations (2 rigid-rotation lemmas shared with Theorem 6.1): Lagrange–Jacobi, virial, constant-$I \implies U'=U''=0$, Dziobek–Wintner axial virial, rigid-rotation dichotomy | Global real ODE continuation, Dedekind-complete $\mathbb{R}$ instantiation, full Albouy–Chenciner rigid-motion assembly |
| **Appendix C.1** (`Rat` calculus witness) | 3 declarations (`1` instance + `2` theorems): `instRealCalculusRat`, nontriviality witness ($x'=1, (x^2)'=2x$), zero-parameter `Rat` instantiation | Extended `inv`/`pos_sqrt` module interfaces, Dedekind completeness / Mathlib `Real` |
| **Theorem 3.1** (General-$N,d$ imaginary-time rigidity) | 6 core declarations (`general_Nd_signed_gram_congruence`, `general_Nd_signed_gram_quad_identity`, `general_Nd_signed_gram_contradiction` for arbitrary `n,p,q : Nat`, Laplacian coercivity, matrix Wronskian derivative zero, norm-square comparison); plus 2 optional 4-body Cayley–Menger lemmas supporting Corollary 3.2 only | Global holomorphic continuation $Y_{\max} = +\infty$, positive square-root branch tracking, $\cosh(\kappa y)$ integration, $H'(y) = (\Phi_1^T \Phi_1)^{-1} \succ 0$ integration |
| **Theorem 4.1** (Determinant curvature & coplanarity) | 7 declarations: `velGrad_sym_iff_L_zero`, left-gradient counterexample ($X = \operatorname{diag}(2,1,1)$), trace decomposition, Riccati & $g''/g$ identity, force-matrix trace | Jacobi's formula $(\log\det X)' = \operatorname{tr}(A)$ over $\mathbb{R}$, Hölder trace bound & uniform Montgomery comparison (verified in SymPy), Sturm integration |
| **Props. 4.2–4.6** (Geometric corollaries) | 10 declarations: regular-tetrahedron sum-of-squares identity ($U'' = 0$ together with $\frac{3}{4 r_0^5}\sum m_i m_j (s_{ij}')^2 = 0 \implies s_{ij}' = 0$, not $U'' \ge 0$ alone), $\mathbf{L}=0$ inertia non-stationarity, vertical-velocity coplanarity law | Fourth-order regular-tetrahedron step, $\mathbf{L}\neq 0$ inertia non-stationarity, volume-spin unbounded integration, principal-axis continuation, regular-stratum geodesic reduction |
| **Theorem 5.1** ($V_4$-disphenoid rigidity) | 3 declarations: symmetry & Sturm differential inequality, Subcase 1 distinct axes $\implies$ reversible, Subcase 2 exact $\mathbb{Q}(\sqrt{2})$ 4-jet obstruction | Continuous Sturm crossing $z(t_0) = 0$, ODE uniqueness lift to Theorem 3.1, real $C^4$ differentiation of $s^{-1/2}$ |
| **Theorem 6.1 & Lemma 6.2** (Spatial antipodal rigidity) | 13 declarations: Lemma 6.2 identities, antipodal reduction, algebraic $\nabla F\cdot T_\Delta = 0$ and $\partial_\Delta U^{(4)} = \frac{p}{4m_a} D_V$ relations, 3D $\|\mathbf{L}\|^2$ identity, Hölder SOS exclusion of exceptional ramified $\infty_3$, selected $P_4/C_4$ leading coefficient identities | Link from arbitrary Newtonian trajectories to jet relations, signed-length curve & $\operatorname{trdeg}=1$, $\infty_1/\infty_2$ asymptotics (SymPy), Little Picard exclusion of a nonconstant entire holomorphic function omitting two distinct finite values, normalization lifting & $\omega$ completeness, full six-regime Puiseux velocity-dominance proof |
| **Theorem 7.1** (Order-15 finite-jet lower bound) | Not in Lean; certified by two independent zero-float exact-integer interval Banach/Krawczyk implementations ($85$-digit and $90$-digit) | Pure stdlib `int`/`isqrt`/`Fraction` outward-rounded interval contraction proof |

*(Six additional Lean declarations in `Spatial4BodySaari_W3.lean` support the companion research supplement: four declarations check the $C_4$ characteristic polynomial, the positive real polynomial factor $(m_0^5+m_2^5)(m_1^5+m_3^5)$, and the factorization and positivity of $G(a,b)$ for Section S.3, while two declarations check the generic $K_{1,3}$ characteristic polynomial and Jordan-chain nilpotency for Sections S.2.2 and S.4.1; the exceptional-$K_{1,3}$ elimination in Section S.4.2 and modular rank checks in Section S.5 remain external to Lean.)*

### C.3 Reproducibility Commands (Windows PowerShell and POSIX `sh`/`bash`)

A single master replay driver executes all Lean `4.37.1` kernel verification, zero-float interval certifiers ($85$-digit and $90$-digit), exact rational/symbolic verifiers, and finite-field rank checks deterministically in single-thread mode under Python `3.12.10` (`SymPy 1.14.0`, `mpmath 1.3.0`) and Lean `4.37.1`, writing a timing-free immutable manifest (`m2_w5_immutable_manifest.json`, SHA-256 `585a9ed1d2aa64611cea7a752f36cc18d8eb42c1f6d678309c59096cd4e7bf14`) separately from execution timings (`m2_w5_exec_receipt.json`) and exiting nonzero immediately on any failure. In addition, a standalone zero-dependency standard-library verifier (`verify_m2_w8_witnesses.py`, `32,933` bytes, SHA-256 `5f8c12135ab3c65ccb06d05699def69c0cc7fff7b244fd0b84b03c8513a570a8`)—containing zero `assert` statements, enforcing explicit runtime checks, and rejecting Python `-O` optimization flags—independently verifies all seven prolongation-rank witness rows across all four primes (including even/odd rank splits and exact antipodal invariants) together with the exact rational candidate coplanarity jets through $D^{(5)}(0)$, writing its deterministic timing-free receipt (`m2_w8_witness_receipt.json`, `14,741` bytes, SHA-256 `0f6ef56716db4f3732d5c66cbb7115694bb869c454c3afd6e1d905e45980b99f`) alongside itself. *(Platform and archival note: the reported execution receipts were recorded on Windows, and the POSIX commands below have not yet been executed separately on a native POSIX host. The complete software, Lean `4.37.1`, and payload bundle matching the pinned SHA-256 hashes is prepared for persistent archival deposit—e.g., via Zenodo or arXiv ancillary files—upon manuscript submission; no external archival DOI has been minted prior to submission.)*

**Windows PowerShell** (run from the verification bundle root with the Python `3.12` environment active):
```powershell
$ErrorActionPreference = 'Stop'
$env:OMP_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:OPENBLAS_NUM_THREADS='1'; $env:NUMEXPR_NUM_THREADS='1'
python -X utf8 -u seat-5\run_all_m2_w5_verification.py
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
python -X utf8 seat-2\verify_m2_w8_witnesses.py
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
```

**POSIX `sh` / `bash`** (run from the verification bundle root):
```sh
set -eu
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -X utf8 -u seat-5/run_all_m2_w5_verification.py
OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -X utf8 seat-2/verify_m2_w8_witnesses.py
```

---

## Bibliography

1. D. G. Saari, *On bounded solutions of the $n$-body problem*, in *Periodic Orbits, Stability and Resonances* (G. E. O. Giacaglia, ed.), D. Reidel, Dordrecht, 1970, pp. 76–81. DOI: `10.1007/978-94-010-3323-7_7`.
2. D. G. Saari, *Collisions, Rings, and Other Newtonian $N$-Body Problems*, CBMS Regional Conference Series in Mathematics, Vol. 104, American Mathematical Society, Providence, RI, 2005. DOI: `10.1090/cbms/104`.
3. D. G. Saari, *Reflections on the "Saari Conjecture" and several new ones*, Discrete Contin. Dyn. Syst. Ser. S **1**(4) (2008), 653–665. DOI: `10.3934/dcdss.2008.1.653`.
4. C. McCord, *Saari's conjecture for the planar three-body problem with equal masses*, Celestial Mech. Dynam. Astronom. **89**(2) (2004), 99–118. DOI: `10.1023/B:CELE.0000034500.64355.f9`.
5. R. Moeckel, *A computer-assisted proof of Saari's conjecture for the planar three-body problem*, Trans. Amer. Math. Soc. **357**(8) (2005), 3105–3117 (Theorem 1). DOI: `10.1090/S0002-9947-04-03527-5`.
6. R. Moeckel, *A proof of Saari's conjecture for the three-body problem in $\mathbb{R}^d$*, Discrete Contin. Dyn. Syst. Ser. S **1**(4) (2008), 631–646 (Theorem 1). DOI: `10.3934/dcdss.2008.1.631`.
7. F. Diacu, E. Pérez-Chavela, and M. Santoprete, *Saari's conjecture for the collinear $n$-body problem*, Trans. Amer. Math. Soc. **357**(10) (2005), 4215–4223 (Theorem 1, Corollary 1, Theorem 2); preprint `arXiv:0909.4909v1`. DOI: `10.1090/S0002-9947-04-03606-2`.
8. F. Diacu, T. Fujiwara, E. Pérez-Chavela, and M. Santoprete, *Saari's homographic conjecture of the three-body problem*, Trans. Amer. Math. Soc. **360**(12) (2008), 6447–6473 (Theorems 1–8); preprint `arXiv:0909.4991v1`. DOI: `10.1090/S0002-9947-08-04517-0`.
9. T. Fujiwara, H. Fukuda, and H. Ozaki, *Evolution of the moment of inertia of three-body figure-eight choreography*, J. Phys. A: Math. Gen. **36**(42) (2003), 10537–10549; preprint `arXiv:math-ph/0304014v3`. DOI: `10.1088/0305-4470/36/42/009`.
10. T. Fujiwara, H. Fukuda, A. Kameyama, H. Ozaki, and M. Yamada, *Synchronized similar triangles for three-body orbits with zero angular momentum*, J. Phys. A: Math. Gen. **37**(44) (2004), 10571–10584; preprint `arXiv:math-ph/0404056v1`. DOI: `10.1088/0305-4470/37/44/008`.
11. M. Santoprete, *A counterexample to a generalized Saari's conjecture with a continuum of central configurations*, Celestial Mech. Dynam. Astronom. **89**(4) (2004), 357–364. DOI: `10.1023/B:CELE.0000043575.00445.21`.
12. G. E. Roberts, *Some counterexamples to a generalized Saari's conjecture*, Trans. Amer. Math. Soc. **358**(1) (2006), 251–265. DOI: `10.1090/S0002-9947-05-03697-4`.
13. G. E. Roberts and L. Melanson, *Saari's conjecture for the restricted three-body problem*, Celestial Mech. Dynam. Astronom. **97**(3) (2007), 211–223. DOI: `10.1007/s10569-006-9061-6`.
14. J. K. Lawson and C. Stoica, *Constant locked inertia tensor trajectories for simple mechanical systems with symmetry*, J. Geom. Phys. **57**(4) (2007), 1247–1258 (§4.2). DOI: `10.1016/j.geomphys.2006.10.003`.
15. T. Schmah and C. Stoica, *Saari's conjecture is true for generic vector fields*, Trans. Amer. Math. Soc. **359**(9) (2007), 4429–4449. DOI: `10.1090/S0002-9947-07-04330-9`.
16. C. Stoica, *Constant inertia trajectories: on Saari's conjecture and more*, AIP Conf. Proc. **1043** (2008), 112–115. DOI: `10.1063/1.2993620`.
17. X. Yu and S. Zhang, *Saari's conjecture for elliptical motions and minimizing solutions of the $N$-body problem*, SIAM J. Math. Anal. **48**(1) (2016), 709–724 (Theorems 3.1–3.4); preprint `arXiv:1308.2376v2`. DOI: `10.1137/140987663`.
18. P. Tibboel, *A proof of Saari's conjecture*, preprint `arXiv:2212.09718v7` (posted 19 December 2022; withdrawn 14 October 2026: *"The proof is incomplete"*).
19. O. Dziobek, *Ueber einen merkwürdigen Fall des Vielkörperproblems*, Astron. Nachr. **152**(3) (1900), 33–46. DOI: `10.1002/asna.19001520302`.
20. P. Pizzetti, *Casi particolari del problema dei tre corpi*, Rend. R. Accad. Lincei (Ser. 5) **13** (1904), 17–26.
21. K. F. Sundman, *Mémoire sur le problème des trois corps*, Acta Math. **36** (1913 [dated 1912]), 105–179. DOI: `10.1007/BF02422379`.
22. A. Wintner, *The Analytical Foundations of Celestial Mechanics*, Princeton Mathematical Series, Vol. 5, Princeton University Press, Princeton, NJ, 1941.
23. A. Albouy, *Symétrie des configurations centrales de quatre corps*, C. R. Acad. Sci. Paris Sér. I Math. **320**(2) (1995), 217–220; and *The symmetric central configurations of four equal masses*, Contemp. Math. **198** (1996), 131–135. DOI: `10.1090/conm/198/02494`.
24. A. Albouy and A. Chenciner, *Le problème des $n$ corps et les distances mutuelles*, Invent. Math. **131**(1) (1998), 151–184 (Proposition 2.14). DOI: `10.1007/s002220050200`.
25. A. Chenciner and R. Montgomery, *A remarkable periodic solution of the three-body problem in the case of equal masses*, Ann. of Math. (2) **152**(3) (2000), 881–901. DOI: `10.2307/2661357`.
26. A. Chenciner, *Action minimizing periodic orbits in the Newtonian $n$-body problem*, Contemp. Math. **292** (2002), 71–90. DOI: `10.1090/conm/292/04917`.
27. A. Hernández-Garduño, J. K. Lawson, and J. E. Marsden, *Relative equilibria for the generalized rigid body*, J. Geom. Phys. **53**(3) (2005), 259–274. DOI: `10.1016/j.geomphys.2004.06.007`.
28. M. Hampton and R. Moeckel, *Finiteness of relative equilibria of the four-body problem*, Invent. Math. **163**(2) (2006), 289–312. DOI: `10.1007/s00222-005-0461-0`.
29. M. Hampton and A. Jensen, *Finiteness of spatial central configurations in the five-body problem*, Celestial Mech. Dynam. Astronom. **109**(4) (2011), 321–332. DOI: `10.1007/s10569-010-9328-9`.
30. M. Khajeh Salehani, *Global geometry of non-planar 3-body motions*, Celestial Mech. Dynam. Astronom. **111**(4) (2011), 465–479. DOI: `10.1007/s10569-011-9381-z`.
31. A. Albouy and V. Kaloshin, *Finiteness of central configurations of five bodies in the plane*, Ann. of Math. (2) **176**(1) (2012), 535–588. DOI: `10.4007/annals.2012.176.1.10`.
32. A. Albouy, H. E. Cabral, and A. A. Santos, *Some problems on the classical $n$-body problem*, Celestial Mech. Dynam. Astronom. **113**(4) (2012), 369–375 (Problem 2); preprint `arXiv:1305.3191v1`. DOI: `10.1007/s10569-012-9431-1`.
33. A. Chenciner, *The Lagrange reduction of the $N$-body problem, a survey*, Acta Math. Vietnam. **38**(1) (2013), 165–186; preprint `arXiv:1111.1334v1` (§2.2, §4.1 Propositions 10 and 12). DOI: `10.1007/s40306-013-0010-7`.
34. R. Moeckel, *Central configurations*, in *Central Configurations, Periodic Orbits, and Hamiltonian Systems*, Advanced Courses in Mathematics — CRM Barcelona, Birkhäuser, Basel, 2015, pp. 105–167. DOI: `10.1007/978-3-0348-0933-7_2`.
35. R. Montgomery, *Oscillating about coplanarity in the 4 body problem*, Invent. Math. **218**(1) (2019), 113–144 (Theorems 1.1–1.2); preprint `arXiv:1811.00608v1` (Proposition 4.1 p. 11, Proposition 5.1 p. 12). DOI: `10.1007/s00222-019-00879-0`.
36. É. Borel, *Sur les zéros des fonctions entières*, Acta Math. **20** (1897), 357–396. DOI: `10.1007/BF02418037`.
37. D. Tischler, *On fibering certain foliated manifolds over $S^1$*, Topology **9**(2) (1970), 153–154. DOI: `10.1016/0040-9383(70)90037-6`.
38. M. L. Green, *Holomorphic maps into complex projective space omitting hyperplanes*, Trans. Amer. Math. Soc. **169** (1972), 89–103. DOI: `10.1090/S0002-9947-1972-0308433-6`.
39. S. Lang, *Introduction to Complex Hyperbolic Spaces*, Springer-Verlag, New York, 1987. DOI: `10.1007/978-1-4757-1945-1`.
40. R. Moeckel, *Partially rigid motions in the $n$-body problem*, preprint `arXiv:2407.17812v1` (25 July 2024; §1 Main Theorem, §2 Proposition 1, §4).
41. R. Moeckel, *Partially rigid motions in the planar three-body problem*, preprint `arXiv:2506.13570v1` (16 June 2025).
42. R. Montgomery and G. Yu, *Approach to total collision in the spatial 4-body problem*, preprint `arXiv:2609.32088v2` (updated 1 December 2026).
43. T. S. Tomar, *Smale's sixth problem for five bodies in the plane, with a proof formalized in Lean*, preprint `arXiv:2610.13100v2` (updated 15 October 2026).
44. C. Barrera-Anzaldo, A. Bengochea, C. Jackman, and E. Pérez-Chavela, *Collinear motions in constant curvature spaces, and coplanar motions in $\mathbb{R}^4$*, preprint `arXiv:2610.30567v1` (22 October 2026).
45. K. Liu and Y. Liu, *Finiteness of Dziobek central configurations in the Newtonian five-body problem*, preprint `arXiv:2610.32751v2` (updated 31 December 2026).
46. Q. Zhou, *Equilibrium finiteness and Saari's conjecture for the planar circular restricted $N$-body problem*, preprint `arXiv:2611.33570v1` (25 November 2026; Theorems 1.1–1.2).
47. A. Mitra and P. M. Cao, *Saari's conjecture for four equal masses in the plane*, preprint `arXiv:2612.01111v2` (updated 7 December 2026, unrefereed); accompanying repository `github.com/am610/SAARI` (commit `eb04d1b0b0bcad37ddb0fbd02a89b304bcdf08fb`, `manuscript/main.tex`, lines 1068–1205 & 2174–2205).
48. `autonomy414941`, *Prove Saari's constant-inertia conjecture for planar orbits of complex span at most two*, GitHub repository `tomato414941/truth-mines`, Pull Request #740 (merged 17 December 2026, merge commit `65a5f44a96211a5b7b11dae9a821b86ab8eedabd`, `TruthMines/Saari/Rotation.lean`, lines 134–140).
49. Google DeepMind `formal-conjectures`, Pull Request #11275 (*"feat(Wikipedia): add Saari's conjecture on the Newtonian n-body problem"*, opened 22 December 2026; statement formalization).
50. X. Zhang and Z. Cui, *How flat can four-body inertia be?*, public repository `github.com/DelicateNorman/inertia-observation` (26 December 2026, tree SHA `4980ee7e531035147ed0ab1af0a897f14b63d95d`, `proof.md`, §2 Theorems A–C).
51. V. Jandhyala, *Saari's conjecture when all bodies but one stay on a moving line*, Preprint v1 (27 December 2026, unrefereed), Zenodo DOI: `10.5281/zenodo.25684488`, Hexagon `2612.09343`, GitHub `jvvk/mathematics` (commit `a5fe52fc3aba607252c14a5b3582596d40b6e9e5`, §5 Lemma 5.1 & Theorem 2).
