# Complex-Null Resonance Obstructions, Generic Prolongation Ranks, and Exploratory Diagnostics for the Spatial Four-Body Problem

*Companion Research Supplement to "Imaginary-Time Rigidity for Newtonian $N$-Body Motions and Applications to Saari's Four-Body Problem"*

## Overview and Evidentiary Scope

This companion research supplement collects technical results decoupled from the main article (*Imaginary-Time Rigidity for Newtonian $N$-Body Motions and Applications to Saari's Four-Body Problem*):

1. **Sections S.1–S.4** analyze local complex-time singularities of constant-inertia spatial Newtonian four-body motions within a **strictly prescribed local expansion class**: finite complex singularities $t_* \in \mathbb{C}$ whose limiting particle positions $q_0(t_*), \dots, q_3(t_*) \in \mathbb{C}^3$ are **four finite, pairwise distinct points** (no coincident-particle collisions) and whose nonempty strict-null edge set $E \subset \binom{\{0,1,2,3\}}{2}$ vanishes at the common leading balance $\rho = 2/5$ ($t - t_* = u^5$), while every complementary edge $e \notin E$ has a finite nonzero limiting squared distance $s_e(t_*) \neq 0$. Within this class, we classify all eleven unlabeled four-vertex graphs (Section S.1), establish the unified determinant obstruction identity and a rigorous logarithmic Jordan-chain obstruction (Section S.2), exclude $P_3$, $P_4$, and $C_4$ unconditionally for all positive masses and all $\mathbf{L} \in \mathbb{C}^3$ (Section S.3), and exclude generic $K_{1,3}$ unconditionally together with the exceptional cube-root $K_{1,3}$ locus on a nonempty Zariski-open mass subset under $\mathbf{L} = 0$, exhausting both $\alpha \neq 0$ and $\alpha = 0$ (Section S.4).
2. **Section S.5** documents exact multi-prime finite-field Jacobian ranks of the order-$k$ inertia observation maps $\mathcal{F}_k$ (strictly scoped to tested mass fibers and a nonempty Zariski-open subset of joint parameters) together with clearly segregated exploratory expected-dimension book-keeping and non-certified numerical diagnostics for the disjoint double-null branch $M_2$ ($\rho = 1/2$), which remains open.

Throughout Sections S.1–S.4, we index the four particles by $0, 1, 2, 3$ (a convenient convention for the central vertex $0$ of $K_{1,3}$ and cyclic indexing modulo $4$ on $C_4$); in Section S.5 we revert to the main article's Cartesian particle indices $1, 2, 3, 4$. Strictly positive masses are denoted $m_0, m_1, m_2, m_3 > 0$ (respectively $m_1, m_2, m_3, m_4 > 0$ in Section S.5) with total mass $M := \sum m_i$, $s_{ij} := (q_i - q_j)^T (q_i - q_j)$ denotes the complex bilinear squared distance on $\mathbb{C}^3$ (without conjugation), $r_{ij}$ denotes a chosen local holomorphic square-root branch of $s_{ij}$, $I = \frac{1}{M}\sum_{i<j} m_i m_j s_{ij}$ is the scalar polar moment of inertia, and $U = \sum_{i<j} m_i m_j r_{ij}^{-1}$ is the Newtonian potential.

---

## S.1 Borel Singularity Existence and Complete Finite-Limit Graph Classification

### S.1.1 Borel Singularity Existence

**Proposition S.1 (Borel Singularity Existence).** *Let $q(t)$ be a non-rigid, collision-free, constant-inertia Newtonian four-body solution in $\mathbb{R}^3$. Then the six reciprocal signed distances $r_{ij}(t)^{-1}$ ($0 \le i < j \le 3$) cannot all extend to nowhere-vanishing entire functions on $\mathbb{C}$.*

*Proof.* Suppose all six $r_{ij}(t)^{-1}$ extend to nowhere-vanishing entire functions on $\mathbb{C}$. By analytic continuation of $U(t) \equiv U_0 > 0$, the seven nowhere-vanishing entire functions $m_i m_j r_{ij}(t)^{-1}$ ($0 \le i < j \le 3$) and $-U_0$ sum identically to zero. By Borel's theorem on linear relations among nowhere-vanishing entire functions, these seven functions partition into proportionality classes whose subsums vanish identically. Because the six pair terms are strictly positive on $\mathbb{R}$, no nonempty proper subsum of pair terms alone can vanish. Every pair term must therefore be proportional to the constant $-U_0$, forcing all $r_{ij}(t)$ to be constant and the motion rigid, a contradiction. $\square$

*Scope remark.* Proposition S.1 rules out simultaneous entire zero-free continuation of all six reciprocal distances, so the maximal common holomorphic zero-free disk $D(0, R_{\mathrm{sing}})$ has finite radius $R_{\mathrm{sing}} < \infty$. Because any boundary point of $D(0, R_{\mathrm{sing}})$ across which $\min_{i<j}|s_{ij}(t)|$ remained bounded away from zero would keep the Newtonian force coefficients $r_{ij}(t)^{-3}$ uniformly bounded and hence permit holomorphic ODE continuation across that point (by Grönwall's inequality), there exists a finite boundary point $t_* \in \partial D(0, R_{\mathrm{sing}})$ with $\liminf_{t \to t_*} \min_{i<j}|s_{ij}(t)| = 0$. In higher-dimensional orbit closures, however, this does not by itself force finite limiting positions, distinct limiting points, or a convergent Puiseux expansion at $t_*$. All results in Sections S.1–S.4 are therefore strictly conditioned on the finite-limit, distinct-point local expansion class defined below.

### S.1.2 Complete Classification of the Eleven Unlabeled Four-Vertex Graphs

Let $t - t_* = u^5$, and consider a finite-limit expansion in center-of-mass coordinates $q_i(u) = q_i(t_*) + q_{i,4} u^4 + \dots$ ($q_i(t_*) \in \mathbb{C}^3$ pairwise distinct) such that every strict-null edge $e = (i, j) \in E$ satisfies
$$s_e(u) = a_e^2 u^4 + o(u^4), \qquad a_e \in \mathbb{C}^*, \tag{S.1}$$
with $r_e(u) = a_e u^2 + o(u^2)$, while every complementary edge $e \notin E$ satisfies $s_e(t_*) \neq 0$. Setting $e_{ij} := q_i(t_*) - q_j(t_*)$ and $e_{ij,4} := q_{i,4} - q_{j,4}$, the leading $u^{-6}$ Newtonian equation $\frac{d^2}{dt^2}(q_{i,4} u^4) = -\frac{4}{25} q_{i,4} u^{-6}$ gives
$$q_{i,4} = -\frac{25}{4}\sum_{j : (i,j)\in E} \frac{m_j}{a_{ij}^3}\big(q_j(t_*) - q_i(t_*)\big), \qquad a_e^2 = [u^4] s_e(u) = 2 e_{ij}^T e_{ij,4} \neq 0. \tag{S.2}$$

The eleven unlabeled graphs on four vertices are $\varnothing$, $K_2$, $2K_2$ ($M_2$), $P_3$, $K_3$, $K_{1,3}$, $P_4$, $C_4$, $\mathrm{Paw}$, $K_4 - e$, and $K_4$. Because the complex bilinear form $v^T w$ on $\mathbb{C}^3$ is nondegenerate, its maximal totally isotropic subspace has complex dimension $1$ (Witt index $1$): two linearly independent nonzero null vectors in $\mathbb{C}^3$ cannot be orthogonal. Applying this together with (S.2) and leading potential balance $U^{[-2]} = \sum_{e \in E} m_i m_j / a_e = 0$ excludes seven of the eleven graphs directly:

1. **$\varnothing$ (empty graph):** No edge vanishes, so no singularity occurs.
2. **$K_2$ (single null edge):** $U^{[-2]} = m_i m_j / a_{ij} \neq 0$ produces an uncancelled $u^{-2}$ pole in $U(u)$.
3. **$K_4$ and $K_4 - e$:** Every null triangle $K_3$ with pairwise distinct vertices has two edges whose difference is the third null edge, forcing their bilinear inner product to vanish. By Witt index $1$, all three vertices of any null triangle lie on a single isotropic line. In $K_4$ and $K_4 - e$ (two triangles sharing an edge), all four distinct limiting points therefore lie on one isotropic line, forcing every pairwise squared distance $s_{ij}(t_*) = 0$ and hence $I_0 = 0$, contradicting $I_0 > 0$.
4. **$K_3$ (isolated null triangle plus a fourth non-null vertex):** By Witt index $1$, the three triangle vertices lie on a single isotropic line with null direction $v \in \mathbb{C}^3 \setminus \{0\}$ ($v^T v = 0$). In (S.2), every leading $u^{-6}$ singular force acting on any vertex of the triangle is a linear combination of the triangle edges, hence a scalar multiple of $v$. Consequently $e_{ij,4}$ is parallel to $v$ for every triangle edge $e = (i, j) \in E$, giving $a_e^2 = 2 e_{ij}^T e_{ij,4} = 0$ (since $v^T v = 0$), contradicting $a_e \in \mathbb{C}^*$.
5. **$\mathrm{Paw}$ (null triangle with one pendant null edge):** Let $e = (i, j)$ be the triangle edge opposite the attachment vertex of the pendant edge. Neither $i$ nor $j$ is incident to the pendant edge, so in (S.2) every leading $u^{-6}$ singular force on both $i$ and $j$ comes solely from the triangle edges and is therefore parallel to the triangle's isotropic direction $v$. Thus $e_{ij,4} \parallel v$ and $a_e^2 = 2 e_{ij}^T e_{ij,4} = 0$, contradicting $a_e \in \mathbb{C}^*$.
6. **$M_2 = 2K_2$ (two disjoint null edges) at $\rho = 2/5$:** Neither endpoint of an isolated null edge $e = (i, j) \in E$ is incident to the other null edge. By (S.2), the leading $u^{-6}$ singular acceleration on both $i$ and $j$ is solely along $e_{ij}$ itself, so $e_{ij,4} \parallel e_{ij}$. Because $e_{ij}^T e_{ij} = 0$, this yields $a_e^2 = 2 e_{ij}^T e_{ij,4} = 0$, contradicting $a_e \in \mathbb{C}^*$. (For $M_2$, the different leading balance $\rho = 1/2$, $t - t_* = u^2$—in which each isolated null edge has a singular relative velocity proportional to $u^{-1} e_{ij}$ whose leading isotropic self-contraction vanishes so that $s_{ij}$ begins at order $u^2$—must be analyzed separately; see Section S.5.2.)

**Proposition S.2 (Preliminary Finite-Limit $\rho = 2/5$ Graph Classification).** *For four pairwise distinct limiting points in $\mathbb{C}^3$ with $I_0 \neq 0$, the remaining unlabeled graph candidates after the preliminary exclusions above for a leading finite-limit $\rho = 2/5$ expansion (S.1) with $U^{[-2]} = 0$ are $P_3$, $P_4$, $C_4$, and $K_{1,3}$ (of which $P_3$ and $P_4$ are subsequently eliminated by leading potential balance in Proposition S.6).* $\square$

*(Remark: coplanarity of a limiting configuration $q(t_*)$ does not imply $\mathrm{Vol}(t) \equiv 0$ along the trajectory, and coincident-particle collisions or simultaneous $\rho = 2/3$ balances lie outside this finite-limit distinct-point class.)*

---

## S.2 Unified Determinant Identity and Logarithmic Resonance Exclusion

### S.2.1 Differential Operator and Unified Determinant Obstruction Identity

Under $t - t_* = u^5$, the chain rule $d/dt = \frac{1}{5} u^{-4} d/du$ gives the exact second-order operator
$$\frac{d^2}{dt^2} = \frac{1}{25} u^{-10}\!\left(u^2 \frac{d^2}{du^2} - 4 u \frac{d}{du}\right) = \frac{1}{25} u^{-10}\big(D^2 - 5D\big), \qquad D := u \frac{d}{du}, \tag{S.3}$$
equivalently $\frac{1}{25} u^{-8}(\partial_u^2 - 4 u^{-1}\partial_u)$, which maps $u^n \mapsto \frac{n(n - 5)}{25} u^{n - 10}$. In mass-orthonormal center-of-mass Jacobi coordinates $Q(u) \in \mathbb{C}^{3\times 3}$ (rows indexed by the three Jacobi coordinates, columns by the three spatial components, so $I(u) = \operatorname{tr}(Q(u) Q(u)^T)$ and $q_i - q_j = Q(u)^T b_e$ for fixed vectors $b_e \in \mathbb{R}^3$ satisfying $s_e = b_e^T Q Q^T b_e$), consider a formal or convergent expansion
$$Q(u) = Q_0 + Q_4 u^4 + Q_5 u^5 + Q_6 u^6 + Q_7 u^7 + Q_8 u^8 + \dots,$$
whose null edges $e = (i, j) \in E$ expand initially as
$$s_e(u) = a_e^2 u^4 \big(1 + h_{1,e} u + c_e u^2 + h_{3,e} u^3 + h_{4,e} u^4 + h_{5,e} u^5 + \dots\big), \qquad a_e \in \mathbb{C}^*, \tag{S.4}$$
with $r_e(u) = a_e u^2(1 + \frac{1}{2} h_{1,e} u + \frac{1}{2}(c_e - \frac{1}{4} h_{1,e}^2) u^2 + \dots)$, and whose non-null edges satisfy $s_e(0) \neq 0$. (We prove immediately below from Newton's equation at order $u^{-5}$ that $h_{1,e} = 0$ individually for every edge $e \in E$ on the surviving graphs $C_4$ and $K_{1,3}$, both in pure power series and in the logarithmic class of Definition S.4.) Writing $I^{[n]} := [u^n] I(u)$ and $U^{[j]} := [u^j] U(u)$, the Lagrange–Jacobi identity $I'' = 2 U + 4 E$ together with $\frac{d^2}{dt^2}(u^{12}) = \frac{84}{25} u^2$ yields the exact pairing
$$I^{[12]} = \frac{25}{42}\, U^{[2]}. \tag{S.5}$$

Define the leading edge weights, leading force coefficients, symmetric Jacobi force Laplacian, and leading configuration Gram matrix:
$$w_e := \frac{m_i m_j}{a_e}, \qquad \nu_e := \frac{m_i m_j}{a_e^3} = \frac{w_e}{a_e^2}, \qquad B_0 := \sum_{e \in E} \nu_e\, b_e b_e^T \in \mathbb{C}^{3\times 3}, \qquad P := Q_0 Q_0^T \in \mathbb{C}^{3\times 3}. \tag{S.6}$$
Notice that $\operatorname{tr}(P) = I_0$ and that Newton's equation reads $\ddot{Q} = -B(u) Q$, where $B(u) = B_0 u^{-6} + B_{-5} u^{-5} + B_{-4} u^{-4} + B_{-3} u^{-3} + B_{-2} u^{-2} + \dots$ has leading singular null coefficients $B_{-5} = -\frac{3}{2}\sum_{e\in E}\nu_e h_{1,e}\, b_e b_e^T$ and (once $h_1 = 0$)
$$B_{-4} = -\frac{3}{2}\sum_{e \in E} \nu_e c_e\, b_e b_e^T, \qquad B_{-2} = \sum_{e \in E} \nu_e\!\left(-\frac{3}{2} h_{4,e} + \frac{15}{8} c_e^2\right) b_e b_e^T.$$

**Vanishing of the Order-Five Radial Mode ($h_1 = 0$).** Absence of the $u^{-1}$ potential pole $U^{[-1]} = -\frac{1}{2}\sum_{e\in E} w_e h_{1,e} = 0$ constrains only a weighted sum, whereas Newton's equation at order $u^{-5}$ forces each individual coefficient $h_{1,e}$ to vanish on $C_4$ and $K_{1,3}$. Indeed, introducing $W := \operatorname{diag}(w_e)$, the symmetric matrix $L_{ef} := \frac{25}{2}\nu_e\nu_f(b_e^T b_f)(b_e^T P b_f)$, and $P_* := W^{-1}L$ (as in (S.15) below), for a pure power series (S.3) annihilates $u^5 Q_5$ ($\frac{5\cdot 0}{25} = 0$), so Newton's equation at order $u^{-5}$ gives $0 = -B_{-5} Q_0 = \frac{3}{2}\sum_{f\in E} \nu_f h_{1,f} b_f b_f^T Q_0$. Applying $2 b_e^T(\cdot) Q_0^T b_e$ and multiplying by $\nu_e$ yields $\frac{6}{25}(L h_1)_e = 0$, i.e., $L h_1 = 0$. More generally, allowing polynomial logarithmic coefficients $Q_5(s)$ and $h_1(s)$ in $s = \log u$ ($D = d/ds$), (S.3) yields $\frac{d^2}{dt^2}(u^5 Q_5(s)) = \frac{1}{25} u^{-5} D(D + 5) Q_5(s) = -B_{-5}(s) Q_0$, and contracting against $2\nu_e b_e^T(\cdot) Q_0^T b_e$ (using $a_e^2 h_{1,e}(s) = 2 b_e^T Q_5(s) Q_0^T b_e$) gives
$$D(D + 5)\, h_1(s) = 6 P_* h_1(s).$$
As computed explicitly in Sections S.3.2 and S.4.1, $P_*$ is invertible on both $C_4$ ($\det(\lambda I - P_*) = (\lambda - 1)^2(\lambda + 1)^2 \implies \det P_* = 1$) and $K_{1,3}$ ($\det(\lambda I - P_*) = (\lambda - 1)^2(\lambda + 2) \implies \det P_* = -2$, generic and exceptional alike). For a **nonzero** polynomial logarithmic solution $h_1(s)$ of degree $r$, the highest-degree coefficient $\eta_r \neq 0$ would satisfy $6 P_* \eta_r = 0$, contradicting invertibility of $P_*$; hence $h_{1,e}(s) \equiv 0$ (and $s_{e,5} = 2 b_e^T Q_5 Q_0^T b_e = 0$, $B_{-5} = 0$, with $Q_5$ constant in $s$) for every edge $e \in E$.

**Lemma S.3 (Unified Determinant Obstruction Identity).** *For any finite-limit $\rho = 2/5$ expansion (S.4) with $h_1 = 0$ and vanishing leading potential pole $U^{[-2]} = \sum_{e \in E} w_e = 0$,*
$$U^{[2]} = \frac{7}{12}\sum_{e \in E} w_e c_e^2 - \frac{625}{36}\det(B_0)\, I_0. \tag{S.7}$$
*In particular, for any common power-mode shift $c_e = c$ (independent of $e \in E$), $\sum_{e\in E} w_e c_e^2 = c^2 \sum_{e\in E} w_e = 0$, yielding the angular-momentum-independent obstruction*
$$U^{[2]} = -\frac{625}{36}\det(B_0)\, I_0. \tag{S.8}$$

*Proof.* Introduce the contracted scalar invariants
$$X_h := \sum_{e \in E} w_e h_{4,e}, \qquad Y_c := \sum_{e \in E} w_e c_e^2, \qquad T_3 := \operatorname{tr}(B_0^3 P).$$
At leading order $u^{-6}$, (S.3) gives $-\frac{4}{25} Q_4 = -B_0 Q_0$, hence
$$Q_4 = \frac{25}{4} B_0 Q_0. \tag{S.9}$$
Because $s_e(0) = b_e^T P b_e = 0$ for every $e \in E$, we immediately have
$$\operatorname{tr}(B_0 P) = \sum_{e \in E} \nu_e\, b_e^T P b_e = 0. \tag{S.10}$$
At order $u^4$, the squared-distance equation gives $a_e^2 = 2 b_e^T Q_4 Q_0^T b_e = \frac{25}{2} b_e^T B_0 P b_e$, so contracting against $\nu_e = w_e / a_e^2$ yields
$$\frac{25}{2}\operatorname{tr}(B_0^2 P) = \sum_{e \in E} \nu_e a_e^2 = \sum_{e \in E} w_e = U^{[-2]} = 0 \implies \operatorname{tr}(B_0^2 P) = 0. \tag{S.11}$$
Now expand Newton's equation at order $u^{-2}$ (where $n = 8$, $\frac{8\cdot 3}{25} = \frac{24}{25}$, and $B_{-5} = 0$):
$$\frac{24}{25} Q_8 = -B_0 Q_4 - B_{-2} Q_0 = -\frac{25}{4} B_0^2 Q_0 - B_{-2} Q_0 \implies Q_8 = -\frac{625}{96} B_0^2 Q_0 - \frac{25}{24} B_{-2} Q_0.$$
Because $Q_4 Q_4^T = \frac{625}{16} B_0 Q_0 Q_0^T B_0^T = \frac{625}{16} B_0 P B_0$ (with $B_0$ and $P$ symmetric, though in general **non-commuting**), substituting $Q_4$ and $Q_8$ into the order-$u^8$ squared-distance identity $a_e^2 h_{4,e} = 2 b_e^T Q_8 Q_0^T b_e + b_e^T Q_4 Q_4^T b_e$ yields the exact edgewise equation
$$a_e^2 h_{4,e} = -\frac{625}{48} b_e^T B_0^2 P b_e + \frac{625}{16} b_e^T B_0 P B_0 b_e - \frac{25}{12} b_e^T B_{-2} P b_e.$$
We retain both matrix orders until after contracting against $\nu_e = w_e / a_e^2$. Summing over $e \in E$ with weight $\nu_e$ gives
$$\sum_{e \in E} \nu_e\, b_e^T B_0^2 P b_e = \operatorname{tr}(B_0^3 P) = T_3, \qquad \sum_{e \in E} \nu_e\, b_e^T B_0 P B_0 b_e = \operatorname{tr}(B_0^2 P B_0) = \operatorname{tr}(B_0^3 P) = T_3$$
by cyclicity of the trace, combining the two cubic coefficients as $-\frac{625}{48} + \frac{625}{16} = +\frac{625}{24}$. Together with the symmetric contraction identity
$$\sum_{e \in E} \nu_e\, b_e^T B_{-2} P b_e = \operatorname{tr}(B_0 B_{-2} P) = \sum_{f \in E} \nu_f\!\left(-\frac{3}{2} h_{4,f} + \frac{15}{8} c_f^2\right) b_f^T B_0 P b_f = \frac{2}{25}\left(-\frac{3}{2} X_h + \frac{15}{8} Y_c\right)$$
(using $b_f^T B_0 P b_f = \frac{2}{25} a_f^2$), this yields the exact order-$8$ contracted equation
$$X_h = \frac{625}{24} T_3 - \frac{25}{12}\cdot\frac{2}{25}\left(-\frac{3}{2} X_h + \frac{15}{8} Y_c\right) = \frac{625}{24} T_3 + \frac{1}{4} X_h - \frac{5}{16} Y_c. \tag{S.12}$$
Solving (S.12) for $X_h$ gives
$$X_h = \frac{625}{18} T_3 - \frac{5}{12} Y_c. \tag{S.13}$$
Since non-null edges expand as $s_e(u) = s_e(0) + O(u^4)$ and therefore contribute nothing to $[u^2] U(u)$, expanding $r_e(u)^{-1} = a_e^{-1} u^{-2}(1 - \frac{1}{2} c_e u^2 + (-\frac{1}{2} h_{4,e} + \frac{3}{8} c_e^2) u^4 + \dots)$ gives
$$U^{[2]} = \sum_{e \in E} w_e\!\left(-\frac{1}{2} h_{4,e} + \frac{3}{8} c_e^2\right) = -\frac{1}{2} X_h + \frac{3}{8} Y_c = \frac{7}{12} Y_c - \frac{625}{36} T_3.$$
Finally, applying the $3\times 3$ Cayley–Hamilton identity $B_0^3 - (\operatorname{tr} B_0) B_0^2 + e_2(B_0) B_0 - \det(B_0) I_3 = 0$, multiplying by $P$, taking traces, and invoking (S.10)–(S.11) yields $T_3 = \operatorname{tr}(B_0^3 P) = \det(B_0)\operatorname{tr}(P) = \det(B_0) I_0$, proving (S.7) and (S.8). $\square$

### S.2.2 Rigorous Exclusion of Logarithmic Resonance Modes

To exclude logarithmic resonance branches rigorously on $C_4$ and generic $K_{1,3}$, we specify the admitted logarithmic expansion class and prove that the order-eight obstruction eliminates every nonzero logarithmic generalized component $\widetilde c$, leaving only the common constant mode $c_0 \mathbf{1}$ at that intermediate stage.

**Definition S.4 (Admitted Logarithmic Expansion Class).** Fix a finite-limit $\rho = 2/5$ leading configuration $(Q_0, Q_4, Q_5)$ on a graph $E \in \{C_4, K_{1,3}\}$ with $U^{[-2]} = \sum_{e \in E} w_e = 0$ and $s_{e,5} = 0$. Write $s := \log u$ and $D := d/ds = u \frac{d}{du}$. We admit formal or convergent logarithmic expansions
$$Q(u) = Q_0 + Q_4 u^4 + Q_5 u^5 + Q_6(s) u^6 + Q_7(s) u^7 + Q_8(s) u^8 + \dots,$$
$$s_e(u) = a_e^2 u^4\big(1 + c_e(s) u^2 + h_{3,e}(s) u^3 + h_{4,e}(s) u^4 + \dots\big) \qquad (e \in E), \tag{S.14}$$
where $Q_n(s)$, $c_e(s)$, and $h_{m,e}(s)$ are polynomials in $s = \log u$, and where the order-$6$ perturbation $c(s) = (c_e(s))_{e\in E}$ lies in the single common-mode generalized eigenspace (Jordan chain) associated with the resonance exponent $n = 6$.

Define the diagonal weight matrix $W := \operatorname{diag}(w_e)_{e\in E}$, the vector $w := W \mathbf{1} = (w_e)_{e\in E}$, and the symmetric $|E|\times|E|$ matrix
$$L_{ef} := \frac{25}{2}\nu_e \nu_f (b_e^T b_f)(b_e^T P b_f) \qquad (e, f \in E), \qquad P_* := W^{-1} L. \tag{S.15}$$
Using $B_0 = \sum_f \nu_f b_f b_f^T$ and the leading equation $a_e^2 = \frac{25}{2} b_e^T B_0 P b_e$, we verify immediately that
$$(L\mathbf{1})_e = \frac{25}{2}\nu_e b_e^T B_0 P b_e = \nu_e a_e^2 = w_e = (W\mathbf{1})_e, \qquad\text{so}\qquad L\mathbf{1} = W\mathbf{1} \quad\text{and}\quad P_* \mathbf{1} = \mathbf{1}. \tag{S.16}$$

**Lemma S.5 (Logarithmic Jordan-Chain Obstruction).** *Let $E \in \{C_4, K_{1,3}\}$ satisfy $U^{[-2]} = \sum_{e\in E} w_e = 0$ and $h_1 = 0$, and suppose the eigenvalue $1$ of $P_* = W^{-1} L$ has a one-dimensional eigenspace $\ker(P_* - I) = \operatorname{span}\{\mathbf{1}\}$ and algebraic multiplicity $2$ (a single $2\times 2$ Jordan block). Then every expansion in the logarithmic class (S.14) satisfying $U^{[2]}(s) \equiv 0$ has $c_e(s) \equiv c_0$ independent of $s$ and $e$.*

*Proof.*
1. **Order-$6$ logarithmic ODE.** By (S.3), $\frac{d^2}{dt^2}(u^6 Q_6(s)) = \frac{1}{25} u^{-4}(D + 6)(D + 1) Q_6(s) = \frac{1}{25} u^{-4}(D^2 + 7D + 6) Q_6(s)$. Equating order-$u^{-4}$ terms in $\ddot{Q} = -B(u) Q$ gives $(D^2 + 7D + 6) Q_6(s) = -25 B_{-4}(s) Q_0 = \frac{75}{2}\sum_{f\in E} \nu_f c_f(s) b_f b_f^T Q_0$. Applying $2 b_e^T (\cdot) Q_0^T b_e$, multiplying by $\nu_e$, and using $a_e^2 c_e(s) = 2 b_e^T Q_6(s) Q_0^T b_e$ yields
   $$(D^2 + 7D + 6) W c(s) = 6 L c(s) \iff (D^2 + 7D + 6) c(s) = 6 P_* c(s). \tag{S.17}$$
   If $c(s) \equiv 0$, the conclusion is immediate. Otherwise let $r = \deg c$, with leading coefficient $\gamma_r \neq 0$, and write $c(s) = \sum_{j=0}^r \gamma_j s^j$ with $\gamma_j \in \mathbb{C}^{|E|}$. Comparing coefficients of $s^r$ gives $6(P_* - I)\gamma_r = 0$, so $\gamma_r \in \ker(P_* - I) = \operatorname{span}\{\mathbf{1}\}$. If $r \ge 2$, then the $s^{r-1}$ equation gives $6(P_* - I)\gamma_{r-1} = 7r \gamma_r$, and the $s^{r-2}$ equation gives $6(P_* - I)\gamma_{r-2} = 7(r-1)\gamma_{r-1} + r(r-1)\gamma_r$; applying $(P_* - I)$ to the latter yields $6(P_* - I)^2 \gamma_{r-2} = 7(r-1)(P_* - I)\gamma_{r-1} = \frac{49}{6} r(r-1)\gamma_r \neq 0$, producing a Jordan chain of length at least $3$ at eigenvalue $1$, which contradicts algebraic multiplicity $2$. Hence $r \le 1$, and the general polynomial solution of (S.17) is
   $$c(s) = c_0 \mathbf{1} + \widetilde c\,(s\mathbf{1} + v), \qquad (P_* - I) v = \frac{7}{6}\mathbf{1}, \tag{S.18}$$
   for scalars $c_0, \widetilde c \in \mathbb{C}$ and a generalized eigenvector $v \in \mathbb{C}^{|E|}$ (unique up to adding multiples of $\mathbf{1}$).
2. **Order-$8$ contracted logarithmic ODE.** By (S.3), $\frac{d^2}{dt^2}(u^8 Q_8(s)) = \frac{1}{25} u^{-2}(D + 8)(D + 3) Q_8(s) = \frac{1}{25} u^{-2}(D^2 + 11D + 24) Q_8(s)$. Applying $(D^2 + 11D + 24)$ to the order-$u^8$ distance relation $a_e^2 h_{4,e}(s) = 2 b_e^T Q_8(s) Q_0^T b_e + b_e^T Q_4 Q_4^T b_e$ (noting $D(Q_4 Q_4^T) = 0$), contracting against $\nu_e$ first, and then invoking trace cyclicity $\operatorname{tr}(B_0^2 P B_0) = \operatorname{tr}(B_0^3 P) = T_3$ exactly as in Lemma S.3 yields
   $$(D^2 + 11D + 24) X_h(s) = \left(-50\cdot\frac{25}{4} + 24\cdot\frac{625}{16}\right) T_3 - 50\cdot\frac{2}{25}\left(-\frac{3}{2} X_h(s) + \frac{15}{8} Y_c(s)\right) = 625 T_3 + 6 X_h(s) - \frac{15}{2} Y_c(s),$$
   where $X_h(s) := \sum_{e\in E} w_e h_{4,e}(s)$ and $Y_c(s) := \sum_{e\in E} w_e c_e(s)^2$. Under the constant-potential condition $U^{[2]}(s) = -\frac{1}{2} X_h(s) + \frac{3}{8} Y_c(s) \equiv 0$, we have $X_h(s) = \frac{3}{4} Y_c(s)$. Substituting $X_h = \frac{3}{4} Y_c$ and multiplying by $4$ gives
   $$(3 D^2 + 33 D + 84)\sum_{e \in E} w_e c_e(s)^2 = 2500 T_3 = 2500 \det(B_0)\, I_0. \tag{S.19}$$
3. **Vanishing of $\widetilde c$ via symmetry of $L - W$.** Because the right-hand side of (S.19) is constant in $s$ (whether or not $\det(B_0) I_0$ vanishes) and the constant term $84$ of the differential operator $3D^2 + 33D + 84$ is nonzero, the unique polynomial solution $Y_c(s) = \sum_{e\in E} w_e c_e(s)^2$ is constant in $s$. Expanding $Y_c(s)$ using (S.18) and $\sum_{e\in E} w_e = \mathbf{1}^T W \mathbf{1} = 0$ gives
   $$Y_c(s) = \sum_{e\in E} w_e\big((c_0 + \widetilde c s) + \widetilde c v_e\big)^2 = 2\widetilde c(c_0 + \widetilde c s)\, w^T v + \widetilde c^{\,2} v^T W v,$$
   whence
   $$\frac{d}{ds}\sum_{e \in E} w_e c_e(s)^2 = 2\widetilde c^{\,2}\, w^T v = 0. \tag{S.20}$$
   We claim that $w^T v \neq 0$. Indeed, from (S.18) we have $(L - W) v = \frac{7}{6} W\mathbf{1} = \frac{7}{6} w$, and $L - W$ is a complex symmetric matrix whose kernel is $\ker(L - W) = \ker(P_* - I) = \operatorname{span}\{\mathbf{1}\}$. If $w^T v = 0$, then $(Wv)^T \mathbf{1} = w^T v = 0$, so $W v$ is orthogonal (under the standard nondegenerate bilinear pairing) to $\ker((L - W)^T) = \ker(L - W)$. Hence $W v \in \operatorname{im}(L - W)$, so there exists $v_2 \in \mathbb{C}^{|E|}$ with $(L - W) v_2 = W v$, i.e. $(P_* - I) v_2 = v$, giving $(P_* - I)^2 v_2 = \frac{7}{6}\mathbf{1} \neq 0$ and $(P_* - I)^3 v_2 = 0$. This yields a Jordan chain of length $3$ at eigenvalue $1$, contradicting the assumption that eigenvalue $1$ has algebraic multiplicity $2$. Therefore $w^T v \neq 0$, and (S.20) forces $\widetilde c = 0$. Thus the order-eight obstruction eliminates every nonzero logarithmic generalized component $\widetilde c$, leaving only the common constant mode $c_0 \mathbf{1}$. $\square$

---

## S.3 Exclusions of $P_3$, $P_4$, and $C_4$

### S.3.1 Elementary Leading Exclusions of $P_3$ and $P_4$

**Proposition S.6.** *No finite-limit $\rho = 2/5$ expansion (S.4) with $U^{[-2]} = 0$ exists for the null graphs $P_3$ or $P_4$ for any strictly positive masses.*

*Proof.*
- **Case $P_3$:** Let the null edges be $01, 12$ with limiting edge vectors $e_1 := q_1(t_*) - q_0(t_*)$, $e_2 := q_2(t_*) - q_1(t_*)$ ($e_1^T e_1 = e_2^T e_2 = 0$, $g := e_1^T e_2 \neq 0$ since the vertices are not collinear on an isotropic line) and leading lengths $a_{01} = a, a_{12} = b \in \mathbb{C}^*$. Equation (S.2) gives
  $$a^2 = 2 e_1^T e_{1,4} = -\frac{25}{2}\frac{m_2}{b^3} g, \qquad b^2 = 2 e_2^T e_{2,4} = -\frac{25}{2}\frac{m_0}{a^3} g.$$
  Dividing the two identities gives $a^2 / b^2 = (m_2 a^3)/(m_0 b^3)$, hence $b / a = m_2 / m_0 > 0$. Substituting $m_2 / b = m_0 / a$ into $U^{[-2]}$ yields
  $$U^{[-2]} = \frac{m_0 m_1}{a} + \frac{m_1 m_2}{b} = m_1\!\left(\frac{m_0}{a} + \frac{m_2}{b}\right) = \frac{2 m_0 m_1}{a} \neq 0,$$
  a contradiction.
- **Case $P_4$:** Let the null edges be $01, 12, 23$ with limiting edge vectors $e_1, e_2, e_3$, leading lengths $a, b, c \in \mathbb{C}^*$, and inner products $g_1 := e_1^T e_2$, $g_2 := e_2^T e_3$. By (S.2),
  $$a^2 = -\frac{25}{2}\frac{m_2}{b^3} g_1, \qquad c^2 = -\frac{25}{2}\frac{m_1}{b^3} g_2, \qquad b^2 = -\frac{25}{2}\!\left(\frac{m_0}{a^3} g_1 + \frac{m_3}{c^3} g_2\right).$$
  Eliminating $g_1, g_2$ gives $b^2 = \frac{m_0 b^3}{m_2 a} + \frac{m_3 b^3}{m_1 c}$, so $\frac{1}{b} = \frac{m_0}{m_2 a} + \frac{m_3}{m_1 c}$. Substituting into $U^{[-2]}$ yields
  $$U^{[-2]} = \frac{m_0 m_1}{a} + \frac{m_1 m_2}{b} + \frac{m_2 m_3}{c} = \frac{2 m_1 m_2}{b} \neq 0,$$
  a contradiction. $\square$

### S.3.2 Universal $C_4$ Obstruction

Index the four cycle vertices $0, 1, 2, 3$ and cycle edges $e_i := (i, i+1)$ cyclically modulo $4$, with leading lengths $a_i \in \mathbb{C}^*$, weights $w_i := m_i m_{i+1}/a_i$, $\nu_i := m_i m_{i+1}/a_i^3$, and non-null diagonal squared distances $D_i := s_{i, i+2}(t_*) \neq 0$ (so $D_0 = D_2$ and $D_1 = D_3$). Define the positive mass ratios
$$a := \frac{m_1}{m_3} > 0, \qquad b := \frac{m_2}{m_0} > 0, \qquad \Phi_5(x, y) := x^4 + x^3 y + x^2 y^2 + x y^3 + y^4.$$

**Theorem S.7 ($C_4$ Resonance Obstruction).** *For arbitrary strictly positive masses $m_0, m_1, m_2, m_3 > 0$, arbitrary $\mathbf{L} \in \mathbb{C}^3$, and any $I_0 \neq 0$ (inherited from a real trajectory, where $I_0 > 0$), no finite-limit $\rho = 2/5$ expansion (S.4) on $C_4$—either pure power-series or within the logarithmic resonance class (S.14)—satisfies $U(u) \equiv U_0$ and $I(u) \equiv I_0$.*

*Proof.* Set $t_i := -\frac{25}{4}\frac{\nu_i \nu_{i+1} D_i}{m_{i+1}}$ for $i \in \mathbb{Z}/4\mathbb{Z}$. Because the inner product of adjacent cycle edge vectors satisfies $2(q_{i+1}-q_i)^T(q_{i+2}-q_{i+1}) = s_{i,i+2}(t_*) = D_i$ (as the cycle edges are null), multiplying the leading squared-distance equation (S.2) for edge $i$ by $\nu_i$ gives the cyclic linear system
$$w_i = t_{i-1} + t_i \qquad (i \in \mathbb{Z}/4\mathbb{Z}). \tag{S.21}$$
Summing with alternating signs gives $w_0 - w_1 + w_2 - w_3 = 0$; combining this with $U^{[-2]} = w_0 + w_1 + w_2 + w_3 = 0$ immediately forces opposite-edge cancellation:
$$w_2 = -w_0, \qquad w_3 = -w_1. \tag{S.22}$$
Using $w_i = m_i m_{i+1}/a_i$ and $\nu_i = w_i^3 / (m_i m_{i+1})^2$, equation (S.22) implies
$$\frac{\nu_2}{\nu_0} = -\frac{m_0^2 m_1^2}{m_2^2 m_3^2}, \qquad \frac{\nu_3}{\nu_1} = -\frac{m_1^2 m_2^2}{m_3^2 m_0^2},$$
and since $D_2 = D_0$ and $D_3 = D_1$, taking the ratios $t_2/t_0$ and $t_3/t_1$ yields
$$t_2 = \left(\frac{m_1}{m_3}\right)^5 t_0 = a^5 t_0, \qquad t_3 = \left(\frac{m_2}{m_0}\right)^5 t_1 = b^5 t_1. \tag{S.23}$$
Substituting (S.23) into $w_0 + w_2 = t_3 + t_0 + t_1 + t_2 = (1 + a^5) t_0 + (1 + b^5) t_1 = 0$ solves uniquely for
$$t_1 = -\frac{1 + a^5}{1 + b^5}\, t_0,$$
and plugging back into (S.21) gives
$$w_0 = \frac{1 - (ab)^5}{1 + b^5}\, t_0, \qquad w_1 = \frac{b^5 - a^5}{1 + b^5}\, t_0. \tag{S.24}$$
Because $a_i \in \mathbb{C}^*$ and $D_i \neq 0$, we have $w_0, w_1, t_0 \in \mathbb{C}^*$. Equation (S.24) therefore **directly excludes** all three exceptional mass loci at leading order:
- $ab = 1$ forces $w_0 = 0$;
- $a = b$ forces $w_1 = 0$;
- $a = b = 1$ forces $w_0 = w_1 = 0$.

Furthermore, dividing $t_1 / t_0 = -(1 + a^5)/(1 + b^5)$ yields the strictly positive diagonal squared-distance ratio
$$\frac{D_0}{D_1} = \frac{m_1^3 m_3^3 (m_0^5 + m_2^5)}{m_0^3 m_2^3 (m_1^5 + m_3^5)} > 0,$$
which rules out the degenerate coplanar relation $D_0 + D_1 = 0$.

Away from the already-excluded loci ($ab \neq 1$ and $a \neq b$), the symmetric matrix $L$ of (S.15) has cyclic off-diagonal entries $L_{i, i+1} = t_i$ and zero diagonal and opposite entries. Direct evaluation gives $\det(\lambda I - P_*) = (\lambda - 1)^2(\lambda + 1)^2$ (so eigenvalue $1$ has algebraic multiplicity $2$ with $\ker(P_* - I) = \operatorname{span}\{\mathbf{1}\}$), together with the explicit nonvanishing Jordan-chain pairing
$$w^T v = \frac{14 t_0 (a^5 - b^5)\big((ab)^5 - 1\big)}{3(1 + a^5)(1 + b^5)^2} = \frac{14 w_0 w_1}{3 t_0 (1 + a^5)} \neq 0.$$
*(In coordinate form, the complex rational denominator of the $2\times 2$ Jordan block is $J_{\mathrm{den}} = -\frac{m_0 m_1 (m_0^5 + m_2^5)(m_1^5 + m_3^5)}{a_0((m_0 m_3)^5 - (m_1 m_2)^5)}$, whose real polynomial factor $(m_0^5 + m_2^5)(m_1^5 + m_3^5)$ is strictly positive for all $m \in \mathbb{R}_{>0}^4$, while $J_{\mathrm{den}}$ itself is a nonzero complex quantity away from $ab = 1$.)* By Lemma S.5, any logarithmic mode vanishes identically ($\widetilde c = 0$), leaving only the common power mode $c_e = c$.

By Lemma S.3 (equation (S.8)) and the weighted matrix-tree theorem for the four spanning trees of $C_4$,
$$\det(B_0) = \frac{M}{m_0 m_1 m_2 m_3}\sum_{T \text{ spanning tree of } C_4}\prod_{e \in T} \nu_e = \frac{M}{m_0 m_1 m_2 m_3}\big(\nu_0\nu_1\nu_2 + \nu_1\nu_2\nu_3 + \nu_2\nu_3\nu_0 + \nu_3\nu_0\nu_1\big).$$
Substituting (S.22) and the ratio $w_1 / w_0 = (b^5 - a^5)/(1 - (ab)^5)$ from (S.24), a direct algebraic simplification expresses $U^{[2]} / I_0 = -\frac{625}{36}\det(B_0)$ as a strictly nonzero prefactor times the sixteen-term polynomial
$$G(a, b) := (a^{17} + 1)(b^{17} + 1) - (a^{15} + a^2)(b^{15} + b^2) - 3(a^{12} + a^5)(b^{12} + b^5) + 3(a^{10} + a^7)(b^{10} + b^7).$$
Elementary regrouping yields the exact positivity factorization
$$G(a, b) = \big((ab)^2 - 1\big)\big((ab)^5 - 1\big)^3 + (a^2 - b^2)(a^5 - b^5)^3 = (ab - 1)^4(ab + 1)\Phi_5(ab, 1)^3 + (a - b)^4(a + b)\Phi_5(a, b)^3. \tag{S.25}$$
For all $a, b > 0$, both summands in (S.25) are manifestly nonnegative and vanish simultaneously if and only if $ab = 1$ and $a = b$, i.e., $a = b = 1$ (already excluded at leading order). Hence $G(a, b) > 0$, forcing $\det(B_0) \neq 0$ and $U^{[2]} \neq 0$ (equivalently $I^{[12]} = \frac{25}{42} U^{[2]} \neq 0$) for every $m \in \mathbb{R}_{>0}^4$ and every $\mathbf{L} \in \mathbb{C}^3$. $\square$

---

## S.4 Generic and Exceptional $K_{1,3}$ Star

Let the null star $K_{1,3}$ have central vertex $0$ (mass $m_0$) and leaf vertices $1, 2, 3$ (masses $m_1, m_2, m_3 > 0$), null edges $0k$ ($k = 1, 2, 3$) with leading lengths $a_k \in \mathbb{C}^*$, and rescaled weights
$$p_k := \frac{m_k}{a_k} \in \mathbb{C}^*, \qquad w_k = m_0 p_k, \qquad p_1 + p_2 + p_3 = 0 \quad (\text{from } U^{[-2]} = m_0(p_1 + p_2 + p_3) = 0). \tag{S.26}$$
By the weighted matrix-tree theorem for the unique spanning tree $K_{1,3}$,
$$\det(B_0) = \frac{m_0^2 M}{a_1^3 a_2^3 a_3^3} \neq 0. \tag{S.27}$$

### S.4.1 Generic $K_{1,3}$ Locus ($p_1^2 + p_1 p_2 + p_2^2 \neq 0$)

**Theorem S.8 (Generic $K_{1,3}$ Obstruction).** *For arbitrary strictly positive masses $m_0, m_1, m_2, m_3 > 0$, arbitrary $\mathbf{L} \in \mathbb{C}^3$, and $I_0 \neq 0$, no finite-limit $\rho = 2/5$ expansion (S.4) on $K_{1,3}$ with $p_1^2 + p_1 p_2 + p_2^2 \neq 0$—either pure power-series or within the logarithmic class (S.14)—satisfies $I(u) \equiv I_0$ and $U(u) \equiv U_0$.*

*Proof.* On $K_{1,3}$, the symmetric matrix $L$ of (S.15) has zero diagonal and off-diagonal entries $L_{ij} = -w_k$ for $\{i, j, k\} = \{1, 2, 3\}$ (since $L\mathbf{1} = W\mathbf{1}$ and $w_1 + w_2 + w_3 = 0$). Direct computation gives $\det(\lambda I - P_*) = (\lambda - 1)^2(\lambda + 2)$, and the order-$6$ resonance polynomial factors as
$$\det\!\big((D^2 + 7D + 6)I - 6 P_*\big) = D^2 (D + 7)^2 (D^2 + 7D + 18),$$
giving the double root at $D = 0$ (eigenvalue $1$ of $P_*$ with algebraic multiplicity $2$), the conjugate shift $D = -7$, and the nonreal algebraic pair $D = (-7 \pm i\sqrt{23})/2$ (exponents $n = 6 + D = (5 \pm i\sqrt{23})/2$). Away from the rank-drop locus $p_1^2 + p_1 p_2 + p_2^2 = 0$, $\ker(P_* - I) = \operatorname{span}\{\mathbf{1}\}$ is one-dimensional and solving $(P_* - I)v = \frac{7}{6}\mathbf{1}$ yields the explicit nonvanishing pairing
$$w^T v = -\frac{7 m_0 p_1 p_2 p_3}{2(p_1^2 + p_1 p_2 + p_2^2)} \neq 0, \qquad [s^1] U^{[2]}(s) = \frac{7}{6}\widetilde c^{\,2}\, w^T v = -\frac{49 m_0 p_1 p_2 p_3}{12(p_1^2 + p_1 p_2 + p_2^2)}\,\widetilde c^{\,2} \neq 0 \quad (\text{when } \widetilde c \neq 0).$$
By Lemma S.5, any logarithmic mode vanishes ($\widetilde c = 0$), leaving only the common power mode $c_k = c$. Lemma S.3 (equation (S.8)) and (S.27) then give
$$U^{[2]} = -\frac{625 m_0^2 M}{36 a_1^3 a_2^3 a_3^3}\, I_0 \neq 0, \qquad I^{[12]} = \frac{25}{42} U^{[2]} \neq 0,$$
contradicting $U(u) \equiv U_0$. $\square$

### S.4.2 Exceptional Cube-Root Locus ($p_1^2 + p_1 p_2 + p_2^2 = 0$)

When $p_1^2 + p_1 p_2 + p_2^2 = 0$ and $p_1 + p_2 + p_3 = 0$, let $\omega \in \mathbb{C}$ be a primitive cube root of unity ($\omega^2 + \omega + 1 = 0$) and set $\xi := (\xi_1, \xi_2, \xi_3) = (1, \omega, \omega^2)$. Up to leaf relabeling and conjugation $\omega \leftrightarrow \omega^2$,
$$p_k = \lambda \xi_k, \qquad a_k = \lambda^{-1} m_k \xi_k^{-1} \qquad (\lambda \in \mathbb{C}^*, \; k = 1, 2, 3). \tag{S.28}$$
At this rank-drop locus, the $u^6$ resonance eigenspace becomes two-dimensional:
$$c_k = c + d \xi_k^{-1} \qquad (k = 1, 2, 3; \; c, d \in \mathbb{C}), \tag{S.29}$$
satisfying the exact character sums
$$\sum_{k=1}^3 p_k c_k = 3 \lambda d, \qquad \sum_{k=1}^3 p_k c_k^2 = 6 \lambda c d, \qquad \sum_{k=1}^3 p_k c_k^3 = 9 \lambda c^2 d. \tag{S.30}$$

#### Relative-Edge Formulation and Non-Null Square Roots

Work in the $3\times 3$ relative-edge matrix $E(u) \in \mathbb{C}^{3\times 3}$ whose rows are $e_k(u) := q_k(u) - q_0(u)$ ($k = 1, 2, 3$), with relative mass metric
$$(M_E)_{kl} := m_k \delta_{kl} - \frac{m_k m_l}{M}, \qquad \det(M_E) = \frac{m_0 m_1 m_2 m_3}{M} > 0, \tag{S.31}$$
so that $I(u) = \operatorname{tr}(M_E E(u) E(u)^T)$ and zero angular momentum $\mathbf{L} = 0$ corresponds to symmetry of $E(u)^T M_E \dot E(u)$ (equivalently, at leading velocity order $u^0$, symmetry of $S_5 := M_E T_5$ below). Writing $G_0 := E_0 E_0^T$ for the limiting edge Gram matrix, the leading balance (S.2) determines $G_0$ uniquely:
$$G_{0,kk} = 0, \qquad G_{0,ij} = -\frac{2}{25}\lambda^{-5} m_i^2 m_j^2 \xi_k \qquad (\{i, j, k\} = \{1, 2, 3\}), \tag{S.32}$$
with exact determinant and leading moment of inertia
$$\det(G_0) = -\frac{16 \lambda^{-15}}{15625} m_1^4 m_2^4 m_3^4 \neq 0, \qquad I_0 = \operatorname{tr}(M_E G_0) = \frac{4 \lambda^{-5}}{25 M}\big(m_2^3 m_3^3 + \omega m_1^3 m_3^3 + \omega^2 m_1^3 m_2^3\big). \tag{S.33}$$

1. **Unconditional Equal-Leaf Exclusion ($m_1 = m_2 = m_3$).** Because $1, \omega, \omega^2$ are equally spaced by $120^\circ$ in $\mathbb{C}$ and $m_1, m_2, m_3 > 0$, we have $I_0 = 0 \iff m_1 = m_2 = m_3$. Thus equal leaf masses are excluded unconditionally for every $m_0 > 0$ and every $\mathbf{L} \in \mathbb{C}^3$.
2. **Non-Null Square Roots.** For unequal leaves ($I_0 \neq 0$), normalize the complex scale to $\lambda = 1$ without loss of generality by homogeneity. For each non-null leaf pair $(i, j)$ with complementary leaf index $k$, the limiting squared distance is
   $$r_{ij}(t_*)^2 = (e_i - e_j)^T (e_i - e_j)\big|_{t_*} = -2 G_{0,ij} = \frac{4}{25} m_i^2 m_j^2 \xi_k.$$
   Because $(\xi_k^2)^2 = \xi_k^4 = \xi_k$ in $\mathbb{Q}(\omega)$ (whereas $\xi_k^2 \neq \xi_k$ for $\xi_k \in \{\omega, \omega^2\}$), the eight compatible square-root branches $\sigma = (\sigma_1, \sigma_2, \sigma_3) \in \{\pm 1\}^3$ are
   $$r_{ij}(t_*) = \sigma_k \frac{2}{5} m_i m_j \xi_k^2 \qquad (\{i, j, k\} = \{1, 2, 3\}). \tag{S.34}$$
   (Explicitly: $r_{12}(t_*) = \sigma_3 \frac{2}{5} m_1 m_2 \omega$, $r_{13}(t_*) = \sigma_2 \frac{2}{5} m_1 m_3 \omega^2$, and $r_{23}(t_*) = \sigma_1 \frac{2}{5} m_2 m_3$.)
3. **Full Constant Potential and Kinetic Cross-Term.** Because $\det(G_0) \neq 0$, $E_0 \in \mathrm{GL}_3(\mathbb{C})$ is invertible and we parameterize the trajectory by the matrix transfer series $E(u) = T(u) E_0$ with
   $$T(u) = I_3 + T_4 u^4 + T_5 u^5 + T_6 u^6 + T_7 u^7 + T_8 u^8 + T_9 u^9 + T_{10} u^{10} + T_{11} u^{11} + \dots, \tag{S.35}$$
   satisfying Newton's equation $\ddot{T}(u) = F(u) T(u)$, where $F(u) = F_{-6} u^{-6} + F_{-4} u^{-4} + F_{-3} u^{-3} + F_{-2} u^{-2} + F_{-1} u^{-1} + F_0 + F_1 u + \dots$ has null-edge part
   $$(F_{\mathrm{null}}(W))_{kl} = -m_0 W_k \delta_{kl} - m_l W_l, \qquad W_{-6,k} := a_k^{-3} = m_k^{-3}. \tag{S.36}$$
   Here $T_4 = -\frac{25}{4} F_{-6}$. At order $u^8$, Lemma S.3 together with (S.27) and (S.30) gives
   $$U^{[2]} = \frac{7}{2} m_0 c d - \frac{625}{36}\det(B_0)\, I_0 = 0 \implies d = \frac{K}{c}, \qquad K := \frac{625 m_0 M}{126 m_1^3 m_2^3 m_3^3}\, I_0 \neq 0, \tag{S.37}$$
   forcing $c \neq 0$ and $d \neq 0$. Expanding the null edges $m_0 m_k / r_{0k}(u) = m_0 p_k u^{-2} - \frac{1}{2} m_0 p_k c_k + O(u)$ and invoking the first identity of (S.30) produces the **exact full constant potential**:
   $$U^{[0]} = U^{[0]}_{\mathrm{nonnull}} - \frac{3}{2} m_0 d = U^{[0]}_{\mathrm{nonnull}} - \frac{3 m_0 K}{2 c}, \qquad U^{[0]}_{\mathrm{nonnull}} := \sum_{1 \le i < j \le 3} \frac{m_i m_j}{r_{ij}(t_*)} = \frac{5}{2}\sum_{k=1}^3 \sigma_k \xi_k. \tag{S.38}$$
   Notice that on the two equal-sign branches $\sigma = \pm(1, 1, 1)$, $U^{[0]}_{\mathrm{nonnull}} = \pm\frac{5}{2}(1 + \omega + \omega^2) = 0$, yet the full constant potential $U^{[0]} = -\frac{3 m_0 K}{2 c}$ is **strictly nonzero**.

#### General-Mass Recurrence, Admissible Denominators, and Complete Proof of Uniform Degree Bounds

At each order $n \in \{7, 8, 9, 10, 11\}$, combining $\frac{n(n-5)}{25} T_n = [u^{n-10}](F T)$ with the squared-distance equation $a_k^2 h_{n-4,k} = 2(T_n G_0)_{kk} + \sum_{a+b=n,\,a,b\ge 4} (T_a G_0 T_b^T)_{kk}$ yields a linear system for $(h_{n-4,1}, h_{n-4,2}, h_{n-4,3})$ whose normalized $3\times 3$ coefficient matrix $M_{n,\mathrm{norm}}$ has the **mass-independent** determinant
$$\det(M_{n,\mathrm{norm}}) = \frac{(n - 6)^2(n + 1)^2(n^2 - 5n + 12)}{n^3(n - 5)^3} \neq 0 \qquad (n \ge 7), \tag{S.39}$$
evaluating to $208/343$, $27/32$, $25/27$, $15004/15625$, and $1300/1331$ at $n = 7, 8, 9, 10, 11$, respectively. In particular, at $n = 7$ the system is homogeneous (since $T_1 = T_2 = T_3 = 0$), forcing $h_{3,k} = 0$, $F_{-3} = 0$, and $T_7 = 0$ identically for all positive masses.

Imposing $\mathbf{L} = 0$ forces $S_5 := M_E T_5$ to be symmetric ($6$ complex variables). Ordering the six symmetric coordinates as $(S_{11}, S_{22}, S_{33}, S_{12}, S_{13}, S_{23})$ and dividing the three radial constraints $s_{k,5} = 2(T_5 G_0)_{kk} = 0$ ($k = 1, 2, 3$) and $I^{[5]} = 2\operatorname{tr}(S_5 G_0) = 0$ by their common factor $2$, the $4\times 4$ minor on columns $(S_{11}, S_{22}, S_{33}, S_{12})$ has exact determinant
$$\det(A_{5,4\times 4}) = \frac{\det(G_0)}{m_0^3}\cdot 2 G_{0,12} = -\frac{64 m_1^6 m_2^6 m_3^4 (1 + \omega)}{390625 m_0^3} \neq 0 \qquad \forall m \in \mathbb{R}_{>0}^4, \tag{S.40}$$
leaving a $2$-parameter family in $T_5$ (independent of $c, d$). At order $u^9$, $T_9 = \frac{25}{36}(F_{-6} T_5 + F_{-1})$ and $h_{5,k}$ are homogeneous linear in $T_5$ and completely independent of $(c, d)$, and imposing $U^{[3]} = -\frac{1}{2}\sum_{k=1}^3 w_k h_{5,k} = 0$ leaves—away from a Zariski-closed mass divisor $D_{U_3}(m) = 0$—a single free amplitude $\alpha \in \mathbb{C}$ in $T_5$.

The constant kinetic energy coefficient is $[u^0](2T) = \operatorname{tr}(M_E T_5 G_0 T_5^T) + \frac{48}{25}\operatorname{tr}(M_E T_4 G_0 T_6^T)$. Direct symbolic evaluation over $\mathbb{Q}(\omega)(m_0, m_1, m_2, m_3)$ verifies the universal cross-term identity
$$\frac{48}{25}\operatorname{tr}(M_E T_4 G_0 T_6^T) \equiv 18 m_0 d \qquad \forall m \in \mathbb{R}_{>0}^4, \tag{S.41}$$
together with the Lagrange–Jacobi identity $I^{[10]} \equiv 2T^{[0]} - U^{[0]}$. Writing $\operatorname{tr}(M_E T_5 G_0 T_5^T) = q_5(m)\alpha^2$, away from the Zariski-closed divisor $q_5(m) = 0$ the virial condition $I^{[10]} = 2T^{[0]} - U^{[0]} = 0$ uniquely determines $\alpha^2$:
$$q_5(m)\alpha^2 = U^{[0]}_{\mathrm{nonnull}} - \frac{39}{2} m_0 d = U^{[0]}_{\mathrm{nonnull}} - \frac{39 m_0 K}{2 c} \implies \alpha^2 = \frac{H_\sigma(c)}{c}, \qquad H_\sigma(c) := \frac{U^{[0]}_{\mathrm{nonnull}}\, c - \frac{39}{2} m_0 K}{q_5(m)}. \tag{S.42}$$
Notice the exact coefficient $39/2 = 18 + 3/2$ combining (S.38) and (S.41).

**Lemma S.9 (General-Mass Uniform Degree Bounds and $\alpha = 0$ Branch Structure).** *On the Zariski-open mass domain $\{I_0(m) D_{U_3}(m) q_5(m) \neq 0\} \subset \mathbb{R}_{>0}^4$ and for every sign choice $\sigma \in \{\pm 1\}^3$, substituting $d = K/c$ and $\alpha^2 = H_\sigma(c)/c$ into $U^{[4]}$ and $U^{[5]}/\alpha$ yields polynomials*
$$F_\sigma(c) := c\, U^{[4]}, \qquad G_\sigma(c) := c\, U^{[5]}/\alpha, \qquad H_\sigma(c) := c\,\alpha^2 \in \mathbb{Q}(\omega)(m_0, m_1, m_2, m_3)[c] \tag{S.43}$$
*with uniform degree bounds*
$$\deg_c F_\sigma \le 2, \qquad \deg_c G_\sigma \le 1, \qquad \deg_c H_\sigma \le 1. \tag{S.44}$$
*Moreover, on the two equal-sign branches $\sigma = \pm(1, 1, 1)$, $H_\sigma(c) = -\frac{39 m_0 K}{2 q_5(m)}$ is a nonzero constant ($\deg_c H_\sigma = 0$), unconditionally excluding $\alpha = 0$ on $\{I_0 q_5 \neq 0\}$; on the six mixed-sign branches, $\alpha = 0$ forces the unique root $c_* = \frac{39 m_0 K}{2 U^{[0]}_{\mathrm{nonnull}}} \neq 0$, which is excluded precisely when $F_\sigma(c_*) \neq 0$ (equivalently $\operatorname{Res}_c(F_\sigma, H_\sigma) \neq 0$).*

*Proof.*
1. **Bound $\deg_c H_\sigma \le 1$ and $\alpha = 0$ branch:** Immediate from (S.42), with $U^{[0]}_{\mathrm{nonnull}} = 0$ on $\sigma = \pm(1, 1, 1)$ and $U^{[0]}_{\mathrm{nonnull}} \neq 0$ on all six mixed-sign branches (since $\pm 1 \pm \omega \pm \omega^2 \neq 0$ when the three signs are not all equal).
2. **Bound $\deg_c F_\sigma \le 2$ (cubic collapse in $U^{[4]}$):** In $T_{10} = \frac{1}{2}(F_{-6} T_6 + F_{-4} T_4 + F_0)$ and $a_k^2 h_{6,k} = 2(T_{10} G_0)_{kk} + 2(T_4 G_0 T_6^T)_{kk} + (T_5 G_0 T_5^T)_{kk}$, every source term falls into one of four $(c, d)$-homogeneity classes:
   - Terms linear in $(c, d)$ (from $F_{-6} T_6$, $F_{-4} T_4$, $T_4 G_0 T_6^T$, and $c_k h_{4,k}^{(\mathrm{const})}$): since $d = K/c$, these span $\{c, c^{-1}\}$.
   - Terms proportional to $\alpha^2 = H_\sigma(c)/c$ (from $T_5 G_0 T_5^T$): these span $\{1, c^{-1}\}$.
   - Non-null force and potential terms ($F_0^{\mathrm{nn}}$ and $U^{[4]}_{\mathrm{nonnull}} = -\frac{1}{2}\sum_{i<j} m_i m_j s_{ij,4} / r_{ij}(t_*)^3$): independent of $(c, d)$, spanning $\{1\}$.
   - The homogeneous cubic null terms arising from $c_k h_{4,k}^{(\mathrm{quad})}$ and $c_k^3$ in $W_0$ and $U^{[4]}_{\mathrm{null}} = \sum_{k=1}^3 w_k(-\frac{1}{2} h_{6,k} + \frac{3}{4} c_k h_{4,k} - \frac{5}{16} c_k^3)$.
   Solving the quadratic part of the order-$8$ linear system for arbitrary $(m_0, m_1, m_2, m_3)$ yields the exact mass-independent formula
   $$h_{4,k}^{(\mathrm{quad})} = -\frac{5}{12}\big(c^2 + 2 c d \xi_k^{-1} - d^2 \xi_k^{-2}\big) \qquad (k = 1, 2, 3),$$
   and solving the resulting homogeneous cubic order-$10$ linear system gives the universal mass-independent identity
   $$U^{[4]}_{\mathrm{cubic}} = -\frac{35}{44}\sum_{k=1}^3 w_k c_k^3 = -\frac{35}{44}\big(9 m_0 c^2 d\big) = -\frac{315}{44} m_0 K c \in \operatorname{span}\{c\}$$
   (using the third identity of (S.30) and $d = K/c$). Every term of $U^{[4]}$ therefore lies in $\operatorname{span}_{\mathbb{Q}(\omega)(m)}\{c, 1, c^{-1}\}$, proving $F_\sigma(c) = c U^{[4]} \in \mathbb{Q}(\omega)(m)[c]$ with $\deg_c F_\sigma \le 2$.
3. **Bound $\deg_c G_\sigma \le 1$ (general-mass common-shift cancellation in $U^{[5]}/\alpha$):** Because $T_1 = T_2 = T_3 = T_7 = 0$ and $F_{-5} = F_{-3} = 0$, the exact order-$11$ equations are
   $$T_{11} = \frac{25}{66}\big(F_{-4} T_5 + F_1\big), \qquad a_k^2 h_{7,k} = 2(T_{11} G_0)_{kk} + 2(T_5 G_0 T_6^T)_{kk},$$
   with $W_{1,k} = W_{-6,k}(-\frac{3}{2} h_{7,k} + \frac{15}{4} c_k h_{5,k})$, $U^{[5]}_{\mathrm{null}} = \sum_{k=1}^3 w_k(-\frac{1}{2} h_{7,k} + \frac{3}{4} c_k h_{5,k})$, and $U^{[5]}_{\mathrm{nonnull}} = -\frac{1}{2}\sum_{i<j} m_i m_j s_{ij,5} / r_{ij}(t_*)^3$. Because $T_5$ and $h_{5,k}$ are homogeneous linear in $\alpha$ and independent of $(c, d)$, while $F_{-4}$ and $T_6 = \frac{25}{6} F_{-4}$ are homogeneous linear in $(c, d)$ and independent of $\alpha$, we obtain $U^{[5]}/\alpha = \beta_1 c + \beta_0 + \beta_{-1} c^{-1}$, where $\beta_1$ comes exclusively from the pure common shift $c_k = c$ ($d = 0$) in the null equations.

   To prove $\beta_1 \equiv 0$ identically for all $(m_0, m_1, m_2, m_3)$, contract against $\nu_k := w_k / a_k^2 = m_0 p_k / a_k^2$ and set $X_5 := \sum_k w_k h_{5,k} = -2 U^{[3]}$ and $Q_5 := \sum_k \nu_k \cdot 2(T_4 G_0 T_5^T)_{kk}$. Direct symbolic evaluation for general positive masses establishes two universal contraction identities:
   $$\sum_{k=1}^3 \nu_k \cdot 2\big(F_{\mathrm{null}}(-\tfrac{3}{2} h W_{-6}) G_0\big)_{kk} = \frac{6}{25}\sum_{k=1}^3 w_k h_k \qquad (\text{for arbitrary } h \in \mathbb{C}^3), \tag{S.45}$$
   $$\sum_{k=1}^3 \nu_k \cdot 2\big(F_{-6} T_5 G_0\big)_{kk} = -\frac{4}{25}\, Q_5 \qquad (\text{for every } T_5 \text{ with } M_E T_5 \text{ symmetric}). \tag{S.46}$$
   Contracting the order-$9$ equation $a_k^2 h_{5,k} = 2\cdot\frac{25}{36}((F_{-6} T_5 + F_{-1}) G_0)_{kk} + 2(T_4 G_0 T_5^T)_{kk}$ against $\nu_k$ and applying (S.45)–(S.46) gives
   $$X_5 = \frac{25}{36}\left(-\frac{4}{25} Q_5 + \frac{6}{25} X_5\right) + Q_5 \implies \frac{5}{6} X_5 = \frac{8}{9} Q_5.$$
   Hence $U^{[3]} = 0 \iff X_5 = 0 \iff Q_5 = 0$. Now restrict to the pure common shift $c_k = c$ ($d = 0$), under which $F_{-4}^{(c)} = -\frac{3}{2} c F_{-6}$ and $T_6^{(c)} = \frac{25}{6} F_{-4}^{(c)} = -\frac{25}{4} c F_{-6} = c T_4$. Contracting the pure-$c$ order-$11$ equation against $\nu_k$ and setting $X_7^{(c)} := \sum_k w_k h_{7,k}^{(c)}$ gives
   $$X_7^{(c)} = \frac{25}{66}\left(-\frac{3}{2} c\!\left(-\frac{4}{25} Q_5\right) + \frac{6}{25} X_7^{(c)} - \frac{5}{2}\cdot\frac{6}{25} c X_5\right) + c Q_5 \implies \frac{10}{11} X_7^{(c)} = \frac{12}{11} c Q_5 - \frac{5}{22} c X_5 = 0$$
   (using $\frac{25}{66}(-\frac{5}{2})\frac{6}{25} = -\frac{15}{66} = -\frac{5}{22}$, together with $X_5 = Q_5 = 0$). Therefore $X_7^{(c)} = 0$, and
   $$\beta_1 = \frac{1}{\alpha}\left(-\frac{1}{2} X_7^{(c)} + \frac{3}{4} c X_5\right)\bigg|_{c=1} \equiv 0 \qquad \forall m \in \mathbb{R}_{>0}^4.$$
   Consequently $U^{[5]}/\alpha \in \operatorname{span}_{\mathbb{Q}(\omega)(m)}\{1, c^{-1}\}$, proving $G_\sigma(c) = c U^{[5]}/\alpha \in \mathbb{Q}(\omega)(m)[c]$ with $\deg_c G_\sigma \le 1$ universally. $\square$

#### Exact Elimination Certificates and Narrowed Theorem

Because the admissible denominators (S.31), (S.33), (S.39), (S.40), $D_{U_3}(m)$, and $q_5(m)$ are nonvanishing rational functions of $m$ and Lemma S.9 proves the uniform degree bounds $\deg_c F_\sigma \le 2$, $\deg_c G_\sigma \le 1$, $\deg_c H_\sigma \le 1$ for all positive masses, exhibiting a single mass tuple $m \in \mathbb{R}_{>0}^4$ on which the elimination certificates for both $\alpha \neq 0$ ($\operatorname{Res}_c(F_\sigma, G_\sigma) \neq 0$, or $G_\sigma \neq 0$ if $\deg_c G_\sigma = 0$) and $\alpha = 0$ ($\operatorname{Res}_c(F_\sigma, H_\sigma) \neq 0$, or $H_\sigma \neq 0$ if $\deg_c H_\sigma = 0$) are nonzero proves rigorously that these rational elimination functions do not vanish identically on $\mathbb{R}_{>0}^4$.

Exact symbolic elimination over $\mathbb{Q}(\omega)$ and independent first-principles modular reconstruction over $\mathbb{F}_{1\,000\,033}$ (testing both primitive cube roots $\omega \equiv 162\,689$ and $\omega^2 \equiv 837\,343 \pmod{1\,000\,033}$) certify nonvanishing across all five test mass tuples and all eight sign branches:

| Mass tuple $(m_0, m_1, m_2, m_3)$ | Sign branches | Exact $\mathbb{Q}(\omega)$: $\alpha \neq 0$ | Exact $\mathbb{Q}(\omega)$: $\alpha = 0$ | Independent $\mathbb{F}_{1\,000\,033}$ (both $\omega, \omega^2$) |
|---|---:|---:|---:|---:|
| $(1, 2, 3, 5)$ | $8$ | $8 / 8$ | $8 / 8$ | $16 / 16$ |
| $(1, 1, 2, 3)$ | $8$ | $8 / 8$ | $8 / 8$ | $16 / 16$ |
| $(2, 3, 5, 7)$ | $8$ | $8 / 8$ | $8 / 8$ | $16 / 16$ |
| $(1, 1, 1, 2)$ | $8$ | $8 / 8$ | $8 / 8$ | $16 / 16$ |
| $(1, 2, 2, 5)$ | $8$ | $8 / 8$ | $8 / 8$ | $16 / 16$ |
| **Total** | **$40$** | **$40 / 40$** | **$40 / 40$** | **$80 / 80$** |

*Independent verification benchmark:* For $m = (1, 2, 3, 5)$ and $\sigma = (+1, +1, +1)$, reducing modulo $p = 1\,000\,003$ with $\omega \equiv 499\,501 \pmod p$ yields $I_0 \equiv 427\,067$, $K \equiv 470\,037$, $c U^{[0]} \equiv 794\,949$, $F(c) \equiv 266\,235 c^2 + 655\,150 c + 65\,083$, and the normalization-invariant product $G(0)^2 H(0) \equiv 633\,786 \pmod p$.

**Theorem S.10 (Generic Exceptional-$K_{1,3}$ Obstruction).** *For equal leaf masses ($m_1 = m_2 = m_3$), the exceptional cube-root $K_{1,3}$ branch is excluded unconditionally ($I_0 = 0$) for all $m_0 > 0$ and all $\mathbf{L} \in \mathbb{C}^3$. For unequal leaf masses under $\mathbf{L} = 0$, Lemma S.9 together with the exact nonvanishing $\mathbb{Q}(\omega)$ elimination certificates across all eight sign branches proves that no finite-limit $\rho = 2/5$ expansion on the exceptional $K_{1,3}$ locus satisfies $I(u) \equiv I_0$ and $U(u) \equiv U_0$ on a nonempty Zariski-open subset of $\mathbb{R}_{>0}^4$. Exceptional algebraic mass tuples inside the resultant zero-locus and the general $\mathbf{L} \neq 0$ exceptional star remain unresolved.* $\square$

---

## S.5 Generic Multi-Prime Prolongation Ranks and Exploratory Diagnostics

*(Evidentiary boundary and indexing convention: Throughout Section S.5, particles are indexed $1, 2, 3, 4$ to match the main article's Cartesian phase-space convention. Section S.5.1 reports exact finite-field Jacobian ranks evaluated at complete explicit rational witnesses on the algebraic signed-distance cover $\{(q, v, r_{ij}) : r_{ij}^2 = \|q_i - q_j\|^2,\; r_{ij} \neq 0\}$. Each nonvanishing minor certifies generic maximal rank on the irreducible (or explicitly parametrized) component of the constrained variety supporting that witness—not automatically on other components of a potentially reducible constrained variety, nor on every individual fixed positive mass tuple. On **flow-invariant** reduced phase spaces carrying an observation map that remains constant along the trajectory (Rows 1–5 below), the Newtonian vector field lies in the observation kernel, so full generic rank confines hypothetical non-rigid constant-inertia orbits to a rank-deficient discriminant stratum (without excluding complete orbits lying wholly inside that stratum). By contrast, the **coplanarity-crossing slices** $M_{\mathrm{cop},0}$ and $M_{\mathrm{rev},0}$ (Rows 6–7) are generally transverse to the physical flow, so the trajectory direction need not lie in their tangent space; full rank on those slices therefore establishes **local independence of the tested constraints** and, **at a compatible point where the relevant restricted Jacobian has full rank, local isolation of compatible crossings**—rather than confinement to the restricted rank-deficient locus. Indeed, exact evaluation confirms $U''(0) \neq 0$ at all five displayed generic crossing witnesses, so those witnesses establish independence of the observation functions rather than solving the constant-potential crossing equations. Section S.5.2 reports exploratory expected-dimension book-keeping and non-certified numerical solver experiments clearly separated from the proved theorems above.)*

### S.5.1 Exact Multi-Prime Prolongation Ranks

On the $24$-dimensional Cartesian four-body phase space $(q_1, \dots, q_4, v_1, \dots, v_4) \in \mathbb{R}^{24}$ lifted to the signed-distance cover, define the order-$k$ inertia observation map
$$\mathcal{F}_k := \big(Q_{\mathrm{COM}},\; V_{\mathrm{COM}},\; \mathbf{L},\; E,\; I,\; I^{(1)},\; \dots,\; I^{(k)}\big). \tag{S.47}$$
We define the seven spaces and gauge quotients explicitly (retaining the centered-phase-space convention $Q_{\mathrm{COM}} = V_{\mathrm{COM}} = 0$ and distinguishing the rotational stabilizer of the angular-momentum observation—$SO(3)$ at $\mathbf{L} = 0$ and $SO(2)_{\mathbf{L}}$ at $\mathbf{L} \neq 0$—from the trivial point stabilizer of a generic non-collinear phase-space state):
1. **Full $\mathbb{R}^{24}$ at $\mathbf{L} = 0$ and $\mathbf{L} \neq 0$:** Ambient dimension $24$, observation map $\mathcal{F}_k$ (which includes $Q_{\mathrm{COM}} = V_{\mathrm{COM}} = 0$); on centered phase space, the rotational symmetry kernel of the observation map has dimension $3$ ($SO(3)$) at $\mathbf{L} = 0$ and dimension $1$ ($SO(2)_{\mathbf{L}}$) at $\mathbf{L} \neq 0$.
2. **Reduced inertia-only at $\mathbf{L} = 0$ ($12\mathrm{D}$):** Center-of-mass reduction ($6$), zero angular momentum $\mathbf{L} = 0$ ($3$), and $SO(3)$ rotational quotient ($3$), giving $24 - 6 - 3 - 3 = 12$, observed solely via $\{I, I^{(1)}, \dots, I^{(k)}\}$.
3. **Reduced inertia-only with varying $\mathbf{L} \neq 0$ ($15\mathrm{D}$):** Center-of-mass reduction ($6$) followed by $SO(3)$ rotational quotient ($3$) while permitting the nonzero angular momentum vector $\mathbf{L}$ to vary, giving $24 - 6 - 3 = 15$, observed solely via $\{I, I^{(1)}, \dots, I^{(k)}\}$. *(Fixing a specific nonzero value of $\mathbf{L}$ would instead leave $14$ dimensions modulo $SO(2)_{\mathbf{L}}$, or $13$ with $E$ fixed.)*
4. **$12\mathrm{D}$ Antipodal invariant manifold:** Under the antipodal relabeling pairing opposite bodies $(1, 3)$ and $(2, 4)$ (equivalent to (6.1) of the main article upon swapping particle labels $2 \leftrightarrow 3$), the linear subspace $\{q_3 = -q_1, q_4 = -q_2, v_3 = -v_1, v_4 = -v_2\} \subset \mathbb{R}^{24}$ ($12$ linear constraints, automatically COM-centered), observed via $\{E, \mathbf{L}, I, I^{(1)}, \dots, I^{(k)}\}$ ($1\mathrm{D}$ $SO(2)_{\mathbf{L}}$ observation-symmetry kernel).
5. **$8\mathrm{D}$ $\mathbf{L} = 0$ coplanarity-crossing slice $M_{\mathrm{cop},0}$:** Defined by $Q_{\mathrm{COM}} = 0$ ($3$), $V_{\mathrm{COM}} = 0$ ($3$), $\mathbf{L} = 0$ ($3$), coplanarity $z_1 = z_2 = z_3 = z_4 = 0$ ($3$ independent given $Q_{\mathrm{COM},z} = 0$), inertia scale $I = I_0$ ($1$), $I' = 0$ ($1$), virial normalization $2T - U = 0$ ($1$, total constraint Jacobian rank $15$), and planar $SO(2)_z$-rotational quotient ($1$), giving $24 - 15 - 1 = 8$ dimensions, observed via $\{U^{(1)}, \dots, U^{(k)}\}$.
6. **$4\mathrm{D}$ Pure-vertical reversible slice $M_{\mathrm{rev},0} \subset M_{\mathrm{cop},0}$:** Additionally imposing $\dot x_i = \dot y_i = 0$ ($4$ independent conditions beyond $V_{\mathrm{COM},x} = V_{\mathrm{COM},y} = L_z = I' = 0$ on the planar velocities, total constraint Jacobian rank $19$) leaves $24 - 19 - 1 = 4$ dimensions (planar shape space modulo scaling and rotation, with vertical velocities determined up to sign by $m_i \dot z_i = \alpha \Delta_i$ and $2T = U$), observed via $\{U^{(2)}, U^{(4)}, U^{(6)}, U^{(8)}\}$.

*Complete explicit rational phase-space witnesses.* Exact modular Gaussian elimination across all four prime fields $p \in \{10^9 + 7,\; 10^9 + 9,\; 2^{61} - 1,\; 2^{61} - 31\}$ is certified by the standalone zero-dependency script `verify_m2_w8_witnesses.py` (`m2_w8_witness_receipt.json`) at the following complete rational position–velocity witnesses:
- **Spatial tetrahedra (Rows 1–4; masses $(1,1,1,1)$ and $(1,2,3,5)$):** Take any of the three rational-distance tetrahedra
  $$(0,0,0),\;(44,0,0),\;(0,117,0),\;(0,0,240) \qquad (\text{distances } 44,117,240,125,244,267),$$
  $$(0,0,0),\;(85,0,0),\;(0,132,0),\;(0,0,720), \qquad\text{or}\qquad (0,0,0),\;(12,0,0),\;(-44,33,0),\;(-16,-21,12),$$
  shifted to the mass-weighted center of mass.
  * *For $\mathbf{L} = 0$ (Rows 1 and 3):* assign symmetric lexicographic integer edge weights $(k_{12}, k_{13}, k_{14}, k_{23}, k_{24}, k_{34}) = (1, 3, 7, -2, 4, 9)$ ($k_{ij} = k_{ji}$) and set
    $$v_i := \sum_{j \neq i} m_j k_{ij}(q_j - q_i) \qquad (i = 1, 2, 3, 4),$$
    which enforces $V_{\mathrm{COM}} = 0$ and $\mathbf{L} = 0$ pairwise over $\mathbb{Q}$.
  * *For $\mathbf{L} \neq 0$ (Rows 2 and 4):* take raw velocity rows $(2, -3, 5)$, $(7, 11, -4)$, $(3, 2, -9)$, $(-5, 6, 13)$ and subtract the mass-weighted COM velocity.
- **Antipodal manifold (Row 5; masses $(m_1, m_2, m_3, m_4) = (1, 3, 1, 3)$, pairing opposite bodies $(1, 3)$ and $(2, 4)$ via label swap $2 \leftrightarrow 3$ from (6.1) of the main article):** Take
  $$q_1 = (3, 0, 0),\quad q_2 = (0, 4, 0),\quad q_3 = (-3, 0, 0),\quad q_4 = (0, -4, 0),$$
  $$v_1 = (1, 2, -4),\quad v_2 = (5, -3, 7),\quad v_3 = (-1, -2, 4),\quad v_4 = (-5, 3, -7),$$
  whose six pairwise distances are the exact integers $(5, 6, 5, 5, 8, 5)$ and whose exact angular momentum is $\mathbf{L} = (168, 24, -108) \neq 0$.
- **Coplanarity slices and rectangular controls (Rows 6–7; masses $(1,1,1,1)$, $(1,2,3,5)$, $(1,1,2,2)$, and $(5,10,15,25)$):** Take either the ordered rational-chord cyclic quadrilateral (from Pythagorean half-angle tangents $t_1 = 0, t_2 = 3/4, t_3 = 5/12, t_4 = -8/15$)
  $$q_1^{\mathrm{raw}} = (1, 0, 0),\quad q_2^{\mathrm{raw}} = \left(\tfrac{7}{25}, \tfrac{24}{25}, 0\right),\quad q_3^{\mathrm{raw}} = \left(\tfrac{119}{169}, \tfrac{120}{169}, 0\right),\quad q_4^{\mathrm{raw}} = \left(\tfrac{161}{289}, -\tfrac{240}{289}, 0\right)$$
  or the ordered $3\times 4$ integer rectangle
  $$q_1^{\mathrm{raw}} = (3, 4, 0),\quad q_2^{\mathrm{raw}} = (-3, 4, 0),\quad q_3^{\mathrm{raw}} = (-3, -4, 0),\quad q_4^{\mathrm{raw}} = (3, -4, 0)$$
  (sides $6, 8$, diagonals $10$). Translate to the mass-weighted center of mass $q_i$, form the alternating signed doubled complementary triangle areas $\Delta_i$ ($\Delta = (48, -48, 48, -48)$ on the ordered rectangle), set pure-vertical velocities $v_i := (0, 0, \Delta_i / m_i)$, and rescale every position by the exact positive rational virial factor
  $$\gamma := \frac{U(q)}{\sum_{i=1}^4 m_i \|v_i\|^2} > 0, \qquad q_i \longmapsto \gamma q_i,$$
  leaving velocities $v_i$ unchanged (which preserves $Q_{\mathrm{COM}} = V_{\mathrm{COM}} = \mathbf{L} = I' = 0$ and enforces $2T = U$ exactly over $\mathbb{Q}$, while leaving $U''(0) \neq 0$ at all five displayed witnesses).

All four prime fields produce identical saturation ranks at every witness above:

| Phase-Space Stratum & Observation Map | Tested Mass Fibers | Saturation Order $k^*$ | Exact Rank / Stratum Dim | Observation-Symmetry Kernel |
|---|---|---:|---:|---|
| Full $\mathbb{R}^{24}$, $\mathcal{F}_k$ at $\mathbf{L} = 0$ | $(1,1,1,1), (1,2,3,5)$ | $k^* = 10$ | $21 / 24$ | $3\mathrm{D}$ ($SO(3)$ on centered space) |
| Full $\mathbb{R}^{24}$, $\mathcal{F}_k$ at $\mathbf{L} \neq 0$ | $(1,1,1,1), (1,2,3,5)$ | $k^* = 12$ | $23 / 24$ | $1\mathrm{D}$ ($SO(2)_{\mathbf{L}}$ on centered space) |
| Reduced inertia-only at $\mathbf{L} = 0$ ($\{I, \dots, I^{(k)}\}$) | $(1,1,1,1), (1,2,3,5)$ | $k^* = 11$ | $12 / 12$ | $0\mathrm{D}$ (full reduced rank) |
| Reduced inertia-only, varying $\mathbf{L} \neq 0$ ($\{I, \dots, I^{(k)}\}$) | $(1,1,1,1), (1,2,3,5)$ | $k^* = 14$ | $15 / 15$ | $0\mathrm{D}$ (full reduced rank) |
| $12\mathrm{D}$ Antipodal invariant manifold ($\{E, \mathbf{L}, I, \dots, I^{(k)}\}$) | $(1,3,1,3)$ | $k^* = 6$ | $11 / 12$ | $1\mathrm{D}$ ($SO(2)_{\mathbf{L}}$) |
| $8\mathrm{D}$ $\mathbf{L} = 0$ coplanarity slice $M_{\mathrm{cop},0}$ ($\{U^{(1..k)}\}$) | $(1,1,1,1), (1,2,3,5), (1,1,2,2)$ | $U^{(8)}$ | $8 / 8$ | $0\mathrm{D}$ ($4 \oplus 4$ even/odd split) |
| $4\mathrm{D}$ Pure-vertical reversible $M_{\mathrm{rev},0}$ ($\{U^{(2,4,6,8)}\}$) | $(1,1,1,1), (1,2,3,5), (1,1,2,2)$ | $U^{(8)}$ | $4 / 4$ | $0\mathrm{D}$ ($D_2$ drop to $1/4$ on equal-mass rectangle; restored to $4/4$ on $(5,10,15,25)$) |

*Non-Antipodal Tumbling Coplanarity Candidate-Jet Observation.* Any genuinely permanently coplanar solution ($q_i(t) \cdot n(t) \equiv 0$ on an interval) trivially satisfies $D(t) := \det[q_1 - q_4, q_2 - q_4, q_3 - q_4] \equiv 0$ and hence $D^{(k)}(0) = 0$ for every $k \ge 0$. To test local obstruction to non-antipodal tumbling coplanarity, we instead examine **candidate initial jets** at $t = 0$ satisfying the zeroth-, first-, and second-order coplanarity compatibility equations $q_i \cdot n = 0$, $v_i \cdot n + q_i \cdot \dot n = 0$, $2\dot n \cdot v_i + \ddot n \cdot q_i = 0$, and $n \times \mathbf{L} + J\dot n = 0$, in an instantaneous body frame with $n(0) = e_3$, $\dot n(0) = \Omega_n e_1$ ($\Omega_n \neq 0$), and $\ddot n(0)\cdot e_2 = \alpha_y$. Writing $a_{i,x} := \ddot q_i(0)\cdot e_1$, $v_{i,y} := \dot q_i(0)\cdot e_2$, and $\Delta_i$ for the signed $2\times 2$ area cofactors of $D$, exact symbolic differentiation over $\mathbb{Q}$ shows that $\frac{d}{dt}(n \times \mathbf{L} + J\dot n) = 0$ imposes no independent second-order condition, $D(0) = D'(0) = D''(0) = 0$ identically for all such candidate jets, and
$$D^{(3)}(0) = 2\Omega_n \sum_{i=1}^4 \Delta_i a_{i,x} + 3\alpha_y \sum_{i=1}^4 \Delta_i v_{i,y}.$$
Specifically, on the COM-centered ordered $3\times 4$ rectangle with vertices $(3, 4, 0), (-3, 4, 0), (-3, -4, 0), (3, -4, 0)$ (exact vertex ordering matters because permuting unequal masses among the corners alters the accelerations) and masses $m = (1, 2, 3, 5)$, one obtains $\Delta = (48, -48, 48, -48)$ and $(a_{1,x}, a_{2,x}, a_{3,x}, a_{4,x}) = (-\frac{331}{4500}, \frac{13}{225}, \frac{163}{1125}, -\frac{143}{1500})$. Setting $\Omega_n = \alpha_y = 1$ and compatible velocities $v_{i,x} = -y_i/2$, $v_{i,z} = -x_i$, exact rational Newtonian differentiation (verified in `verify_m2_w8_witnesses.py`) shows:
- $v_{i,y} = 0$ gives $D^{(0..2)}(0) = 0$ and $D^{(3)}(0) = \frac{784}{75} \neq 0$;
- $v_{i,y} = -\frac{2}{3} a_{i,x} + h x_i$ preserves all zeroth- through second-order compatibility conditions and $D^{(3)}(0) = 0$ (since $\sum \Delta_i x_i = 0$) with $D^{(4)}(0) = -\frac{410683 + 324000 h}{390625}$: taking $h = 0$ gives $D^{(4)}(0) = -\frac{410683}{390625} \neq 0$, whereas taking $h = -\frac{410683}{324000}$ annihilates $D^{(4)}(0)$ as well ($D^{(0..4)}(0) = 0$) and defers obstruction to $D^{(5)}(0) = -\frac{2979609233583401}{20503125000000} \neq 0$.

Thus imposing $D^{(3)}(0) = 0$ introduces $D^{(4)}(0)$ as the next necessary compatibility condition rather than forcing $D^{(4)}(0) \neq 0$ universally. By contrast, on antipodal parallelograms $D^{(0..10)}(0) \equiv 0$ identically.

### S.5.2 Exploratory $M_2$ Expected-Dimension Book-Keeping and Non-Certified Diagnostics

For the disjoint double-null branch $M_2$ ($\rho = 1/2$, local parameter $t - t_* = u^2$, so $\frac{d^2}{dt^2} = \frac{1}{4} u^{-4}(u^2 \partial_u^2 - u\partial_u)$ maps $u^n \mapsto \frac{n(n-2)}{4} u^{n-4}$), expand each isolated null edge vector as $e(u) = e_0 + e_1 u + e_2 u^2 + \dots$ with $e_0^T e_0 = 0$ and $r(u) \sim a u$ ($a \in \mathbb{C}^*$). Because $\frac{d^2}{dt^2}(e_1 u) = -\frac{1}{4} e_1 u^{-3}$, the leading relative Newtonian equation $-\frac{1}{4} e_1 = -\frac{m_i + m_j}{a^3} e_0$ forces
$$e_1 = \frac{4(m_i + m_j)}{a^3}\, e_0 \neq 0.$$
Consequently, the relative velocity $\dot e(t) = \frac{1}{2 u} e'(u) = \frac{1}{2} e_1 u^{-1} + e_2 + O(u)$ is **singular** (proportional to $u^{-1} e_0$ at leading order); its leading self-contraction $e_1^T e_1 = 0$ and cross-contraction $2 e_0^T e_1 = 0$ vanish by isotropy of $e_0$, allowing the squared distance $s(u) = e(u)^T e(u) = 2 e_0^T e_2 u^2 + O(u^3) = a^2 u^2 + O(u^3)$ to start at order $u^2$. For unequal masses $(m_1, m_2, m_3, m_4)$, the two leading squared-distance coefficients $s_{12}(u) \sim a_{12}^2 u^2$ and $s_{34}(u) \sim a_{34}^2 u^2$ are in general distinct, linked by the leading potential pole cancellation $U^{[-1]} = \frac{m_1 m_2}{a_{12}} + \frac{m_3 m_4}{a_{34}} = 0 \implies a_{34} = -\frac{m_3 m_4}{m_1 m_2} a_{12}$.

Lagrange–Jacobi yields the exact coefficient pairing
$$\frac{d^2}{dt^2}(u^n) = \frac{n(n - 2)}{4} u^{n - 4} \implies I^{[n]} = \frac{8}{n(n - 2)}\, U^{[n - 4]} \qquad (n \ge 5), \tag{S.48}$$
in particular $I^{[10]} = \frac{1}{10} U^{[6]}$ and $I^{[11]} = \frac{8}{99} U^{[7]}$. On the open chart of distinct, nonparallel limiting null directions (parallel limiting directions require separate consideration), fixing the rotational and scaling gauge so that the two leading null edge directions are $v_{12} = (1, i, 0)$ and $v_{34} = (1, -i, 0)$ leaves an $11$-parameter complex ambient space; naive constraint counting yields the following **expected dimensions** (not proved to be exact algebraic dimensions, which would require component-wise Jacobian independence and control of singular loci):

| Imposed Conditions on Gauge-Fixed $M_2$ Data | Expected Complex Dimension |
|---|---:|
| Basic gauge-fixed $M_2$ parameters | $11$ |
| Zero angular momentum $\mathbf{L} = 0$ | $8$ |
| Additionally $I^{[2]} = 0$ (equivalently $I'(t_*) = 0$) | $7$ |
| Additionally $U^{[1]} = \dots = U^{[k]} = 0$ | $7 - k$ |
| Additionally virial condition $2T^{[0]} = U^{[0]}$ | $6 - k$ |
| Full constant-$I$, unrestricted $\mathbf{L}$ | $9 - k$ |

*Exploratory Non-Certified Numerical Observations (Not Proved Theorems):*

1. On $M_2$ under $\mathbf{L} = 0$ for unequal masses $(1, 1.3, 1.7, 2.1)$, high-precision Newton polishing finds an isolated numerical root through $U^{[7]} = 0$ (residual $\sim 2.9 \times 10^{-46}$ in $50$-digit arithmetic, with $U^{[8]} \approx 232.7 \neq 0$). On symmetric pair masses $(m_1, m_2, m_1, m_2)$, if one additionally imposes the branch-monodromy involution exchanging the two null pairs $(1, 2) \leftrightarrow (3, 4)$ simultaneously with $u \mapsto -u$ and the spatial reflection/rotation mapping $v_{12} \leftrightarrow v_{34}$ (note that equal pair masses alone do not force this symmetry for arbitrary initial data), all odd potential coefficients vanish structurally ($U^{[2j+1]} \equiv 0$), yielding numerical roots through $U^{[11]} = 0$ with $U^{[12]} \neq 0$. Because failed overdetermined numerical solves do not establish algebraic inconsistency and these roots have not been interval-certified, **the local obstruction of the $M_2$ branch remains completely open**.
2. Earlier exploratory numerical searches on pure-vertical reversible $\mathbf{L} = 0$ jets (residuals $\sim 10^{-60}$ through $I^{(11)}(0) = 0$ with nonvanishing $U^{(10)}(0)$) and antipodal $\mathbf{L} \neq 0$ order-$9$ jets serve solely as non-certified motivation; rigorous global exclusion of those families rests exclusively on the analytic proofs of Theorems 3.1 and 6.1 in the main article, while Theorem 7.1 in the main article provides the sole interval-certified finite-jet existence result.
