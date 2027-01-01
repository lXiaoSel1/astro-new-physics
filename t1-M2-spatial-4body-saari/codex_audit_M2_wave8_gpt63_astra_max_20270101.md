## 给老大的中文终审摘要

**终审决定：ACCEPT（接受）。**

Wave-7 提出的五项实质性验收要求已全部闭合。主文 Theorems 3.1–7.1 和补充稿的证明链未发现新的阻断性数学缺陷。

| 终审对象 | Wave-7 | Wave-8 |
|---|---:|---:|
| 主文 | 95 | **97** |
| 补充稿 | 92 | **95** |
| 综合评分 | 94.1 | **96.4** |

本轮独立复核确认：

- 四份内联文件的字节数和 SHA-256 **全部吻合**。
- 验证器包含零条可执行 `assert`，优化模式保护有效，34 处显式运行时检查。
- 独立重算全部七行秩、四个素数域、矩形对照及五阶候选射流，重建的 JSON 回执与指定摘要完全一致。
- 独立完成四个区间盒的高精度整数区间验证，表中 **40/40** 项界限通过。
- 例外星形分支的 **80/80** 组模素数消元测试通过。

仍有两处可在校样阶段微调的措辞，不构成退修条件。

**验收边界**：本机 Windows 执行环境启动失败，原件检查工具也受到审批策略限制，因此本轮采用内联文件与独立算术实现复核，未直接启动原 Python 脚本的 `-O` 测试，也未重新运行外部 Lean/Wave-5 全套程序。

**论文定位维持 T2。** 这是具有独立发表价值的数学物理研究成果。一般空间四体 Saari 猜想仍然开放。

---

# Wave-8 Final Acceptance Sign-Off Report

**Recommendation — ACCEPT**  
**Classification — Tier T2**  
**Blocking mathematical defects — 0**  
**Wave-7 acceptance conditions — 5/5 substantially closed**

## 1. Final scoring

I retain the prescribed 30/30/20/20 weighting. The supplied Wave-7 summary specifies mathematical correctness as the first category. I use the following category descriptions for the remaining three.

| Criterion | Maximum | Main | Supplement | Weighted |
|---|---:|---:|---:|---:|
| Mathematical correctness | 30 | **30** | **30** | 30.0 |
| Originality and significance | 30 | 29 | 27 | 28.4 |
| Exposition and precision of scope | 20 | 19 | 19 | 19.0 |
| Reproducibility and verification | 20 | 19 | 19 | 19.0 |
| **Total** | **100** | **97** | **95** | **96.4** |

\[
0.70(97)+0.30(95)=\boxed{96.4/100}.
\]

The remaining deductions reflect the restricted scope of several results, minor editorial imperfections and the outstanding external archival and execution evidence.

## 2. Wave-7 acceptance conditions

| Item | Wave-8 verification | Verdict |
|---|---|---|
| **1. Planar predecessors** | §§1.2 and 8 distinguish the equal-mass preprint, the proposed arbitrary-positive-mass extension, its incomplete formalization coverage and peer-review status, and the separate complex-rank-two result. Independence of the spatial proofs is explicit. | **CLOSED** |
| **2. Logarithmic resonance** | §S.2.2 handles \(c(s)\equiv0\) before taking its degree. The Jordan-chain argument eliminates every \(\widetilde c\neq0\), retaining \(c_0\mathbf1\) at the intermediate stage. | **CLOSED** |
| **3. Crossing isolation** | §S.5 distinguishes invariant manifolds from crossing slices. Local isolation expressly requires compatibility and full restricted rank. All five crossing witnesses have \(U''(0)\neq0\). Centered rotational-kernel qualifications are present. | **CLOSED** |
| **4. Verifier hardening** | Zero executable assertions, explicit runtime checks, valid optimization guard, removed dead cofactor expression, exact rational antipodal comparisons, explicit parity checks, portable commands and matching updated digests. | **CLOSED** |
| **5. Editorial and notation** | The abstract correctly identifies the monotone quotient and the Montgomery comparison. The four specified obsolete expressions are absent. Interval/tensor notation, parameter/Jacobi notation, particle numbering and Row-5 relabeling are clarified. | **CLOSED** |

The historical attribution is supported by the [Mitra–Cao equal-mass preprint](https://arxiv.org/abs/2612.01111v2), the [pinned repository manuscript](https://github.com/am610/SAARI/blob/eb04d1b0b0bcad37ddb0fbd02a89b304bcdf08fb/manuscript/main.tex#L16-L21), its [planar parallelogram treatment](https://github.com/am610/SAARI/blob/eb04d1b0b0bcad37ddb0fbd02a89b304bcdf08fb/manuscript/main.tex#L1068-L1205), and the [pinned rank-two Lean declaration](https://github.com/tomato414941/truth-mines/blob/65a5f44a96211a5b7b11dae9a821b86ab8eedabd/TruthMines/Saari/Rotation.lean#L134-L140).

## 3. Main article mathematical regression audit

| Result | Referee assessment | Status |
|---|---|---|
| **Theorem 3.1** | Imaginary-time continuation, positive force-Laplacian bounds, hyperbolic singular-value growth, matrix Wronskians and signed-Gram contradiction remain valid in arbitrary dimension. | **PASS** |
| **Theorem 4.1** | Riccati identity, angular-momentum contribution, trace decomposition, Hölder estimate and ordered-mass inequalities are consistent. | **PASS** |
| **Propositions 4.2–4.6** | Regular-tetrahedron exclusion, tensor non-stationarity, volume-spin ceiling, principal-axis argument and regular-stratum reduction retain their required hypotheses. | **PASS** |
| **Theorem 5.1** | Both crossing cases are exhaustive. Independent exact arithmetic confirms the square-crossing fourth-order obstruction. | **PASS** |
| **Theorem 6.1** | Velocity elimination, nonvanishing at poles, algebraic orbit closure, meromorphic time-form continuation and both finite-puncture exclusions survive scrutiny. | **PASS** |
| **Theorem 7.1** | Independent interval evaluation confirms contraction, non-coplanarity, positive initial separations, nonzero angular momentum and nonzero sixteenth derivative. | **PASS** |

### 3.1 General-dimensional rigidity

The decisive identity remains

\[
H'=(\Phi_1^T\Phi_1)^{-1}\succ0.
\]

Its derivation requires symmetry of the instantaneous force Laplacian and the two conserved Wronskians. Commutativity at distinct imaginary times is unnecessary.

For a nonzero column \(z\) of \(Z\), the lower bound

\[
\|Z^TH(y)z\|^2
\geq \lambda_{\min}(H(1))^2\|z\|^4
\]

contradicts the exponentially decaying congruence in (3.7). The proof covers rank-deficient configurations as claimed.

### 3.2 Quantitative coplanarity

The comparison

\[
\frac{\omega_{\mathrm H}^2}{M/c_0^3}
\geq \frac13\left(\frac{kS}{M}\right)^{3/2}
\geq\sqrt3
\]

is correct, establishing

\[
\Delta t_{\mathrm H}\leq3^{-1/4}T_{\mathrm{Mont}}(c_0).
\]

The manuscript properly qualifies the benchmark as the inertia-derived diameter bound. The underlying comparison time agrees with [Montgomery, Proposition 5.1, p. 12](https://arxiv.org/pdf/1811.00608#page=12).

### 3.3 Disphenoid and antipodal rigidity

Independent calculation over \(\mathbb Q(\sqrt2)\) reproduces

\[
U^{(4)}(0)
=-\frac{661524+59919\sqrt2}{129032}\neq0.
\]

For Theorem 6.1, I specifically checked the potentially vulnerable transitions involving

- the cancellation of \(\Delta\) through third order,
- \(D_V=-6F_jF_{dd}\),
- the leading quartic coefficient \(c_4\sim-20D\epsilon^9\),
- the equal-mass exceptional-end exclusion,
- completeness of the meromorphic time differential along the finite radial path,
- all six exponent regimes for both \(P_4\) and \(C_4\).

The treatment of the integration constant in the velocity-dominance estimate is essential and is retained correctly.

**No blocking gap was identified.**

### 3.4 Independent interval certification

I reconstructed the Cartesian Taylor and first-variation calculation using directed integer interval arithmetic at scale \(10^{90}\), with an independently calculated midpoint preconditioner.

| Box | Independently computed contraction ratio | Result |
|---|---:|---|
| \(W_1\) | \(1.21313427412\times10^{-4}\) | PASS |
| \(W_2\) | \(1.10155313963\times10^{-4}\) | PASS |
| \(W_3\) | \(5.98319046005\times10^{-5}\) | PASS |
| \(W_4\) | \(7.27438632303\times10^{-5}\) | PASS |

All forty printed bounds in §7.2 pass strict enclosure comparisons.

The conclusion remains precisely an order-15 lower bound on universal instantaneous finite-jet criteria. Sufficiency at order 16 and global collision-freeness of these witness trajectories remain unclaimed.

## 4. Companion supplement mathematical audit

### 4.1 Logarithmic obstruction

The revised Lemma S.5 is satisfactory.

The zero-polynomial case is explicit. For nonzero polynomial \(c(s)\), algebraic multiplicity two excludes degree greater than one. The contracted order-eight equation then forces \(Y_c(s)\) to be constant.

Since

\[
Y_c'(s)=2\widetilde c^{\,2}w^Tv
\]

and \(w^Tv=0\) would generate a forbidden Jordan chain of length three, one obtains

\[
\boxed{\widetilde c=0,\qquad c(s)=c_0\mathbf1.}
\]

The determinant obstruction subsequently excludes the remaining common mode in the stated graph classes. The logical order is correct.

### 4.2 Graph classification and exceptional star

| Component | Assessment |
|---|---|
| S.1 | Borel argument and preliminary eleven-graph classification are correctly scoped. |
| S.2 | Contracted determinant identity and noncommuting matrix products are handled correctly. |
| S.3 | \(P_3,P_4\) leading exclusions and \(C_4\) positivity factorization are valid. |
| S.4.1 | Generic-star characteristic polynomial and Jordan obstruction are consistent. |
| S.4.2 | Exceptional-star degree bounds, constant kinetic cross-term and separate \(\alpha=0\) treatment support the stated generic theorem. |
| S.5.2 | Exploratory \(M_2\) diagnostics remain appropriately segregated from proved statements. |

Independent modular reconstruction over \(\mathbb F_{1000033}\), using both specified primitive cube roots, returned **80/80 successful tests for each elimination branch**.

The separate benchmark modulo \(1000003\) also reproduces

\[
\begin{aligned}
I_0&=427067, &K&=470037,\\
cU^{[0]}&=794949,\\
F(c)&=266235c^2+655150c+65083,\\
G(0)^2H(0)&=633786.
\end{aligned}
\]

Theorem S.10 retains the necessary Zariski-open and angular-momentum restrictions.

### 4.3 Prolongation ranks and crossing witnesses

Independent exact first-variation propagation and constrained rank computation give identical results across all four specified primes.

| Row | Verified rank | Result |
|---|---:|---|
| 1. Full, \(\mathbf L=0\) | 21 | PASS |
| 2. Full, \(\mathbf L\neq0\) | 23 | PASS |
| 3. Reduced inertia-only, \(\mathbf L=0\) | 12 | PASS |
| 4. Reduced inertia-only, varying \(\mathbf L\neq0\) | 15 | PASS |
| 5. Antipodal | 11 | PASS |
| 6. Generic coplanarity slice | \(8=4+4\) | PASS |
| 7. Generic reversible slice | 4 | PASS |

The equal-mass rectangular control gives \(2=1+1\) and reversible rank \(1\). The unequal-mass rectangular control restores \(8=4+4\) and reversible rank \(4\).

The candidate coplanarity jets independently reproduce

\[
D^{(3)}=\frac{784}{75},\qquad
D^{(4)}\big|_{h=0}=-\frac{410683}{390625},
\]

and, at \(h=-410683/324000\),

\[
D^{(0..4)}=0,\qquad
D^{(5)}=-\frac{2979609233583401}{20503125000000}.
\]

All five crossing witnesses have strictly negative \(U''(0)\). Their evidentiary role is correctly limited.

## 5. Standalone verifier and artifact integrity

### 5.1 Source audit

| Required property | Finding |
|---|---|
| Executable `assert` statements | **0** |
| Explicit `require()` call sites | **34** |
| Unconditional verification exceptions | `RuntimeError` |
| Optimization startup guard | Valid, lines 23–24 |
| Unreachable `if False` expression | Absent |
| Antipodal distances | Exact `Fraction` comparison |
| Antipodal angular momentum | Exactly \((168,24,-108)\) |
| Even/odd rank checks | Explicitly enforced |
| Crossing \(U''\neq0\) | Explicitly enforced |
| Portable invocation | Present in both command blocks |
| Receipt | Deterministic, LF-only, timing-free |

The optimization guard is valid under [Python's documented optimization semantics](https://docs.python.org/3.12/using/cmdline.html#cmdoption-O). It terminates execution before witness verification or receipt writing. This conclusion is based on source inspection.

The absence of the Wave-7 source prevents a historical one-to-one comparison of the original 31 assertions. The resulting Wave-8 implementation satisfies the requested behavioral requirements.

### 5.2 SHA-256 verification

I reconstructed the supplied LF-only artifacts and independently regenerated the mathematical receipt. All four byte counts and digests match exactly.

| Artifact | Bytes | SHA-256 result |
|---|---:|---|
| Main manuscript | 108,441 | **MATCH** |
| Companion supplement | 68,446 | **MATCH** |
| Standalone verifier | 32,933 | **MATCH** |
| Deterministic receipt | 14,741 | **MATCH** |

**Main manuscript**
```text
E7FCF23D9E5BDF548AD7259CE1760737221E2139029FC492B7F980156BC1F98F
```

**Companion supplement**
```text
28AD8E0DC5160C27E4AD754D265BBFE802818EEC47D59D25CE5239A622FB11EE
```

**Standalone verifier**
```text
5F8C12135AB3C65CCB06D05699DEF69C0CC7FFF7B244FD0B84B03C8513A570A8
```

**Deterministic receipt**
```text
0F6EF56716DB4F3732D5C66CBB7115694BB869C454C3AFD6E1D905E45980B99F
```

These findings establish the identity of the supplied inline artifacts. Direct inspection of the local filesystem copies and execution of the original external verification bundle remain unperformed because of the execution-environment failure and approval restrictions.

## 6. Non-blocking copyediting observations

Two small wording refinements would improve precision during ordinary production editing.

1. **Main §8, item 3.** Replace “eliminates all antipodal parallelograms” with “excludes all non-rigid constant-inertia antipodal parallelogram motions.” Theorem 6.1 explicitly permits planar relative equilibria.

2. **Supplement §S.5 opening paragraph.** Prefer “all five displayed crossing witnesses, including the two rectangular controls.” The equal-mass rectangular control is deliberately rank-deficient.

Neither observation requires another mathematical review cycle.

## 7. Final editorial decision

> **ACCEPT — Tier T2 — 96.4/100**

All five substantive Wave-7 conditions are satisfied. The mathematical arguments retain their claimed scope, the independently reconstructed computational evidence supports the reported results, and the four supplied artifacts match their pinned digests.

I recommend acceptance of the main article and companion research supplement as a coordinated research package.

The general spatial four-body conjecture, unrestricted exceptional-star obstruction and disjoint double-null branch remain open, as the manuscript acknowledges.

**No further substantive revision is requested.**