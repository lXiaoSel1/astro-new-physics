## 给老大的中文终审摘要

**终审评分：95/100（30/29/19/17）。编辑决定：MINOR REVISION。**

Wave-5 的数学主体已经达到接受标准。Theorem A、Theorem B、§5.3 的模平移轨道不稳定性及 §6 均通过复核，未发现实质性数学回归。

本次独立核验结果如下。

- **6/6 文件**的字节数、完整 SHA-256 和 LF 格式全部吻合。
- **三个工作点全部独立复现**。我用 JavaScript BigInt 重新实现认证计算，得到完全相同的整数下界、9,305 个保留叶节点及分区面积，最终重建的 7,963 字节 JSON 与归档逐字节一致。
- 两份 Python 程序均为 **0 个 `assert` 语句**。原有 37 个检查条件全部保留，新增验证器自身检查。`-O` 防护逻辑正确。
- **43/43 参考文献均被正文引用**，没有缺号或孤立条目。但实际读取固定 Git 提交后，确认 [2]、[6] 的标题仍未完全对应原文。
- 对称子空间证明、Newton 核分解、角向归一化和执行回执说明均已得到实质性修复。

**尚未给予无条件 ACCEPT 的主要原因是两条固定版本引文仍有错误，以及少量技术措辞需要修正。无需重做 PDE 证明或生产认证器。**

本机 Windows 进程启动失败，无法直接重新执行 CPython 及其 `-O` 模式。因此，本次运行证据来自独立 BigInt 重实现、源码检查及归档回执核对。

---

# Wave-5 Final Acceptance Sign-Off Report

**Manuscript:** *Nonlinear Orbital Instability of Regular Anisotropic Osipkov–Merritt Plummer Galaxies for the Three-Dimensional Gravitational Vlasov–Poisson System*

**Referee assessment:** Upper T2, approaching T1  
**Previous assessment:** 93/100  
**Current assessment:** **95/100**  
**Editorial recommendation:** **MINOR REVISION**

## 1. Evaluation rubric

| Category | Wave-4 | Wave-5 | Maximum |
|---|---:|---:|---:|
| Theorem A and nonlinear PDE analysis | 29 | **30** | 30 |
| Theorem B and analytical certification | 29 | **29** | 30 |
| Computational rigor and reproducibility | 18 | **19** | 20 |
| Literature positioning and exposition | 17 | **17** | 20 |
| **Total** | **93** | **95** | **100** |

The mathematical conclusions are accepted. The outstanding deductions concern precision of presentation, bibliographic fidelity and verification terminology.

## 2. Wave-4 acceptance conditions — 7/7 examined

| # | Required correction | Finding | Status |
|---|---|---|---|
| 1 | Symmetry-restricted dominant seed | The new six-step argument correctly restricts the operator, establishes quadrupolar instability in \(X^H\), chooses a restricted dominant seed and uses restricted bootstrap constants. | **CLOSED** |
| 2 | Eliminate optimization-sensitive assertions | All 37 original predicates survive. One additional verifier self-check is present. Both programs contain zero assertion statements. | **CLOSED** |
| 3 | Suite 7 numerical-reference terminology | The obsolete evaluator name and unused 96-point quadrature are removed. The finite-resolution discretization is documented correctly. | **CLOSED** |
| 4 | External reports and priority attribution | Fei and Ma are correctly identified. Bai’s scope is narrowed and Chen’s energy result is credited. Two pinned-source titles remain inaccurate. | **PARTIAL** |
| 5 | Proposition 5.1 technical details | Both the velocity substitution and the absolutely convergent Hessian decomposition are correct. | **CLOSED** |
| 6 | Angular normalization before (5.7) | The phase-volume coefficient and both harmonic weights are derived correctly. One coordinate-description correction remains advisable. | **CLOSED** |
| 7 | Receipt qualification, closed support and editorial restraint | Receipt provenance and closed velocity support are corrected. Several unnecessary emphatic expressions survive. | **PARTIAL** |

**Strict disposition:** Five fully closed conditions and two partially closed conditions. All seven substantive mathematical and computational concerns have been addressed.

## 3. Independent artifact-integrity audit

I checked the six source files against the supplied pins, reconstructed their LF-only UTF-8 contents and independently calculated their SHA-256 digests.

Digests are abbreviated below for readability. All 64 hexadecimal characters were compared.

| Artifact | Bytes | SHA-256 | Result |
|---|---:|---|---|
| `M1_NL_WAVE5_CAMERA_READY.md` | 135,275 | `39514255bcac…7d97e798` | PASS |
| `certify_m1nl_linear_mode_w4.py` | 67,794 | `546a812f7fef…72ffb9df` | PASS |
| `verify_certifier_primitives_w5.py` | 34,014 | `e5ea1f1c123d…52f1fc9b` | PASS |
| `m1nl_linear_mode_cert_w4_payload.json` | 7,963 | `99efaa5ef4af…66f02349` | PASS |
| `m1nl_linear_mode_cert_w4_exec_receipt.json` | 735 | `f64aeb8515af…92447d71` | PASS |
| `verify_certifier_primitives_w5_receipt.json` | 1,979 | `1fb3b1cd9372…3ce6720c` | PASS |

**Integrity verdict: 6/6 PASS.**

The production certifier and deterministic payload also match the Wave-4 manuscript’s recorded hashes.

The production and companion receipts correctly identify their respective source files. The production receipt correctly identifies the payload size and hash.

## 4. Independent reproduction of Theorem B

I independently implemented the fixed-point calculation in JavaScript BigInt, including the interval primitives, quadratic Taylor models, angular antiderivatives, harmonic remainder, analytic exterior bounds and adaptive subdivision.

### 4.1 Exact integer results

With \(S=2^{56}\), the independent calculation returned the following values.

| \(a\) | \(\lambda_0\) | Interior lower integer | Exterior upper integer | Net lower integer |
|---|---|---:|---:|---:|
| \(6/5\) | \(1/200\) | 75890946581700933 | 228110568812404 | **75662836012888529** |
| \(6/5\) | \(1/100\) | 73799098971896184 | 298589459802047 | **73500509512094137** |
| \(1\) | \(1/1000\) | 72324214939158396 | 122066925406018 | **72202148013752378** |

Every integer agrees with the submitted certificate.

### 4.2 Adaptive subdivision

| Operating point | Evaluations | Splits | Grid upgrades | Leaves | Certified RQ lower bound |
|---|---:|---:|---:|---:|---:|
| \(6/5,\ 1/200\) | 3,924 | 1,774 | 288 | 1,691 | **1.050032783** |
| \(6/5,\ 1/100\) | 5,512 | 2,524 | 376 | 2,397 | **1.020024474** |
| \(1,\ 1/1000\) | 11,740 | 5,487 | 678 | 5,217 | **1.002006089** |

The independent replay also reproduced every leaf-mode count, retained area, pruned area and exact area-conservation identity.

Both negative controls agree exactly.

| Control | Reproduced upper bound |
|---|---:|
| High-\(\lambda\) Parseval | 0.301911023 |
| Isotropic Antonov | 0.302098113 |

### 4.3 Deterministic payload

After correcting an omitted 22-character descriptive suffix in my independent serialization, the reconstructed payload matched the archived file byte-for-byte.

```text
Bytes     7963
SHA-256   99efaa5ef4af72e52f86a9ef0846d686ba0d7132e6b8b3d7288c99c266f02349
Equality  TRUE
```

The numerical fields had already matched before that serialization correction.

**Theorem B computational verdict: ACCEPTED.**

This constitutes an additional independent implementation replay. It does not establish the historical duration of the unarchived first Python execution.

## 5. Full companion-verifier audit

### 5.1 Assertion elimination and optimization safety

The direct Wave-4/Wave-5 source comparison gives the following results.

| Check | Result |
|---|---:|
| Wave-4 verifier assertion statements | 37 |
| Wave-5 verifier assertion statements | **0** |
| Production certifier assertion statements | **0** |
| Wave-5 `_require` call sites | 38 |
| Original predicates preserved | **37/37** |
| Additional verifier self-check | 1 |
| Removed or weakened original predicates | **0** |

The startup guard at lines 26–27 is correct.

```python
if not __debug__:
    raise RuntimeError("Run verification without -O optimization flags.")
```

It precedes dependency imports, suite execution and receipt generation. Under optimized Python execution, `__debug__` is false, so the verifier terminates before issuing a successful receipt. This follows directly from the [Python 3.12 language documentation](https://docs.python.org/3.12/library/constants.html#__debug__).

The production program retains explicit proof-critical exception checks independently of optimization.

### 5.2 Eight-suite assessment

| Suite | Independent assessment | Verdict |
|---|---|---|
| 1. Static audit | Zero assertion statements confirmed by source inspection. All three production true-division sites use rational operands under the supplied calls. | PASS |
| 2. Interval primitives | Reproduced the seeded 500-trial sweep with rational comparisons. | PASS |
| 3. Trigonometric containment | Reproduced 2,000 evaluations against a higher-precision independent calculation. | PASS |
| 4. TM2 primitives | Reproduced the 25-trial, 47-point structure, including both antiderivatives and all four spectral parameters. | PASS |
| 5. Trial potential | Exact norm \(50239/82944\) and 2,200 sampled potential enclosures confirmed. | PASS |
| 6. Tails and controls | Exact exterior integers and both controls independently reproduced. Guard branches inspected. | PASS |
| 7. Box consistency | All eight boxes independently checked at the stated resolution and at increased angular and harmonic resolution. | PASS |
| 8. Rational affine regression | Original counterexample and seeded 200-box sweep independently reproduced. | PASS |

These findings combine source inspection, independent computations and receipt examination. A fresh execution of the submitted Python verifier was unavailable because the Windows execution service failed to initialize.

### 5.3 Suite 7

The following changes are confirmed.

- `exact_float_truth` is absent.
- `independent_finite_resolution_float_reference` is present.
- The unused 96-point Gauss–Legendre computation is absent.
- The remaining `leggauss(4)` is used.
- The documented 2,048 angular cells, 24 radial harmonics, \(4\times4\) outer quadrature and binary64 arithmetic match the implementation.

An informative independent resolution check is the \(a=1\) deep-eccentric box.

| Reference resolution | Numerical average |
|---|---:|
| 2,048 cells, 24 harmonics | 0.04619244 |
| 4,096 cells, 48 harmonics | 0.05833435 |
| Certified TM2 lower bound | −1.77971574 |

The visible resolution dependence confirms the importance of the revised terminology. Both numerical evaluations satisfy the diagnostic inequalities.

### 5.4 Suite 8

The independent seeded sweep returned exactly the archived counts.

| Quantity | Independent result |
|---|---:|
| Rational boxes | 200 |
| Even-width intervals | 187 |
| Odd-width intervals | 213 |
| Old-formula midpoint failures | 173 |
| Repaired-formula failures | **0** |

The original midpoint discrepancy is exactly

\[
\frac{1}{5\cdot2^{56}}
=\frac{1}{360287970189639680}.
\]

The unconditional one-unit remainder in `tm2_var` remains mathematically sufficient.

### 5.5 Remaining verifier wording

Three small corrections would improve accuracy.

1. Lines 3–19 still use “Exhaustive” and “Exact containment” for sampled numerical checks. Use “sampled high-precision containment checks.”
2. Line 201 reports strict enclosure. At \(x=0\), the enclosure for \(\cos x\) attains its upper endpoint \(1\). Use “enclosed.”
3. Lines 494–499 implement a \(10^{-12}\) allowance, while the success message prints unqualified inequalities. State the tolerance explicitly.

The AST division whitelist identifies permitted function locations. It does not independently establish operand types. Manual inspection confirms that the present three divisions at production lines 963, 975 and 1460 are rational.

None of these observations invalidates the production certificate.

## 6. Mathematical regression audit

### 6.1 Theorem A and §§2–4

**ACCEPTED.**

The following proof components survive the revision.

- The weighted velocity identities and exact \(K_1\) norm.
- Compactness of \(\mathcal K\) and the Schatten-class argument.
- Uniform high-frequency resolvent decay, spectral separation and the complementary Gearhart–Prüss estimate.
- Strong commutation and velocity-reversal adjointness.
- The generalized-eigenvector construction and Friedrichs approximation.
- The three nonlinear remainder estimates and weighted \(L^6\) elliptic upgrade.
- The Jordan-block and complex-frequency escape argument.

The short-window exponent remains

\[
\beta=\min\left\{\frac{3}{16},\frac{\Lambda}{4}\right\}>0.
\]

The constant-selection order remains logically consistent.

### 6.2 Symmetry-restricted construction

**CLOSED.**

The revised argument correctly selects the growing seed after restricting the generator to \(X^H\).

In particular,

\[
\Pi_H w_{\mathbb R}=w_{\mathbb R}\ne0
\]

and orthogonal projection preserves the required approximation estimate.

At the two Theorem B parameters, the certified \(\ell=2,m_{\rm az}=0\) sector supplies the required restricted instability. The general Theorem A variant explicitly retains its additional spectral hypothesis.

The argument correctly allows higher even harmonics.

### 6.3 Proposition 5.1 and §5.3

**ACCEPTED.**

The near-particle substitution explicitly establishes

\[
w'=W(s),\qquad |w|^{-3}\le8|w'|^{-3}.
\]

The Hessian decomposition has the correct positive local term \(4\pi\delta_{ij}\rho/3\), concentric spherical convention, Lipschitz subtraction and integrable exterior contribution.

The resulting inner and outer estimates are respectively \(O(\varepsilon)\) and \(O(R^{-3})\).

The revised uniqueness citation is accurate. [Loeper, Theorem 1.1 and Remark 2](https://arxiv.org/pdf/math/0504140) explicitly accommodate bounded-density uniqueness without moment assumptions, including the gravitational sign.

The modulo-translation escape proof remains valid. Uniform tightness excludes escaping translations, uniform first-moment integrability identifies the limiting translation with zero, and localization yields the simultaneous lower bounds for every \(p,q\in[1,\infty]\).

### 6.4 Angular normalization

**The normalization is correct.**

The phase-volume calculation gives

\[
(2\pi)^3(2L)\frac{T_r}{2\pi}
=8\pi^2LT_r.
\]

Averaging the normalized spherical harmonic contributes \(1/(4\pi)\), leaving \(2\pi LT_r\).

Moreover,

\[
P_2(\cos\alpha)
=\frac14+\frac38e^{2i\alpha}+\frac38e^{-2i\alpha}.
\]

Pairing the appropriate Fourier indices gives the two coefficients

\[
2\cdot\frac14=\frac12,\qquad
2\cdot\frac38=\frac34.
\]

Equation (5.7) therefore has the correct normalization.

**Minor technical correction.** Manuscript line 439 calls \(E\) a canonical action coordinate. The canonical radial action is \(J_r\). I recommend the following replacement.

> Introduce canonical action–angle variables \((J_r,L,L_z;\theta_r,\theta_\psi,\psi_{\rm node})\), and subsequently replace \(J_r\) by \(E\) using \(\partial J_r/\partial E=T_r/(2\pi)\).

The existing integral already uses the correct Jacobian.

### 6.5 Section 6

**ACCEPTED.**

Independent quadrature reproduced the reported values.

| Quantity | Independent calculation |
|---|---:|
| \(T_r(0.005)\) | 6284.41882357 |
| \(\varepsilon^{5/2}v_0^2T_r'(E)\) | 6.63100456 |
| \(v_0^2T_r'(E)/T_r^{5/3}\) | 1.75271962 |
| \(I(1)\) | 0.614953599343 |
| \(I(1)/4\) | 0.153738399836 |

The distinction between the weakly bound \(s^{5/3}\) mechanism and the scattering \(s^2\) mechanism is maintained. Neither is improperly used as a global upper bound.

## 7. Bibliography and priority audit

### 7.1 Internal hygiene

| Check | Result |
|---|---:|
| Numbered references | 43 |
| Distinct references | 43 |
| References cited in the main text | **43/43** |
| Uncited entries | 0 |
| Missing reference numbers | 0 |
| Out-of-range citation keys | 0 |
| Distinct arXiv identifiers | 15/15 |
| Distinct listed DOIs | 4/4 |

All 15 arXiv identifiers resolved to the intended works. The numbered bibliography is internally clean.

External title fidelity has two confirmed exceptions.

### 7.2 Required correction to [2]

The pinned file at commit `323f90ce180b789012dbb6ed12df51022798ccfc` has the following heading.

[**Rigorous Two-Sided Bounds on the Radial-Orbit-Instability Threshold of the Osipkov–Merritt Plummer Sphere (PC-90440)**](https://github.com/wwwbxy123/physics-commons-solutions/blob/323f90ce180b789012dbb6ed12df51022798ccfc/pc-90440/proof.md#L1)

The Wave-5 bibliography still supplies an abbreviated and differently worded title.

The scientific attribution in §1.2 is correct. [Submission #5492](https://github.com/OpenRSI-Foundation/physics-commons/issues/5492) claims a large-radius linear spectral-stability bound and leaves nonlinear orbital stability unclaimed.

### 7.3 Required correction to [6]

The pinned TeX source at commit `e9a4077f96384e118b0fb1f1457dd06a4c16a691` contains the following `\title` declaration.

[**Rigorous Existence of Exponentially Growing Radial-Orbit-Instability Modes in the Osipkov–Merritt Plummer Sphere up to \(r_a=1.03\)**](https://github.com/bochencs/pc90440-om-plummer-radial-orbit-instability-bound/blob/e9a4077f96384e118b0fb1f1457dd06a4c16a691/PC90440.tex#L33)

The current reference omits substantial parts of that title.

The four-radius attribution, radial stability statement and explicit acknowledgment following Proposition 2.5 are supported by [Chen’s submission #5454](https://github.com/OpenRSI-Foundation/physics-commons/issues/5454).

### 7.4 References [9] and [43]

Both pass the requested checks.

- **[9] Fei.** The title agrees with the [pinned `CITATION.bib`](https://github.com/felixfei-research/Research/blob/381235fe98705423dae0817f4eca523f3e751596/physics/mathematical-physics/om-plummer-quadrupole-linear-instability/CITATION.bib).
- **[43] Ma.** [Issue #13028](https://github.com/OpenRSI-Foundation/physics-commons/issues/13028) identifies Yue Ma, the December 29, 2026 date and momentum-induced growth in the linearized Plummer space.

The priority statement appropriately reserves the manuscript’s principal novelty claim for intrinsic nonlinear orbital instability. The external reports remain correctly classified as unrefereed.

## 8. Final editorial corrections

I require only the following bounded changes before unconditional sign-off.

1. **Replace the titles of [2] and [6]** with their pinned-source titles.
2. **Correct the canonical-coordinate sentence** preceding (5.6).
3. **Remove residual editorial overstatement**, particularly “one-line proof,” bold “once and for all,” and “trivially.” Align the companion verifier’s sampled-containment and tolerance messages with its actual tests.
4. **Refresh affected hashes and the companion receipt** if the verifier text changes. Preserve the accepted production certifier and deterministic payload.

The single archived production receipt is now described honestly. The closed velocity-support notation is correct throughout the relevant passages.

No additional mathematical construction, harmonic expansion, parameter sweep or production certificate redesign is required.

---

## 9. Final editorial decision

| Component | Decision |
|---|---|
| Theorem A | **ACCEPT** |
| Theorem B | **ACCEPT** |
| Symmetry-preserving variant | **ACCEPT** |
| Proposition 5.1 | **ACCEPT** |
| Modulo-translation orbital instability | **ACCEPT** |
| Section 6 | **ACCEPT** |
| Production integer certificate | **ACCEPT** |
| Companion verification logic | **ACCEPT** |
| Camera-ready manuscript | **MINOR REVISION** |

**Final score: 95/100.**

**FINAL DECISION: MINOR REVISION — mathematical acceptance granted, final editorial sign-off pending the bounded corrections above.**