## 给老大的中文终审摘要

**终审评分：88/100（28/27/17/16），Tier T2，MINOR REVISION。**

Wave-7 的核心科学计算通过了独立复核，但我暂时不签发无条件 ACCEPT。

- **W6-M1 基本关闭。** Fisher 与 observed Hessian 的数学表达和四组 Poisson/HC0 对照计算正确。
- **W6-M2 完全关闭。** 七组解析传递矩阵全部通过。700 个 Galactic-x 删块值和另外 700 个特征值删块值独立复算，14 个标准误全部吻合。
- **W6-M3 完全关闭。** \(A_Q=4.29641\) 正确，4.222 的来源和 GP 不确定性的表述合格。
- **W6-M4 尚未完全关闭。** 公开脚本依赖未提供的辅助模块和旧版内部 JSON，而且没有实现 Table 2 声称的受限 Poisson 拟合及完整偏差统计量计算。

另外发现几处需要纠正的数值和文字问题，其中最明确的是 §3.3 的 raw CatWISE 坐标，以及 §5.3 的 nuisance annihilation 误差与 JSON 不一致。

**没有发现推翻核心结论的致命数学错误。** 论文最有价值的结果仍然是共享源协方差、选择函数版本依赖，以及联合模板拟合如何改变两目录之间的统计差异。当前最合适的投稿目标是 MNRAS。

我的建议是做最后一次有明确边界的可复现性与勘误修订，然后提交。没有必要为了这篇方法论文重新启动整个宇宙学研究计划。

---

# Independent final referee report — Wave 7

**Manuscript:** *Shared-Source Covariance, Selection-Release Dependence, and Dipole Transfer in CatWISE2020 and Quaia*

**Editorial recommendation:** **MINOR REVISION**

**Scientific assessment:** Tier T2, publishable after bounded corrections.

## 1. Scope and verification standard

I independently examined the supplied manuscript, numerical supplement and Python implementation. I recalculated the principal matrix identities, contrast statistics, confidence-ellipsoid projections, transfer functions and both families of block-jackknife standard errors using independent, in-memory numerical calculations.

No subprocesses were launched, no project files were modified, and the submitted Python analysis was not executed. The local `code-review` skill could not be loaded because the read-only interface failed to initialize, so the source review was performed directly.

The following distinctions matter for final acceptance.

| Verification level | Result |
|---|---|
| Mathematical derivations | Independently reviewed |
| Numerical reconstruction from supplied covariance matrices | Passed |
| Seven analytic transfer matrices | Passed |
| All 1,400 jackknife replicate values | Passed |
| Python statistical implementation | Static review completed |
| Reproduction from original FITS files | Not performed |
| Independent regeneration of 53,000 simulated maps | Not performed |
| Authentication of the three pinned original files | Unverified |

The reconstructed JSON parsed successfully and reproduced the specified byte count of 171,891 bytes. Its SHA-256 did not match the supplied digest. Because this reconstruction involved transcription and serialization, that discrepancy cannot establish an error in the original file.

The external file digests therefore remain author-supplied provenance claims. I do not certify byte-level identity.

## 2. Scoring under the 30/30/20/20 rubric

The requested weights are retained exactly. The four category descriptions below are my operational interpretation because the previous rubric's descriptive labels were not supplied.

| Category | Maximum | Wave 6 | Wave 7 |
|---|---:|---:|---:|
| Mathematical and statistical correctness | 30 | 27 | **28** |
| Numerical evidence and empirical robustness | 30 | 27 | **27** |
| Scientific contribution and interpretation | 20 | 16 | **17** |
| Reproducibility, presentation and submission readiness | 20 | 17 | **16** |
| **Total** | **100** | **87** | **88** |

The improvement in mathematical disclosure and numerical traceability is genuine. The reduction in the final category reflects deficiencies exposed by inspecting the actual reproduction script.

A score above 90 would require a substantially more complete executable reproduction package.

---

## 3. Formal closure of Wave-6 findings

### 3.1 Moderate findings

| ID | Requirement | Wave-7 assessment | Status |
|---|---|---|---|
| W6-M1 | Distinguish expected Fisher and observed Hessian | Correct operators, both Poisson and HC0 implementations, numerical comparisons verified. One expectation statement needs qualification. | **Substantially closed** |
| W6-M2 | Complete \(A,M_{\rm eff},R\) and Galactic-x jackknife archive | All seven matrix systems and both sets of 700 replicates independently checked. | **Closed** |
| W6-M3 | Correct fiducial response, sensitivity attribution and GP uncertainty claims | Numerical values and attribution corrected. Appendix A.3 clearly identifies borrowed covariance. | **Closed** |
| W6-M4 | Complete pipeline specification and executable provenance | Considerably improved documentation, but the released script omits important calculations and depends on unavailable internal artifacts. | **Partially closed** |

### 3.2 Minor findings

| Previous requirement | Independent finding | Status |
|---|---|---|
| Correct starting point of \(18.81^\circ\) rotation | Correctly identified as S21-corrected baseline | Closed |
| Raw CatWISE to two-template rotation | \(27.038687^\circ\) verified, but raw coordinates in prose disagree with JSON | **Partial** |
| Abstract ≤250 whitespace tokens | **229 tokens** | Closed |
| Single-paragraph abstract | Confirmed | Closed |
| Restrained attenuation wording | Correctly restricted to reconstructed pipelines and suppressed eigenmodes | Closed |
| Selection-model uncertainty wording | Appropriate conditional qualifications | Closed |
| Define relative maximum-entry norm | Correct definition and numerical implementation | Closed |
| Table 3 normalization shift | \(0.0024972124\%\rightarrow0.00250\%\) | Closed |
| Table B1 Quaia difference | \(2.9745898629\times10^{-5}\rightarrow2.97\times10^{-5}\) | Closed |
| Table 9 negative 5% perturbation | \(27.1524946537\rightarrow27.152\) | Closed |
| Appendix B.2 direct double rounding | All six configurations checked | Closed |
| Explicit \(L_{X,d}\) notation | Three-row operator consistently distinguished | Closed |
| Oayda et al. publication details | MNRAS 554, Issue 1, January 2027 confirmed | Closed |
| MNRAS Key words | Five appropriate terms supplied | Closed |
| Data Availability | Present, permanent software deposit remains pending | Partial |
| Neutral manuscript language | No internal review terminology detected | Closed |
| Neutral JSON metadata | No internal wave, seat or audit jargon detected | Closed |
| Neutral, portable public script | Internal paths, filenames and dependencies remain | **Open** |

The updated Oayda bibliographic entry agrees with the [publisher's record](https://academic.oup.com/mnras/article/554/1/stag2049/9005619).

---

## 4. Independent mathematical assessment

### 4.1 Fixed normalization and operational GLS

The distinction between exact linear propagation and first-order operational propagation is now mathematically satisfactory.

For fixed design, completeness and normalization,

\[
\Sigma_{CQ}
=
L_{C,d}\operatorname{Cov}(N_C,N_Q)L_{Q,d}^{\mathsf T}
\]

is an exact finite-sample covariance identity.

The sample-mean GLS Jacobian follows correctly from differentiating the ratio,

\[
L_{\rm raw}^{\rm IF}
=
\frac{K_d-\hat d_{\rm raw}h^{\mathsf T}}{\bar n}.
\]

The cancellation of the sample-mean factor under monopole normalization is also correct,

\[
L_{\rm norm}^{\rm IF}
=
\frac{K_d-\hat d_{\rm norm}K_0}{K_0N}.
\]

The code implements both expressions consistently.

One remaining qualification concerns the word *conditional*. Holding a fitted S21 trend, a count-dependent mask and catalog-derived templates fixed defines a useful working covariance calculation. It does not automatically establish the exact conditional sampling distribution given those estimated quantities.

The present paper can retain its conditional framework with a short clarification.

### 4.2 Poisson Fisher and observed-Hessian operators

The revised distinction is correct.

For a linear-intensity Poisson model,

\[
U=D^{\mathsf T}(N/\lambda-\mathbf1),
\]

implicit differentiation gives

\[
H_{\rm obs}
=
D^{\mathsf T}
\operatorname{diag}(N/\hat\lambda^2)D,
\]

and the observed-data count Jacobian is

\[
L_{\rm obs}
=
J\left[H_{\rm obs}^{-1}
D^{\mathsf T}\hat\Lambda^{-1}\right]_{0:3,:}.
\]

The corresponding expected-information approximation replaces \(H_{\rm obs}\) with

\[
F=D^{\mathsf T}\hat\Lambda^{-1}D.
\]

The implementation correctly uses the fitted Poisson intensity as the model-based variance and squared residuals as the empirical HC0 variance. It also uses the paired residual product for the HC0 cross-block.

**One sentence in §2.1 should be corrected.**

At a fixed true parameter and fixed design,

\[
\mathbb E[H_{\rm obs}(p)]=F(p)
\]

when the mean is correctly specified. This identity does not guarantee equality of the expectations of the two random matrices evaluated at the fitted parameter.

Moreover, overdispersion alone need not change that fixed-parameter expectation if the mean remains correct.

This is a precision issue in the exposition. I found no corresponding numerical implementation error.

### 4.3 Contrast and ellipsoid theory

The following results pass mathematical review.

- The full nonsymmetric cross-covariance enters the contrast through its symmetric part.
- Positive semidefiniteness of that symmetric part is sufficient for overlap to increase the contrast statistic, assuming positive-definite contrast covariances.
- The deterministic \(B_{\min}\) bound is sharp.
- The confidence-ellipsoid projection and secular equation are correct.
- The correlated two-tracer LOTO identity correctly yields the original three-dimensional consistency test.

The canonical symmetric overlap eigenvalues independently reproduce

\[
(0.9594441,\ 2.7553792,\ 2.9134392)\times10^{-6}.
\]

The distinction between an exact geometric projection and the approximate coverage of a fitted covariance model is appropriately emphasized.

---

## 5. Independent numerical audit of Table 3

I reconstructed the contrast matrices directly from the supplied auto-covariances and nonsymmetric cross-covariances, using

\[
V_0=\Sigma_{CC}+r^2\Sigma_{QQ},
\qquad
V=V_0-r(\Sigma_{CQ}+\Sigma_{CQ}^{\mathsf T}),
\]

with \(r=72/53\).

The tail probabilities, two-sided Gaussian equivalents and ellipsoid bounds were independently evaluated.

| Estimator | \(T_0\) | \(Z_0\) | \(T_{\rm ov}\) | \(Z_{\rm ov}\) | \(B_{95}\) |
|---|---:|---:|---:|---:|---:|
| Fixed GLS, diagonal | 17.603930 | 3.464702 | 26.461730 | 4.475212 | 0.003775599 |
| Fixed GLS, exact pairs | 17.603930 | 3.464702 | 26.461691 | 4.475208 | 0.003775597 |
| Raw GLS IF | 17.604026 | 3.464714 | 26.461759 | 4.475215 | 0.003775637 |
| Monopole GLS IF | 17.604267 | 3.464745 | 26.461069 | 4.475144 | 0.003775807 |
| MLE Fisher, Poisson | 17.550531 | 3.457884 | 26.378161 | 4.466592 | 0.003763622 |
| MLE Hessian, Poisson | 17.558728 | 3.458931 | 26.388241 | 4.467632 | 0.003763340 |
| MLE Fisher, HC0 | 16.293527 | 3.294153 | 25.837565 | 4.410479 | 0.003718323 |
| MLE Hessian, HC0 | 16.301321 | 3.295188 | 25.847596 | 4.411526 | 0.003718141 |

**All eight published rows pass at their displayed precision.**

The canonical probability is independently recovered as

\[
p_3=7.6335530769\times10^{-6}.
\]

The curvature comparisons give

\[
\begin{aligned}
|\Delta Z|_{\rm Poisson}&=0.0010404435,\\
|\Delta Z|_{\rm HC0}&=0.0010467452.
\end{aligned}
\]

Both reported differences are correctly rounded.

### Relative matrix agreement

| Comparison against fixed GLS | \(\Delta V_{\max}\) | \(|\Delta T|/T\) |
|---|---:|---:|
| Exact pairs | 0.00014276% | 0.00014793% |
| Raw GLS IF | 0.01348090% | 0.00011004% |
| Monopole GLS IF | 0.02135392% | 0.00249721% |
| Fisher MLE | 0.02926799% | 0.31580923% |
| Observed-Hessian MLE | 0.59283909% | 0.27771906% |

The revised maximum-entry norm resolves the previous ambiguity.

There are two small remaining wording issues.

1. The maximum significance shift is \(0.008620109\sigma\). Use the rigorous upper bound \(0.0087\sigma\) consistently.
2. The quoted \(4.31\%\) relative change is correct for \(V_{yz}\) under observed curvature. The corresponding \(V_{xz}\) change reaches approximately **6.58%**. Avoid implying that 4.31% is the largest individual entrywise percentage.

The abstract should explicitly associate the estimator-agreement range with the common Poisson benchmark.

---

## 6. Independent verification of all seven transfer pipelines

### 6.1 Analytic matrix identities

For every configuration, I independently solved

\[
AR=M_{\rm eff}
\]

and compared all nine recovered entries with the archived analytic transfer matrix.

Across all **63 matrix entries**, the largest absolute discrepancy was

\[
\boxed{2.22\times10^{-16}}.
\]

I also checked the normalized information matrices, minimum eigenvalues, directional variances and the relation between the nominal and marginalized information.

| Pipeline | \(\lambda_{\min}\) | Maximum \(R\) discrepancy | Analytic Galactic-x SD ratio |
|---|---:|---:|---:|
| CatWISE 7 | 0.60902892 | \(1.11\times10^{-16}\) | 1.279796 |
| CatWISE 7 + zodi | 0.60902276 | \(1.11\times10^{-16}\) | 1.279799 |
| CatWISE quadratic | 0.56808247 | \(2.22\times10^{-16}\) | 1.323440 |
| Quaia 7 | 0.63760409 | \(6.94\times10^{-18}\) | 1.251305 |
| Quaia 7 + zodi | 0.63760083 | \(1.11\times10^{-16}\) | 1.251305 |
| Quaia quadratic | 0.60000909 | \(1.11\times10^{-16}\) | 1.288449 |
| Quaia own mask | 0.64835052 | \(1.11\times10^{-16}\) | 1.240283 |

The similarity theorem is correct. The manuscript also correctly distinguishes eigenmode attenuation, Euclidean singular values, worst-direction variance inflation and Galactic-x variance inflation.

The verified attenuation ranges are

- **Amplitude:** 35.1649%–43.1918%.
- **Power:** 57.9642%–67.7282%.

The abstract's rounded ranges are accurate.

### 6.2 Complete Galactic-x jackknife verification

The SD estimator is now defined adequately.

For each pipeline, the numerator is the sample SD with `ddof=1` of the analytically debiased null dipole's Galactic-x component. The denominator is \(\sqrt{(A^{-1})_{xx}}\).

For each deletion, 990 of the original 1,000 null realizations remain.

I independently recomputed

\[
{\rm SE}_{\rm JK}
=
\left[
\frac{99}{100}
\sum_{b=1}^{100}
(q_{(-b)}-\bar q_{(-\cdot)})^2
\right]^{1/2}
\]

from every supplied replicate.

| Pipeline | Replicates | Empirical SD ratio | Recomputed SE | \(z_x\) |
|---|---:|---:|---:|---:|
| CatWISE 7 | 100 | 1.301230 | 0.0283822141 | +0.7552 |
| CatWISE 7 + zodi | 100 | 1.283334 | 0.0289939663 | +0.1219 |
| CatWISE quadratic | 100 | 1.314760 | 0.0307300809 | −0.2825 |
| Quaia 7 | 100 | 1.298468 | 0.0302596225 | +1.5586 |
| Quaia 7 + zodi | 100 | 1.250397 | 0.0274468758 | −0.0331 |
| Quaia quadratic | 100 | 1.288695 | 0.0283708285 | +0.0087 |
| Quaia own mask | 100 | 1.289542 | 0.0230992213 | +2.1325 |

**Result — 700/700 replicates accounted for.**

The maximum discrepancy between my recomputed standard errors and the archived standard errors is approximately \(6.94\times10^{-18}\).

### 6.3 Additional verification of eigenvalue jackknifes

I repeated the calculation for the separate 700 minimum-eigenvalue replicates.

| Pipeline | Recomputed eigenvalue SE |
|---|---:|
| CatWISE 7 | 0.0015657771 |
| CatWISE 7 + zodi | 0.0016962595 |
| CatWISE quadratic | 0.0016730331 |
| Quaia 7 | 0.0029157392 |
| Quaia 7 + zodi | 0.0028502142 |
| Quaia quadratic | 0.0027586588 |
| Quaia own mask | 0.0026061143 |

All seven agree with the supplement to floating-point precision.

**W6-M2 is fully closed at the numerical-archive level.** Independent verification that the archived replicates originated from the claimed random draws would require executing the simulations.

### 6.4 Remaining transfer-calibration observations

Three small issues deserve attention.

- The maximum empirical SD discrepancy is \(2.132528\), slightly exceeding the literal inequality \(|z|\le2.13\). Write “approximately 2.13” or “below 2.14”.
- Galactic-y amplitude attenuation spans approximately **4.0475%–6.0116%**, which rounds to 4.0%–6.0%.
- The Quaia own-mask null mean is \(-3.99023\times10^{-4}\), approximately **−3.15 Monte Carlo standard errors** from zero. This warrants a diagnostic check. Given the number of diagnostics examined, it does not independently establish bias or a coding defect.

---

## 7. Verification of the remaining principal scientific results

### 7.1 Shared-source covariance

The match arithmetic reconciles exactly.

\[
377623-2=377621=377596+25.
\]

The two disjoint-control counts are also consistent.

| Removal policy | Removed CatWISE sources | Remaining |
|---|---:|---:|
| Unique nearest partners | 377,621 | 935,060 |
| Any neighbour within \(2''\) | 377,686 | 934,995 |

The exact-pair correction independently yields

- Maximum-entry relative difference of **0.0002696863%**.
- Frobenius relative difference of **0.0002778103%**.
- Relative contrast shift of **0.0001479272%**.

The smooth expected-overlap approximation gives a maximum-entry relative difference of approximately **1.48573%**, consistent with §3.2.

The shared-source correction is therefore substantively important in this application. Boundary leakage and the two duplicate matches are negligible at the adopted pixel resolution.

### 7.2 Selection-release dependence

From the supplied full-precision vectors, I recover

\[
\|\hat d_{Q,v1}-\hat d_{Q,v0}\|
=0.00490697914,
\]

with an angular displacement of

\[
11.7495087^\circ.
\]

Both headline results pass.

The [Quaia v0.1.0 archive](https://zenodo.org/records/8060755) and [v1.0.0 archive](https://zenodo.org/records/10403370) support the distinction between the releases.

An important attribution correction remains. The relevant passage in [Williams et al.](https://arxiv.org/pdf/2612.35505) is the unnumbered data-access statement following the acknowledgements. It explicitly excludes the zodiacal-light selection products from the linked public archive.

Replace references to “§VII” with the actual data-access statement. The manuscript's substantive caution concerning their independent GP analysis is justified.

### 7.3 Six simultaneous template refits

All six overlap-aware contrasts were reconstructed from the full-precision covariance blocks.

| Configuration | Recomputed \(T\) | \(Z_3\) | \(B_{\min,95\%}\) |
|---|---:|---:|---:|
| R1 Poisson | 11.630241 | 2.621151 | 0.001254985 |
| R1 HC0 | 11.171843 | 2.548071 | 0.001140602 |
| R2 Poisson | 11.324440 | 2.572563 | 0.001022232 |
| R2 HC0 | 10.667827 | 2.465962 | 0.000857913 |
| R3 HC0 | 11.077842 | 2.532900 | 0.000932880 |
| R4 HC0 | 10.046264 | 2.361994 | 0.000675365 |

The direct rounding of Appendix B.2's six sets of covariance matrices also passes, including all 216 displayed matrix entries.

The central scientific conclusion survives independent numerical review.

Under the adopted working covariances, simultaneous nuisance refitting substantially reduces the apparent inter-catalogue discrepancy.

The R2 HC0 order decomposition also reproduces correctly.

\[
\begin{aligned}
T_{\rm original}&=25.9132691,\\
T_{\rm covariance\ first}&=16.3692275,\\
T_{\rm vector\ first}&=16.4755020,\\
T_{\rm refitted}&=10.6678267.
\end{aligned}
\]

The symmetric descriptive allocation of 50.35% covariance contribution and 49.65% vector contribution is accurate.

### 7.4 Response factors and sensitivity calculations

The revised response factors are correct.

\[
\begin{aligned}
\beta_{\rm CMB}&=0.00123358673686,\\
A_C&=5.83663862852,\\
A_Q&=4.29641454600.
\end{aligned}
\]

The author-selected \(A_Q=4.222\) implies \(r=1.38243454\), a reduction of 1.7320% from the fiducial Quaia response.

The distinction between this illustrative numerical choice and the theoretical motivation from [Bonnefous](https://arxiv.org/abs/2602.05700) and [Takeuchi](https://arxiv.org/abs/2602.07389) is appropriate.

The Table 9 response perturbations independently reproduce

| Perturbation | Recomputed \(T\) |
|---|---:|
| −10% | 28.0400366 |
| −5% | 27.1524947 |
| +5% | 25.9277633 |
| +10% | 25.5188915 |
| Williams text-based response | 26.5397857 |
| Illustrative \(A_Q=4.222\) | 26.2573960 |

The R2 additional-floor threshold of \(0.0015839161\) also passes.

### 7.5 Transverse bound and plug-in experiment

The Williams scalar-summary reconstruction gives

\[
\Delta\chi^2_{\perp,\rm CS}=22.453695,
\]

with the 32-corner rounding range approximately

\[
[19.96169,\ 25.46026].
\]

The corresponding two-degree-of-freedom conservative tail calculation is correct under the common Gaussian covariance assumption.

The dedicated plug-in experiment's reported count-based probabilities are internally consistent.

| Diagnostic | Count | Probability | Plus-one estimate |
|---|---:|---:|---:|
| Ratio at fitted-dipole null | 210/2,000 | 0.1050 | 0.105447 |
| Drop at fitted-dipole null | 444/2,000 | 0.2220 | 0.222389 |
| Drop at pure-CMB null | 3/2,000 | 0.0015 | 0.001999 |

The interpretation of the fitted-dipole experiment as a contamination diagnostic is reasonable. Its plug-in construction limits the inferential scope.

---

## 8. Detailed audit of the Python reproduction script

This section determines my editorial recommendation.

### 8.1 Appendix C closure

| Appendix item | Implementation assessment | Verdict |
|---|---|---|
| C.1 Alternative Galactic mask | Detailed prose supplied. Script imports previously computed vectors and covariance blocks. | **Open** |
| C.2 S21 trend and refit design | OLS coefficients, normalization and analyzed domain reconcile. | Pass |
| C.3 Ancillary aggregation | Source-level arithmetic means followed by logarithm implemented correctly. | Pass |
| C.4 Poisson fitting | Free-model initialization and curvature correct. Restricted fits and deviance calculations absent. | **Open** |
| C.5 Cross-match policy | Nearest and all-neighbour counts reconcile. Exact tie and domain conventions require clarification. | Partial |
| C.6 Simulation streams | Seeds, ordering, batches and normalization conventions match the code. | Pass |
| C.7 Software and provenance | Six input hashes supplied. Missing executable dependencies and alternative-mask provenance remain. | **Open** |

### 8.2 Principal outstanding problem — incomplete executable reproduction

The script imports seven functions from an external module.

```python
from audit_catwise_quaia_real import (
    healpix_ang2pix_ring,
    self_test_healpix,
    lonlat_to_unitvec,
    eq_to_gal_matrix,
    gal_to_ecl_sinlat,
    vec_to_lb,
    ang_sep_deg,
)
```

That module is absent from the supplied three-artifact package.

More importantly, the alternative-mask calculation depends on

```python
with open(ALT_MASK_JSON, "r", encoding="utf-8") as f:
    s5 = json.load(f)[...]
```

where the input is an earlier internal verification receipt.

The script imports precomputed results instead of implementing the Galactic `NSIDE=256` mask construction, alternative estimators and HC0 covariance calculation.

This creates a concrete reproducibility failure. A reader with the six stated public inputs and the submitted Python file cannot complete the advertised analysis.

The authors should supply the missing helper module and alternative-mask implementation, or explicitly identify and archive the latter as a separate input product with its generator and checksum.

### 8.3 Table 2 likelihood calculations are absent

This is the most important new finding.

Appendix C.4 describes three likelihood models.

\[
H_{\rm free},\qquad H_1,\qquad H_0.
\]

The supplied fitter calls

```python
p_mle, lam_mle, g_mle, n_iter_mle = solve_poisson(A, p_init)
```

for the unrestricted design.

I find no construction and optimization of the restricted \(H_1\) and \(H_0\) designs, no nested log-likelihood differences, and no implementation producing the complete Table 2 deviance columns.

The top-level script invokes the unrestricted fitter for 13 configurations, which also differ from the 15 configurations tabulated in Table 2.

Consequently, the published claim that all 15 relevant fits converged cannot be established from this executable.

I am **not declaring the Table 2 deviances numerically false**. Their computational provenance is incomplete.

This must be resolved before final acceptance.

### 8.4 Newton solver safeguards

The analytic score and Hessian are correct. The convergence handling is less reliable than the manuscript implies.

- The code tests a gradient threshold of \(10^{-10}\).
- Appendix C.4 describes \(1.40\times10^{-10}\) as the stopping tolerance.
- Exhausting the iteration limit returns the current parameter vector without a failure flag.
- Exhausting the backtracking search likewise does not raise an explicit convergence failure.

The three archived canonical gradients are satisfactory. They do not establish convergence for every claimed fit.

The revised executable should record convergence status, final score norm, minimum fitted intensity and restricted-model likelihoods.

### 8.5 Cross-match edge cases

The stable angular separation sort correctly resolves several Quaia entries competing for one CatWISE entry, given the ascending initial Quaia indices.

However, `cKDTree.query(..., k=1)` does not implement a specified secondary CatWISE index preference for exactly equidistant candidates.

There is also a sample-domain difference.

The nearest-partner calculation starts from canonical-mask Quaia sources. The all-neighbour exclusion calculation queries the complete Quaia catalog.

The difference of 65 excluded sources is numerically correct. Its attribution entirely to reverse multiplicity requires demonstrating that out-of-mask Quaia sources do not contribute additional neighbours.

Two further implementation details deserve correction.

- The duplicate counter would include outer-mask losses if those losses were nonzero.
- Unequal pixel numbers identify different pixels. The code does not independently test pixel adjacency.

These limitations appear immaterial for the reported canonical result, but the public definitions should be exact.

The original [Secrest data archive](https://zenodo.org/records/8303800) also describes a strict \(W1<16.4\) selection. Quantify the effect of the manuscript's canonical \(W1\le16.4\) convention or confirm that no boundary objects differ.

### 8.6 S21 trend verification

The supplied coefficients reconcile with the mask counts.

\[
\frac{1,312,681}{23,223}=56.5250398312.
\]

The normalized completeness relation is

\[
c_C
=
1.0216569515
-
0.00073804400639\,|\beta_{\rm ecl}|.
\]

The implementation calculates the logarithm of the per-pixel mean `w1cov`, consistently with Appendix C.3.

The statistical limitation persists because the S21 trend is estimated from the same observed count map and subsequently held fixed in most covariance calculations. The manuscript now discloses this sufficiently for the restricted benchmark.

### 8.7 Simulation and numerical safeguards

The apparent 1,000-versus-7,000 ambiguity has been resolved.

| Experiment | Maps |
|---|---:|
| Seven transfer pipelines, 1,000 null maps each | 7,000 |
| Seven pipelines, six signed injections of 1,000 maps | 42,000 |
| Fitted-dipole plug-in null | 2,000 |
| Pure-CMB null | 2,000 |
| **Total** | **53,000** |

The PCG64 streams and consumption order agree with Appendix C.6.

I recommend three additional safeguards.

1. **Complex eigenvalues.** The noisy empirical transfer matrix is nonsymmetric. The implementation silently discards imaginary components using `np.real(np.linalg.eigvals(...))`. Check the imaginary part of the selected eigenvalue before accepting it as a real minimum eigenvalue.

2. **Finite-difference identity.** The code explicitly calculates the analytic identity residual at \(h=0.02\). At \(h=0.01\), it records the departure from the zero-step transfer matrix. Add the direct analytic identity comparison at both step sizes before claiming the same \(9\times10^{-16}\) bound for both.

3. **Template-rank convention.** The transfer calculation initially screens columns using an unweighted SD, whereas the regression fitter uses a weighted SD. The observed ranks are consistent, but document the distinction.

None of these findings currently invalidates Table 7.

### 8.8 Provenance and JSON neutrality

The JSON output mechanism is appropriately designed for strict serialization.

```python
json.dumps(payload, indent=2, allow_nan=False)
```

The explicit final LF and binary UTF-8 output are also appropriate.

The manuscript and numerical metadata are acceptably neutral. The public script still contains internal workflow identifiers, machine-specific paths and dependencies on older outputs.

Two further provenance corrections are appropriate.

- The `runtime_sec` field makes byte-identical JSON reproduction across executions impractical. Separate volatile runtime metadata from the deterministic scientific payload.
- The script records input SHA-256 values but does not compare them against an expected manifest. Include the executable and all imported modules in that manifest.

---

## 9. Newly identified factual and editorial corrections

### E1. Raw CatWISE coordinates

The supplement reports

\[
(l,b)_{\rm raw}
=(246.78300495^\circ,\ 23.72311742^\circ).
\]

These round to

\[
\boxed{(246.78^\circ,\ +23.72^\circ)}.
\]

Section 3.3 instead prints \((246.84^\circ,+23.68^\circ)\).

The latter coordinates give approximately \(27.106^\circ\) against the full-precision two-template direction, inconsistent with the quoted \(27.039^\circ\).

The two verified rotations are

\[
\begin{aligned}
\theta_{\rm S21\rightarrow2t}&=18.8093220^\circ,\\
\theta_{\rm raw\rightarrow2t}&=27.0386874^\circ.
\end{aligned}
\]

Correct the raw coordinates in the prose. Table 2's one-decimal coordinates are already consistent with the supplement.

### E2. Nuisance-annihilation numerical mismatch

Section 5.3 reports

\[
\max |R_{\rm nuis}|=2.54\times10^{-13}.
\]

The corresponding JSON field contains

\[
\boxed{1.1938366962\times10^{-14}}.
\]

The script evaluates the standardized nuisance basis. Use the archived result or specify the alternative basis responsible for the other value.

The unit signal-response residual of \(1.35\times10^{-14}\) is consistent.

### E3. Dependence of the profiled transverse statistic on precision

Section 5.3 describes the transverse statistic as linear in the precision matrix.

After profiling the parallel component,

\[
T_\perp(d,F)
=
d^{\mathsf T}Fd-
\frac{(e^{\mathsf T}Fd)^2}{e^{\mathsf T}Fe}.
\]

This expression is generally nonlinear in \(F\).

The order-dependent numerical decomposition remains valid because the implementation recomputes the profiled direction for each precision matrix. Revise the explanatory sentence.

### E4. Appendix A2 rounding

Reconstructing the OD-A scaling from the supplied overdispersion thresholds gives approximately

\[
T=37.8610702,\qquad
p_3=3.0245234\times10^{-8}.
\]

At three significant digits, the probability is \(3.02\times10^{-8}\). Check the printed \(3.03\times10^{-8}\) against the original unrounded calculation.

### E5. Remaining presentation details

- Describe R4 as six linear template columns plus four squared columns.
- Express the illustrative LSS amplitudes as \((1.2,1.0)\times10^{-3}\) to remove the unit ambiguity.
- Use “Williams text-based response” in place of “unrounded Williams response” since the underlying published inputs retain finite decimal precision.
- Harmonize the requested paper title and the actual title shared by the three artifacts before submission.

---

## 10. MNRAS submission readiness

The abstract passes the requested mechanical criterion.

**Independent whitespace count — 229 words.**

It is a single paragraph and distinguishes conditional noise significance from selection-model uncertainty. Its density remains high, particularly the opening coordinate specification and multiple significance comparisons.

The five selected keywords are appropriate.

The manuscript is nevertheless not fully typeset according to the [MNRAS author instructions](https://academic.oup.com/mnras/pages/General_Instructions). In particular, the journal calls for conclusions in the final numbered section, followed by unnumbered acknowledgements, data availability and references, with appendices placed after the references.

Before submission, I recommend the following production corrections.

1. Make the conclusions explicit in the final numbered section.
2. Move Appendices A–C after the references.
3. Number the equations that are used subsequently.
4. Supply the author and affiliation block.
5. Test the extensive matrix displays and Tables 2 and 7 in the actual journal layout.
6. Replace the future software-archiving promise with a permanent release location when available.

The current Data Availability statement satisfies the basic disclosure requirement. The software archive still needs completion.

---

## 11. Likely challenges from human astronomy and cosmology referees

### 11.1 Cross-pixel clustering covariance

This remains the strongest scientific challenge.

Pixel-level HC0 agreement with Poisson covariance does not establish the adequacy of the dipole covariance at low multipoles.

A human referee will reasonably ask how correlated large-scale structure, survey masks, redshift distributions and higher-multipole leakage affect the inter-catalogue contrast.

The authors have correctly identified this limitation. A realistic joint angular-covariance calculation would strengthen the paper considerably.

The current conditional methodology remains publishable if its claims remain restricted accordingly.

### 11.2 Selection-function estimation and reuse of catalog data

The most important unresolved modeling question concerns uncertainty in the adopted selection functions.

The S21 trend is estimated using the analyzed counts. Some ancillary templates are constructed from those same sources. Quaia's public selection model also has a training history.

An end-to-end simulation that repeats these estimation steps would establish how much the existing fixed-map approximation misses.

### 11.3 Physical calibration of the response ratio

The algebra for \(r=72/53\) is correct. Its physical interpretation is less secure.

Real selections involve magnitude limits, color selection, source classification, masking and population-dependent spectral responses.

A referee may request a catalog-specific response calculation using forward perturbations of the underlying selection procedure.

The paper's current sensitivity grid provides useful evidence but cannot determine that physical response.

### 11.4 Galactic-x dominance

The largest template attenuation and much of the observed contrast reduction occur along Galactic \(x\).

This is scientifically informative and potentially suspicious.

I would expect requests for sky maps showing the selection-release difference, stellar-density gradients, dust patterns, residuals and the relevant dipole components.

A small set of well-designed diagnostic figures would make the paper more persuasive than additional numerical precision.

### 11.5 Choice of nuisance models

The R1–R4 configurations demonstrate sensitivity to plausible template choices.

A referee will ask how these templates were selected and whether any configuration was preferred after inspecting the significance reduction.

The paper should explain that the reported range is a sensitivity analysis. The individual ellipsoid coverage statements apply to their respective fixed specifications and do not automatically provide simultaneous coverage across the entire model-selection exercise.

### 11.6 Interpretation of the Williams comparison

Appendix A.3 remains vulnerable to misquotation because the borrowed-covariance illustration produces a visually striking \(5.697\sigma\).

The disclaimer is adequate. I would nevertheless consider removing that significance column or presenting the illustration primarily through changes in covariance and deterministic displacement.

The published Williams GP estimator has its own sampling distribution, which cannot be established from the borrowed covariance blocks.

### 11.7 Originality

Several mathematical components rely on standard regression, likelihood and projection theory.

The paper's strongest contribution is their concrete combination in a highly overlapping pair of real quasar catalogs, together with the empirical selection-release comparison and explicitly quantified transfer losses.

The introduction and conclusions should emphasize that contribution. Claims of broad new statistical theory would invite avoidable criticism.

---

## 12. Realistic journal assessment

| Journal | Fit | Referee assessment |
|---|---|---|
| **MNRAS** | **Strongest** | Directly relevant survey analysis, catalog systematics and statistical methodology. A credible submission after the outstanding revisions. |
| **JCAP** | Strong | Attractive for cosmological inference and covariance methodology. A physically motivated correlated-LSS calculation would improve competitiveness. |
| **ApJ** | Good | Suitable observational application. The submission would benefit from stronger sky-map diagnostics and a more compact presentation. |
| **PRD** | Moderate | Relevant to isotropy tests, although the current contribution is primarily catalog methodology. A more general physical inference framework would strengthen the case. |

My preferred submission order is **MNRAS, JCAP, ApJ, PRD**.

This ranking reflects the manuscript's present scientific emphasis and the journals' respective scopes, including those of [JCAP](https://jcap.sissa.it/site/about/), [ApJ](https://journals.aas.org/scope-statements/) and [Physical Review D](https://journals.aps.org/prd/about).

---

## 13. Final acceptance conditions

I would restrict the remaining mandatory revision to four deliverables.

| Priority | Required correction | Acceptance criterion |
|---|---|---|
| **1** | Complete the public computational package | All imported helper functions and alternative-mask inputs or generators supplied, with portable paths and provenance |
| **2** | Restore Table 2 computational provenance | All 15 configurations, restricted likelihoods, deviances and convergence diagnostics independently reproducible |
| **3** | Correct remaining factual and mathematical wording | Raw coordinates, nuisance residual, profiled precision dependence, expectation qualification and remaining rounding issues reconciled |
| **4** | Finalize submission package | Neutral filenames, complete checksums, MNRAS ordering and a verified numerical release |

I would not require a complete GP retraining campaign, a new radio-survey analysis or a full cosmological simulation suite as conditions for accepting this narrowly framed methodological paper.

## 14. Final editorial decision

| Assessment | Verdict |
|---|---|
| Fatal mathematical or scientific blockers | **0 identified** |
| Outstanding substantive reproducibility finding | **1 consolidated finding** |
| Core numerical conclusions | **Verified at supplied-summary level** |
| W6-M1 | Substantially closed |
| W6-M2 | Closed |
| W6-M3 | Closed |
| W6-M4 | Partially closed |
| Score | **88/100** |
| Tier | **T2** |
| Recommended journal | **MNRAS** |
| **Final decision** | **MINOR REVISION** |

The numerical evidence supports the paper's principal methodological findings. The remaining obstacle to unconditional acceptance is the discrepancy between the breadth of the published computational claims and the coverage of the supplied reproduction script.

Once those bounded deficiencies are corrected and the release is verified, I would be prepared to recommend acceptance without another broad scientific review.