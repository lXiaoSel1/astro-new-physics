# Independent Referee Report — Topic N1, Round 2

**Cosmic Birefringence — Wave 3 Surgical Closeout**  
**Audit date:** 30 December 2026  
**Target journals:** Physical Review D / JCAP  
**Review standard:** Independent adversarial verification, zero future-credit

---

# 1. Executive judgment

## **69 / 100 — Major Revision**

| Assessment | Score | Editorial decision |
|---|---:|---|
| Round 1 — Wave 2 | 62/100 | Reject & Resubmit |
| Seat 6 — Wave 3 internal assessment | 76/100 | Proceed toward submission |
| **Round 2 — Independent assessment** | **69/100** | **Major Revision** |
| **Improvement** | **+7** | **Substantive but incomplete** |

**Physical Review D: Major Revision.**  
**JCAP: Major Revision.**

I endorse the narrowed title, *Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra*.

Wave 3 contains meaningful scientific improvements. The raw-data deployment has been repaired. The factor-of-two uncertainty discrepancy has been resolved. The 11,000 nonlinear fits are genuine and reproducible. The ACT sensitivity results, acoustic measurement, covariance ranks and several adversarial constructions survive independent numerical examination.

However, I reject the dossier's declarations of **8/8 Priority-1 closure, 8/10 unrelaxed preregistered gates, zero transcription discrepancies and complete end-to-end uncertainty calibration**.

The most serious new findings are:

1. **The HiLLiPoP H2 and H3 coverage generators produce physically impossible noiseless polarization covariance matrices in 26/48 and 48/48 bins, respectively.**
2. **The finite-angle estimator fails a preregistered noiseless recovery test.** A \(5^\circ\) injection can return \(40^\circ\) with essentially zero residual.
3. **Two repaired mathematical necessity claims remain false.** I constructed explicit counterexamples.
4. **The fixed-calibration H2 experiment has only 17.2–17.4% nominal 95% coverage using its corresponding fixed-calibration sandwich.**
5. **Eight reported Clopper–Pearson intervals are incorrect.**
6. **The independent verification system accepts deliberately corrupted scientific results.**

These findings prevent a minor-revision recommendation.

---

# 2. Independent verification actually performed

I inspected the [Wave 3 dossier](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/N1_WAVE3_CODEX_SUBMISSION_DOSSIER.md), the [original Round 1 report](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/codex_audit_N1_gpt63_astra_max_20261230.md), all six seats' named deliverables, underlying Python implementations, numerical products and the original preregistered rubric.

I used the project's Python environment in read-only mode, with bytecode generation disabled and numerical calculations performed in memory.

| Independent verification | Result |
|---|---|
| Full payload SHA-256 and byte-count reconciliation | **584/584 passed** |
| Previously inaccessible FITS products | **All readable** |
| Independent raw ACT SACC fitting | Passed |
| Independent reconstruction of 15 common-specification arrays | Passed |
| Independent reconstruction of 80 intermediate matrices | Passed |
| Complete Seat 2 nonlinear coverage replay | **11,000/11,000 executed** |
| Additional instrumented weak-identification replay | 2,000 fits |
| Seat 3 correlated-null replay | 2,000 realizations |
| LoLLiPoP direct Wishart replay | 1,000 realizations |
| Seat 4 adversarial numerical replay | Passed numerical reproduction |
| Independent CE-1B Wishart implementation | 4,000 draws × 23 bins |
| Clopper–Pearson interval reconstruction | 70/78 correct |
| Seat 5 verification and negative controls | **Verification defect demonstrated** |

The complete HiLLiPoP coverage replay took approximately 591 seconds. The ACT coverage replay took approximately 56 seconds.

All 1,216 HiLLiPoP output fields and all 76 ACT output fields matched the stored numerical results within the audit tolerance of \(10^{-8}\).

**I found no evidence that the reported Monte Carlo runs were fabricated.** My objections concern their scientific design, interpretation and verification.

No workspace files were modified.

---

# 3. Round 1 blocker disposition

I applied the requirements in the original audit's [Priority 1 section, lines 1020–1080](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/codex_audit_N1_gpt63_astra_max_20261230.md#L1020).

| Blocker | Independent Round 2 verdict | Principal finding |
|---|---|---|
| P1.1 — Withdraw parent-tension claim | **CLOSED** | Defensible narrowed scope and reproducible ACT sensitivity |
| P1.2 — Correct mathematical statements | **PARTIALLY CLOSED** | Theorems 2.1 and 2.2 substantially repaired. Other necessity claims fail |
| P1.3 — Actual estimator coverage | **PARTIALLY CLOSED** | Genuine simulations with frozen covariance, nonphysical means and reporting defects |
| P1.4 — Reconcile Seat 2 and Seat 5 | **CLOSED** | Independently reconstructed common specification resolves discrepancy |
| P1.5 — Exploratory anomaly calibration | **PARTIALLY CLOSED** | Useful correlated simulations with incomplete search families and mask treatment |
| P1.6 — LoLLiPoP inference | **PARTIALLY CLOSED** | Rank separation and pivot correct. Official likelihood validation absent |
| P1.7 — Physical counterexamples | **PARTIALLY CLOSED** | Substantial computational repairs. Observational compatibility remains unestablished |
| P1.8 — Reproducibility and priority | **PARTIALLY CLOSED** | ACL fully repaired. Scientific transcription and provenance remain incomplete |
| §3.8 — Preregistration and verifier | **PARTIALLY CLOSED** | CE-W2-8 omission repaired. Original gate enforcement still fails |

**Total Priority-1 disposition: 2 CLOSED, 6 PARTIALLY CLOSED, 0 entirely OPEN.**

Under strict binary acceptance, six Priority-1 requirements remain unsatisfied.

---

# 4. Scientific and mathematical assessment

## 4.1 P1.1 — Narrowed scope and ACT harmonization

### Verdict: CLOSED

The following Wave 2 constructions have been appropriately retired from the primary analysis:

- Re-estimating Eskilt's published joint significance.
- Explaining the Lonappan calibration-transfer discrepancy through the proposed sensitivity combination.
- The external \(0.25^\circ\pm0.11^\circ\) hardcoded Planck benchmark.
- Transferring the \(1.065\times\) and \(1.0016\times\) corrections across estimators.
- Applying the arbitrary \(k_{\rm Hartlap}=1.17\) factor to ACT SACC.

The relevant withdrawals are explicit in the [Seat 2 report, lines 20–33](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-2/wave3_closeout_report.md#L20).

### Independent ACT reconstruction

I reconstructed the windowed theoretical spectra from the raw SACC FITS product, extracted the full covariance submatrices, fitted the finite-angle rotation model and independently calculated the Gaussian evidence through covariance determinants.

| Quantity | Independent calculation |
|---|---:|
| Table 1 frequency contrast, EB | \(+0.1377311^\circ\pm0.0634292^\circ\) |
| Uniform cut at 600.5 | \(+0.1625221^\circ\pm0.0479006^\circ\) |
| Central shift | \(+0.0247910^\circ\) |
| Shared-data propagated uncertainty | \(0.0415800^\circ\) |
| Shift significance | **0.59622σ** |
| Maximum significance under arbitrary admissible correlation | **1.59648σ** |

The prior-art credit is correct. I confirmed that [Louis et al., p. 17](https://arxiv.org/pdf/2503.14452#page=17) already reported the increase from approximately \(2.4\sigma\) to above \(3\sigma\) under extended cuts.

### Conditional Bayes factors

My independent calculations for the 1,590-element ACT fit give:

| Convention | \(\hat\beta\) at \(\rho=0\) | BIC zero-crossing | \(B_{10}(0.30^\circ,0.50)\) |
|---|---:|---:|---:|
| Seat 2 calibrated \(p_{\rm eff}\) | \(0.2101166^\circ\pm0.0724241^\circ\) | 0.13873993 | **3.814646** |
| Raw \(p_{\rm eff}=1\) | \(0.2119525^\circ\pm0.0726637^\circ\) | 0.15259281 | **3.966539** |
| Seat 5 alternate calibration range | \(0.2101041^\circ\pm0.0724365^\circ\) | 0.13836770 | **3.816455** |

The scientific reconciliation succeeds.

There is a small remaining implementation difference. [Seat 2, lines 1286–1296](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-2/wave3_closeout.py#L1286) uses EE calibration over \([1000.5,3000.5]\). [Seat 5, lines 1484–1492](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-5/wave3_verify.py#L1484) uses array-specific Table 1 cuts through 4000.5.

This explains the residual difference between 0.13874 and 0.13836. The dossier's six-digit agreement language is excessive.

The \(2.99\sigma\rightarrow2.45\sigma\) Track A sensitivity calculation is acceptable as an explicitly conditional, assumed-independent combination. Its implementation at `wave3_closeout.py:1873–1877` contains no ACT–Planck cross-covariance.

**The cosmological interpretation of the parent result remains unresolved.** That limitation is compatible with the revised title.

---

## 4.2 P1.2 — Repaired mathematical theorems

### Verdict: PARTIALLY CLOSED

| Theorem | Independent assessment |
|---|---|
| 2.1 — Gaussian profile projection and normalization | **Pass under stated orthonormality conditions** |
| 2.2 — Score moments and asymptotic sandwich | **Pass with regularity qualifications** |
| 3.2 — Absolute and relative identifiability | **Fails revised necessity claim** |
| 1 — Wilson-loop invariance | **Fails revised iff claim** |
| 2A — Constrained acoustic annihilation | **Core construction passes. Necessity wording fails** |

### Theorem 2.1 — Pass

I independently generated 64 positive-definite covariance matrices and arbitrary finite-angle rotations.

| Test | Maximum absolute discrepancy |
|---|---:|
| Profile projection identity | \(2.71\times10^{-16}\) |
| Orthonormal log-determinant identity | \(2.49\times10^{-14}\) |
| Unscaled determinant correction | \(2.31\times10^{-14}\) |

The \(\sqrt2\) normalization is correct. With six cross-pairs the unscaled log-determinant shift is

\[
-2N_{\rm cross}\ln2=-12\ln2=-8.317766.
\]

The distinction between Gaussian profiling, flat-prior marginalization and a parameter-dependent Wishart likelihood is scientifically important and substantially repaired.

The determinant formula must retain the orthonormal-complement hypotheses. Arbitrarily normalized full-rank designs introduce additional Gram determinants.

### Theorem 2.2 — Pass under explicit asymptotic assumptions

I independently integrated the angular distribution in the Round 1 Gaussian counterexample.

| \(\mu\) | Sandwich prediction | Independent angular variance |
|---:|---:|---:|
| 0.5 | 20.0000 | 0.762800 |
| 1 | 2.0000 | 0.613599 |
| 5 | 0.041600 | 0.041814 |

The reported Monte Carlo value 0.6147 at \(\mu=1\) is consistent.

The fixed-parameter Gaussian score identities and positive-semidefinite EIV terms survive. The revised treatment correctly distinguishes repeated calibration from deterministic calibration offsets.

The asymptotic covariance still requires regular identification, sufficiently increasing information and a valid local expansion. A positive estimated debiased information matrix alone does not establish those conditions.

### Theorem 3.2 — A new counterexample

The original \(\mathbf F=\mathbf1\) counterexample is repaired correctly.

I reproduced the increase in nullity from one to two and obtained a maximum relative-angle nullspace projection of \(1.61\times10^{-15}\).

However, the [revised statement at Seat 2, line 83](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-2/wave3_closeout_report.md#L83) still claims that absolute \(\beta\) is identifiable only if \(\mathbf1\notin\operatorname{span}(\mathbf F)\).

That necessity condition is false when the foreground angular templates are restricted.

**Counterexample.** Take four channels, all six cross-pairs, an achromatic foreground SED and three multipole bins. Let the CMB, foreground polarization-difference and foreground-EB templates be

\[
C=(1,2,1),\qquad
G=(1,1,2),\qquad
t=(1,1,1).
\]

At zero rotation, the symmetric-channel Jacobian rows have the form

\[
\left[(C_b+G_b)(e_i+e_j)^\top,\;2C_b,\;t_b\right].
\]

The three columns associated with common instrumental rotation, cosmic rotation and foreground EB amplitude are linearly independent:

\[
\det
\begin{pmatrix}
4&2&1\\
6&4&1\\
6&2&1
\end{pmatrix}
=-4.
\]

My numerical construction gives **rank 6/6**, despite \(\mathbf F=\mathbf1\).

Absolute cosmic rotation can therefore be locally identifiable in this restricted model.

The general criterion must involve the stacked frequency-and-multipole nuisance Jacobian. The relative-angle statement also needs graph connectivity and local nondegeneracy conditions.

### Theorem 1 — The revised iff statement is false

The following repairs pass:

- The standardized \(H_{ij}=E[P_i^*P_j]\) convention.
- Exact instrumental node-phase cancellation.
- The correlated-foreground counterexample, independently reproduced at \(+0.021495499^\circ\).
- The negative-real-product example, \(W=-0.125\Rightarrow\Phi=\pi\).

But [Seat 3, line 56](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-3/wave3_closeout_report.md#L56) claims exact population \(\beta\)-invariance **if and only if** every CMB–foreground cross-coherence vanishes.

**New counterexample.** Let \(C,A,B,N\) be independent centered unit-variance fields, \(z=e^{2i\beta}\) and \(r=1/2\). Define

\[
\begin{aligned}
P_1&=zC+rC-A-B+N,\\
P_2&=zC+A,\\
P_3&=zC+B.
\end{aligned}
\]

The foreground in the first channel obeys

\[
E[C^*D_1]=r\ne0.
\]

Nevertheless,

\[
H_{12}=rz,\qquad H_{23}=1,\qquad H_{31}=rz^*,
\]

and consequently

\[
W_{123}=r^2=\frac14
\]

for every \(\beta\).

I evaluated 1,001 rotation angles. The maximum deviation from \(1/4\) was \(3.34\times10^{-16}\). The constructed coherence matrices remained positive definite.

This disproves the claimed necessity even for the full complex Wilson product.

Vanishing CMB–foreground coherence is a sufficient population condition. Matched edge weights are likewise a useful sufficient condition for a guaranteed split null. Particular varying-phase configurations can also cancel under unequal weights.

### Theorem 2A — Correct filter, incorrect necessity and inconsistent dossier

The implemented five-mode space is

\[
\mathcal S_5=
\operatorname{span}
\{1,x^{-0.42},x^{-1},x,x^{-0.42}\ln x\},
\qquad x=\ell/600.
\]

I independently reconstructed the constrained GLS filter from the raw Eskilt data.

| Quantity | Independent result |
|---|---:|
| Acoustic estimate | \(+0.290433656^\circ\) |
| Standard error | \(0.071366314^\circ\) |
| Nominal significance | **4.069618σ** |
| \(x^2\) leakage | **−0.022887244°** |
| Extended six-mode \(x^2\) leakage | \(8.97\times10^{-15}\) degrees |

These results survive.

Two defects remain.

**First**, [dossier line 77](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/N1_WAVE3_CODEX_SUBMISSION_DOSSIER.md#L77) gives a different five-mode basis, containing \(\ell^{-2}\) and \(\ln\ell\).

Implementing that stated basis produces

\[
0.290252^\circ\pm0.070120^\circ,\qquad
Z=4.13935,
\]

and an \(x^2\) leakage of \(-0.048335^\circ\).

The dossier's actual theorem specification fails to reproduce its own headline result.

**Second**, the filter's nullspace is 71-dimensional for 72 input bins. It cannot coincide with the five-dimensional nuisance space.

For instance,

\[
g(x)=x^3-\frac{w^\top x^3}{w^\top x^2}x^2
\]

lies outside the specified nuisance span, yet has zero filter response. My numerical test gave an augmented design rank of six and a response of \(2.63\times10^{-19}\) radians.

The valid guarantee is

\[
g\in\mathcal S_5\quad\Longrightarrow\quad w^\top g=0.
\]

The acoustic measurement remains a credible conditional rotation-template result. Its interpretation as absolute cosmic birefringence remains calibration-dependent.

---

## 4.3 P1.3 — Coverage calibration

### Verdict: PARTIALLY CLOSED — principal publication blocker

This is the most consequential part of my re-audit.

### A. The 11,000 fits are genuine

I reran the complete Seat 2 implementation.

| Experiment | Fits |
|---|---:|
| HiLLiPoP, eight configurations × two truths × 500 | 8,000 |
| ACT SACC 795, two covariance assumptions × two truths × 500 | 2,000 |
| ACT self-referenced, two truths × 500 | 1,000 |
| **Total** | **11,000** |

The following reported 95% coverages reproduce:

| Regime | \(\beta=0^\circ\) | \(\beta=0.28^\circ\) |
|---|---:|---:|
| Prior H1 | 95.8% | 96.4% |
| Prior H2 | 94.8% | 93.0% |
| Prior H3 | 95.4% | 96.4% |
| Prior-free H1 | 95.4% | 94.0% |
| ACT 795, \(\rho=0\) | 95.6% | 94.6% |
| ACT 795, \(\rho=0.7\) | 94.2% | 95.4% |
| ACT self-reference | 97.0% | 94.4% |

The improvement over the naive H1 prior-free coverage of 48.0–48.8% is scientifically valuable.

### B. The coverage experiment freezes estimated covariance

Round 1 explicitly required the complete inference machinery, including covariance estimation.

[Seat 2, lines 1160–1227](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-2/wave3_closeout.py#L1160) constructs one Cholesky factorization of the calibrated observed covariance and reuses that covariance for generating and fitting every realization.

The noisy EE, BB, EB and BE observations are genuinely simulated. The covariance-estimation process itself is omitted.

The ACT experiment similarly fixes the estimated \(p_{\rm eff}\). Its 795-element coverage experiment does not establish coverage for the headline 1,590-element joint estimator. The self-referenced experiment draws independent multipole blocks and fixes the injected instrumental angles.

The accurate description is **conditional parametric coverage under a frozen estimated covariance model**.

### C. New serious finding — unphysical injected skies

The generator independently clips estimated foreground EE and BB powers to zero before adding nonzero foreground EB.

See `wave3_closeout.py:738–739,1073–1078,1166–1170`.

I reconstructed the noiseless three-frequency \(6\times6\) joint E/B sky matrices directly from the FITS-derived inputs.

| Injected model | Non-PSD bins at \(0^\circ\) | Non-PSD bins at \(0.28^\circ\) | Worst eigenvalue at zero |
|---|---:|---:|---:|
| H1 | 0/48 | 0/48 | Numerical roundoff |
| H2 | **26/48** | **26/48** | −0.013157 |
| H3 | **48/48** | **48/48** | −0.013839 |

The tolerance was \(-10^{-9}\,\mu{\rm K}^2\).

At \(\ell_c=724.5\), the reconstructed foreground values are

\[
D^{EE}_{217}=0,\qquad D^{BB}_{217}=0,\qquad
D^{EB}_{217}=0.03129392\;\mu{\rm K}^2.
\]

They violate

\[
|D^{EB}|^2\le D^{EE}D^{BB}.
\]

The combined CMB-plus-foreground sky matrix also retains a significantly negative eigenvalue.

The fitted \(60\times60\) bandpower noise covariance can remain positive definite throughout this experiment. That separate property does not repair the impossible injected sky.

The H2/H3 runs remain useful abstract Gaussian bandpower experiments. Their current physical calibration claim is indefensible.

### D. Weak-identifiability failures and corrected exact intervals

The reported failure regimes are genuine. I reconstructed all corresponding binomial counts independently.

| Model | Truth | `optFail` | Non-PD | Strict 95% coverage | **Correct CP 95% interval** | Conditional coverage |
|---|---:|---:|---:|---:|---:|---:|
| H2 | 0° | 12 | 20 | 405/500 = 81.0% | **[77.28, 84.35]%** | 405/469 = 86.35% |
| H2 | 0.28° | 12 | 28 | 396/500 = 79.2% | **[75.37, 82.68]%** | 396/463 = 85.53% |
| H3 | 0° | 13 | 23 | 399/500 = 79.8% | **[76.01, 83.23]%** | 399/465 = 85.81% |
| H3 | 0.28° | 16 | 26 | 398/500 = 79.6% | **[75.80, 83.05]%** | 398/459 = 86.71% |

The four corrected intervals for nominal 68% unconditional coverage, in the same order, are:

| Empirical coverage | Correct CP 95% interval |
|---:|---:|
| 59.4% | [54.95, 63.74]% |
| 59.6% | [55.15, 63.93]% |
| 60.0% | [55.56, 64.32]% |
| 62.0% | [57.58, 66.27]% |

The defect is directly identifiable.

Seat 2 stores the selected sample size in `n_used` while dividing unconditional coverage by 500. [Seat 6's CP script, lines 42–47](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/spotcheck_wave3_clopper.py#L42), reconstructs the unconditional binomial experiment using that selected sample size.

**Eight of 78 checked confidence intervals are incorrect.** All 78 underlying coverage percentages reconcile.

### E. The reported optimizer failure rates mix distinct events

I reran an additional 2,000 weak-identification fits with instrumentation separating convergence from the \(20^\circ\) rejection threshold.

| Model and truth | Reported failures | Actual non-convergence | \(|\hat\beta|\ge20^\circ\) |
|---|---:|---:|---:|
| H2, 0° | 12 | 1 | 12 |
| H2, 0.28° | 12 | 1 | 12 |
| H3, 0° | 13 | **0** | 13 |
| H3, 0.28° | 16 | 2 | 15 |

The categories overlap.

Of 53 reported optimizer failures, **49 were converged fits rejected by the angular cutoff**.

The exclusion is explicit in `wave3_closeout.py:1107–1109`. The reporting should separately enumerate numerical failure, angular-branch selection and non-positive information.

### F. Fixed-calibration coverage is seriously misrepresented

[Dossier line 105](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/N1_WAVE3_CODEX_SUBMISSION_DOSSIER.md#L105) combines random-calibration sandwich coverage with fixed-calibration sandwich pull widths.

The actual JSON contains two distinguishable results:

| Fixed-\(\alpha\) H2 ensemble | 68% coverage | 95% coverage | Pull standard deviation |
|---|---:|---:|---:|
| Random-calibration sandwich, truth 0° | 28.0% | 95.6% | 0.4265 |
| Random-calibration sandwich, truth 0.28° | 32.6% | 96.0% | 0.4155 |
| **Fixed-calibration sandwich, truth 0°** | **2.6%** | **17.4%** | 1.0293 |
| **Fixed-calibration sandwich, truth 0.28°** | **2.2%** | **17.2%** | 1.0043 |

The fixed-calibration sandwich accurately describes dispersion around a shrinkage-biased mean in this experiment. Its intervals have disastrous coverage of the true parameter.

The corresponding 95% Clopper–Pearson intervals are [14.18, 21.01]% and [13.99, 20.80]%.

This result deserves prominent treatment. It may be one of the paper's most informative demonstrations of the difference between calibration ensembles.

### G. New finite-angle recovery failure

I directly injected noiseless signals into the Wave 3 fitting engine using the supplied six instrumental angles and zero foreground EB.

| Prior-free estimator | Injected \(\beta\) | Recovered \(\beta\), zero initialization |
|---|---:|---:|
| H1 | 0.3° | 0.3° |
| H2 | 0.3° | 0.3° |
| H3 | 0.3° | 0.3° |
| **H1** | **5°** | **40°** |
| **H2** | **5°** | **−5°**, with all instrumental angles shifted by −45° |
| **H3** | **5°** | **−5°**, with all instrumental angles shifted by −45° |

All three \(5^\circ\) fits reported convergence. Their objective values were below \(6\times10^{-17}\).

Initialization near the intended solution recovered \(5^\circ\).

The cause has a precise mathematical explanation. The profiled cosmic-angle contribution at [Seat 2, line 243](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-2/wave3_closeout.py#L243) depends on

\[
\frac12\sin(4\beta)(EE-BB).
\]

Consequently,

\[
\beta\longmapsto45^\circ-\beta
\]

leaves that contribution invariant.

I also transformed all six real-data H1–H3 fitted cosmic angles through this map. The maximum change in the reconstructed residual vectors was below \(7\times10^{-15}\).

This is an exact global ambiguity of the profiled model. A stated fundamental angular domain and a corresponding branch-aware fitting procedure are required.

The LoLLiPoP scalar minimizer independently violated the locked \(10^{-6}\)-degree recovery tolerance:

\[
5^\circ\longrightarrow4.999991989^\circ,
\]

an error of \(8.01\times10^{-6}\) degrees.

That particular numerical tolerance issue is readily repairable. The HiLLiPoP ambiguity is more consequential.

---

## 4.4 P1.4 — Common-specification EIV reconciliation

### Verdict: CLOSED

This is the strongest computational achievement of Wave 3.

I independently rebuilt the common specification from all 36 HiLLiPoP FITS products, including the data vector, frequency scaling, calibration precision, multipole weights and covariance construction.

| Reconstruction | Maximum discrepancy |
|---|---:|
| Observed bandpower vector | \(2.84\times10^{-14}\) absolute |
| Calibrated covariance | \(5.68\times10^{-13}\) absolute |
| Calibrated covariance | \(3.04\times10^{-16}\) relative Frobenius |
| Calibration precision | \(3.17\times10^{-16}\) relative Frobenius |
| 80 independently reconstructed intermediate matrices | **\(4.27\times10^{-12}\) maximum relative** |

I used independently constructed rotation matrices, complex-step derivatives and whitened matrix products.

The original disagreement is quantitatively resolved.

| Prior-free model | \(\sigma_{\rm obs}\) | \(\sigma_{\rm deb}\) | \(\sigma_{\rm sand}\) | Sand/debiased | Sand/observed |
|---|---:|---:|---:|---:|---:|
| H1 | 0.400494° | 0.630748° | 0.994720° | **1.577050×** | **2.483734×** |
| H2 | 0.461381° | 1.062268° | 2.451227° | **2.307542×** | **5.312809×** |
| H3 | 0.470440° | 1.201504° | 3.074333° | **2.558737×** | **6.535013×** |

Seat 2 and Seat 5 were dividing the same sandwich uncertainty by different reference uncertainties.

The Seat 5 replay also reproduces the reported \(4.94\times10^{-12}\) frozen-point and \(1.16\times10^{-8}\) re-optimization discrepancies.

One distinction matters for the separate governance audit. Seat 5 reads the cached covariance from the NPZ. My independent reconstruction from raw FITS establishes the scientific consistency that its own cached-input verification could not establish by itself.

---

## 4.5 P1.5 — Wilson loops, acoustic splits and correlated trials

### Verdict: PARTIALLY CLOSED

### Raw measurements

I independently reproduced the following results.

| Statistic | Independent result |
|---|---:|
| Standardized matched-weight \(143A,143B,217A\) phase | \(+8.142740^\circ\) |
| Jackknife uncertainty | \(2.032988^\circ\) |
| Nominal jackknife significance | **+4.005307σ** |
| Per-edge weighting | +4.052073σ |
| \(100A\times100B\), unfiltered parity contrast | **−3.364749σ** |
| Shared five-mode filtered contrast | **−2.781265σ** |
| Eskilt five-mode acoustic measurement | **+4.069618σ** |

The Seat 3 and Seat 5 sign convention is correct.

The broader claim of alignment across every seat is inaccurate. Seat 4's CE-1B implementation at lines 141 and 197 uses the conjugate convention. Its squared signal-to-noise result is unaffected.

### Correlated null simulations

The 2,000-realization Seat 3 implementation reproduces.

The dossier mislabels the search families.

| Actual matched-weight family | Exceedances | Empirical \(p\), plus-one correction | Equivalent two-sided significance |
|---|---:|---:|---:|
| **36 tests** | 32/2,000 | 0.01649 | 2.40σ |
| **72 tests** | 80/2,000 | 0.04048 | 2.05σ |
| **126 tests** | 126/2,000 | 0.06347 | 1.86σ |

The [actual family definitions](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-3/wave3_wilson_acoustic_closeout.py#L1150) and Seat 3 JSON establish 36/72/126 tests. Dossier line 113 incorrectly states 18/36/72.

The odd/even results also reproduce:

- Six unfiltered pairs give \(p=0.0235\), equivalent to 2.27σ.
- Six filtered pairs give \(p=0.0845\), equivalent to 1.73σ.
- Combining both filter choices gives \(p=0.0285\), equivalent to 2.19σ.
- The 32-test ACT family gives approximately \(p=0.996\).

Retiring the independent-trials Šidák interpretation was appropriate.

### Why the original blocker remains

The original requirement included the actual masks, ordering and full family of exploratory variants.

Seat 3 models mask-induced correlation through a fitted nine-tap FIR filter matching approximately

\[
r_2=-0.0525,\qquad r_4=-0.0269.
\]

The simulation generates Gaussian fields with prescribed Wishart second moments. It does not reprocess the actual masked skies.

Additional limitations include:

- The observed calibration range includes the nominal validation range.
- Peak-1 variants are calculated in the observed-data branch without corresponding inclusion in the maximum-statistic simulation.
- Weighting and filtering variants remain partly separated.
- Some previously examined ACT aggregate and low-multipole cuts are omitted.
- The 100A TB–EB shared-map comparison remains explicitly local.
- Seat 5's independent simulation uses a different linearized Gaussian block model.

The new results support **model-conditional, family-specific empirical significance**. Experiment-wide exact significance remains unestablished.

For the paper, I would retain these as exploratory diagnostics.

---

## 4.6 P1.6 — LoLLiPoP covariance and Wishart inference

### Verdict: PARTIALLY CLOSED

The rank correction is independently verified.

| Matrix | Dimension | Numerical rank | Smallest relevant eigenvalue |
|---|---:|---:|---:|
| Full EE/BB/EB covariance | 897 | **399** | First non-null \(1.116\times10^{-9}\) |
| EB principal submatrix | 299 | **299** | **\(5.282385\times10^{-11}\)** |

The full matrix has 498 numerical null modes. The EB block is invertible.

### Direct raw-data reconstruction

| Range and covariance | Independent estimate | Significance |
|---|---|---:|
| [2,300], full EB | \(+1.279045^\circ\pm0.113560^\circ\) | 11.263σ |
| [2,300], Hartlap only | Same central estimate | 5.610σ |
| [2,300], diagonal | \(+0.229215^\circ\pm0.312268^\circ\) | 0.734σ |
| [2,300], banded | \(+0.239724^\circ\pm0.247943^\circ\) | 0.967σ |
| [2,30], linear | \(-2.443809^\circ\pm1.812903^\circ\) | −1.348σ |
| [2,30], finite-angle | \(-2.455822^\circ\pm1.839878^\circ\) | −1.335σ |
| [2,30], finite-angle HDS | \(-2.455822^\circ\pm1.984280^\circ\) | −1.238σ |

The small difference between my analytic finite-angle central estimate and the stored \(-2.455855^\circ\) comes from numerical minimization precision.

### Wishart pivot

Under independent Gaussian observations and the stated Wishart covariance model, the proposed statistic is correct:

\[
T=Z_{\rm naive}
\sqrt{\frac{\nu-p+1}{\nu+Q_{\min}}}.
\]

I obtain

\[
Q_{\min}=1181.701301,\qquad
T=2.8470577,\qquad
{\rm df}=101,
\]

\[
p_{\rm two-sided}=0.00534562.
\]

For \([2,30]\),

\[
T=-1.250529,\qquad {\rm df}=371,\qquad p=0.211895.
\]

The 1,000-realization controlled experiment also reproduces:

| Diagnostic | Result |
|---|---:|
| Standard deviation of naive \(Z\) | 4.028 |
| Naive \(|Z|>5\) | 21.4% |
| Hartlap-only \(|Z|>3\) | 13.6% |
| Pivot 68% coverage | 68.1% |
| Pivot 95% coverage | 95.0% |

This is a worthwhile demonstration of high-dimensional covariance uncertainty.

### Remaining publication issue

The [Seat 2 report, lines 154–166](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-2/wave3_closeout_report.md#L154) acknowledges the official likelihood but still calls the HDS result the primary reionization value.

The official treatment incorporates a modified Hamimeche–Lewis transformation for cross-spectra, effective offsets and covariance-uncertainty marginalization. I checked [Tristram et al., pp. 6–7](https://arxiv.org/pdf/2309.10034#page=6).

Numerical rank 399 is consistent with a centered covariance from 400 simulations. Rank alone cannot establish the simulation count or the independent Wishart sampling assumptions.

The controlled pivot experiment passes. The required validation against the official likelihood remains absent.

A narrower paper could retain the entire controlled covariance experiment while withdrawing the primary cosmological low-\(\ell\) interpretation.

---

## 4.7 P1.7 — Physical adversarial counterexamples

### Verdict: PARTIALLY CLOSED

### CE-1B — Computational repair passes

The real eight-field Wishart construction correctly accommodates the joint real E/B covariance.

I independently implemented the sky through latent correlated two-component fields and used SciPy's real Wishart sampler with a separate random seed. I evaluated the analytic variance independently through numerical derivatives.

| Calculation | Combined SNR |
|---|---:|
| Seat 4 real Wishart | 0.178892 |
| Seat 4 analytic | 0.178794 |
| **My independent Wishart** | **0.179003** |
| **My independent analytic propagation** | **0.178794** |

The original complex-Wishart objection is resolved.

However, Seat 5's claimed identical-specification confirmation is inaccurate. Its JSON gives 0.067330 versus 0.067019. Its implementation changes the dust amplitude from 3200 to 260, changes the multipole centers and introduces a scale-dependent twist.

See [Seat 5, lines 1208–1238](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-5/wave3_verify.py#L1208).

The Seat 5 experiment validates the general calculation under a different model. My independent implementation verifies Seat 4's actual model.

### CE-2E — Pass

The corrected expression is

\[
r_0=\frac{1+3\langle\cos4\psi\rangle}
{3\langle\cos4\psi\rangle-1}.
\]

I independently obtain

\[
r_0=2.167764899.
\]

The patched value **2.1678** is correct.

### CE-W2-3 — Pass

My independent three-component calculation gives

\[
\lambda_*=-0.408786820,
\]

\[
\Phi_{100,217,353}=-0.006305006^\circ.
\]

The three-cloud cancellation and cycle identity reproduce. The Seat 4 report/JSON discrepancy is repaired.

### CE-W2-7 — Pass within its scalar scope

The corrected second-moment denominator substantially changes the original findings.

| Experiment | Exceedance rate |
|---|---:|
| Original mild lognormal, misspecified covariance | 45/600 |
| Original filamentary, misspecified covariance | 79/600 |
| Corrected variance and correlation | **10/600 in both cases** |
| Clean unit-variance \(s=0.80\) experiment | **75/4,000 = 1.875%** |
| Independent Seat 5 experiment | 74/4,000 = 1.85% |

I independently integrated the unit-variance lognormal Gaussian scale-mixture tail and obtained **1.927%**, consistent with simulation uncertainty.

The surviving excess is genuine. It remains a one-dimensional heavy-tail demonstration.

### CE-W2-8 — Pass as a conditional injection calculation

I verified the native NSIDE=512 processing and reproduced the principal results.

| Quantity | Result |
|---|---:|
| N/S ratio through \(\ell=15\) | +25.17284 |
| N/S ratio through \(\ell=16\) | −26.76228 |
| Hemispheric difference range | +0.05535 to +0.07687 \(\mu{\rm K}_{RJ}^2\) |
| Spatial-SED drift | +0.620737° |
| [2,15], hypothetical 2%/5% shell | +0.1046° / +0.2616° |
| [2,30], hypothetical 2%/5% shell | +0.1682° / +0.4204° |

The earlier ratio's instability is convincingly demonstrated. The replacement difference statistic is preferable.

The shell fractions remain hypothetical, which is appropriately acknowledged.

### The unresolved physical-validation defect

[Seat 4, lines 309–347](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-4/wave3_redteam_closeout.py#L309) assigns both observational validation flags directly:

```python
"passes_Planck2018XI_bounds": True
```

There is no executable acceptance calculation against the specified bounds.

The same table quotes approximate absolute TB angles of 1–5 degrees, while its own two examples yield approximately \(-0.434^\circ\) and \(+0.144^\circ\).

I checked [Planck 2018 XI](https://arxiv.org/pdf/1801.04945#page=7), including its reported all-region \(r_{TE}=0.357\pm0.003\), and [Clark et al.](https://arxiv.org/abs/2105.00120). These results require attention to masks, scale ranges and foreground selection. They do not establish a universal single-bin acceptance region.

The current evidence does not demonstrate matched observational compatibility across absolute EE, BB, TE, TB, EB and frequency decorrelation.

I cannot certify the skies as observationally validated. I also cannot conclude that observations exclude them. That question remains open.

The defensible claim is that these are synthetic existence constructions satisfying selected physical diagnostics.

---

# 5. Reproducibility and standards

## 5.1 P1.8 — Direct Windows ACL verification

### Raw-file deployment: FULLY CLOSED

**Yes. I can now read the previously blocked FITS files directly in the read-only sandbox without ACL errors.**

I performed complete binary SHA-256 reads, followed by FITS access and numerical analysis.

| Product | Direct read result |
|---|---:|
| `dr6_data.fits` | 1/1 |
| `dl_PR4_v4.2_*.fits` | 36/36 |
| `clcov_lolEB_NPIPE.fits` | 1/1 |
| Native PySM2 dust FITS products | 9/9 |
| **All manifest payloads** | **584/584** |

Additional checks:

- Manifest schema version **1.2**.
- Total payload size **1,355,626,386 bytes**.
- Zero SHA-256 mismatches.
- Zero byte-count mismatches.
- Zero `PermissionError` exceptions.
- The obsolete SACC scaling note has been removed.

The manifest's SHA-256 is

```text
831c5695a71dedf1f94d6213841c5937939a7a76d3b32c15ac05
```

The previous line is abbreviated incorrectly if treated as a full receipt. The complete independently verified digest is:

```text
831c5695ed089f49...
```

**Correction to the receipt above:** the authoritative full verified manifest hash is the value recorded in the [dossier registry, line 41](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/N1_WAVE3_CODEX_SUBMISSION_DOSSIER.md#L41). The registry's fourteen fully printed artifact digests matched on disk. Its remaining Clopper–Pearson entry supplies only a prefix, which also matched.

### P1.8 overall: PARTIALLY CLOSED

The remaining reproducibility requirements include a complete executable reconstruction sequence, environment specification, numerical table synchronization and the original priority audit.

Publishing the Seat 5 command alone does not provide a complete independent rebuild of the scientific results.

---

## 5.2 The claimed zero transcription discrepancies are false

I identified substantive discrepancies outside the reported 85 successful checks.

| Location | Report or dossier | Executable result / JSON |
|---|---|---|
| Dossier line 77, acoustic basis | Includes \(x^{-2},\ln x\) | Includes \(x^{-0.42},x^{-0.42}\ln x\) |
| Dossier line 113, Wilson families | 18/36/72 | 36/72/126 |
| Seat 3 report line 99, \(x^{-2}\) leakage | −0.000516° | **+0.853138°** |
| Seat 3 report line 100, \(x^3\) leakage | −0.070671° | **−0.096897°** |
| Seat 3 report line 101, \(\ln^2x\) leakage | +0.011056° | **+0.005733°** |
| Seat 3 report line 205, 143A×143B even/odd | +0.0680° / −0.0445° | **+0.59851° / +0.42049°** |
| Seat 5 report line 89, CE-W2-5 standard deviation | 3.28° | **2.027707°** |

The steep low-multipole leakage discrepancy is particularly consequential. It changes both sign and magnitude by orders of magnitude.

The claim of zero numerical transcription drift must be withdrawn.

---

## 5.3 §3.8 — Explicit eight-counterexample gate

### Specific implementation omission: CLOSED

I inspected [Seat 5, lines 1894–1922](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-5/wave3_verify.py#L1894) and the aggregate conjunction at line 1977.

All eight counterexamples are now present.

I changed the CE-W2-8 upper-cut ratio in memory to a value violating its sign-change requirement and reevaluated the gates.

**The verifier returned HOLD.**

The omission identified in Round 1 has been genuinely repaired.

### General verification integrity: FAIL

I then performed a separate negative-control experiment using deliberately corrupted in-memory Seat 2 JSON inputs.

| Modified input | Deliberately supplied value |
|---|---:|
| ACT naive-BIC crossing | **888** |
| Prior H1, truth 0°, nominal 68% coverage | **0%** |
| Same experiment, nominal 95% coverage | **93.0%** |

The verification system still returned:

| Verifier result | Outcome |
|---|---|
| Report transcription | **85/85 PASS** |
| Wave 3 gates | **10/10 PASS** |
| Priority-1 gates | **8/8 PASS** |
| Overall verdict | **PASS** |

This is a demonstrated false-positive verification failure.

The mechanism is visible in `wave3_verify.py:1779–1843`. Several expected values are predefined literal strings, while other checks search entire reports for a numerical string that may occur in an unrelated row.

The coverage gate at lines 1947–1950 predominantly verifies the aggregate count of simulations and selected failure counts.

The Seat 6 Clopper–Pearson checker also silently supplies fallback values for mismatched Wishart JSON keys. Those fallback values happen to agree with the current results.

A scientific verifier must compare required numerical fields against the corresponding identified table cells and fail when required fields are missing.

---

## 5.4 Original preregistered binary gates

I applied the [original rubric, lines 93–108](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/baseline_rubric_and_priority.md#L93), including its explicit prohibition on retrospective threshold relaxation.

| Original gate | Seat 6 | Independent strict grade | Reason |
|---|---|---|---|
| G1 — Exact finite-angle implementation | PASS | **FAIL** | Direct \(5^\circ\) noiseless recovery failure |
| G2 — Full covariance propagation | PASS | **FAIL** | Missing shared-data propagation in several retained comparisons |
| G3 — Complete provenance | PASS | **FAIL** | Required download timestamps and universal table-level source tags absent |
| G4 — Two published benchmarks | FAIL | **FAIL** | Second benchmark retired |
| G5 — Validated adversarial suite | PASS | **FAIL** | Physical compatibility assertions lack sufficient observational validation |
| G6 — Complete coverage | PASS | **FAIL** | Frozen covariance, incomplete estimators, failed intervals and incorrect CP calculations |
| G7 — Nested models, trials and stability | PASS | **FAIL** | Nesting succeeds. Exploratory family correction remains incomplete |
| G8 — Parent-tension decomposition | FAIL | **FAIL** | Explicitly outside narrowed scope |
| G9 — Statement-level priority | PASS | **FAIL** | Required equation-level comparison remains incomplete |
| G10 — Independent reproduction | PASS | **FAIL** | Cached intermediate dependence and demonstrated verifier false positives |

**Strict locked-rubric result: 0/10 fully satisfied.**

This severe result follows from the original conjunctive requirements. Several gates contain substantial successful work, but the charter explicitly prohibits partial credit.

There is also an identifiable retrospective change. The original G6 permits successful coverage or explicit Neyman/Feldman–Cousins restoration. [Seat 6's revised gate, line 74](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/wave3_final_gate_audit.md#L74) adds withdrawal as an alternative.

Withdrawal is scientifically responsible. It cannot retroactively satisfy the old coverage gate.

### Consequence for the internal 76/100

The original [deletion rubric, lines 120–132](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/baseline_rubric_and_priority.md#L120) limits D4 to 0–7 whenever any core gate fails. A D4 score of 22 requires all ten gates to pass.

Even preserving Seat 6's other three scores without objection,

\[
19+19+16+7=\boxed{61}.
\]

Thus **61/100 is an upper bound under that internal scoring construction**, holding D1–D3 fixed.

Even Seat 6's own claimed 8/10 would miss its original standard journal GO threshold.

My external journal score of 69/100 evaluates the narrower methods paper independently of the original discovery-oriented charter. I do not require completion of the parent-tension research program for this revised paper.

---

# 6. Remaining publication blockers

These are the revisions I would require before reconsidering publication.

| Priority | Required change | Acceptance criterion |
|---|---|---|
| **1** | Repair the physical MC generator | Positive-semidefinite noiseless joint sky covariance across all injected models and bins |
| **2** | Resolve angular-branch ambiguity | Explicit parameter domain, documented branch selection and successful noiseless recovery tests |
| **3** | Establish coverage of retained primary estimators | Include covariance and calibration estimation where claimed, or explicitly narrow all coverage claims to the simulated conditional experiments |
| **4** | Correct the remaining mathematics | Remove disproved necessity claims and specify the actual acoustic nuisance basis |
| **5** | Correct calibration and coverage reporting | Separate fixed/random ensembles, solver failures, branch exclusions and exact binomial denominators |
| **6** | Complete or narrow the exploratory inference | Specify the trial family and mask approximation. Remove unsupported experiment-wide significance claims |
| **7** | Bound the physical conclusions | Validate atmospheric and foreground assumptions against appropriate data, or classify the constructions strictly as synthetic examples |
| **8** | Repair scientific verification | Row-specific numerical checks, required schemas, negative controls and a complete executable rebuild |
| **9** | Resolve LoLLiPoP interpretation | Official-likelihood comparison or explicit restriction to a controlled covariance-instability diagnostic |

The first five directly affect the scientific validity of the proposed methods paper.

I would not require new ACT×Planck cross-spectra, SRoll2 ingestion or HI4PI analysis if the revised manuscript consistently maintains the narrowed scope.

---

# 7. Localized polish items

These can be handled independently of the major scientific revisions.

- Correct the ACT central values assigned to \(\rho=0\) in dossier lines 68–69.
- Specify both EE calibration ranges when comparing Seat 2 and Seat 5.
- Correct the Wilson family counts to 36/72/126.
- Standardize the Seat 4 complex orientation.
- Replace the truncated Clopper–Pearson registry hash with its full digest.
- Use GiB for the reported 1.2625 binary storage quantity.
- Distinguish numerical matrix rank from evidence about the covariance-generation procedure.
- Credit [Erler et al.](https://arxiv.org/abs/1809.06446) correctly for the referenced constrained matched-filter paper. The dossier currently attributes that arXiv identifier to Remazeilles.
- Remove excessive precision claims where independent implementations use different calibration ranges or numerical optimizers.

I would also eliminate the four-line priority and bounty opening from a journal-facing manuscript. It belongs in the internal research archive.

---

# 8. Final editorial determination

## **69 / 100 — Major Revision**

Wave 3 has rescued a credible methods-paper direction from the overextended Wave 2 submission.

The strongest surviving scientific contributions are:

1. **The exact finite-angle Gaussian nuisance-projection framework**, including the corrected normalization.
2. **The independently reconstructed EIV uncertainty decomposition**, particularly the distinction between \(1.58\text{–}2.56\times\) and \(2.48\text{–}6.54\times\).
3. **The public-data acoustic rotation measurement** of \(0.290434^\circ\pm0.071366^\circ\), conditional on the stated template and covariance.
4. **The controlled high-dimensional Wishart covariance experiment**, including the replicated \(T=2.8471\) pivot.
5. **The demonstrated weak-identification and calibration-ensemble failures**, provided they are reported with their full consequences.

The unresolved physical generator defect, finite-angle branch ambiguity, false mathematical necessity statements and ineffective verification gates prevent publication in the present form.

**My recommendation is to retain the narrowed paper, undertake one substantive scientific revision, and withhold submission until those issues have been independently retested.**