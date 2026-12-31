# Independent Referee Report — Topic N1, Round 3

**Manuscript:** *Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra*  
**Target journals:** Physical Review D / JCAP  
**Review standard:** Independent adversarial verification, Zero Future-Credit

## 1. Executive judgment

# **77 / 100 — Major Revision**

| Assessment | Score | Editorial decision |
|---|---:|---|
| Round 1 — Wave 2 | 62/100 | Reject & Resubmit |
| Round 2 — Wave 3 | 69/100 | Major Revision |
| Seat 6 — Wave 4 internal assessment | 83/100 | GO |
| **Round 3 — Independent assessment** | **77/100** | **Major Revision** |

**Physical Review D:** Major Revision.  
**JCAP:** Major Revision.

Wave 4 makes substantial scientific progress. The physical covariance generator is repaired, the exact binomial intervals reproduce, and the raw-data reconstruction succeeds. The headline ACT coverage experiment is genuine.

However, I reject the dossier's declarations of **9/9 publication blockers closed, 9/9 polish items closed, and zero remaining verification discrepancies.**

Three findings independently prevent acceptance.

1. The production H3 solver still fails mandatory noiseless recovery from zero initialization.
2. The repaired Theorem 3.2 admits a new exact counterexample.
3. Both verification systems accept deliberately corrupted scientific results.

These are substantive defects in a methods paper whose principal contribution is statistical reliability and identifiability.

---

## 2. Independent verification performed

I inspected the [Wave 4 dossier](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/N1_WAVE4_CODEX_SUBMISSION_DOSSIER.md), its generator, the [actual Round 2 referee report](D:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_N1_round2_gpt63_astra_max_20261230.md), and all fifteen specified seat-level deliverables.

I executed read-only Python checks using the project's Python 3.12.10 environment, NumPy 2.6.0, SciPy 1.18.1 and Astropy 8.0.3.

| Independent experiment | Extent | Result |
|---|---:|---|
| Physical sky covariance eigendecomposition | 576 matrices | PASS |
| Noiseless finite-angle recovery | 18 submitted cases, single-start and multistart comparisons | **FAIL for single-start H3** |
| Headline ACT joint coverage | 2,000 fits | PASS |
| HiLLiPoP calibration and weak-identification replay | 4,000 fits | PASS against archived simulations |
| Clopper–Pearson recomputation | 246 intervals | PASS |
| Dossier coverage transcription | 66 displayed intervals | PASS |
| HiLLiPoP raw-FITS reconstruction | 36 files, 15 arrays, 80 matrices | PASS |
| Seat 3 correlated exploratory simulations | 2,000 realizations | PASS on reported numerical families |
| CE-1B independent real Wishart simulation | 23 bins × 4,000 draws | PASS on principal SNR |
| LoLLiPoP Wishart experiment | 1,000 realizations | PASS |
| Data manifest integrity | 584 files | PASS |
| Independent adversarial verifier controls | Both Seats 5 and 6 | **FAIL** |

I reran the complete Seat 5 scientific verification pipeline with its output redirected into memory. Its clean baseline returned 10/10 PASS.

I did not rerun every one of the 13,000 nonlinear fits. The independent nonlinear replay covered 6,000 selected fits, including the entire headline ACT experiment and all four weak-identification ensembles.

All workspace artifacts remained unchanged. The dossier's SHA-256 remained `84e661aae6c003226bc386260f2c3eb32b69b3d3b8e4c01022a2ac0103ed3bb3`.

---

# 3. Round 2 §6 blocker disposition

| # | Publication blocker | Round 3 independent verdict |
|---|---|---|
| 1 | Physical PSD Monte Carlo generator | **CLOSED** |
| 2 | Angular branches and noiseless recovery | **PARTIALLY CLOSED** |
| 3 | Honest conditional coverage scope | **CLOSED** |
| 4 | Remaining mathematical claims | **PARTIALLY CLOSED** |
| 5 | Calibration, failure counts and exact CP intervals | **CLOSED** |
| 6 | Exploratory inference and trial families | **PARTIALLY CLOSED** |
| 7 | Synthetic classification and exact CE-1B verification | **PARTIALLY CLOSED** |
| 8 | Scientific verification and executable reproducibility | **PARTIALLY CLOSED** |
| 9 | LoLLiPoP interpretation | **CLOSED** |

**Total — 4 CLOSED, 5 PARTIALLY CLOSED, 0 wholly OPEN.**

The publication-critical failures are #2, #4 and #8.

---

# 4. Detailed scientific findings

## 4.1 Blocker #1 — Physical PSD generator

### Verdict — CLOSED

I independently reconstructed the covariance matrices using complex-valued mixing coefficients and latent physical covariance matrices, separately from the submitted real block-rotation implementation.

| Model | Injected β | Non-PSD 6×6 | Non-PSD 12×12 | Independent minimum 12×12 eigenvalue |
|---|---:|---:|---:|---:|
| H1 | 0° | 0/48 | 0/48 | −5.30×10⁻¹⁴ |
| H1 | 0.28° | 0/48 | 0/48 | −7.65×10⁻¹⁴ |
| H2 | 0° | 0/48 | 0/48 | −4.13×10⁻¹⁴ |
| H2 | 0.28° | 0/48 | 0/48 | −4.16×10⁻¹⁴ |
| H3 | 0° | 0/48 | 0/48 | −9.09×10⁻¹⁴ |
| H3 | 0.28° | 0/48 | 0/48 | −4.25×10⁻¹⁴ |

The small negative eigenvalues are consistent with floating-point roundoff. The largest negative excursion was approximately 2.25 machine epsilons multiplied by the matrix spectral norm.

My independently constructed observable vectors agreed with Seat 2 to within \(2.14\times10^{-14}\).

The H3 three-frequency minimum eigenvalue is genuinely positive, approximately \(8.590\times10^{-6}\).

The severe Round 2 physical-realizability defect is resolved.

---

## 4.2 Blocker #2 — Finite-angle recovery

### Verdict — PARTIALLY CLOSED

The discrete reflection problem is substantially repaired. I observed no return to the previous \(40^\circ\) or reflected \(-5^\circ\) solutions.

The submitted multistart experiment reproduces its maximum error of \(8.934\times10^{-10}\) degrees.

**The claimed zero-initialization recovery does not reproduce under the production solver configuration.**

### New finding — Different optimization procedures are being tested and deployed

In [Seat 2's implementation](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-2/wave4_closeout.py#L515):

- Lines 230–241 introduce additional starts at \(+4^\circ\) and \(-4^\circ\).
- Line 515 enables those starts for noiseless certification.
- Line 821 disables them for Monte Carlo coverage.

I injected the exact supplied instrumental angles and used the original Wave 4 physical generator, with `multistart=False`.

| Prior-free fit | Sky | Injected | Recovered from zero | Absolute error |
|---|---|---:|---:|---:|
| H1 | H1 | 5° | 5.000000000346° | 3.46×10⁻¹⁰° |
| H2 | H1 | 5° | 4.999999999107° | 8.93×10⁻¹⁰° |
| H2 | H2 | 5° | 4.999999999706° | 2.94×10⁻¹⁰° |
| **H3** | **H1** | **5°** | **5.005304962301°** | **0.005305°** |
| **H3** | **H3** | **5°** | **5.000173048802°** | **0.000173°** |

The first H3 failure correctly reports nonconvergence. The second reports **convergence** despite exceeding the requested tolerance by more than four orders of magnitude.

Both failures also exceed the original locked \(10^{-6}\)-degree acceptance criterion.

With multistart enabled, both recoveries return \(5^\circ\) to approximately machine precision.

### Other recovery tests

- All \(0.3^\circ\) HiLLiPoP cases pass.
- ACT \(n=795\) and \(n=1590\) both pass, with maximum error \(5.55\times10^{-17}\) degrees.
- LoLLiPoP passes with the polished bounded scalar solver and an independently initialized zero-start Gauss–Newton calculation.
- Seat 5's independent optimizer also passes. It uses a different optimization procedure with substantially more polishing.

**Independent disposition:** 16/18 submitted cases satisfy the strict single-start recovery requirement. All 18 pass under the submitted multistart certification procedure.

The authors must identify one production optimization policy, certify that policy directly, and recalibrate any coverage experiments affected by changing it.

The angular box removes the specified discrete reflection. It cannot establish general joint identifiability, as the next mathematical finding demonstrates.

---

## 4.3 Blocker #3 — Coverage scope

### Verdict — CLOSED

The dossier and Seat 2 report now explicitly restrict the Monte Carlo conclusions to conditional parametric coverage under a frozen estimated covariance model.

I accept this scope.

The estimated bandpower covariance, \(c_{\rm mc}\), and \(p_{\rm eff}\) remain fixed. The results cannot establish unconditional map-to-inference coverage.

### Independent headline ACT \(n=1590\) replay

| \(\rho_{\rm cross}\) | True β | 68% covered | 95% covered | Failures |
|---:|---:|---:|---:|---:|
| 0.0 | 0° | 339/500 | 476/500 | 0 |
| 0.0 | 0.28° | 353/500 | 476/500 | 0 |
| 0.7 | 0° | 339/500 | 472/500 | 0 |
| 0.7 | 0.28° | 359/500 | 472/500 | 0 |

All four counts reproduce exactly. Pull-standard-deviation differences were below \(3\times10^{-16}\).

One qualification should be added to the ACT self-referenced row. That experiment uses 30 independent \(55\times55\) covariance blocks and fixed instrumental offsets. I reconstructed the corresponding full \(1650\times1650\) SACC covariance and found maximum omitted inter-bin correlation of **0.04720**.

The conditional interpretation survives. The self-referenced experiment should explicitly name its additional restrictions.

---

## 4.4 Blocker #4 — Mathematical correctness

### Verdict — PARTIALLY CLOSED

### Theorem 3.2 — Original counterexample passes

I independently constructed the ordered-pair Jacobian for the three-bin achromatic example.

\[
\det[2(C+G),2C,t]=-4.
\]

The resulting Fisher eigenvalues are approximately

\[
(0.958204,\ 12.556446,\ 349.44,\ 349.44,\ 349.44,\ 574.485350).
\]

The rank is **6/6**.

The old SED-only necessity assertion has been successfully defeated.

### New counterexample to the repaired theorem

The [repaired statement, Seat 2 report line 62](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-2/wave4_closeout_report.md#L62), asserts that local identifiability of a linear functional holds if and only if its coefficient vector belongs to the stacked Jacobian's row space.

This equivalence is false without further regularity or structural assumptions.

Consider four identical frequency channels, all six cross-pairs, the prior-free H1 model, and a single multipole bin. The construction can be repeated across bins.

Choose

\[
S_{\rm CMB}=
\begin{pmatrix}
2&0\\0&1
\end{pmatrix},
\qquad
S_{\rm fg}=
\begin{pmatrix}
1&0\\0&1+\cos20^\circ
\end{pmatrix},
\]

with \(\alpha_i=0\) and \(\beta=5^\circ\).

The observed polarization covariance is

\[
Y=
\begin{pmatrix}
2.5+\frac12\cos20^\circ & \frac12\sin20^\circ\\
\frac12\sin20^\circ & 2.5+\frac12\cos20^\circ
\end{pmatrix}.
\]

At this point the submitted engine gives Fisher rank 4/5, while the projection residual of \(e_\beta\) onto the Fisher row space is only \(1.11\times10^{-16}\).

The proposed criterion therefore declares \(\beta\) identifiable.

Now introduce an arbitrarily small common instrumental rotation \(a\), setting

\[
\alpha_i=a,\qquad
\beta(a)=\frac14\arcsin\!\left[\sin20^\circ\cos(4a)\right].
\]

The nuisance foreground covariance can be chosen as

\[
S_{\rm fg}(a)=
R(a)^\top YR(a)
-
R(\beta(a))S_{\rm CMB}R(\beta(a))^\top,
\]

where \(R\) is the spin-2 rotation matrix.

This foreground remains diagonal and positive definite for sufficiently small \(a\). The observed covariance is unchanged.

I evaluated this construction directly in the submitted engine.

| Common α | β | Foreground diagonal | Profile \(\chi^2\) |
|---:|---:|---|---:|
| 0° | 5.000000000° | (1.000000, 1.939693) | 0 |
| 0.001° | 4.999999987° | (1.000012, 1.939681) | 0 |
| 1° | 4.987302248° | (1.011778, 1.927915) | 9.24×10⁻³³ |

Every solution lies inside the declared fundamental angular domain.

**Consequently, the repaired theorem confuses first-order estimability with nonlinear local identifiability.** The derivative of \(\beta(a)\) vanishes at the original point, while the actual parameter changes at second order.

There is also a logical error in the written interpretation of the three-bin example. The example establishes that \(\mathbf1\in\operatorname{span}(F)\) is insufficient for non-identifiability under restricted templates. The report describes it as disproving necessity for non-identifiability.

Theorem 3.2 requires another revision.

### Theorem 1 — Main repair passes, two qualifications remain

My independent 1,001-angle calculation gives

\[
\max_\beta |W_{123}(\beta)-1/4|
=3.61\times10^{-16},
\qquad
\min_\beta\lambda_{\min}(H)=1.
\]

The retraction of necessity is correct. The standardized orientation and negative-real-product phase example also pass.

Two residual points remain.

1. The band-averaged split-null result requires nonzero averaged coherence. Matched weights can produce \(W=0\), where the phase is undefined.
2. [Seat 3, lines 247–258](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-3/wave4_closeout.py#L247), assigns each real and imaginary cross-moment component variance \(S_CS_D/N\). Under the independent circular-complex Gaussian interpretation, their combined variance should be \(S_CS_D/N\). The implementation doubles it.

My corresponding low-band RMS calculation changes from approximately \(0.0004155^\circ\) to \(0.0002937^\circ\).

This affects the finite-sky illustration. The corrected population-level sufficient condition survives.

### Theorem 2A — PASS

The implemented basis is correct:

\[
\mathcal S_5=
\operatorname{span}
\{1,x^{-0.42},x^{-1},x,x^{-0.42}\ln x\}.
\]

Using the raw Eskilt array and an independent SVD-based constrained regression, I obtained

\[
\boxed{\hat\gamma_{\rm ac}
=0.29043366^\circ\pm0.07136631^\circ}
\]

and

\[
Z=4.06961828.
\]

The \(g_{\rm null}\) augmented design has rank 6. My filter response was \(2.63\times10^{-19}\) radians.

The constrained-filter attribution to [Erler et al. (2019)](https://arxiv.org/abs/1809.06446) is correct.

This is a defensible conditional acoustic-spectrum result. Absolute cosmological interpretation still depends on calibration and foreground assumptions.

---

## 4.5 Blocker #5 — Calibration and exact binomial accounting

### Verdict — CLOSED

This is one of Wave 4's strongest repairs.

### Fixed versus random calibration

I independently replayed all 1,000 fixed-alpha H2 simulations and all 1,000 random-alpha H2 simulations.

| Data-generating ensemble | Reported uncertainty | β = 0° | β = 0.28° |
|---|---|---:|---:|
| Fixed α | Fixed-calibration sandwich | **16.2%** | **14.0%** |
| Fixed α | Random-calibration sandwich | **96.2%** | **96.0%** |
| Random α | Random-calibration sandwich | **94.8%** | **93.4%** |

All archived counts reproduce exactly.

The distinction between the first two rows is important. They use identical fixed-alpha realizations with different uncertainty formulas. The third row genuinely resamples calibration angles.

The approximately \(+0.26^\circ\) shrinkage bias explains why an uncertainty estimator can track sampling dispersion while exhibiting catastrophic coverage of the true parameter.

This deserves prominence in the eventual manuscript.

### Weak-identification event counts

I also independently replayed the 2,000 prior-free H2/H3 simulations.

| Regime | β | Nonconvergence | Boundary | Non-PD | Eligible PD interior | 95% hits |
|---|---:|---:|---:|---:|---:|---:|
| H2 | 0° | 0 | 6 | 28 | 469 | 411 |
| H2 | 0.28° | 0 | 9 | 23 | 469 | 397 |
| H3 | 0° | 39 | 6 | 26 | 435 | 381 |
| H3 | 0.28° | 50 | 5 | 31 | 424 | 377 |

Every archived result reproduced.

Non-PD events overlap other exclusion events in 3, 1, 6 and 10 realizations respectively. The implementation correctly handles these overlaps when computing eligible denominators.

### Exact Clopper–Pearson verification

I independently traversed the JSON and recomputed every interval from its integer numerator and independently determined denominator using `scipy.stats.beta.ppf`.

| Interval family | Checked | Errors |
|---|---:|---:|
| HiLLiPoP unconditional | 128 | 0 |
| HiLLiPoP conditional PD | 96 | 0 |
| ACT | 20 | 0 |
| LoLLiPoP Wishart | 2 | 0 |
| **Total** | **246** | **0** |

**Maximum endpoint discrepancy — 0.0.**

All 66 coverage intervals explicitly displayed in the Wave 4 dossier also match the corresponding JSON values at their printed precision.

The Round 2 denominator defect is closed.

---

## 4.6 Blocker #6 — Exploratory inference

### Verdict — PARTIALLY CLOSED

The submitted correlated null simulations reproduce.

| Family | Tests | Empirical family \(p\) |
|---|---:|---:|
| Wilson, selected split-null triangles | 36 | 0.01649 |
| Wilson, all split-null triangles | 72 | 0.04048 |
| Wilson, all triangles | 126 | 0.06347 |
| Wilson, both weightings | 252 | 0.07646 |
| Odd/even, unfiltered | 6 | 0.02349 |
| Odd/even, five-mode filtered | 6 | 0.08446 |
| Odd/even, combined | 12 | 0.02849 |
| Odd/even, including Peak 1 | 18 | 0.02949 |

The nine-tap FIR approximation is explicitly implemented and documented. Its fitted lag correlations are \(r_2=-0.0524813\) and \(r_4=-0.0269318\).

The withdrawal of experiment-wide exact significance is appropriate.

### All four Round 2 transcription repairs pass

| Quantity | Independent result |
|---|---:|
| \(x^{-2}\) leakage | +0.853138° |
| \(x^3\) leakage | −0.096897° |
| \(\ln^2x\) leakage | +0.005733° |
| 143A×143B unfiltered even/odd | +0.59851° / +0.42049° |

### Remaining issue — The ACT acoustic split is mislabeled

[Seat 3 report, lines 159–174](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-3/wave4_closeout_report.md#L159), describes the table using even peaks \(\{2,4\}\) and odd peaks \(\{3,5\}\).

The [actual ACT implementation](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-3/wave4_closeout.py#L1415) assigns a broader set of peak indices up to 10.

My raw SACC readback confirms that the ACT arrays use peak indices 3–10 or 4–10, depending on the array cut.

There is also a substantive interpretation issue in the filtered HiLLiPoP comparison. Injecting a uniform \(1^\circ\) linear acoustic signal into the 100A×100B filter produces

\[
\hat\gamma_{\rm even}=0.714192^\circ,\qquad
\hat\gamma_{\rm odd}=0.658636^\circ.
\]

The apparent \(0.055556^\circ\) contrast arises despite identical underlying rotations. The shared smooth projection uses data outside the two restricted template windows.

The existing simulations remain useful for the sharp zero-EB null. An equality test at arbitrary common rotation needs a corresponding nuisance treatment or a more restrictive interpretation.

---

## 4.7 Blocker #7 — Synthetic adversaries

### Verdict — PARTIALLY CLOSED

I confirm the following repairs.

- Zero executable hardcoded `passes_Planck2018XI_bounds = True` assignments in the audited Wave 4 implementation.
- Zero such scientific JSON fields.
- Explicitly open observational compatibility for CE-1B and CE-2E.
- Standardized principal orientation \(H_{ij}=E[P_i^*P_j]\) across the numerical implementations.
- Restored CE-1B dust amplitude of 3200 and the correct 23 multipole bins.

### Independent CE-1B verification

I independently constructed the latent real eight-field covariance and used a separate random seed for the Wishart simulation.

| Implementation | Analytic stacked SNR | Real Wishart SNR |
|---|---:|---:|
| Seat 4 | 0.178794 | 0.178682 |
| Seat 5 | 0.178792 | 0.179018 |
| **Independent Round 3** | **0.178794** | **0.178480** |

The principal CE-1B result passes. The small analytic difference follows from rounding the effective Wishart degrees of freedom.

### Remaining defect — The auxiliary CE-1B diagnostic is still inconsistent

The two implementations use different multipole-dependent twist functions at \(\ell=81\).

- [Seat 4, lines 225–229](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-4/wave4_redteam_closeout.py#L225), uses a damped cosine.
- [Seat 5, lines 2181–2202](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-5/wave4_verify.py#L2181), uses a power law and a different temperature-polarization construction.

| Diagnostic | Seat 4 | Seat 5 |
|---|---:|---:|
| Twist multiplier | 1.308663 | 1.311485 |
| \(\psi_{TB}\) | −0.433960° | −0.449758° |
| \(E/B\) | 1.999288 | 1.999285 |
| Twist decorrelation increment | 0.001197 pp | 0.001202 pp |

The discrepancy has negligible impact on the principal stacked SNR. It invalidates the claimed exact specification match across all associated diagnostics.

The physical classification component of this blocker is resolved. The remaining cross-implementation discrepancy belongs in the verification correction.

---

## 4.8 Blocker #8 — Scientific verification

### Verdict — PARTIALLY CLOSED

### A. Raw-FITS reconstruction passes

I instrumented Seat 5's reconstruction to record when the NPZ oracle was accessed.

At the moment of access, all 36 distinct HiLLiPoP FITS files had been opened and all eight model/regime fits, each containing ten matrix comparisons, had already been evaluated.

| Reconstruction quantity | Independent readback |
|---|---:|
| Common-specification arrays | 15/15 |
| Intermediate matrices | 80/80 |
| \(c_{\rm mc}\) | 1.199557082117 |
| Maximum array relative discrepancy | 1.013×10⁻¹⁵ |
| Covariance relative discrepancy | 3.109×10⁻¹⁶ |
| Frozen-parameter matrix discrepancy | 1.073×10⁻¹² |
| Reoptimized matrix discrepancy | 1.808×10⁻⁸ |
| Nesting violations | 0 |

The NPZ is genuinely used as a comparison oracle. The rebuild also uses the Planck theory input, specified priors and frozen reference parameters.

The original cached-intermediate objection is resolved.

### B. CE-W2-5 passes

My independent reconstruction gives

\[
\boxed{\sigma_{\rm noisy}=2.027707141466^\circ}.
\]

The old 3.28° transcription discrepancy is repaired.

### C. New adversarial negative controls expose false positives

I deliberately modified the parsed scientific inputs in memory while leaving the on-disk files and their hashes untouched.

The strongest test changed a headline ACT row from zero nonconverged fits to **400 nonconverged fits**, while preserving **476 successful coverage hits out of 500**.

These counts are mathematically incompatible.

| Independent corruption | Seat 5 | Seat 6 |
|---|---|---|
| ACT 400 nonconverged, 476 covered | **PASS, 10/10** | **Unchanged clean result** |
| ACT H3 recovery value changed to 40° while stored error remains unchanged¹ | Recovery inconsistency detected | **Unchanged clean result** |
| ACT displayed denominator changed from 476/500 to 476/999 | **PASS, 776 checks** | Outside report-cell checker |
| Seat 4 raw ACT BIC crossing changed to 888 | **PASS, 776 checks** | Outside selected fields |
| ACT CP upper endpoint increased by 0.001 | FAIL | FAIL |
| Seat 2 calibrated BIC crossing changed to 888 | FAIL | Outside selected fields |

¹ The corrupted recovery field was the prior-free HiLLiPoP H3 physical-sky recovery record.

The original built-in negative controls work. My independent controls demonstrate incomplete scientific validation.

The principal omissions are visible in [Seat 5, lines 2810–2823](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-5/wave4_verify.py#L2810). The ACT row checker skips the event-count column and the denominator token inside the displayed coverage fractions.

Seat 6 accepts internally self-consistent binomial intervals even when the supplied 95% hit count falls below the corresponding 68% hit count.

### D. Dossier reconstruction is deterministic, with inadequate validation

I regenerated the dossier in memory. The baseline output matches the existing file **byte for byte**.

Its scientific self-audit is insufficient.

[The generator at lines 148–153](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/build_wave4_dossier.py#L148) hardcodes ACT event counts as `0/0/0`. Lines 246–250 hardcode closure and GO classifications.

My corrupted 400-failure ACT input produced a dossier identical to the original.

Supplying zero successful Seat 5 gates and 100 transcription mismatches still produced the assertions `9/9 CLOSED` and `GO`.

The final generator validation at lines 349–353 checks a small banned-word list. It does not implement the mandatory dossier-level numerical self-audit described in Seat 6's checklist.

### E. Hash verification has a separate integrity failure

The dossier's own 19 digest entries all match disk. The Seat 5 registry's 12 entries also match.

However, [Seat 6's report, lines 44–48](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/wave4_final_gate_audit.md#L44), contains three incorrect complete SHA-256 digests and four incorrect file sizes.

| Artifact | Seat 6 reported bytes | Actual bytes |
|---|---:|---:|
| `wave4_verify.py` | 157,493 | 205,228 |
| `wave4_verification_results.json` | 50,829 | 47,388 |
| `wave4_verification_report.md` | 14,501 | 17,836 |
| `wave3_final_gate_audit.md` | 22,526 | 35,368 |

[Seat 6's checker](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/spotcheck_wave4.py#L283) verifies only eight-character prefixes for the three Seat 5 artifacts and records those matches as exact.

The machine-readable Seat 6 output contains correct current digests. Its assertion of 19 independently verified exact expected hashes is false. Only 16 expected digests are fully pinned.

The executable rebuild also requires attention. Regenerating timestamped results changes historical file hashes, while Seat 6 continues checking frozen hashes. The checker prints failures without enforcing a failing process exit. I additionally encountered an `icacls` decoding failure under UTF-8 mode and completed verification using the native Windows code page.

**The numerical reconstruction succeeds. The claimed comprehensive verification barrier fails.**

---

## 4.9 Blocker #9 — LoLLiPoP

### Verdict — CLOSED for the required scientific scope

The primary cosmological reionization interpretation has been explicitly withdrawn.

This satisfies the alternative acceptance criterion in Round 2 §6. The official likelihood incorporates the modified Hamimeche–Lewis treatment and covariance uncertainty, as described by [Tristram et al., Section 4](https://arxiv.org/pdf/2309.10034#page=6).

My independent results are:

| Quantity | Round 3 result |
|---|---:|
| Full covariance numerical rank | 399/897 |
| EB covariance numerical rank | 299/299 |
| Minimum EB eigenvalue | 5.282385×10⁻¹¹ |
| Full-range rotation | +1.279045° |
| Raw uncertainty | 0.113560° |
| \(Q_{\min}\) | 1181.701301 |
| Wishart pivot \(T\) | **2.847058** |
| Degrees of freedom | 101 |
| Two-sided \(p\) | 0.005346 |
| Controlled MC 68% coverage | 68.0% |
| Controlled MC 95% coverage | 94.2% |

The controlled high-dimensional covariance-instability experiment survives.

### New localized formula error

The dossier and Seat 6 describe Seat 5's \(1.984661^\circ\) uncertainty as the exact Percival (2014) Eq. 18 correction.

That attribution is incorrect.

[Percival et al., Eqs. 8 and 18](https://arxiv.org/pdf/1312.4841#page=3), give

\[
m_1=\frac{1+B(n_b-n_p)}
{1+A+B(n_p+1)}.
\]

[Seat 5, lines 1273–1278](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-5/wave4_verify.py#L1273), omits the denominator.

Applying the full quoted formula gives

\[
\sigma_{\rm Percival}
=\boxed{1.979274875^\circ}.
\]

This correction leaves the controlled Wishart pivot and the scope decision unchanged. The ancillary uncertainty must be corrected or accurately relabeled.

---

# 5. Round 2 §7 — All nine polish items

| # | Required polish | Verdict | Independent finding |
|---|---|---|---|
| 1 | Correct ACT \(\rho=0\) central values | **CLOSED** | Both calibrated and raw results reproduce |
| 2 | Specify both EE calibration ranges | **CLOSED** | Both ranges and their numerical consequences are documented |
| 3 | Correct Wilson family counts | **CLOSED** | 36/72/126 and combined 252 verified |
| 4 | Standardize complex orientation | **PARTIALLY CLOSED** | Numerical implementations agree. Seat 3 report line 30 retains the obsolete conjugation statement |
| 5 | Full Clopper–Pearson registry digest | **CLOSED** | Original CP JSON digest independently verified in full |
| 6 | Use GiB | **CLOSED** | 1,355,626,386 bytes corresponds to 1.2625 GiB |
| 7 | Separate numerical rank from covariance provenance | **CLOSED** | Correct qualification explicitly present |
| 8 | Correct Erler attribution | **CLOSED** | Verified against the original publication |
| 9 | Remove excessive precision claims | **PARTIALLY CLOSED** | Calibration differences explained, but CE-1B exact-match and Percival claims remain inaccurate |

**Result — 7 CLOSED, 2 PARTIALLY CLOSED.**

The excessive priority/bounty preamble has been removed from the main dossier. That additional editorial recommendation passes.

### ACT harmonization readback

| Convention | \(\hat\beta(\rho=0)\) | BIC crossing | \(B_{10}(0.30^\circ,0.50)\) |
|---|---:|---:|---:|
| Seat 2 EE calibration | 0.210117° ± 0.072424° | 0.138740 | 3.814646 |
| Raw \(p_{\rm eff}=1\) | 0.211953° ± 0.072664° | 0.152593 | 3.966539 |
| Seat 5 Table-1 sensitivity | 0.210104° ± 0.072437° | 0.138368 | 3.816455 |

These results reproduce. Seat 4's inherited raw crossing of 0.152598 should be harmonized with the recalculated value of 0.152593.

---

# 6. Two-track governance audit

### Verdict — FAIL

Separating the original discovery charter from the narrower methods-paper assessment is scientifically reasonable.

The present accounting still contradicts the [original locked rubric](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/baseline_rubric_and_priority.md#L99).

### Track 1 — Original discovery charter

Seat 6 reports G1 and G9 as passing.

**G1 fails.** The production H3 solver violates the original noiseless recovery threshold.

**G9 fails.** The comparison table does not provide the required equation-level comparison for every reference or the explicit May Say / Must Not Say / Must Credit lists.

I also found a concrete misattribution in [Seat 6, line 131](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/wave4_final_gate_audit.md#L131).

The report identifies arXiv:2408.06214 as Murphy et al.'s ACT optical-calibration paper. That identifier belongs to [Hervías-Caimapo et al.'s Galactic dust paper](https://arxiv.org/abs/2408.06214). The intended Murphy et al. reference is [arXiv:2403.00763](https://arxiv.org/abs/2403.00763).

My strict original-gate assessment therefore remains **0/10 fully satisfied**.

The D4 cap of seven points has finally been applied correctly. Two additional inconsistencies remain.

- D2 receives 17 points, entering the rubric's highest category despite observational compatibility remaining open.
- The original PIVOT category requires 8–9 passing gates and specified integrity conditions. The claimed 2/10 cannot qualify.

The discovery route can remain retired. Its locked-rubric result should be reported honestly.

### Track 2 — Narrowed methods paper

I do not require completion of the retired cosmological-tension program to publish this methods paper.

My external score evaluates the narrower scientific contribution independently.

| Assessment axis | Seat 6 | Independent Round 3 |
|---|---:|---:|
| Mathematical soundness and identifiability | 22 | 17 |
| Statistical calibration and covariance diagnostics | 21 | 22 |
| Real-data and adversarial scientific value | 18 | 20 |
| Verification and editorial discipline | 22 | 18 |
| **Total** | **83** | **77** |

The strongest scientific advance is the demonstrated separation between sampling dispersion, shrinkage bias and true-parameter coverage.

---

# 7. Remaining publication requirements

I would require one focused substantive revision.

| Priority | Required correction | Acceptance criterion |
|---|---|---|
| **1** | Unify production and certification optimization | Actual production solver passes all mandatory injections, including both H3 5° cases |
| **2** | Repair Theorem 3.2 | Distinguish first-order estimability from nonlinear identification and address the new exact counterexample |
| **3** | Harden scientific verification | Both verifiers reject impossible counts, inconsistent recovery fields and corrupted displayed denominators |
| **4** | Repair dossier and hash verification | Automated dossier-level numerical comparisons, complete digest validation and failure-propagating rebuild |
| 5 | Harmonize CE-1B auxiliary diagnostics | Identical twist and temperature-polarization prescriptions or separately labeled experiments |
| 6 | Correct exploratory split descriptions | Accurate ACT peak families and explicit zero-rotation null interpretation |
| 7 | Correct remaining formulas and citations | Percival denominator, finite-sky normalization, Murphy reference and obsolete orientation statement |
| 8 | Correct governance accounting | Original rubric grades and route classifications applied literally |

No additional ACT×Planck cross-spectra, SRoll2 ingestion or HI4PI analysis are required for the endorsed narrowed title.

---

# 8. Final editorial determination

## **77 / 100 — Major Revision**

**Round 1 62 → Round 2 69 → Round 3 77.**

The following scientific contributions survive independent verification:

- The repaired physical PSD injection generator.
- The raw-FITS errors-in-variables covariance reconstruction.
- The calibration-ensemble coverage failure demonstration.
- The conditional ACT \(n=1590\) estimator and sensitivity analysis.
- The constrained acoustic rotation measurement of \(0.290434^\circ\pm0.071366^\circ\).
- The controlled high-dimensional Wishart covariance experiment.
- The principal synthetic CE-1B closure-phase calculation.

These results support a credible PRD/JCAP methods paper.

**Publication-ready — NO.**  
**Wave 4 closeout-complete — NO.**  
**Only minor polish remaining — NO.**

The remaining optimization, mathematical-identification and verification defects require substantive correction. Their scope is considerably narrower than in Round 2, and the underlying research direction deserves to be retained.