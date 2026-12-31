# Round-4 Independent Referee Report — Topic N1

**Cosmic Birefringence · Track 2 Methods & Identifiability · Wave-5 Final Closeout**

**Editorial recommendation — Major Revision for both Physical Review D and JCAP**

**Independent score — 82 / 100 (+5 from Round 3)**

**Wave-5 surgical closeout accepted — NO.**

The submission makes genuine mathematical and computational progress. I reproduced the principal scientific numerical results, including the entire 13,000-fit conditional Monte Carlo experiment. The repaired identifiability theorem is mathematically sound under its stated abstract hypotheses.

Nevertheless, the submission fails two explicit Round-3 acceptance requirements. Both scientific verification and dossier generation admit materially corrupted numerical results. I also found a new, physically admissible noiseless counterexample to the broader optimizer-reliability claim.

The strongest finding against acceptance is particularly straightforward. **I changed the ACT global significance from \(p=0.9960\) to \(p=0.0001\) in memory. The scientific verifier still awarded 10/10, all eight of its adversarial controls passed, and the dossier builder accepted and printed the corrupted significance.**

The authenticated submission itself contains the correct ACT result. The defect concerns what the verification machinery actually establishes.

---

# 1. Executive scoreboard

## 1.1 Independent assessment

| Assessment dimension | Round 3 | Round 4 | Change |
|---|---:|---:|---:|
| Mathematical soundness and identifiability | 17/25 | **21/25** | +4 |
| Statistical calibration and covariance diagnostics | 22/25 | **22/25** | 0 |
| Real-data and adversarial scientific value | 20/25 | **21/25** | +1 |
| Verification and editorial discipline | 18/25 | **18/25** | 0 |
| **Total** | **77/100** | **82/100** | **+5** |

**Independent trajectory — 62 → 69 → 77 → 82.**

The improved mathematical score follows from the valid constant-rank theorem, corrected first-order interpretation, and successful mandatory recovery experiments. Statistical credit remains constrained by weak-identification undercoverage, conditional covariance assumptions and the newly demonstrated optimizer failure. Verification credit remains constrained by serious false negatives in the adversarial tests.

I assign no credit for proposed corrections or future experiments.

## 1.2 Editorial decisions

| Decision | Verdict |
|---|---|
| Track 1 original discovery charter | **KILL / NO-GO — formally retired** |
| Track 1 recorded deletion score | **50/100**, arithmetic verified |
| Track 2 scientific contribution survives | **YES** |
| Track 2 suitable in principle for PRD / JCAP | **YES** |
| All eight Round-3 priorities closed | **NO** |
| Corruption-proof submission dossier established | **NO** |
| Publication-ready in its present form | **NO** |
| Editorial recommendation | **MAJOR REVISION** |

---

# 2. Artifact and numerical replay verification

## 2.1 Execution and independence

I performed the audit in strictly read-only mode using the specified virtual-environment Python executable with `-B`, bytecode disabled, all four prescribed thread limits set to two and GPU visibility disabled.

Numerical replays and corruption experiments ran in memory. The clean-room verifier's measured peak working set was approximately 1.37 GiB.

I used three distinct levels of evidence.

- Direct inspection and execution of the submitted production implementations.
- Independent numerical implementations using the underlying FITS, SACC, spectra and covariance products.
- Adversarial modifications of parsed data with cached summaries, verdicts and reference receipts preserved.

No workspace files were modified. No replacement artifacts were generated on disk.

## 2.2 Complete authoritative receipt audit

All **20 full 64-hex SHA-256 digests** matched exactly. All byte counts matched the supplied receipts or the corresponding pinned manifest entries.

The digest column below abbreviates the independently verified full hashes for readability.

| # | Authoritative artifact | Bytes | SHA-256 prefix | Result |
|---:|---|---:|---|---|
| 1 | `synthesis/N1_WAVE5_CODEX_SUBMISSION_DOSSIER.md` | 11,131 | `00ca8c111d92` | PASS |
| 2 | `synthesis/N1_WAVE5_CODEX_SUBMISSION_MANIFEST.json` | 15,202 | `eca7e333f316` | PASS |
| 3 | `synthesis/build_wave5_dossier.py` | 62,180 | `b393ec2b01bb` | PASS |
| 4 | Round-3 independent referee baseline | 34,681 | `770690e2ac2a` | PASS |
| 5 | `data/manifest.json` | 285,878 | `831c569599f0` | PASS |
| 6 | `seat-2/wave5_closeout.py` | 137,901 | `28b935b5de7f` | PASS |
| 7 | `seat-2/wave5_closeout_results.json` | 144,539 | `0ea6930afc75` | PASS |
| 8 | `seat-2/wave5_closeout_report.md` | 29,100 | `d0223262a6b7` | PASS |
| 9 | `seat-3/wave5_closeout.py` | 164,710 | `6d1f8b01e50a` | PASS |
| 10 | `seat-3/wave5_closeout.json` | 169,268 | `1aaa8827bfa1` | PASS |
| 11 | `seat-3/wave5_closeout_report.md` | 30,703 | `bf161c29c6e1` | PASS |
| 12 | `seat-4/wave5_redteam_closeout.py` | 90,763 | `6f96e000e662` | PASS |
| 13 | `seat-4/wave5_redteam_closeout.json` | 41,678 | `d7668ebfef7c` | PASS |
| 14 | `seat-4/wave5_redteam_closeout.md` | 17,185 | `bb802fe68540` | PASS |
| 15 | `seat-5/wave5_verify.py` | 212,623 | `6ebb2a5351f5` | PASS |
| 16 | `seat-5/wave5_verification_results.json` | 49,203 | `253f2f0e5dcb` | PASS |
| 17 | `seat-5/wave5_verification_report.md` | 15,661 | `89eca0ed2dc7` | PASS |
| 18 | `seat-6/spotcheck_wave5.py` | 147,513 | `52553a802960` | PASS |
| 19 | `seat-6/spotcheck_wave5.json` | 58,477 | `6aa8583f1234` | PASS |
| 20 | `seat-6/wave5_final_gate_audit.md` | 51,151 | `34e4308e122d` | PASS |

I repeated the receipt audit after completing the numerical experiments. All 20 still matched.

## 2.3 Data integrity and reproducibility

| Verification | Independent result | Verdict |
|---|---:|---|
| Strict JSON validation, including duplicate keys and nonfinite numbers | 7/7 | PASS |
| Raw manifest files individually hashed | 584/584 | PASS |
| Exact raw byte count | 1,355,626,386 | PASS |
| Distinct resolved raw paths | 584 | PASS |
| Unlisted raw files, excluding manifest itself | 0 | PASS |
| Per-file UTC download timestamps | Absent | Disclosed limitation |
| Seat 5 pinned and frozen receipts | 9/9 + 16/16 | PASS |
| Seat 6 pinned and frozen receipts | 13/13 + 12/12 | PASS |
| Seat Markdown regeneration from frozen JSON | 5/5 | PASS |
| Dossier regeneration at archived timestamp | Byte-identical | PASS |
| Manifest regeneration at archived timestamp | Byte-identical | PASS |
| Seat 5 clean scientific verification | 10/10 | PASS |
| Seat 5 parsed-cell audit | 990 checked, zero reported errors | PASS |
| Submitted negative controls, Seats 2–6 | 6/6, 4/4, 6/6, 8/8, 6/6 | PASS |
| Submitted dossier negative controls | 12/12 | PASS |
| Independent adversarial semantic tests | See §4 | **FAIL** |

The raw-file audit establishes local package integrity. It does not independently establish historical download times or remote-source authenticity through fresh downloads.

## 2.4 Independent raw-FITS HiLLiPoP rebuild

I reconstructed the 15-array common specification from the 36 raw HiLLiPoP FITS files and the underlying reference inputs. I completed the reconstruction before opening the comparison NPZ.

| Quantity | Independent result |
|---|---:|
| Raw FITS products | 36 |
| Multipole bins | 48 |
| Observation array shape | \(48\times60\) |
| Covariance array shape | \(48\times60\times60\) |
| \(c_{\rm MC}\) | 1.199557082116658 |
| Maximum relative norm difference across 15 arrays | \(6.6570\times10^{-16}\) |
| Covariance relative Frobenius difference | \(3.3226\times10^{-16}\) |
| Worst individual covariance-bin difference | \(4.4106\times10^{-15}\) |
| Minimum final covariance eigenvalue | \(1.70814\times10^{-4}\) |
| Seat 5 independently replayed maximum difference | \(1.0129\times10^{-15}\) |

**Verdict — PASS.** The zero-NPZ-input reconstruction claim is substantiated. The NPZ serves as an end-only comparison oracle in this calculation.

One scientifically important qualification remains. The empirical \(12\times12\) signal matrix entering the covariance construction required eigenvalue clipping in **48/48 bins**, with 227 negative eigenvalues across those bins. Its minimum eigenvalues ranged from approximately \(-123.87\) to \(-0.0882\) before projection.

This operation is explicit in [Seat 5, lines 725–734](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-5/wave5_verify.py#L725).

The reconstructed covariance is consequently a regularized estimated covariance model. The simulated physical sky passes its separate PSD test. These are different mathematical objects, and their PSD statements must remain separate.

## 2.5 Principal numerical results

| Scientific quantity | Independent replay | Verdict |
|---|---:|---|
| Mandatory noiseless recovery | 18/18 | PASS |
| H3 \(5^\circ\), zero dust EB | \(5.000000000027^\circ\) | PASS |
| H3 \(5^\circ\), physical PSD dust EB | \(5.000000000029^\circ\) | PASS |
| Conditional nonlinear MC fits | 13,000/13,000 | PASS |
| MC convergence failures | 0 | PASS |
| Clopper–Pearson intervals | 246/246 | PASS |
| Maximum independent CP endpoint discrepancy | \(2.22\times10^{-16}\) | PASS |
| ACT omitted inter-bin maximum \(|\rho|\) | 0.04719623134 | PASS |
| Four-channel H1 curvature | \(-1.455880937\ {\rm rad}^{-1}\) | PASS |
| Three-bin determinant | \(-4.0\) | PASS |
| HiLLiPoP H1/H2/H3 ranks | 7/7, 8/8, 11/11 | PASS |
| CE-1B Part A analytic SNR | 0.178793844136 | PASS |
| CE-1B Part B \(g_{\rm twist}(81)\) | 1.308663048685 | PASS |
| CE-1B \(\psi_{TB}(353)\) | \(-0.433960304^\circ\) | PASS |
| CE-1B \(E/B\) | 1.999288318 | PASS |
| CE-1B decorrelation increment | 0.001196853 pp | PASS |
| ACT raw BIC crossing | 0.152592817213 | PASS |
| ACT calibrated BIC crossing | 0.138739929499 | PASS |
| ACT 32-test family global \(p\) | \(1993/2001=0.996002\) | PASS |
| HiLLiPoP 252-test family global \(p\) | \(153/2001=0.076462\) | PASS |
| Circular-complex low-band leakage | \(0.000293674^\circ\) | PASS |
| \(100A\times100B\) uniform-injection contrast | \(+0.055555831^\circ\) | PASS |
| Eskilt constrained acoustic angle | \(0.290433656^\circ\pm0.071366314^\circ\) | PASS |
| Corrected Percival uncertainty | \(1.979274875^\circ\) | PASS |
| LoLLiPoP Wishart pivot | 2.847057735 | PASS |
| LoLLiPoP pivot two-sided \(p\) | 0.005345622 | PASS |

The numerical agreement is substantial. The outstanding editorial problems concern interpretation, robustness, provenance of particular claims and verification completeness.

---

# 3. One-to-one closure audit

## 3.1 Summary matrix

| R3 item | Wave-5 claimed status | Independent R4 verdict |
|---|---|---|
| 1. Production optimizer and certification | CLOSED | **Mandatory criterion passed, broader claim qualified** |
| 2. Theorem 3.2 | CLOSED | **Abstract theorem closed, application requires correction** |
| 3. Scientific verification | CLOSED | **OPEN — major** |
| 4. Dossier and hash verification | CLOSED | **OPEN — major** |
| 5. CE-1B auxiliary harmonization | CLOSED | **CLOSED** |
| 6. Exploratory split descriptions | CLOSED | **CLOSED with scope clarification** |
| 7. Percival, circular-complex normalization and orientation | CLOSED | **CLOSED with minor wording correction** |
| 8. Citation and governance accounting | CLOSED | **PARTIALLY CLOSED** |
| Polish #9. Precision and ACT BIC harmonization | CLOSED | **Principal numerical correction closed** |

The controlling criteria are those in the [Round-3 report, lines 716–731](D:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_N1_round3_gpt63_astra_max_20261230.md#L716).

## Priority 1 — Production optimizer and MC calibration

### A. Source-level inspection

[Seat 2, `fit_production`, lines 361–463](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-2/wave5_closeout.py#L361) contains the expected signature.

```python
def fit_production(self, obs_override=None)
```

The implementation genuinely initializes the full parameter vector at zero. Its stages include bounded damped Levenberg–Marquardt, preconditioned L-BFGS-B and active-set refinement. Acceptance requires finite parameters and a scaled projected gradient below \(10^{-8}\).

I found no hidden production multistart switch, alternative certification budget or truth-dependent initialization in this engine. The remaining `multistart=False` occurrence is associated with the historical Wave-4 comparison.

The scope of the unification must nevertheless be stated precisely.

| Experiment | Actual production routine | MC fits |
|---|---|---:|
| HiLLiPoP | `fit_production` | 8,000 |
| ACT self-reference | `fit_production` | 1,000 |
| ACT EB+BE and joint EB+BE+TB | `fit_act_production` | 4,000 |
| LoLLiPoP finite-angle diagnostic | `fit_lollipop_production` | Separate experiment |

The ACT joint estimator uses its own zero-initialized Gauss–Newton solver. LoLLiPoP uses bounded scalar minimization and subsequent refinement.

Thus, the certification-versus-production discrepancy identified in Round 3 has been repaired for the relevant estimators. A literal claim that one numerical optimizer processed every experiment would be inaccurate.

### B. Mandatory finite-angle recovery

All 18 submitted cases pass.

| H3 \(5^\circ\) injection | Wave-4 single-start error | Wave-5 production error |
|---|---:|---:|
| Zero dust EB | \(0.005305^\circ\) | \(2.724\times10^{-11}\)° |
| Physical PSD dust EB | \(0.000173^\circ\) | \(2.890\times10^{-11}\)° |

My independent physical mixing and residual calculations support these recoveries. The independent Seat-5 implementation achieves a maximum H3 error of approximately \(2.665\times10^{-15}\) degrees.

The submitted physical PSD experiment also survives independent reconstruction. The small negative eigenvalues of the complete injected sky are consistent with floating-point roundoff.

One qualification concerns branch reporting. Several recovery records assign `branch_flip=False` directly. The supplied injections recover their intended parameters, but those constants do not constitute a general branch-monitoring mechanism.

### C. Full 13,000-fit replay

I executed the complete conditional production Monte Carlo experiment, instrumenting the actual solver returns and comparing the resulting scientific fields against the archive.

**All archived HiLLiPoP and ACT Monte Carlo numerical leaves reproduced.**

| Diagnostic | Replay |
|---|---:|
| HiLLiPoP fits | 8,000 |
| ACT fits | 5,000 |
| Total | 13,000 |
| Non-converged | **0** |
| Largest observed scaled KKT residual | \(9.5843\times10^{-11}\) |
| Boundary hits | 28 |
| Non-positive-definite debiased information matrices | 108 |
| Overlap between these failures | 5 |
| Unique exclusions | **131** |

The zero non-convergence count is correct under the implemented KKT definition.

It must be accompanied by the remaining 131 exclusions. Stationarity, interior admissibility and valid interval construction are separate properties.

### D. Coverage and ensemble accounting

The following table gives the exact H2 comparison. Each cell represents 500 realizations.

| Calibration ensemble | Interval construction | \(\beta=0^\circ\) | \(\beta=0.28^\circ\) |
|---|---|---:|---:|
| Fixed calibration | Fixed sandwich | **81/500 = 16.2%** | **70/500 = 14.0%** |
| Fixed calibration | Random sandwich | **481/500 = 96.2%** | **480/500 = 96.0%** |
| Resampled calibration | Fixed sandwich | **286/500 = 57.2%** | **283/500 = 56.6%** |
| Resampled calibration | Random sandwich | **474/500 = 94.8%** | **467/500 = 93.4%** |

The fixed-draw biases are \(+0.262027^\circ\) and \(+0.266981^\circ\). Resampling calibration produces biases of approximately \(-0.011241^\circ\) and \(+0.007522^\circ\).

A consequential discrepancy remains in [Seat 6, lines 145 and 185](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/wave5_final_gate_audit.md#L185), including its publication-authorized “May Say” text.

Seat 6 describes 96.2% and 96.0% as results from random-calibration ensembles. Those two numbers belong to the **fixed-calibration ensemble evaluated using the random-calibration sandwich**.

The dossier and Seat 2 correctly distinguish these cases. Seat 6 does not.

Moreover, the corresponding 68% coverages of that apparently successful fixed-draw random sandwich are only **31.0% and 27.8%**. Its near-nominal 95% coverage cannot establish broadly successful calibration.

### E. Weak-identification coverage

| Prior-free case | Boundary / non-PD / overlap | Eligible | Conditional 95% | Strict 95% |
|---|---|---:|---:|---:|
| H2, \(0^\circ\) | 6 / 28 / 3 | 469 | 411/469 = 87.6% | 82.2% |
| H2, \(0.28^\circ\) | 9 / 23 / 1 | 469 | 397/469 = 84.6% | 79.4% |
| H3, \(0^\circ\) | 7 / 26 / 0 | 467 | 405/467 = 86.7% | 81.0% |
| H3, \(0.28^\circ\) | 6 / 31 / 1 | 464 | 400/464 = 86.2% | 80.0% |

All figures reproduce.

The uncertainty failure remains scientifically significant. It is a valuable methods-paper result when reported as a failure diagnosis.

### F. Exact intervals and ACT self-reference

I independently inverted the binomial tails for all 246 Clopper–Pearson intervals.

- 224 HiLLiPoP intervals.
- 20 ACT intervals.
- Two separate LoLLiPoP intervals.

The largest absolute endpoint discrepancy was \(2.22\times10^{-16}\).

The ACT self-reference approximation also reproduces directly from the full \(1650\times1650\) SACC covariance.

| Quantity | Independent value |
|---|---:|
| Retained blocks | \(30\times(55\times55)\) |
| Maximum omitted \(|\rho|\) | 0.04719623134 |
| 99th percentile omitted \(|\rho|\) | 0.001853814 |
| 95% coverage at \(0^\circ\) | 484/500 |
| 95% coverage at \(0.28^\circ\) | 486/500 |

This disclosure is numerically correct. A maximum individual correlation of 0.04720 alone provides no bound on the combined impact of all omitted covariance elements.

**Priority 1 verdict — The original mandatory recovery requirement passes. General optimizer robustness and cross-document statistical accuracy remain open.**

---

## Priority 2 — Theorem 3.2

### A. First-order estimability

For a differentiable map \(F\) and positive-definite residual covariance \(M\), define

\[
J=DF(\theta_0),\qquad
\mathcal I=J^\top M^{-1}J.
\]

Then

\[
\ker\mathcal I=\ker J
\]

and therefore

\[
c^\top w=0\quad\forall w\in\ker J
\iff
c\in\operatorname{row}(J)
=\operatorname{row}(\mathcal I).
\]

This is mathematically correct for the stated first-order definition.

The use of unpenalized information is essential. A calibration prior can remove a numerical singularity without supplying observational identification.

**Part A passes.**

### B. Nonlinear local identifiability

The repaired Part B.1 assumes throughout an open neighborhood that

\[
\operatorname{rank}DF(\theta)=r,\qquad
c\in\operatorname{row}(DF(\theta)).
\]

The constant-rank theorem supplies a sufficiently small product chart in which local fibers are connected coordinate slices. Along a differentiable path \(\gamma\) inside one such fiber,

\[
\frac{d}{dt}c^\top\gamma(t)
=c^\top\gamma'(t)=0.
\]

The claimed conclusion follows.

Part B.2 follows by selecting an invertible \(p\times p\) Jacobian minor and applying the inverse function theorem.

**Both abstract sufficient conditions are valid.** I did not find a counterexample satisfying their complete hypotheses.

### C. Four-channel H1 counterexample

The submitted nonlinear curve correctly satisfies

\[
\beta(a)=\frac14\arcsin\!\left[
\sin(20^\circ)\cos(4a)
\right].
\]

Independent differentiation gives

\[
\beta'(0)=0,\qquad
\beta''(0)=-4\tan20^\circ
=-1.455880937\ {\rm rad}^{-1}.
\]

| Common instrumental angle | Recovered \(\beta\) | Jacobian rank |
|---:|---:|---:|
| \(0^\circ\) | \(5.000000000^\circ\) | 4/5 |
| \(0.001^\circ\) | \(4.999999987^\circ\) | 4/5 |
| \(0.1^\circ\) | \(4.999872951^\circ\) | 4/5 |
| \(1^\circ\) | \(4.987302248^\circ\) | 4/5 |
| \(2^\circ\) | \(4.949295236^\circ\) | 4/5 |

The submitted maximum profiled \(\chi^2=9.244\times10^{-33}\) reproduces. My independently structured rotation residual yields the same zero to numerical precision.

The example correctly refutes the former inference from pointwise first-order estimability to nonlinear identification.

### D. Rank-drop and achromatic examples

For

\[
G(x,y)=(x-y^2,(x-y^2)y),
\]

I obtain

\[
\det DG=x-y^2.
\]

The reported ranks one and two are correct.

There is a logical weakness in the accompanying interpretation. Along \(x=y^2\), the row space is generated by \((1,-2y)\). The neighborhood row-space condition also fails. Consequently, this example does not independently isolate the role of constant rank.

I supply a stronger example in §4.2.

The three-bin achromatic calculation passes independently.

\[
\det[2(C+G),2C,t]=-4,
\]

with information rank \(6/6\) and minimum eigenvalue approximately 0.958204.

The corrected inference concerning restricted multipole templates is sound.

### E. HiLLiPoP ranks — a provenance correction

[Seat 2, lines 767–790](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-2/wave5_closeout.py#L767) labels the calculation as real prior-free HiLLiPoP while replacing the observations with a noiseless PSD injection at \(\beta=0.28^\circ\).

I independently constructed the residual Jacobian using complex-step differentiation and repeated the calculation both with the designated injection and with the actual observed spectra.

| Model | Injected rank | Injected \(\lambda_{\min}\) | Observed rank | Observed \(\lambda_{\min}\) |
|---|---:|---:|---:|---:|
| H1 | 7/7 | 887.448764 | 7/7 | 2970.383655 |
| H2 | 8/8 | 103.759213 | 8/8 | 1972.802453 |
| H3 | 11/11 | 64.089734 | 11/11 | 61.493668 |

The numerical rank conclusion survives. The submitted description of the original calculation is inaccurate.

The observed residual Jacobian establishes a local property of the fitted residual map. Extending its interpretation to the entire physical generative model requires additional care, detailed below.

**Priority 2 verdict — The abstract theorem is repaired. Its empirical application and the distinction between fixed-data and generative identification require revision.**

---

## Priorities 3 and 4 — Clean-room verifier and dossier builder

**Both remain open.**

The built-in test suites succeed, and the clean numerical results reproduce. Independent mutations reveal substantial missing scientific checks.

| Evaluator | Clean result | Submitted negative controls | Fresh mutations rejected |
|---|---|---:|---:|
| Dossier builder | PASS | 12/12 | **8/28** |
| Seat 5 scientific evaluator | PASS | 8/8 | **10/28** |
| Seat 6 payload evaluator | PASS | 6/6 | **8/28** |

Of the 28 independent mutations, **13 passed all three evaluators**. Twelve of those produced byte-identical dossier Markdown.

These are deliberately selected adversarial examples. Their frequencies should not be interpreted as estimated failure probabilities for arbitrary changes.

The full evidence appears in §4.4–4.6.

---

## Priority 5 — CE-1B single-specification harmonization

I reconstructed the latent covariance and Wishart calculations independently.

### Part A — Principal 23-bin experiment

The independent implementation used the 36 unique entries of the symmetric eight-field covariance, integer degrees of freedom and the closure-phase delta-method covariance.

| Quantity | Independent result |
|---|---:|
| Number of bins | 23 |
| Analytic stacked SNR | **0.178793844135831** |
| Fresh Wishart replay, 4,000 realizations per bin | 0.179137574 |
| Independent Seat-5 replay | 0.178829 |

The fresh simulation is consistent with the analytic result at the expected Monte Carlo precision.

### Part B — Auxiliary \(\ell=81\) experiment

| Quantity | Independent result |
|---|---:|
| Twist multiplier | 1.30866304868466 |
| \(\psi_{TB}(353)\) | \(-0.433960303936^\circ\) |
| \(E/B(353)\) | 1.999288318146 |
| Baseline BB decorrelation loss | 0.08004982741% |
| Twisted BB decorrelation loss | 0.08124668046% |
| Increment | **0.001196853046 pp** |

The previous cross-seat specification mismatch is resolved.

Part A and Part B remain distinct experiments. The principal experiment includes its specified constant-angle latent sky and Wishart treatment. The auxiliary experiment introduces a multipole-dependent twist and temperature-polarization structure.

The dossier correctly labels **Planck multi-observable compatibility OPEN**.

A negative \(\psi_{TB}\), approximate \(E/B=2\), and a small decorrelation increment do not establish compatibility with the complete observed dust statistics.

**Priority 5 verdict — CLOSED.**

---

## Priority 6 — ACT peak families and HiLLiPoP split nulls

### A. Raw SACC peak assignment

I read `dr6_data.fits` directly, resolved its bandpower windows and applied the stated multipole selections. The complete SACC file contains 6,840 rows and 120 windows.

| ACT array | Lower cut | Selected auto-EB bins | Even peaks | Odd peaks |
|---|---:|---:|---|---|
| PA4 f220 | 1000.5 | 28 | 4, 6, 8, 10 | 5, 7, 9 |
| PA5 f090 | 1000.5 | 28 | 4, 6, 8, 10 | 5, 7, 9 |
| PA5 f150 | 800.5 | 32 | 4, 6, 8, 10 | 3, 5, 7, 9 |
| PA6 f090 | 1000.5 | 28 | 4, 6, 8, 10 | 5, 7, 9 |
| PA6 f150 | 600.5 | 36 | 4, 6, 8, 10 | 3, 5, 7, 9 |

All five assignments reproduce.

These are deterministic template-based peak labels. The calculation does not independently locate measured acoustic maxima.

### B. Uniform \(1^\circ\) injection

Using the raw HiLLiPoP error spectra, the reference acoustic template, and an independently constructed weighted least-squares fit, I obtained

| \(100A\times100B\) estimator | Recovered value |
|---|---:|
| Even component | \(0.714192224594^\circ\) |
| Odd component | \(0.658636393234^\circ\) |
| Apparent contrast | **\(+0.055555831361^\circ\)** |
| Three-component control contrast | \(3.33\times10^{-16}\)° |

The out-of-window acoustic component explains the leakage. Including it in the design matrix removes the false contrast.

The two-component calculation therefore supports the specified sharp zero-EB null test. It cannot directly test equality of arbitrary nonzero even and odd rotations without addressing that leakage.

### C. ACT null qualification

[Seat 3, lines 1726–1731](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-3/wave5_closeout.py#L1726) sets

\[
EB_{\rm null}=BE_{\rm null}
=\frac{EB_{\rm obs}+BE_{\rm obs}}{2}.
\]

The resulting antisymmetric mean vanishes. This is sufficient for the implemented Wilson-loop statistic because its imaginary component uses \(EB-BE\).

For exact reporting, describe this as the zero-antisymmetric-EB null for the ACT statistic. Both underlying symmetric cross-spectra are generally nonzero.

**Priority 6 verdict — CLOSED for the original acceptance requirement, with this clarification.**

---

## Priority 7 — Circular-complex normalization, Percival and LoLLiPoP

### A. Theorem 1

For a circular-complex random variable \(Z\) satisfying

\[
\mathbb E|Z|^2=\frac{S_CS_D}{N_{\rm eff}},
\]

the appropriate component variance is

\[
\operatorname{Var}(\Re Z)
=\operatorname{Var}(\Im Z)
=\frac{S_CS_D}{2N_{\rm eff}}.
\]

The corrected factor \(0.5\) is valid.

My independent low-band simulation with \(N_{\rm eff}=14040\) and 2,000 draws gives

| Statistic | Degrees |
|---|---:|
| Mean leakage | 0.000001745382 |
| Standard deviation | **0.000293673689** |
| Uncentered RMS | **0.000293678876** |

Both round to the reported \(0.0002937^\circ\).

A minor terminology defect remains in [Seat 3, lines 264–265](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-3/wave5_closeout.py#L264). The fields labeled RMS use `np.std`.

The orientation \(H_{ij}=\mathbb E[P_i^*P_j]\) and the explicit \(W_{ABC}\ne0\) hypothesis are correctly repaired. Independently evaluating the necessity counterexample also reproduces the constant nonzero closure product.

### B. Percival correction

I checked the formula directly against [Percival et al. (2014), equations 8 and 18](https://arxiv.org/pdf/1312.4841#page=3).

For \(N_s=400,\ n_b=29,\ n_p=1\),

\[
A=\frac{2}{370\cdot367},\qquad
B=\frac{369}{370\cdot367},
\]

\[
h=\frac{369}{399},
\qquad
m_1=\frac{1+28B}{1+A+2B}.
\]

| Quantity | Independent result |
|---|---:|
| Raw finite-angle uncertainty | \(1.839878261^\circ\) |
| Full \(m_1\) denominator | 1.005449591 |
| \(m_1\) | 1.070255621 |
| Corrected uncertainty | **\(1.979274874709^\circ\)** |
| Retired omitted-denominator result | \(1.984660666637^\circ\) |

The mathematical correction is complete.

### C. LoLLiPoP pivot

The full public covariance has numerical rank 399/897. The selected EB subblock has rank 299/299.

My independent calculation gives

\[
Q_{\min}=1181.70130079,
\]

\[
T=2.847057734899,\qquad
\nu=101,\qquad
p=0.005345622.
\]

The separate controlled Monte Carlo experiment reproduces 680/1,000 and 942/1,000 coverage.

The formula and the controlled Wishart experiment are valid diagnostics under their stated assumptions. Numerical matrix rank alone cannot establish the actual Wishart sampling model or exact coverage of the official likelihood.

The dossier correctly discloses that the official modified Hamimeche–Lewis likelihood was not re-executed. The relevant methodological distinction is documented by [Tristram et al., §4](https://arxiv.org/pdf/2309.10034#page=6).

**Priority 7 verdict — CLOSED, with minor statistical terminology corrections.**

---

## Priority 8 — Citations and two-track governance

### A. Citation correction

The principal misattribution has been repaired.

- [Murphy et al., arXiv:2403.00763](https://arxiv.org/abs/2403.00763) concerns ACT polarization-angle optical calibration.
- [Hervías-Caimapo et al., arXiv:2408.06214](https://arxiv.org/abs/2408.06214) concerns polarized dust and cosmic birefringence modeling.

One attribution qualification remains. The 90% within-array correlation is a prior configuration imposed in the subsequent ACT analysis. The optical uncertainties motivate this treatment, but the numerical correlation assumption should be credited directly to [Diego-Palazuelos and Komatsu, Figure 1](https://arxiv.org/pdf/2509.13654#page=2).

### B. Track 1

The submitted deletion score adds correctly.

\[
16+13+14+7=50.
\]

The original discovery program remains **KILL / NO-GO (FORMALLY RETIRED)**.

The revised D2 and D4 scores respect the original rubric's restrictions. The retirement decision is warranted by the multiple hard-gate failures.

I do not certify the advertised literal **2/10 PASS** tally.

The [locked G9 requirement](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/baseline_rubric_and_priority.md#L107) requires equation-level comparisons against every specified predecessor. The expanded Seat-6 comparison table includes the requested references and explicit attribution lists. Several entries, including lines 169, 171–172 and 174, remain principally scope exclusions or summaries of other studies.

Under strict application, I would grant **at most 1/10** on the original submitted mandatory tests.

Seat 6 also inaccurately includes G6 among the printed PIVOT exclusion conditions. The original PIVOT row omits G6, while the KILL row includes it. The original table itself leaves an ambiguity between the hard-failure rule and its displayed deletion-score band below 45.

These details do not rescue Track 1.

### C. Independence and hype

The dossier honestly reports the Seat-6 **81/100 unblinded internal pre-dossier assessment**. Its timing and role are adequately disclosed.

The remaining overstatements concern verification completeness, optimizer generality, and characterization of specific simulated experiments as real-data calculations. I found no defensible basis for promoting the package into an independent discovery claim.

**Priority 8 verdict — PARTIALLY CLOSED.**

---

## Polish #9 — Raw ACT BIC harmonization

I independently assembled the forward-model templates from the SACC windows, selected 795 EB+BE and 795 TB measurements, whitened the covariance, fitted the five rotation parameters and solved the continuous BIC crossing equation.

\[
\Delta\mathrm{BIC}(\rho)
=\ln(1590)-Z(\rho)^2.
\]

| Convention | \(\widehat\beta\) | \(\sigma_\beta\) | Crossing |
|---|---:|---:|---:|
| Raw \(p_{\rm eff}=1\) | \(0.211952524^\circ\) | \(0.072663717^\circ\) | **0.152592817213** |
| Calibrated, \(1000.5\)–\(3000.5\) EE | \(0.210116645^\circ\) | \(0.072424098^\circ\) | **0.138739929499** |
| Alternative EE calibration range | \(0.210104^\circ\) | \(0.072437^\circ\) | 0.138367702 |

The authoritative crossings are harmonized.

The historical rounded-objective reconstruction still differs slightly across Seats 4 and 5. I reproduced both historical outputs by changing only the root-finding bracket.

| Rounded objective bracket | Returned historical crossing |
|---|---:|
| \([0,0.5]\) | 0.152598184 |
| \([0,0.9]\) | 0.152595031 |

Rounding creates a flat zero interval. The corrected continuous objective eliminates this ambiguity.

The displayed six-decimal modern crossing is justified as an algorithmic reproducibility value. Its physical precision is much weaker, as illustrated below.

**Polish #9 verdict — Principal numerical issue CLOSED.**

---

# 4. Independent adversarial attacks

## 4.1 New optimizer counterexample — physical noiseless H3

**Severity — Major scientific qualification.**

I retained the submitted 48-bin physical PSD generator, prior-free H3 objective, fundamental-domain bounds and true \(\beta=5^\circ\).

I changed only the common instrumental calibration offset by \(+0.50^\circ\).

The submitted calibration vector is

\[
(0.11,-0.04,0.44,0.42,0.33,0.33)^\circ.
\]

The adversarial calibration vector is

\[
(0.61,0.46,0.94,0.92,0.83,0.83)^\circ.
\]

Every injected instrumental angle remains below one degree.

| Noiseless H3 fit | Zero dust EB | Physical PSD dust EB |
|---|---:|---:|
| True \(\beta\) | 5° | 5° |
| Production estimate | **17.396601139°** | **17.395750173°** |
| Returned \(\chi^2\) | 42.57506735 | 42.5617288 |
| Scaled KKT residual | \(2.24\times10^{-14}\) | \(1.12\times10^{-14}\) |
| `converged` | True | True |
| `boundary_hit` | True | True |
| Debiased information PD | False | False |
| Objective at injected truth | \(<1.2\times10^{-27}\) | \(<1.2\times10^{-27}\) |

The production solver reaches a boundary stationary point with a radically incorrect recovered rotation. An independent residual-based solution recovers the intended noiseless parameters.

The existing boundary flag correctly identifies a problem. This is important credit.

The experiment establishes that a tiny projected KKT gradient is insufficient to certify recovery, even on a nearby physically generated noiseless sky.

### Additional noisy-data counterexample

I also examined 50 noisy prior-free H3 realizations starting from the archived zero-rotation seed sequence.

For realization index 40, using RNG seed `202613100`, the production and independent diagnostic fits gave

| Quantity | Production | Alternative feasible fit |
|---|---:|---:|
| \(\widehat\beta\) | \(-20.541333^\circ\) | \(+20.603787^\circ\) |
| \(\chi^2\) | 1481.976278 | **1481.412613** |
| Maximum angle | Boundary | \(21.72544^\circ\) |

The production solution had a scaled KKT residual around \(1.91\times10^{-14}\).

The alternative feasible point has a lower objective. I make no claim that it is the global minimum.

The production realization was already excluded by the boundary treatment, so this finding does not invalidate the reproduced conditional coverage counts.

**Required correction.** Preserve the mandatory recovery results, add the two new noiseless regression cases and explicitly distinguish successful numerical stationarity from a scientifically admissible recovered solution. If the optimization policy changes, rerun the affected coverage experiment.

---

## 4.2 Stronger counterexample isolating the constant-rank hypothesis

Consider

\[
F(x,y)=(x-y^3,y^2),\qquad c=e_1.
\]

Its Jacobian is

\[
DF(x,y)=
\begin{pmatrix}
1&-3y^2\\
0&2y
\end{pmatrix}.
\]

For every point near the origin,

\[
e_1\in\operatorname{row}(DF).
\]

At \(y=0\), the rank is one. Elsewhere, the rank is two.

Yet for every sufficiently small \(t>0\),

\[
F(t^3,t)=F(-t^3,-t)=(0,t^2),
\]

while

\[
c^\top(t^3,t)=t^3\ne-t^3
=c^\top(-t^3,-t).
\]

This example preserves neighborhood-wide row-space inclusion and removes constant rank alone.

It establishes directly why dropping that hypothesis can invalidate the neighborhood-pair conclusion.

The repaired abstract Part B.1 survives this attack.

---

## 4.3 New physical counterexample — fixed-data versus generative identification

**Severity — Major theorem-application qualification.**

The manuscript should distinguish the following two objects explicitly.

\[
F_{Y_0}(\theta)=v(\theta;Y_0),
\qquad
\Phi(\theta,\eta)=Y.
\]

The former fixes one observation. The latter describes a family of physical observations with foreground nuisance parameters.

Consider the four-channel, single-bin H1 model with

\[
S_{\rm CMB}=\operatorname{diag}(2,1),\qquad
Y_0=3I.
\]

At the base point, set every instrumental angle and \(\beta\) to zero and take foreground covariance \(\operatorname{diag}(1,2)\).

Up to the sign convention of the antisymmetric residual, the fixed-data residual components reduce to

\[
v_{\rm sym}=-\frac12\sin(4\beta),
\]

\[
v_{{\rm anti},ij}
=-3\sin(2(\alpha_j-\alpha_i)).
\]

The fixed-data Jacobian has constant rank \(4/5\) near the origin, and \(e_\beta\) lies in its row space throughout that neighborhood.

Thus, the fixed-data version satisfies Part B.1.

Now perturb the observation to

\[
Y_t=\operatorname{diag}(3+t,3).
\]

One physical realization has zero angles and foreground \(\operatorname{diag}(1+t,2)\).

Another has all instrumental angles equal to \(a\), with

\[
\beta=-\frac14\arcsin(t\sin4a),
\]

and foreground

\[
S_{\rm fg}
=
R(a)^\top Y_tR(a)
-
R(\beta)S_{\rm CMB}R(\beta)^\top.
\]

The off-diagonal foreground term vanishes by construction. The foreground diagonal remains positive for sufficiently small \(t,a\).

Both realizations generate the same \(Y_t\) and have different \(\beta\).

For \(t=0.01\) and \(a=0.01\) radians, I obtained

\[
\beta=-0.00572805034^\circ,
\]

with maximum reconstruction discrepancy \(4.44\times10^{-16}\).

The two realizations approach the original physical point as \(t,a\to0\).

**Consequence.** Neighborhood identification for one fixed residual map does not automatically establish neighborhood identification across the full generative family.

The exact first-order nuisance-elimination argument at a realizable interior point remains valid. The full-column-rank corollary also survives this attack. The manuscript must specify which map carries the nonlinear hypotheses and which identification conclusion follows.

This is a targeted mathematical revision, not a demand to abandon Theorem 3.2.

---

## 4.4 Fresh 28-case in-memory corruption suite

I mutated one underlying numeric field per experiment while preserving the cached verdicts and summaries. I directly evaluated the dossier renderer, Seat-5 hardened evaluator and Seat-6 payload evaluator.

**Legend**

- **R** — corruption rejected.
- **A** — corruption accepted.
- **Same** — corrupted input produced byte-identical dossier Markdown at the original timestamp.

| # | Independent mutation | Builder | N1-5 | N1-6 | MD same? |
|---:|---|:---:|:---:|:---:|:---:|
| 1 | H3 recovered angle → 6.25° | R | R | R | No |
| 2 | H3 maximum alpha error → 0.7° | A | R | R | No |
| 3 | H3 noiseless \(\chi^2\) → 773 | **A** | **A** | **A** | **Yes** |
| 4 | ACT 95% covered count → 476.5 | A | A | R | Yes |
| 5 | ACT \(>3\sigma\) count → 300 | **A** | **A** | **A** | **Yes** |
| 6 | ACT empirical standard deviation → −3 | A | R | A | Yes |
| 7 | ACT effective denominator → 501 | R | R | R | No |
| 8 | ACT converged-interior count → 415 | R | R | R | No |
| 9 | ACT injected truth → 3° in zero-truth record | **A** | **A** | **A** | **Yes** |
| 10 | H3 maximum converged KKT → 0.125 | **A** | **A** | **A** | **Yes** |
| 11 | Fixed-H2 bias → −0.9° | A | R | A | No |
| 12 | H3 full-rank minimum eigenvalue → −5 | R | A | A | No |
| 13 | Four-channel foreground diagonal → −4 | A | R | A | Yes |
| 14 | ACT self-reference block dimension → 54 | R | A | A | No |
| 15 | ACT even-peak bin count → 800 | A | R | A | Yes |
| 16 | PA5 f150 injected even recovery → 6° | **A** | **A** | **A** | **Yes** |
| 17 | HiLLiPoP out-of-window leakage → +2° | **A** | **A** | **A** | **Yes** |
| 18 | HiLLiPoP three-component odd fit → −1° | **A** | **A** | **A** | **Yes** |
| 19 | ACT global \(p\) → 0.0001 | **A** | **A** | **A** | No |
| 20 | CE-1B first-bin degrees of freedom → 7 | **A** | **A** | **A** | **Yes** |
| 21 | CE-1B bin-12 analytic uncertainty → −2 | **A** | **A** | **A** | **Yes** |
| 22 | CE-1B final twist-scan \(TB_{353}\) → +1.5 | **A** | **A** | **A** | **Yes** |
| 23 | CE-1B headline \(EE_{353}\) → −1 | A | A | R | Yes |
| 24 | PA4 polarization efficiency → −2 | **A** | **A** | **A** | **Yes** |
| 25 | LoLLiPoP \(Q_{\min}\) → −11 | **A** | **A** | **A** | **Yes** |
| 26 | Rank-drop off-curve rank → 1 | R | A | A | No |
| 27 | Physical sky minimum eigenvalue → −12 | R | R | R | No |
| 28 | Authoritative raw ACT BIC crossing → 0.881 | R | R | R | No |

### Aggregate result

| Outcome | Count |
|---|---:|
| Builder accepted corrupted payload | **20/28** |
| Builder produced byte-identical Markdown | **17/28** |
| Seat 5 accepted corrupted payload | **18/28** |
| Seat 6 accepted corrupted payload | **20/28** |
| All three accepted | **13/28** |
| All three accepted and Markdown remained identical | **12/28** |

Some fields outside the displayed dossier might reasonably receive less checking. That does not explain impossible counts, inconsistent recovery diagnostics, physically invalid covariance entries or reversed headline significance.

Those failures directly contradict the advertised invariant coverage.

---

## 4.5 Decisive scientific-verifier failure

The most consequential experiment changed

```text
module4_priority6_act_sacc
    .family_32test_correlated_p_global

0.996001999... → 0.0001
```

The original correlated experiment uses 2,000 simulations and the plus-one Monte Carlo convention. Its minimum attainable nonzero reported probability is

\[
\frac{1}{2001}\approx0.00049975.
\]

The corrupted \(p=0.0001\) is therefore impossible under the submitted convention.

It is also incompatible with the recorded observed maximum of 1.262 and simulated median near 2.27.

I repeated the attack through the actual Seat-5 scientific verification stages, including a regenerated upstream Markdown report.

| Check | Result after corruption |
|---|---|
| Seat 5 binary gates | **10/10 PASS** |
| Parsed cells | 990 |
| Transcription mismatches | 0 |
| Physics failures | 0 |
| Schema errors | 0 |
| Submitted negative controls | 8/8 rejected |
| Seat 6 payload evaluator | PASS |
| Builder exit code | 0 |
| Builder negative controls | 12/12 |
| Corrupted dossier significance | **\(p=0.0001\)** |

I also tested a feasible Monte Carlo grid value near 0.0100. It passed despite the inconsistent accompanying significance information.

This is a publication-relevant failure. The machinery can reverse a null scientific finding into an apparently significant result while maintaining all advertised verification gates.

**Priority 3 cannot be closed.**

### Additional denominator attacks

I repeated the original Round-3-style denominator and count tests.

| Mutation | Seat 5 | Seat 6 |
|---|---|---|
| 400 non-converged alongside 476 covered | Reject | Reject |
| Stale recovered \(\beta=40^\circ\) | Reject | Reject |
| Corrupted CP upper endpoint | Reject | Reject |
| Self-consistent 95% count below the 68% count | Reject | Reject |
| Displayed `476/777` replacing `476/500` | Reject | **Accept** |
| Displayed boundary count changed to 401 | Reject | **Accept** |
| Displayed `476/500.9` | **Accept** | **Accept** |

The final failure is consistent with the fraction extractor in [Seat 5, line 2425](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-5/wave5_verify.py#L2425). Its regular expression can match the integer prefix of a malformed fractional denominator.

The explicit Round-3 requirement that **both verifiers reject corrupted displayed denominators** remains unsatisfied.

---

## 4.6 Dossier-builder failure modes

I exercised the actual builder entry point in memory with output sinks and the original archived timestamp.

| Builder experiment | Exit | Markdown | Manifest |
|---|---:|---|---|
| Clean inputs | 0 | Identical | Identical |
| ACT global \(p=0.0001\) | **0** | Corrupted value displayed | Changed |
| Fractional covered count 476.5 | **0** | Identical | Identical |
| Maximum converged KKT 0.125 | **0** | Identical | Identical |
| Altered simulated Round-3 baseline receipt | **0** | Changed | Changed |
| Altered pinned Wave-5 input receipt | 1 | Rejected | Rejected |
| Impossible 400 non-converged count | 1 | Rejected | Rejected |

The nonzero-exit mechanism works when a designated invariant fails. The deficiencies concern invariant coverage and receipt comparison.

### A. Cached verdict dependence

[Builder lines 609–625](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/build_wave5_dossier.py#L609) count stored Seat-5 pass flags, stored control rejection flags and stored audit totals.

[Lines 660–669](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/build_wave5_dossier.py#L660) perform similar operations on Seat 6.

Consequently, the dossier's claims of zero cached-summary trust and zero cached booleans are demonstrably inaccurate.

### B. Post-render verification

[Builder lines 1024–1049](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/build_wave5_dossier.py#L1024) verify the presence of 20 formatted tokens using substring membership.

This does not establish that each numerical value occupies the correct scientific row, belongs to the correct experiment, or agrees with all underlying quantities.

### C. Baseline digest verification

[Builder lines 990–998](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/build_wave5_dossier.py#L990) read and record the Round-3 baseline digest without comparing it to a locked expected value.

I supplied a synthetic eight-byte baseline receipt with a 64-character placeholder digest in memory. The builder accepted it.

The actual submitted baseline digest is correct. The builder's claimed complete expected-digest validation is broader than its implementation.

### D. Interpretation of these attacks

The pinned disk receipts remain intact. The experiments test semantic verification after parsing and the builder's treatment of receipt information. They do not demonstrate any failure of SHA-256.

The package has a functioning immutable-file check and an incomplete scientific consistency check. Both need to be described accurately.

**Priority 4 remains open.**

---

## 4.7 Independent ACT BIC stress test

I changed one analytic choice in the raw SACC calculation. I extended the joint-spectrum upper cut from 4000.5 to the published Table I upper bin center of 7525.5, while retaining the same calibration prescription.

The published selection is documented in [Diego-Palazuelos and Komatsu, Table I](https://arxiv.org/pdf/2509.13654#page=3).

| Convention | Upper cut | \(n\) | \(\widehat\beta\pm\sigma_\beta\) | BIC crossing |
|---|---:|---:|---:|---:|
| Raw | 4000.5 | 1590 | \(0.211953\pm0.072664\)° | 0.152593 |
| Raw | 7525.5 | 1990 | \(0.211968\pm0.072664\)° | **0.118716** |
| Calibrated | 4000.5 | 1590 | \(0.210117\pm0.072424\)° | 0.138740 |
| Calibrated | 7525.5 | 1990 | \(0.210133\pm0.072424\)° | **0.105660** |

The angle estimates barely change. The naive BIC threshold moves appreciably, substantially through its dependence on \(\ln n\).

This is an informative robustness result for the proposed methods paper.

The reported crossings should remain explicitly conditional on the data selection, bin counting, calibration prescription and naive BIC convention. They are unsuitable as universal physical thresholds.

This sensitivity test does not claim to reproduce the entire published ACT Bayesian analysis.

---

# 5. Remaining publication requirements and final verdict

## 5.1 Blockers

| Priority | Required correction | Acceptance criterion |
|---|---|---|
| **B1** | Repair scientific verification | Reject the impossible ACT significance, fractional counts, contradictory tail counts, invalid recovery diagnostics and corrupted displayed denominators in both relevant verifiers. |
| **B2** | Correct dossier verification and advertised scope | Validate derived scientific identities, remove inaccurate zero-cache claims, pin the expected Round-3 receipt and propagate actual failures. |
| **B3** | Correct publication-facing calibration statements | All seats and manuscript text distinguish the calibration ensemble from the sandwich construction, including the 68% failures. |

B1 is the most serious obstacle. A verifier accepting an impossible and scientifically reversed global probability cannot support the current closeout certification.

## 5.2 Major revisions

| Item | Required action |
|---|---|
| **M1. Optimizer robustness** | Add the two nearby physical H3 counterexamples. Specify when a stationary solution is inadmissible and how those outcomes enter reported coverage. |
| **M2. Theorem scope** | Separate fixed-observation residual identification, first-order nuisance elimination and neighborhood identification for the generative map. Address the new physical counterexample. |
| **M3. Rank provenance** | Label the injected HiLLiPoP rank experiment accurately and distinguish observed-data Jacobian results. |
| **M4. Covariance interpretation** | Disclose the extent of empirical signal-matrix PSD projection and preserve the conditional interpretation of MC coverage. |
| **M5. Governance** | Correct the G9 attribution grade and the exact PIVOT gate list, while retaining Track 1 retirement. |

## 5.3 Minor corrections

1. Replace the ambiguous dossier expression `prior_free_H3 nonConv 0/0` with two explicit \(0/500\) counts.
2. Attach the \(2.909\times10^{-11}\)-degree maximum instrumental-angle error specifically to noiseless recovery.
3. Distinguish standard deviation and uncentered RMS in the finite-sky simulation.
4. Describe the ACT closure null using its antisymmetric combination.
5. Attribute the 90% within-array prior correlation to the ACT inference configuration.
6. Explain the bracket-dependent historical rounded BIC crossing.
7. Preserve the distinction between numerical reproducibility precision and observational uncertainty.

## 5.4 What I would retain in the paper

The following contributions survive this independent audit.

- The corrected physical PSD sky construction.
- The reproducible raw-FITS errors-in-variables covariance calculation.
- The distinction between first-order estimability and sufficient conditions for nonlinear identification.
- The demonstrated separation of calibration-induced bias, sampling dispersion and frequentist coverage.
- The conditional ACT rotation estimate and calibration-correlation sensitivity.
- The constrained acoustic rotation estimate of \(0.290434^\circ\pm0.071366^\circ\).
- The controlled high-dimensional LoLLiPoP covariance diagnostics.
- The synthetic CE-1B construction, with observational compatibility explicitly open.
- The demonstrated leakage of the two-component odd/even acoustic estimator.

These results support a coherent and worthwhile methods paper.

I do not require restoration of the retired discovery program, new ACT×Planck cross-spectra, SRoll2 ingestion or a new HI4PI analysis to meet the narrowed Track 2 publication objective.

---

# Final editorial determination

## **82 / 100 — MAJOR REVISION**

The mathematical repair and full numerical replay justify a five-point improvement over Round 3.

The Wave-5 package has demonstrated authentic numerical progress. Its strongest remaining vulnerability is the gap between the scientific content of the verification claims and the actual behavior of the verification software.

The independent optimizer counterexample further prevents a general reliability certification. The new identifiability counterexample limits how the repaired theorem can be applied to nearby physical skies.

| Final question | Independent determination |
|---|---|
| Are the authenticated numerical results substantially reproducible? | **YES** |
| Is Theorem 3.2's abstract two-part repair valid? | **YES** |
| Have the original mandatory production injections passed? | **YES** |
| Is scientific corruption resistance established? | **NO** |
| Have all Round-3 acceptance criteria been met? | **NO** |
| Is Track 1 retired? | **YES** |
| Should Track 2 be retained and revised? | **YES** |
| Should the current submission be accepted by PRD or JCAP? | **NO** |

**Wave-5 final closeout — REJECTED.**

**Track 2 research direction — RETAIN.**

**Next editorial stage — focused substantive revision and independent re-audit.**