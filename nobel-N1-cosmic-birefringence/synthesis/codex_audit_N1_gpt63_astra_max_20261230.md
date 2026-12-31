# Independent Referee Report — Topic N1

**Cosmic Birefringence — Identifiability, Errors-in-Variables Calibration, and Public CMB Polarization Forensics**

**Audit date:** 30 December 2026  
**Target journals:** Physical Review D / JCAP  
**Review standard:** Independent adversarial verification, strict Zero Future-Credit

---

# 1. Executive score and publication decision

## **62/100 — Reject & Resubmit**

| Research submission | Independent score | Publication decision |
|---|---:|---|
| Track A-I — Microlensing identifiability | 83 | Major Revision |
| Track B-Main — Tidal stability and AC focusing | 81 | Major Revision |
| Track B-Wild — Nonlinear plasma transmission | 69 | Major Revision |
| **Topic N1 — Cosmic birefringence forensics** | **62** | **Reject & Resubmit** |
| Track A-II — Gaia photometric inference | 60 | Reject & Resubmit |

I calibrated this assessment against the actual [previous independent referee report](D:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_round3_gpt63_astra_max_20261230.md).

I reject Seat 6's proposed **77/100**, its anticipated **80–82/100**, and its recommendation to proceed directly to PRD/JCAP submission.

The dossier contains several scientifically worthwhile results. Its principal statistical conclusion substantially exceeds the evidence.

**The existing work does not establish that the published \(4.8\sigma\) cosmic birefringence result falls to \(1.8\)–\(2.6\sigma\).** It establishes that selected alternative combinations of public measurements become substantially less significant under selected systematic-error assumptions.

That distinction determines my editorial decision.

## 1.1 Principal findings

| Component | Independent verdict |
|---|---|
| Exact profile-likelihood projection | **Pass under stated linear-Gaussian conditions** |
| Frobenius determinant identity | **Pass**, with normalization clarification |
| Exact score unbiasedness | **Conditional pass** |
| Exact finite-sample Godambe covariance | **Fail. Explicit mathematical counterexample** |
| Wilson-loop instrumental-angle invariance | **Pass** |
| Universal Wilson-loop cosmic-angle immunity | **Fail without additional assumptions** |
| Five-mode acoustic filtering | **Numerically reproduced** |
| Arbitrary smooth-foreground immunity | **Fail** |
| ACT internal frequency anomaly | **Credible exploratory result** |
| ACT explanation of Lonappan transfer discrepancy | **Unestablished** |
| Planck split-null anomalies | **Interesting local diagnostics with incomplete significance calibration** |
| Rank-399 covariance warning | **Reproduced, interpretation overstated** |
| CE-1B and CE-2E | **Useful existence constructions with overstated physical validation** |
| Kill #3 joint significance | **Scenario-dependent arithmetic reproduced. Physical inference fails** |
| Independent verification and preregistered gates | **Fail as claimed** |

The most defensible surviving contribution is a methods paper combining finite-angle nuisance projection, a careful treatment of noisy polarization spectra, closure-phase diagnostics, and reproducible stress tests.

The current manuscript cannot support a quantitative reassessment of the parent discovery significance.

---

# 2. Independent raw-data spot-checks

## 2.1 Audit integrity and material access limitation

I began with the [submission dossier](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/synthesis/N1_CODEX_SUBMISSION_DOSSIER.md), inspected the six seats' reports, numerical products, and relevant implementation branches, and executed independent in-memory Python calculations with two numerical threads.

The workspace remained unchanged.

There is a material limitation on the requested raw-data audit.

| Manifest verification | Result |
|---|---:|
| Distinct manifest entries | 584 |
| Manifest-declared bytes | 1,355,626,386 |
| Independently opened and SHA-256 matched | **70** |
| Independently verified bytes | 164,867,168 |
| Accessible files with hash mismatches | **0** |
| Files denied by Windows filesystem permissions | **514** |

The manifest SHA-256 independently matches `93a66da89b2f0adcd5da4cd6c6b8416b2a847bbb2e15446e1eb4be52d5322a66`.

The inaccessible directories include the extracted ACT SACC, ACT best fits, ACT spectrum archives and HiLLiPoP FITS products. Direct Python access produced `PermissionError`, and attempts to reach the original public archive hosts from the execution environment failed.

Consequently, I distinguish three evidence levels throughout this report.

- **RAW** — independently recomputed from actual accessible public data.
- **RECONSTRUCTED** — independently calculated from saved numerical estimates, covariance matrices or sufficient statistics.
- **INSPECTED** — checked against implementation and saved products without an independent raw-file execution.

The access failure does not establish any data corruption. I have not deducted scientific points merely because of sandbox permissions. I also cannot certify a complete 584-file independent replication.

## 2.2 ACT DR6.02

**Evidence level — RECONSTRUCTED, with RAW verification of the released binning file.**

I independently counted the retained multipole bins using `data/act_dr6/binning/binning_50` and the actual per-array cuts in `seat-1/cmb_data_loader.py`.

| Selection | Independent count |
|---|---:|
| Baseline EB+BE | 795 |
| Extended upper multipole cut | 995 |
| Uniform lower cut 600.5 | 975 |
| Uniform lower cut 1000.5 | 775 |
| Baseline EB+BE+TB+BT | 1,590 |

These counts agree.

### Independent reconstruction of the principal ACT statistics

I extracted the five-dimensional angle estimate and its full covariance from `seat-5/wave2_phase2b_verification.json` and constructed the GLS restrictions independently.

For angle vector \(g\) and covariance \(C\),

\[
\hat\gamma=
\frac{\mathbf1^TC^{-1}g}{\mathbf1^TC^{-1}\mathbf1},
\qquad
\sigma_\gamma^2=(\mathbf1^TC^{-1}\mathbf1)^{-1}.
\]

For the wafer restrictions, I used

\[
D=
\begin{pmatrix}
0&-1&1&0&0\\
0&0&0&-1&1
\end{pmatrix}.
\]

The corresponding Wald statistic is

\[
W=(Dg)^T(DCD^T)^{-1}(Dg).
\]

| Observable | Independent calculation | Verdict |
|---|---:|---|
| Joint 1-const | \(0.202286^\circ\pm0.031587^\circ\) | Matches |
| Direct saved finite-angle 1-const | \(0.202292^\circ\) | Consistent |
| PA5 f150 − f090 | \(0.209267^\circ\pm0.084806^\circ\) | \(2.468\sigma\) |
| PA6 f150 − f090 | \(0.057452^\circ\pm0.092650^\circ\) | \(0.620\sigma\) |
| Five-array versus three-wafer | \(W=6.446206\) | Pass |
| Two-degree-of-freedom probability | \(0.0398313\) | Pass |

The direct saved likelihood difference is independently consistent:

\[
1644.619499-1638.173500=6.445999.
\]

The small discrepancy from the Wald reconstruction is expected from nonlinear versus quadratic fitting.

The joint constant angle is measured precisely, but it is an effective polarization rotation. Its nominal \(6.4\sigma\) significance cannot be interpreted as a \(6.4\sigma\) measurement of cosmic \(\beta\).

### Antisymmetric and cut-dependent results

The saved numerical products give the following mutually consistent arithmetic.

| Analysis | Estimate | Local significance |
|---|---:|---:|
| Four-pair antisymmetric 90×150 | \(0.160262^\circ\pm0.080525^\circ\) | 1.990 |
| Seat 5 independent implementation | \(0.160211^\circ\pm0.080591^\circ\) | 1.988 |
| PA5-only antisymmetric | \(0.221003^\circ\pm0.122835^\circ\) | 1.799 |
| PA6-only antisymmetric | \(0.204397^\circ\pm0.157590^\circ\) | 1.297 |
| Table-1 frequency contrast | \(0.137731^\circ\pm0.063429^\circ\) | 2.171 |
| Uniform 600.5 contrast | \(0.162522^\circ\pm0.047901^\circ\) | 3.393 |

The uniform-cut subtraction checks directly:

\[
0.292673534-0.130151450
=0.162522084^\circ.
\]

**The critical interpretive error concerns the claimed significance jump.**

The estimated contrast itself shifts by only

\[
0.024791^\circ.
\]

For any admissible correlation between the two estimates,

\[
\sigma_{\rm difference}\geq
|0.063429-0.047901|=0.015528^\circ.
\]

Thus the movement of the central value cannot exceed **\(1.60\sigma\)** using the quoted uncertainties. Under the usual nested optimal-GLS covariance relation, it would be approximately \(0.60\sigma\).

Most of the reported significance increase comes from improved precision. The evidence for a physical change with the multipole cut is weak.

The PA5 and PA6 individual antisymmetric measurements also do not establish two separate anomalies.

### Murphy optics priors and the BIC reversal

Using the reconstructed five-angle covariance, Murphy widths \(0.09^\circ,0.11^\circ\), within-tube correlation 0.90, and the dossier's inter-tube correlation model, I obtain:

| \(\rho_{\rm inter}\) | \(\hat\beta\) | \(\sigma_\beta\) | \(Z\) | Dossier \(\Delta\mathrm{BIC}\) |
|---:|---:|---:|---:|---:|
| 0.00 | 0.21195° | 0.07266° | 2.917 | −1.137 |
| 0.15 | 0.21166° | 0.07787° | 2.718 | −0.017 |
| 0.20 | 0.21160° | 0.07951° | 2.661 | +0.289 |
| 0.30 | 0.21155° | 0.08266° | 2.559 | +0.822 |
| 0.50 | 0.21193° | 0.08845° | 2.396 | +1.631 |
| 0.70 | 0.21372° | 0.09348° | 2.286 | +2.145 |
| 0.85 | 0.21771° | 0.09646° | 2.257 | +2.277 |

The numerical reversal is real under the implemented formula,

\[
\Delta{\rm BIC}=\ln(1590)-Z^2.
\]

I independently located its zero at

\[
\boxed{\rho_{\rm inter}=0.152588}.
\]

The dossier's \(\rho\geq0.50\) statement identifies a sufficient range. It misses the actual crossing.

More seriously, the conventional BIC penalty assumes regular asymptotic information growth. Here the common cosmic rotation remains degenerate with common instrumental rotation, and its precision becomes calibration-prior limited.

A proper Gaussian alternative illustrates the consequence. For a centered prior \(\beta\sim N(0,\tau^2)\), the exact conditional Bayes factor is

\[
B_{10}=
\frac{1}{\sqrt{1+\tau^2/s^2}}
\exp\left[
\frac{Z^2\tau^2}{2(s^2+\tau^2)}
\right].
\]

At \(\rho=0.50\), choosing an illustrative \(\tau=0.30^\circ\) gives

\[
B_{10}=3.97.
\]

This favors the free-angle model, whereas the dossier's BIC favors the null.

**Verdict:** The optics sensitivity is publishable as a conditional sensitivity analysis. The claimed model-selection reversal is insufficiently justified.

## 2.3 Eskilt 2023 stacked HFI acoustic filter

**Evidence level — RAW.**

I independently loaded the 72-bin `.npy` product and Planck PR3 theory, reconstructed the multipole grid, converted \(C_\ell\) to \(D_\ell\), and used whitened QR projection rather than the submitted normal-equation implementation.

I used the actual Wave-2 nuisance basis

\[
B=\left[
1,x^{-0.42},x^{-1},x,x^{-0.42}\ln x
\right],\qquad x=\ell/600.
\]

The angle template was \(2(D_\ell^{EE}-D_\ell^{BB})\).

| Quantity | Independent raw result |
|---|---:|
| Broadband angle | \(0.287361^\circ\pm0.032364^\circ\) |
| Broadband significance | 8.879σ |
| Broadband \(\chi^2\) | 65.8492 / 71 |
| **Five-mode acoustic angle** | **\(0.290434^\circ\pm0.071366^\circ\)** |
| **Acoustic significance** | **4.06962σ** |
| Acoustic \(\chi^2\) | 65.4041 / 66 |
| Acoustic minus broadband | \(0.003073^\circ\pm0.063606^\circ\) |
| Difference significance | 0.0483σ |
| Nuisance-model improvement | \(\Delta\chi^2=0.4451\) |

**This is the strongest independently reproduced numerical result in N1.**

I also performed additional adversarial checks.

| Modification | Recovered angle | Significance |
|---|---:|---:|
| Original protocol | 0.29043° | 4.070σ |
| Average theory in \(C_\ell\) before conversion | 0.29031° | 4.070σ |
| Restrict centers to Wave-1's 200–1350 range | 0.31531° | 3.889σ |
| Retain only bins entirely inside 200–1350 | 0.31232° | 3.785σ |
| Leave one bin out | 0.2665°–0.3303° | 3.618–4.491σ |

The result is reasonably stable under these changes.

However, the public stacked product supplies limited covariance information. Illustrative nearest-neighbor AR(1) correlations of 0.10 and 0.20 reduce the matched-filter significance to 3.72 and 3.41 respectively. These are sensitivity experiments, not measured corrections.

Furthermore, \(\Delta\chi^2=0.445/5\) tests the additional smooth nuisance directions. It is not a test of acoustic phase coherence against all competing physical explanations.

The correct conclusion is that a CMB-shaped effective rotation survives projection against five specified nuisance templates. The [original stacked-spectrum construction](https://arxiv.org/pdf/2303.15369) uses inverse-variance combinations of observed EB spectra. It cannot independently identify absolute cosmic rotation.

## 2.4 Planck PR4 HiLLiPoP Wilson-loop anomaly

**Evidence level — RECONSTRUCTED and INSPECTED.**

For the triangle \((143A,143B,217A)\), the two implementations give:

| Implementation | Spin-2 phase | Jackknife error | Local \(Z\) |
|---|---:|---:|---:|
| Seat 3 | −8.1427° | 2.0330° | −4.005 |
| Seat 5 | +8.1421° | 2.0094° | +4.052 |

I independently reconstructed the Seat 3 phase from its reported edge angles:

\[
2(-0.9478-0.9971-2.1265)
=-8.1428^\circ.
\]

The opposite signs have an identifiable implementation origin.

- Seat 3 uses \(\operatorname{Im}H_{ij}=EB_{ji}-EB_{ij}\).
- Seat 5 uses \(\operatorname{Im}H_{ij}=EB_{ij}-EB_{ji}\).

The second convention complex-conjugates the first. Seat 5 also uses different edge weighting.

See `seat-3/wave2_real_wilson_acoustic.py`, lines 105–157, and `seat-5/wave2_phase2b_verify.py`, lines 1061–1098.

The two reported anomalies reflect substantially the same fluctuation.

Three further problems remain.

1. The actual Python slice is \(850\leq\ell<1150\).
2. Independent edge weights can destroy the exact band-averaged split-null identity when the underlying sky phase varies with multipole.
3. The quoted coadd \(p=0.528\) concerns a different six-band, three-frequency test. The corresponding coadded band still has \(Z=-2.086\).

It is scientifically premature to claim that a specific instrumental anomaly has been identified and demonstrably canceled.

### Global significance

The dossier's Šidák arithmetic is reproducible.

| Test | Assumed trials | Calculated global Gaussian equivalent |
|---|---:|---:|
| ACT uniform cut | 3 | 3.080σ |
| Wilson loop, Seat 3 | 36 | 3.058σ |
| Wilson loop, Seat 5 | 72 | 2.907σ |
| Odd/even split | 6 | 2.835σ |

The claimed **exact global significances fail** because the tests share spectra, multipoles, detector splits and analysis choices.

There is also no demonstrated Gaussian-tail calibration of a roughly four-standard-deviation statistic estimated through 30 leave-one-block-out jackknife samples.

These are exploratory local anomalies. Their experiment-wide significance remains open.

## 2.5 Planck 100A × 100B odd-versus-even split

**Evidence level — RECONSTRUCTED and INSPECTED.**

The Seat 5 saved values give

\[
\frac{-0.247018-0.669185}
{\sqrt{0.124257^2+0.242290^2}}
=-3.36475.
\]

The arithmetic checks.

The dossier's explanation of the cross-seat discrepancy is incorrect.

| Implementation | Actual procedure | Result |
|---|---|---:|
| Seat 4 | Single ordering, separate multipole windows | −3.40σ |
| Seat 5 | Symmetrized, unfiltered | −3.365σ |
| Seat 5 | Symmetrized, five-mode filtered | **−2.781σ** |
| Seat 3 | Different peak assignment, three nuisance columns per subset | +0.435σ |

Seat 3's `quick_half()` at lines 1426–1444 uses three nuisance functions and a different construction of peak labels. Its indexing assigns the peak near 395 to the even subset.

The discrepancy cannot be attributed solely to five-mode filtering.

The independent Seat 5 TB–EB diagnostic also gives

\[
\frac{0.347029}
{\sqrt{0.211974^2+0.145380^2}}
=1.3501.
\]

The claimed \(1.7\)–\(2.2\sigma\) corroboration therefore requires a separately established covariance treatment.

## 2.6 LoLLiPoP covariance and the \(11.3\sigma\) trap

**Evidence level — RAW.**

I loaded the actual `clcov_lolEB_NPIPE.fits`, observed spectrum and fiducial spectrum, and independently diagonalized the covariance.

| Matrix property | Independent result |
|---|---:|
| Full covariance dimensions | 897 × 897 |
| Numerical rank | **399** |
| Numerically null directions | 498 |
| Largest eigenvalue immediately below the rank gap | \(4.60\times10^{-20}\) |
| First eigenvalue above the gap | \(1.12\times10^{-9}\) |
| EB-only covariance dimensions | 299 × 299 |
| **EB-only rank** | **299** |
| Smallest EB eigenvalue | \(5.28\times10^{-11}\) |

The rank-399 observation is correct.

**The \(11.3\sigma\) calculation does not invert the singular 897-dimensional matrix.** It inverts the positive-definite 299-dimensional EB submatrix.

That distinction changes the mathematical diagnosis.

### Independent angle fits

| Multipoles / covariance | Estimate | Nominal significance |
|---|---:|---:|
| 2–300, full EB block | \(+1.27905^\circ\pm0.11356^\circ\) | **11.263σ** |
| 2–300, diagonal | \(+0.22922^\circ\pm0.31227^\circ\) | 0.734σ |
| 2–300, retain \(|\Delta\ell|\leq5\) | \(+0.23972^\circ\pm0.24794^\circ\) | 0.967σ |
| 101–150, full EB block | \(+1.43252^\circ\pm0.51431^\circ\) | 2.785σ |
| 2–30, linear | \(-2.44381^\circ\pm1.81290^\circ\) | −1.348σ |
| 2–30, finite angle | \(-2.45582^\circ\pm1.83988^\circ\) | −1.335σ |
| 2–30, finite angle plus submitted HDS factor | \(-2.45582^\circ\pm1.98428^\circ\) | −1.238σ |

The requested \(-2.46^\circ\pm1.81^\circ\) combines the nonlinear central estimate with the linear uncertainty. The consistent alternatives are listed above.

### Additional finite-simulation covariance test

Under an idealized independent Gaussian data vector and Wishart covariance estimate from 400 simulations, a one-template regression admits the conditional pivot

\[
T=Z_{\rm naive}
\sqrt{\frac{\nu-p+1}{\nu+Q_{\min}}}
\sim t_{\nu-p+1}.
\]

This follows by whitening the data, rotating the template to a coordinate axis, and using the Wishart Schur complement.

For the observed EB block I obtain

\[
\nu=399,\quad p=299,\quad Q_{\min}=1181.7013,
\]

and consequently

\[
T=2.8471,\qquad p_{\rm two-sided}=0.00535.
\]

The conventional Hartlap factor alone would instead give \(Z=5.61\).

These different answers illustrate the severity of finite-covariance uncertainty. The conditional pivot has explicit assumptions that still need validation against the actual likelihood.

The official LoLLiPoP methodology uses a modified Hamimeche–Lewis transformation and treats covariance uncertainty explicitly. See [Tristram et al., description of the PR4 likelihood](https://arxiv.org/pdf/2309.10034#page=6).

**Verdict:** The instability warning survives. The claim that singular inversion demonstrably manufactured the entirety of the \(11.3\sigma\) signal does not.

## 2.7 Live Godambe EIV inflation and nesting

**HiLLiPoP evidence level — RECONSTRUCTED and INSPECTED.**

The reported Seat 2 prior-free inflation factors are arithmetically correct.

| Model | Debiased Fisher error | Sandwich error | Ratio | Seat 5 reported ratio |
|---|---:|---:|---:|---:|
| H1 | 0.63075° | 0.99472° | 1.577 | 2.469 |
| H2 | 1.06227° | 2.45123° | 2.308 | 5.258 |
| H3 | 1.20150° | 3.07433° | 2.559 | 5.490 |

Both implementations are using \(c_{\rm mc}\simeq1.199557\) in these calibrated runs.

The discrepancy persists because Seat 2 compares against the debiased Fisher covariance, whereas Seat 5's naive denominator uses \(F_{\rm obs}^{-1}\). The covariance constructions, sandwich matrices and some foreground models also differ.

The dossier's explanation that the discrepancy is purely a factor of 1.20 fails.

For example, the calibrated-prior H1-to-H2 improvements are

\[
6.38187\quad\text{versus}\quad5.29121.
\]

I independently checked all seven declared nesting edges across the six saved HiLLiPoP hierarchies.

**Result — 0 violations in 42 comparisons.**

This confirms monotonicity of the recorded objective values. It does not establish covariance equivalence, correct uncertainty coverage, or global optimization.

### Independent raw LoLLiPoP EIV cross-check

I constructed the full 87-dimensional low-\(\ell\) observation and covariance, using

\[
A(\gamma)=
\left[-\tfrac12\sin4\gamma\,I,\;
+\tfrac12\sin4\gamma\,I,\;
\cos4\gamma\,I\right].
\]

My independent calculation gives

| Quantity | Result |
|---|---:|
| Self-referenced fitted angle | −0.146634° |
| \(F_{\rm obs}\) | 2085.534 |
| \(B_{\rm EIV}\) | 1211.358 |
| \(F_{\rm deb}\) | 874.176 |
| \(V_{\rm EIV}\) | 1128.101 |
| Sandwich / debiased-Fisher error | **1.51343** |
| Uncorrected sandwich uncertainty | 2.93282° |
| With Seat 2's 87-dimensional HDS convention | 3.75194° |

The reported \(1.51\times\) inflation is independently reproduced.

## 2.8 PySM2 and WMAP

**Evidence level — RAW.**

I independently implemented a native NSIDE=512 spin-2 spherical transform using ring Fourier transforms and Wigner small-\(d\) functions evaluated through Jacobi polynomials.

This provides a separate numerical route from the submitted harmonic-transform implementation.

| PySM2 quantity | Independent result |
|---|---:|
| Northern \(D^{EB}\), 2–15 | 0.05937566 |
| Southern \(D^{EB}\), 2–15 | 0.00235872 |
| North/South ratio | **25.17284** |
| North/South ratio, 2–30 | **11.33843** |
| 353→143 GHz spatial-MBB angle drift, 2–15 | **+0.620737°** |
| Same drift, 2–30 | +0.416308° |

The reported native-resolution results reproduce.

The ratio is extremely unstable.

| Upper multipole | North/South \(D^{EB}\) ratio |
|---:|---:|
| 14 | +9.442 |
| 15 | +25.173 |
| 16 | **−26.762** |
| 30 | +11.338 |

The southern denominator passes through zero. A single additional multipole reverses the sign of the claimed 25-fold asymmetry.

I independently propagated the actual native-resolution spectra through the LoLLiPoP covariance using the proposed \(5^\circ\) shell construction.

| Construction | 2% injection | 5% injection |
|---|---:|---:|
| Constant SED, 2–15 | +0.1082° | +0.2706° |
| Constant SED, 2–30 | +0.1752° | +0.4380° |
| Spatially varying SED, 2–15 | +0.1046° | +0.2616° |
| Spatially varying SED, 2–30 | +0.1682° | +0.4204° |

The scale of the hypothetical contamination survives. Its attribution to an actual Local Bubble shell remains unsupported.

Seat 4's submitted injection uses constant SED scaling, despite separately calculating the spatial variation. Seat 5 substitutes an approximate pure-E power law in its shell calculation.

The WMAP DR5 TB file also confirms the unusual \((\ell+1)C_\ell/(2\pi)\) normalization. My 29-bin fit gives

\[
\gamma_{\rm WMAP}=-0.26768^\circ\pm1.29338^\circ.
\]

WMAP adds little independent discriminatory power here.

---

# 3. Adversarial mathematical, statistical and priority audit

## 3.1 N1-2 Theorem 2.1 — Projection and determinant

**Verdict — Pass with explicit hypotheses.**

The fundamental profile identity is correct.

For fixed positive-definite covariance, full-column-rank nuisance matrix \(U\), and a complete annihilator \(AU=0\),

\[
A^T(A\Sigma A^T)^{-1}A
=
\Sigma^{-1}
-\Sigma^{-1}U
(U^T\Sigma^{-1}U)^{-1}
U^T\Sigma^{-1}.
\]

Both sides describe the same whitened residual projection.

The determinant identity

\[
\det(A\Sigma A^T)
=\det(\Sigma)\det(U^T\Sigma^{-1}U)
\]

also follows from the block determinant and Schur complement when the two bases constitute orthonormal complements.

Two corrections are necessary.

- The reported half-sum and half-difference coordinates are not individually Euclidean-orthonormal. The explicit \(\sqrt2\) Frobenius scaling matters.
- Gaussian quadratic profiling, flat-prior nuisance marginalization and exact Wishart likelihood inference are different statistical operations.

The MK Jacobian contribution is real and worth documenting carefully. The result should be presented as an application of established matrix identities to polarization-angle inference.

## 3.2 N1-2 Theorem 2.2 — Exact Godambe covariance

**Verdict — Priority 1 mathematical failure.**

The expected score cancellation is correct when the data covariance is fixed and correctly specified.

The Gaussian quadratic-noise covariance term

\[
V_{kl}=2\sum_b
\operatorname{tr}(P_{b,k}\Sigma_bP_{b,l}\Sigma_b)
\]

is also correct under the corresponding Gaussian and independent-bin assumptions.

The logical failure occurs in [Wave-1 theory, lines 108–114](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-2/wave1_blue_theory.md#L108), where the exact covariance of the score is promoted to the exact sampling covariance of the nonlinear estimator.

### Explicit counterexample

Consider one Gaussian observation

\[
X\sim N((\mu,0)^T,I_2)
\]

with nuisance direction

\[
U(\theta)=(\cos\theta,\sin\theta)^T
\]

and annihilator

\[
A(\theta)=(-\sin\theta,\cos\theta).
\]

The profile objective is

\[
Q(\theta)=(-X_1\sin\theta+X_2\cos\theta)^2.
\]

Its minimizing angle is

\[
\hat\theta=\operatorname{atan2}(X_2,X_1)\pmod{\pi},
\qquad
\hat\theta\in[-\pi/2,\pi/2).
\]

At the true angle zero,

\[
E[g]=0,\qquad F_{\rm true}=\mu^2,\qquad V_{\rm EIV}=1.
\]

The claimed exact Godambe covariance would predict

\[
\operatorname{Var}(\hat\theta)
=\frac{\mu^2+1}{\mu^4}.
\]

Set \(\mu=0.5\). The prediction is

\[
\operatorname{Var}(\hat\theta)=20.
\]

But the estimator's support implies

\[
\operatorname{Var}(\hat\theta)\leq\frac{\pi^2}{4}
=2.4674.
\]

**Contradiction.**

This counterexample satisfies the stated Gaussian assumptions.

At \(\mu=1\), a separate 200,000-draw calculation gives approximately \(0.616\) for the actual variance, versus the claimed value of 2.

There are further issues.

- The EIV bias matrix is positive semidefinite, with strict positivity requiring additional rank assumptions.
- Subtracting the expected noise contribution removes an expectation bias at fixed parameters. It does not guarantee a positive-definite realization.
- The derivative of a log determinant may vanish. For isotropic covariance in this counterexample, it vanishes identically.
- A prior penalty contributes to frequentist score variance only under an explicitly defined repeated-calibration experiment.

The corrected theorem should establish exact fixed-parameter score moments and an **asymptotic sandwich covariance**, followed by finite-sample coverage validation.

### Additional identifiability counterexample

Theorem 3.2's necessity claim concerning relative angles also fails.

Take a foreground SED matrix \(F=\mathbf1\). The CMB direction belongs to the foreground span, and free foreground EB can absorb changes in cosmic rotation.

Nevertheless, with nonvanishing polarization power, the antisymmetric channel still measures relative angles through a term proportional to

\[
(\alpha_j-\alpha_i)(EE+BB).
\]

The absolute-angle degeneracy increases while relative-angle information survives.

The claimed universal “if and only if” statement conflates these two identifiability problems.

## 3.3 N1-3 Theorem 1 — Wilson-loop holonomy

**Verdict — Valid gauge identity with materially overstated physical consequences.**

Under node rephasing,

\[
H_{ij}\mapsto
e^{2i(\alpha_i-\alpha_j)}H_{ij},
\]

the triangle product

\[
W_{ijk}=H_{ij}H_{jk}H_{ki}
\]

is invariant. This is exact whenever the measured edges transform accordingly and the phase is defined.

The cosmic-angle statement requires more care.

### Explicit cosmic-angle counterexample

Take

\[
P_i=e^{2i\beta}C+f_iD,
\qquad
f=(0.1,1,2),
\]

with

\[
E|C|^2=E|D|^2=1,\qquad E[CD^*]=0.5.
\]

This is a valid positive-semidefinite single-SED model.

Its correlation matrix is

\[
H_{ij}=1+f_if_j+
\frac12\left(e^{2i\beta}f_j+
e^{-2i\beta}f_i\right).
\]

I obtain

\[
\Phi(0)=0,\qquad
\Phi(0.28^\circ)=-0.0214955^\circ.
\]

The rotation dependence is nonzero.

This does not invalidate the theorem within a population model that explicitly sets the CMB–foreground cross terms to zero. It invalidates the broader claim of exact immunity on arbitrary observed skies. Finite sky realizations also contain chance cross-correlations.

Other necessary qualifications include:

- Real triangle products imply phases of zero or \(\pi\).
- Nonzero antisymmetric foreground correlations can cancel in a triangle.
- Nonzero pair phases need not produce nonzero closure.
- A split-null identity requires matching sky response, masks, transfer functions and compatible band weights.

The eight ACT triangles provide no significant rejection of closure under the submitted null models. They cannot establish the absence of calibration or foreground systematics.

## 3.4 N1-3 Theorem 2A — Acoustic-harmonic filter

**Verdict — Mathematically valid constrained filter. Universal foreground immunity fails.**

The implemented filter is a standard constrained GLS construction:

\[
\hat\gamma=
\frac{t^TC^{-1}P_\perp y}
{t^TC^{-1}P_\perp t}.
\]

It annihilates the selected nuisance span exactly in exact arithmetic, provided the residualized template remains identifiable.

It cannot annihilate all smooth foreground functions with a finite number of linear constraints.

I tested the actual public-data filter against the smooth function

\[
g(x)=x^2.
\]

A unit-amplitude contaminant in these \(D_\ell\) units produces

\[
\Delta\hat\gamma=-0.022887^\circ.
\]

A contaminant proportional to the matched CMB template passes with unit response.

There is also a difference between the Wave-1 theorem's advertised basis and multipole range and the Wave-2 implementation.

The dossier should replace “exact smooth-foreground immunity” with immunity to an explicitly enumerated finite-dimensional nuisance space. The claimed \(10^{-15}\) orthogonality also needs one common normalization across implementations.

## 3.5 Red-team counterexamples

### CE-1B — Helical two-cloud dust

I independently reconstructed the modified-blackbody mixing and decorrelation calculation at the nearest supplied multipole, \(\ell=81\).

| Twist | \(100(1-\mathcal R_{217,353}^{BB})\) |
|---:|---:|
| 0° | 0.080050% |
| −0.575° | 0.080349% |
| −1.15° | 0.081247% |

The reported 0.081% is correct.

The claimed quadratic interpretation requires subtracting the already-present decorrelation at zero twist. The twist-induced increment is approximately **0.00120 percentage points**.

The construction also gives

\[
C^{E_2B_2}_{\rm total}/C^{E_1E_1}
\simeq-0.004736.
\]

Thus the final rotated second cloud possesses nonzero intrinsic EB in its observable coordinates. Parity-even input components remain a valid construction, but “both final clouds individually have zero EB” is incorrect.

I also challenged the reported \(0.295\sigma\) Wilson-loop sensitivity. At `seat-4/wave2_redteam_real_attack.py:943–959`, the code constructs an \(H+2N\) matrix, subsequently draws using \(H+N\), and assumes a proper complex Wishart field.

Using the equivalent real eight-field \(E/B\) covariance, 4,000 Wishart draws per multipole bin and independent first-order covariance propagation gave:

| Calculation | Stacked SNR |
|---|---:|
| Submitted complex Wishart | 0.295 |
| Independent real Wishart | **0.179** |
| Independent analytic propagation | **0.179** |

The qualitative limitation becomes stronger. The precise published sensitivity requires correction.

### CE-2E — Skewed filament population and ACT roll

The different second and fourth angular harmonics genuinely can have opposite signs.

For the supplied mixture near \(\ell=81\), I recover approximately

\[
\psi_{TB}=+0.144^\circ,
\qquad
\psi_{EB,\rm code}=-0.108^\circ.
\]

For a literal mixture of rigidly rotated components, the corresponding full phase is

\[
\frac14\arg\langle e^{4i\psi}\rangle
\simeq-0.1196^\circ.
\]

The sign-decoupling mechanism survives. The submitted formula suppresses the associated cosine response, and the phenomenon should be described through distinct trigonometric moments rather than an unrestricted Jensen identity.

The injected \(+0.215^\circ\) common ACT roll is exactly degenerate with an effective common rotation.

The synthetic \(+0.270^\circ\pm0.057^\circ\) example demonstrates existence under the chosen sky model. It has not established observational equivalence to Eskilt's actual cross-experiment likelihood or its mask-based mitigation test.

### CE-W2-1 through CE-W2-8

| Counterexample | Independent assessment |
|---|---|
| **W2-1** | Valid symmetric single-SED closure blind spot. Already consistent with the restricted null theorem. |
| **W2-2** | Valid uncorrelated two-cloud blind spot. Independent decorrelation calculation gives approximately 0.946%. |
| **W2-3** | Valid triangle cancellation. I recover \(\lambda=-0.408787\), with residual \(-0.006305^\circ\) on the other triangle. The report's −0.3712 and +0.029° disagree with its JSON. |
| **W2-4** | Valid leakage mechanism. Flat 0.5% and 1% spin-2 mixing give approximately 0.143° and 0.286°. Detector-level attribution remains open. |
| **W2-5** | Demonstrates noisy rank-recovery instability. The noiseless example actually succeeds. |
| **W2-6/6b** | Valid failure of the assumed synchrotron anchor. The retirement of unrestricted Theorems 3B/3C is justified. |
| **W2-7** | Genuine non-positive debiasing and weak-identification problems. The advertised non-Gaussian attribution is confounded. |
| **W2-8** | Correct scale for a hypothetical dust-shell injection. No observational identification of the shell or its residual fraction. |

### W2-7 — Independent replay of the non-Gaussian failure

This deserves special attention.

I independently replayed the synthetic experiment with its RNG seed `20261232`.

The low-SNR non-positive Fisher counts reproduce exactly:

\[
51/600=8.50\%,\qquad197/600=32.83\%.
\]

The two non-Gaussian branches explicitly introduce both inter-bin correlation and increased EB variance,

\[
c=1+1.5s^2.
\]

The submitted uncertainty calculation continues using the original independent-bin variance.

Using the same generated realizations, I recomputed the pull with the injected covariance included,

\[
Z_{\rm corrected}=
-\frac{j^TEB}{\sqrt{M_0c\,j^TRj}}.
\]

| Simulation | Submitted \(>3\sigma\) counts | Covariance-aware counts |
|---|---:|---:|
| Gaussian control | 0/600 | 0/600 |
| Mild lognormal dust | 45/600 | **10/600** |
| Strong filamentary dust | 79/600 | **10/600** |

Heavy tails remain important. Much of the claimed 7.5%–13.2% failure rate originates in intentionally misspecified second moments.

Moreover, this is a scalar one-step scoring experiment. It is insufficient evidence for the actual multi-parameter HiLLiPoP H3 estimator's coverage.

## 3.6 Kill #3 — The central statistical failure

I independently rebuilt the significance calculations from the saved covariance, foreground summaries and code-level multipliers.

The relevant implementation is `seat-2/wave2_real_data_pipeline.py:1845–1948`.

| Scenario | Reconstructed raw result | Raw \(Z\) | Mitigated \(Z\) |
|---|---:|---:|---:|
| Murphy baseline, Track B | \(0.23062^\circ\pm0.06181^\circ\) | 3.731 | 3.506 |
| Track A, HiLLiPoP H2, Kill #3 | \(0.20704^\circ\pm0.09290^\circ\) | 2.229 | — |
| Track B, Murphy, no ACT Hartlap | \(0.22369^\circ\pm0.08516^\circ\) | 2.627 | 2.526 |
| Track B, Murphy, both Hartlap | \(0.22275^\circ\pm0.08687^\circ\) | 2.564 | 2.462 |
| Track B, conservative, both Hartlap | \(0.22240^\circ\pm0.11426^\circ\) | 1.946 | 1.811 |

Two dossier rows contain central values and uncertainties inconsistent with their own code. The rounded significances survive.

The deeper problem is the statistical construction.

1. **Track B hardcodes Planck measurements.** The inputs are \(0.30^\circ\pm0.11^\circ\) and \(0.25^\circ\pm0.11^\circ\). I could verify the first measurement. I could not substantiate the second as the corresponding dust-mitigated full-HFI measurement in the cited papers. The published filamentary correction includes \(0.36^\circ\pm0.11^\circ\). See [Diego-Palazuelos et al. 2022](https://arxiv.org/pdf/2201.07682) and [Eskilt 2022](https://arxiv.org/pdf/2201.13347).

2. **The EIV transfer is unvalidated.** Track B imports the prior-constrained HiLLiPoP H1 ratio of 1.06546 into a different published HFI likelihood. It does not propagate the advertised prior-free 1.58–2.56 factors.

3. **The ACT correction is transferred across estimators.** The factor 1.00156 comes from a self-referenced subset and is applied to another theory-based measurement.

4. **The non-Gaussian factor of 1.50 is chosen.** The existing simulations do not infer this factor for the actual likelihood.

5. **The Hartlap multiplier of 1.17 is chosen independently of the dimension and covariance construction of the likelihood receiving it.** Applying it to ACT's semi-analytic covariance is particularly difficult to justify.

6. **The conservative ACT prior differs between implementations.** Seat 2 uses \(0.18^\circ\) for PA4, \(0.15^\circ\) elsewhere, with equicorrelation. Seat 4's nominally corresponding setup uses a different covariance structure.

7. **The published joint analysis includes cross-experiment information.** Combining two summary estimates with assumed independence does not reconstruct that likelihood.

The separately reported Seat 4 joint null fit is likewise conditional on its nuisance budgets. The quoted \(0.20^\circ/0.28^\circ\) values identify nominal calibration offsets, rather than a measured common cosmic angle.

**Kill #3 survives as a stress-test table. It fails as a revised measurement of the parent \(4.8\sigma\) claim.**

## 3.7 Literature priority and attribution

I checked the primary literature referenced in the submission.

| Prior work | Established boundary |
|---|---|
| [Eskilt 2608.06480](https://arxiv.org/pdf/2608.06480) | Actual joint ACT–Planck analysis gives \(0.277^\circ\pm0.057^\circ\), with a foreground-reduction analysis giving \(0.236^\circ\pm0.067^\circ\). |
| [Lonappan, Keating & Arnold 2609.09149](https://arxiv.org/pdf/2609.09149) | Differential calibration, explicit E/B SED mismatch analysis, and acknowledgment of further spatial-decorrelation validation needs. |
| [Lonappan, Keating & Arnold 2612.13768](https://arxiv.org/pdf/2612.13768) | ACT-to-Planck transfer gives \(0.048^\circ\pm0.103^\circ_{\rm stat}\pm0.066^\circ_{\rm cal}\). Their route difference is \(-0.458^\circ\pm0.176^\circ\). |
| [Diego-Palazuelos & Komatsu 2509.13654](https://arxiv.org/pdf/2509.13654) | ACT polarization-angle likelihood, optics correlations, approximately \(0.212^\circ\pm0.072^\circ\) and leakage-corrected \(0.215^\circ\pm0.074^\circ\). |
| [Louis et al. 2503.14452](https://arxiv.org/pdf/2503.14452#page=17) | Explicitly reports the PA5 frequency discrepancy increasing from 2.4σ to above 3σ with extended cuts. |
| [Vacher et al. 2210.14768](https://arxiv.org/abs/2210.14768) and [2411.11649](https://arxiv.org/abs/2411.11649) | Spin-moment foreground physics, frequency-dependent EB behavior and three-dimensional dust complexity. |
| [Bracco et al. 2512.11656](https://arxiv.org/abs/2512.11656) | Multiphase interstellar-medium interpretation of large-scale misalignment and TB parity asymmetry. |
| [Rigouzzo et al. 2606.11300](https://arxiv.org/abs/2606.11300) | Earlier cross-experiment polarization-calibration methodology. |

Three priority corrections are especially important.

**First**, the ACT PA5 discrepancy and its sensitivity to cuts are established prior art. N1's potentially original contribution is a particular joint covariance decomposition and associated cross-checks.

**Second**, Lonappan's transfer split involves calibration response matrices, shared 220 GHz information and calibration covariance. N1's internal \(+0.1625^\circ\) contrast has compatible direction after harmonizing orientation. The magnitude and estimator are different. The claimed physical explanation has not been demonstrated.

**Third**, a multicomponent antisymmetric dust contribution generalizes earlier differential-calibration models. The sign must be specified consistently:

\[
EB_{ij}-BE_{ij}
=
2(f_{1i}f_{2j}-f_{2i}f_{1j})A_{12}.
\]

The dossier defines its differential observable in the opposite direction in several places. The corresponding contribution changes sign.

The closure construction also has established mathematical ancestors in [Abelian interferometric gauge invariants](https://arxiv.org/abs/2108.11399), and the filter belongs to the established family of [constrained matched filters](https://arxiv.org/abs/1809.06446).

I found no basis to award blanket “confirmed first” status on all five axes. A narrowly defined CMB application may still deserve priority after the claims are rewritten.

## 3.8 Seat 6 preregistration audit

This is a separate standards failure.

The [original blind rubric](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/baseline_rubric_and_priority.md#L93) explicitly requires binary grading and prohibits retrospective threshold relaxation.

The [final internal audit](D:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-6/final_n1_pre_codex_audit.md#L15) introduces four conditional passes.

| Original gate | Independent assessment |
|---|---|
| G1 — Exact finite-angle implementation | Incomplete across all claimed estimators |
| G2 — Full covariance propagation | Fail |
| G3 — Provenance | Substantial evidence. External raw verification incomplete |
| G4 — Two matched published benchmark reproductions | Fail |
| G5 — Validated physical adversaries or exact indistinguishability bounds | Incomplete |
| G6 — End-to-end coverage at both injected angles | Fail |
| G7 — Nesting, trials, numerical stability | Nesting passes. Overall gate fails |
| G8 — Quantitative decomposition of the 2026 tension | Fail |
| G9 — Statement-level priority | Fail as currently worded |
| G10 — Independent reproduction of headline results | Fail |

An additional implementation issue occurs in `seat-5/wave2_phase2b_verify.py:2453–2463`. The Boolean gate named `G9_All_8_RedTeam_Counterexamples_Verified` checks CE-W2-1 through CE-W2-7 and omits CE-W2-8.

The internal assertion of zero hard failures is incompatible with the preregistered requirements.

---

# 4. Prioritized revisions before PRD / JCAP submission

## Priority 1 — Genuine publication blockers

### P1.1 — Withdraw the revised \(1.8\)–\(2.6\sigma\) joint-evidence headline

Choose a defensible scope.

A methods submission can retain conditional sensitivity tables while explicitly stating that Eskilt's joint significance and Lonappan's calibration-transfer likelihood have not been re-estimated.

A manuscript retaining the stronger parent claim requires matched cross-experiment spectra, covariance, calibration transfer and foreground treatments.

### P1.2 — Correct the false mathematical statements

Rewrite Theorem 2.2 around exact score moments and asymptotic estimator covariance.

Correct the relative-angle necessity claim, specify the Wilson-loop population assumptions, and restrict acoustic annihilation to the actual constrained nuisance span.

Include the counterexamples in the paper.

### P1.3 — Establish coverage of the actual estimators

Run the complete Wave-2 inference machinery at both preregistered truth values, including noisy foreground templates, covariance estimation and calibration uncertainty.

Report interval coverage, non-positive information frequency, optimizer failures and conditional selection effects.

The existing scalar and idealized Monte Carlo experiments cannot substitute for these runs.

### P1.4 — Reconcile Seat 2 and Seat 5 scientifically

Freeze one common data vector, residual definition, covariance, nuisance basis, prior convention, Fisher denominator and sandwich formula.

Require both pipelines to reproduce intermediate matrices and final uncertainties.

The present factor-of-two disagreement in some EIV ratios remains unresolved.

### P1.5 — Recalibrate the exploratory anomaly search

Specify the full family of tested cuts, triangles, detector splits, peak definitions and filtering variants.

Calibrate the maximum statistic using correlated null simulations. Include the actual masks, ordering, shared spectra and covariance structure.

Remove exact-global-significance language until this is complete.

### P1.6 — Correct the LoLLiPoP inference

Separate the singular full covariance from the invertible EB block.

Validate the selected low-multipole inference against the official likelihood treatment, and present the high-dimensional failure as a controlled covariance-estimation experiment.

### P1.7 — Repair physical counterexample attribution

Validate the proposed adversarial skies against independent EE, BB, TE, TB, EB and frequency-decorrelation constraints.

Correct the complex Wishart implementation, the CE-W2-3 report/JSON disagreement and the non-Gaussian covariance confounding.

Keep the Local Bubble residual fraction explicitly hypothetical unless supported by independent observations.

### P1.8 — Restore reproducibility and correct the priority matrix

Resolve the inaccessible raw-file deployment, publish executable reproduction instructions, reconcile the numerical tables with JSON, and rerun the original binary gates without conditional reclassification.

Limit novelty claims to precisely identified additions beyond the cited literature.

## Priority 2 — Scientifically useful upgrades

These would improve the paper but are unnecessary for a properly scoped methods submission.

- Replace the fragile hemispheric EB ratio with a covariance-aware difference or joint hemispheric model.
- Develop independent acoustic phase and amplitude diagnostics with held-out multipole ranges.
- Characterize the independent closure combinations using the cycle space of the frequency graph.
- Derive calibration-correlation priors from a hierarchical optical-error model.
- Extend the analysis to SRoll2, raw 353 GHz polarization maps and HI4PI-conditioned foreground tests.
- Construct a physically consistent full fourth-moment covariance treatment for non-Gaussian dust.

---

# Final editorial determination

**Score: 62/100.**

**Physical Review D: Reject & Resubmit.**  
**JCAP: Reject & Resubmit.**

Three results survive particularly well:

1. The independently reproduced \(0.29043^\circ\pm0.07137^\circ\) five-mode HFI acoustic-template measurement.
2. The finite-angle profile-projection and determinant framework under explicit hypotheses.
3. The demonstration that small foreground decorrelation and apparently satisfactory closure tests can coexist with appreciable rotation-estimator bias.

The exact Godambe sampling-covariance theorem fails. The global anomaly significances lack adequate calibration. The central combined-evidence claim comes from an unvalidated sensitivity construction.

A credible revised paper is possible under the narrower title:

**“Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra.”**

The present evidence supports a substantive investigation of calibration degeneracy and estimator robustness. It leaves the cosmological interpretation of the published \(4.8\sigma\) signal unresolved.