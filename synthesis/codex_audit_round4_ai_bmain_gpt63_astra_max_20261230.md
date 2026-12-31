# Round 4 Independent Referee Report
**30 December 2026 · Evidence cutoff — Round 6 closeout artifacts · Zero Future-Credit**

**I reject the dossier’s unconditional closure verdict for both manuscripts.** The corrected shell threshold, grazing uniqueness proof, constrained radial Hessian calculation and five-run resolution ladder survive independent examination. Fresh counterexamples remain, including a generality failure in Paper A-I and a demonstrably false numerical-accuracy claim in B-Main.

All six principal artifact SHA-256 hashes match the dossier. I inspected both manuscripts, both verification scripts, both result archives, all four sign-offs and relevant underlying Round 4–5 records. I performed fresh CPU calculations with two-thread limits, including an independently constructed radial spectral solver and three-dimensional Poisson checks. I did not rerun the full GPU time evolutions.

The workspace remained read-only.

---

# 1. Executive scoreboard and publication decisions

| Rank | Manuscript | Round 1 | Round 2 | Round 3 | **Round 4** | Decision |
|---:|---|---:|---:|---:|---:|---|
| **1** | A-I — Microlensing identifiability | 68* | 70* | 83 | **87/100** | **Major Revision — MNRAS / PRD** |
| **2** | B-Main — Static tidal stability and AC focusing | 59 | 76 | 81 | **85/100** | **Major Revision — PRD** |

\* Rounds 1 and 2 awarded a combined Track A score. Separate historical A-I scores were never awarded.

These are independent referee scores, not official journal scoring scales.

### Principal assessment

| Manuscript | Strongest result surviving Round 4 | Most consequential remaining failure |
|---|---|---|
| A-I | Global three-image mimic, shell-edge criterion, standard limb-darkening polarity and uniqueness | The general brightness-profile theorem remains false under its stated hypotheses. The numerical verification also contains reproducible discrepancies. |
| B-Main | Local perturbative static response and resolved high-frequency focusing onset | The purported exact explanation of the HE–VGF differences exceeds the available evidence. The numerical initial states also fail the implemented convergence test. |

Both papers have improved by four points. Neither earns acceptance on the present record.

---

# 2. One-to-one verification of the ten Round 3 blockers

I retain the five grouped mandates per manuscript from the [Round 3 referee report](D:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_round3_gpt63_astra_max_20261230.md#L1106), with separate judgments for the individual identifiers.

## 2.1 Paper A-I

| Mandate | Status | Independent verification |
|---|---|---|
| **A8 — Shell threshold and root isolation** | **CLOSED** | Independent 78-digit arithmetic, transformed thickness equation, direct differentiation of the mass map, two-root bisection and a stronger global curvature factorization. |
| **A7 — Sufficient-only Corollary 1C** | **CLOSED** | Re-derived proper-map continuation and independently recovered the continuous non-\(C^1\) cusp's critical point, caustic and Einstein radius. |
| **Lemma 1 — Monotonicity regularity** | **CLOSED** | Verified both step-function examples and the direct integral inequality without absolute continuity. |
| **A9 — Partial occultation, limb trace and uniqueness** | **PARTIALLY CLOSED** | Independent image-plane integration and all six grazing roots pass. A new integrable brightness-profile counterexample invalidates the claimed generality. |
| **A10 — Spline accuracy** | **PARTIALLY CLOSED** | Rebuilt the spline, replayed all 10,000 seeded samples and repeated the comparison with higher-order quadrature. The advertised reference calculation differs from the implemented calculation. |
| **A11 — Open-domain confusion optimization** | **PARTIALLY CLOSED** | Independently evaluated all eight radii, optimized directly on the dense grid, and checked selected rows with 48,001 positive-grid nodes. Found smaller admissible residuals. |
| **Theorem 1B(3) — Complete affine support** | **CLOSED** | Verified the stated support restriction algebraically and by circular-source averaging. |

**Grouped outcome — three closed, two partially closed.**

## 2.2 Track B-Main

| Mandate | Status | Independent verification |
|---|---|---|
| **B6 — Constrained radial Hessian** | **CLOSED**, within local perturbation theory | Independent sine-basis radial GPP solution at four resolutions, explicit tangent-space restriction, bordered SVD, finite differences, quadrupole response and BdG frequency. |
| **B7 — Matched five-run resolution ladder** | **CLOSED**, for sampled focusing onset | Checked all five archived runs, all 15 density-marker width records, cell-mass arithmetic, ramp definitions and timing comparisons. The six-cell criterion passes at the first recorded \(5\times\) state. |
| **B8 — Mathieu separation and threshold provenance** | **PARTIALLY CLOSED** | Independent Fourier continued-fraction calculation confirms Mathieu asymptotics. Reconstructed both HE bisections. The HE–VGF discussion reintroduces incorrect resolution provenance. |
| **B9 — Mass-ratio-dependent Hill bound** | **CLOSED** | Re-derived the inequality and evaluated both adopted mass and radius conventions. |
| **B10 — Keplerian subgroups** | **CLOSED**, as an archived-run recount | Independently reconstructed all 27 separations, outcomes and energy signs from Round 4 records. |
| **B11 — Poisson accuracy and contact correction** | **PARTIALLY CLOSED** | Independent direct summation, FFT, Ewald calculation, Gaussian energy convergence and spherical-state grid calculations. The corner repair works. The claimed uniform accuracy and complete causal attribution fail. |

**Grouped outcome — three closed, two partially closed.**

---

# 3. Final adversarial counterexample hunt

## 3.1 Paper A-I

### A8 — The corrected shell threshold survives

**Verdict — Pass.**

I independently obtained

\[
\boxed{
\delta_{\rm crit}(1.5)
=0.2273648700269328509576072175996633205061\ldots
}
\]

The archived numerical string differs by \(7.2051\times10^{-34}\). Every displayed digit in the manuscript's principal threshold is correct.

My fresh calculations give:

| Quantity | Independent result |
|---|---:|
| \(u'(i)\), \(\delta=0.227363\) | \(-5.12596900522077\times10^{-6}\) |
| Left critical radius | \(1.32947774999413100249643452\) |
| Right critical radius | \(1.32948005626742868595271188\) |
| Caustic separation | \(5.9109387793209651\times10^{-12}\) |
| \(u''(x_1)\) | \(-436697.746\) |
| \(u''(x_2)\) | \(+2.222627\) |
| \(u'(i)\), \(\delta=0.227365\) | \(+3.562694395249\times10^{-7}\) |
| Minimum at \(\delta=0.35\) | \(0.2407627136350810137754309\) |

Both critical points are genuinely simple folds.

#### Stronger analytical verification

The [submitted Proposition 2A](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round6_identifiability_theorem.md#L101) imposes \(\delta\leq2/3\) and \(P(s)>0\).

I found an exact factorization that removes both restrictions:

\[
\begin{aligned}
P(q)
&=3o^2(o^2-q^2)-2q(D-q^3)\\
&=(o-q)^2(2q^2+4oq+3o^2)+2qi^3.
\end{aligned}
\]

Consequently,

\[
P(q)>0\qquad (0<q<s,\;0<i<o).
\]

The wall curvature is strictly positive for **every** hollow shell with \(0<\delta<2\).

Furthermore, setting \(t=\sqrt{\delta/2}\) gives

\[
u'(i)=
1-\frac{3/t-1-2/(1+t)^2}{\xi^2(3+t^4)}.
\]

The numerator of the fraction is positive and strictly decreasing on \(0<t<1\), while its denominator increases. Thus the inner-edge eigenvalue increases strictly with thickness.

Combined with the submitted cavity proof, this establishes the uniqueness of the transition at \(\xi=1.5\) and excludes a second fold-producing thickness interval.

The manuscript should incorporate this short argument if it retains its unrestricted above-threshold summary.

**No surviving numerical threshold objection.**

---

### A7 and Lemma 1 — The principal repairs pass

For

\[
m(r)=\left(\frac r{1+r}\right)^{3/2},
\]

I independently recover

\[
r_c=0.09966528668467743,\qquad
u_c=-0.17410176975414665,
\]

\[
r_E=0.3802775690976141.
\]

Origin continuity excludes \(x=0\) from the preimages of the positive source interval. Properness and the inverse-function theorem then establish the point-source continuation result under the specified hypotheses.

The downward-step and upward-step examples give respective mean convergences at \(x=1.5\) of

\[
0.46666667,\qquad 0.42222222,
\]

confirming the intended distinction.

One smaller false numerical statement remains in [line 83](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round6_identifiability_theorem.md#L83). For \(m(x)=1-e^{-x}\),

\[
u'(x)=1+\frac{1-(1+x)e^{-x}}{x^2}.
\]

Its infimum is \(1\). The reported \(1.0025\) is a finite-grid value near \(x=20\). At \(x=100\), I obtain \(1.0001\).

This does not invalidate Corollary 1C.

---

### A9 — Partial occultation and the linear limb-darkening theorem pass

Using direct integration of the moving image-plane annulus at \(u_0=10^{-12}\), I obtain

\[
\boxed{g_{\rm partial}(1,0.8)
=-0.04226762443188245956\ldots}
\]

and

\[
R_{\rm occ,0}(1)=0.8506508083520399\ldots.
\]

The earlier positive-polarity overclaim has been corrected.

I also independently integrated the original grazing numerator and transparent contribution using a sine substitution, then solved for the roots.

| \(\Gamma\) | Independent \(\rho_{\rm flip}\) | \(\Phi'_\Gamma\) at root |
|---:|---:|---:|
| 0 | 0.313171217313015438 | −4.675084 |
| 0.3 | 0.233963277785543865 | −5.768836 |
| 0.5 | 0.176207710393766750 | −7.175229 |
| 0.7 | 0.112619727089704469 | −10.382206 |
| 0.9 | 0.040548150540493474 | −26.164044 |
| 0.99 | 0.004223710663169557 | −238.258900 |

Maximum discrepancy against the archived 20-digit strings is \(3.673\times10^{-21}\).

The analytical monotonicity argument is correct. The numerator decreases strictly, the denominator increases strictly, and the endpoint limits establish a unique crossing for every \(0\leq\Gamma<1\).

**The standard limb-darkening result survives.**

#### New counterexample A18 — An interior limb trace does not control central singularities

**Severity — genuine mathematical failure.**

[Theorems 3A and 3B](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round6_identifiability_theorem.md#L119) remain too general.

First, \(I\in L^1(r\,dr)\) alone permits \(I(r)=1/r\) on \(0<r<1\), for which the aligned lensed flux diverges.

There is a stronger counterexample even when the aligned lensed flux is finite.

Set \(\rho_*=1\) and define

\[
r_n=2^{-n},\qquad h_n=r_n e^{-4^n},
\]

\[
I(r)=1+
\sum_{n=2}^{\infty}
\frac{r_n}{h_n}
\mathbf 1_{[r_n,r_n+h_n]}(r).
\]

This nonnegative circular profile satisfies

\[
\int_0^1 I(r)\,dr=1+\sum_{n=2}^{\infty}r_n<\infty.
\]

It has finite \(D_I\) and is identically smooth near the outer limb, with \(I(1^-)=1\).

Now evaluate the lensed flux at offsets \(u_n=r_n\). The point-lens magnification behaves as \(1/s\) near perfect alignment. The \(n\)-th annulus contributes at least a constant times

\[
r_n\log\frac{r_n}{h_n}=2^n
\]

to the flux.

Meanwhile, the signed image-moment kernel is bounded near alignment. Angular cancellation bounds its integrated first moment by \(O(u_n\int I\,dr)\).

Therefore, along this sequence,

\[
\frac{\bar{x}(u_n)}{u_n}\longrightarrow0,
\qquad
\boxed{g(u_n)\longrightarrow-1.}
\]

Equation (13) instead predicts a value between \(-1/4\) and zero.

The limb-trace repair leaves this counterexample untouched.

**Required correction.** Impose sufficient central regularity, such as boundedness near the source center together with suitable integrability elsewhere. Prove the corresponding limiting interchange. The square-root boundary-layer claim also requires the specified square-root limb behavior.

---

### A10 — The reported 10,000-point benchmark uses the wrong reference order

**Severity — reproducible numerical reporting error.**

The [manuscript, lines 180–191](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round6_identifiability_theorem.md#L180) describes 256-point reference quadrature.

The actual [10,000-point verification loop](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round6_theorem_verify.py#L521) calls `fs_bh_exact_unif`, which uses 64-point quadrature. The spline is trained using that same quadrature.

Only the seven dedicated probes receive the 256-point reference.

I reconstructed the spline and replayed the exact seeded sample.

| Reference calculation | Maximum \(|\Delta A|\) | Maximum \(|\Delta g|\) |
|---|---:|---:|
| Submitted GL64 replay | \(2.6418194\times10^{-6}\) | \(6.7240043\times10^{-7}\) |
| Fresh GL256 replay | **\(2.6860445\times10^{-6}\)** | \(6.7240043\times10^{-7}\) |

The discrepancy occurs within the original seeded sample at

\[
\rho_*=0.06,\qquad z=1.0000007859413187.
\]

Independent angular quadrature with analytical radial primitives gives

\[
A_{\rm ref}=21.24597935929615,
\]

while the spline gives approximately \(21.24597667325503\).

The resulting error is \(2.6860411\times10^{-6}\), confirmed at 512 and 1,024 quadrature points.

I also found two fresh in-domain adversarial points.

| \(\rho_*\) | \(z\) | Independent error |
|---:|---:|---:|
| 0.06 | 0.01269042316 | \(|\Delta A|=3.16355\times10^{-6}\) |
| 0.06 | 152.82158401 | \(|\Delta g|=1.07227\times10^{-6}\) |

The second exceeds the quoted empirical centroid-error maximum by approximately 59%.

These additional points do not refute a properly labeled sample maximum. The incorrect reference-order description does.

The original Round 3 adversarial point is genuinely repaired. I recover \(|\Delta A|=1.31577\times10^{-6}\) and \(|\Delta g|=6.85462\times10^{-8}\).

---

### A11 — Smaller admissible confusion residuals still exist

**Severity — small numerical discrepancy with a significant verification-provenance failure.**

I independently integrated the uniform-disk flux and first moment using lens-centered angular integration with analytical radial primitives. I then optimized the luminosity fraction directly on the submitted dense grid.

The original \(\rho_*=0.25\) counterexample is resolved:

| Quantity | Independent value |
|---|---:|
| Anchored residual at \(f_L=0.28105\) | 0.50356608654 |
| Right-hand limiting anchored residual | 0.50347597529 |
| Right-hand limiting subinterval residual | 0.72658955895 |

At \(\rho_*=3\), the submitted optimum remains improvable.

| Metric | Submitted value | Independent admissible value |
|---|---:|---:|
| Anchored residual | 0.20162670110 | **0.20162613130** |
| Corresponding \(f_L\) | 0.53804797942 | 0.53804819075 |
| Subinterval residual | 0.37389314517 | **0.37389218618** |
| Corresponding \(f_L\) | 0.47758549096 | 0.47758581458 |

The improved anchored configuration has

\[
g_{\rm obs}(0)=0.01477731>0,\qquad
\mathrm{dip}=70.0403\%.
\]

I reproduced the improvement using the author's own integration function in memory, as well as my independent implementation. Refinement to 48,001 positive-grid nodes preserves the improvement.

The cause is visible in [lines 344–380](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round6_theorem_verify.py#L344). The optimizer minimizes the 1,201-point objective and subsequently evaluates the chosen fraction on the dense grid. It never minimizes the dense-grid objective itself.

The reported upper luminosity boundary is also the last valid scan point. At \(\rho_*=3\), the actual 2% dip boundary is approximately \(0.86624974187\), compared with the archived \(0.86584640327\).

#### Independent sign-off contradiction

The [A4 sign-off](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round6_a3_redteam_signoff.md#L29) claims successful verification of the \(\rho_*=3\) result.

Its own [saved metrics, lines 50–56](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round6_a3_redteam_metrics.json#L50) contain:

| Metric | A4 archived | A3 archived |
|---|---:|---:|
| Anchored | **0.21073227** | 0.20162670 |
| Subinterval | **0.39192390** | 0.37389315 |

I reproduced this discrepancy. The A4 contour integrator substitutes \(u=\rho_*+10^{-11}\) at the endpoint and produces a spurious \(g_{\rm FS}\approx0.00102788\). Independent integration gives approximately \(1.67\times10^{-11}\).

Correcting that endpoint recovers the independently optimized values above.

The A5 script checks the objective at the author's supplied luminosity fractions, which cannot independently establish optimality.

**The claimed unanimous independent numerical agreement is contradicted by the archived evidence.**

---

### Additional mathematical defects in the revised standalone manuscript

Two precise corrections remain necessary beyond the original blocker list.

**A19 — Pointwise convergence identifiability.** The setup permits arbitrary locally integrable \(\kappa\), while [Theorem 1A](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round6_identifiability_theorem.md#L43) makes pointwise claims.

Take \(\kappa=1/2\) inside \(r=\sqrt2\) and zero outside. Redefine only \(\kappa(2)=1\). This preserves the mass map and every lensing observable.

At \(x=2\),

\[
\bar\kappa=\frac14,\qquad
\mathcal N=-\frac{32}{45}<0,
\]

yet the redefined \(\kappa-\bar\kappa=3/4>0\).

Equation (4) fails as a pointwise statement. Require continuity at the evaluated radii, specify the derivative-defined representative, or state the appropriate almost-everywhere result.

**A20 — Non-axisymmetric jet invariance.** [Theorem 1B(2)](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round6_identifiability_theorem.md#L67) preserves the derivatives of the potential along one image curve. Another contributing image can still be perturbed.

For the smooth Plummer lens \(m(r)=r^2/(r^2+1/4)\) at source coordinate \(u=0.2\), I recover three signed images at

\[
1,\quad-0.7316624790,\quad-0.0683375210.
\]

A compact perturbation supported around the second image can leave the first curve untouched while changing the second image's magnification. For a local radial Hessian perturbation of \(0.002\), its absolute magnification changes from \(2.501171\) to \(2.504596\).

Require a single contributing branch or protection of every contributing image curve, together with exclusion of newly created branches.

The complete-support repair to **Theorem 1B(3)** itself passes.

---

## 3.2 Track B-Main

### B6 — Independent constrained-Hessian verification succeeds

**Verdict — Pass within the stated local formal-perturbative scope.**

I constructed a separate radial discretization using the transformed radial field \(U=r\psi\), a sine spectral basis, the radial gravitational Green operator and an explicit orthonormal basis of the mass tangent space.

This avoids reproducing the submitted Chebyshev collocation implementation.

| Quantity | Round 6 | Independent calculation |
|---|---:|---:|
| \(\mu_c\) | −4.5364622488 | −4.5364622488 |
| \(M_c\) | 3.5892055430 | 3.5892055430 |
| \(M''(\mu_c)\) | −0.12897417 | −0.12897417 |
| \(\min|\lambda(L_{+,0})|\) | 1.87399702 | 1.87399702 |
| First constrained eigenvalue | \(-3.34\times10^{-12}\) | \(3.65\times10^{-13}\) |
| Second constrained eigenvalue | 3.63317489 | 3.63317489 |
| Bordered smallest singular value | \(3.31\times10^{-14}\) | \(3.43\times10^{-14}\) |
| Bordered second singular value | 2.29802942 | 2.29802942 |
| \(\lambda_{\min}(L_{+,2})\) | 3.75483846 | 3.75483846 |
| \(M_2/M_c\) | 0.02166736342 | 0.02166736342 |
| \(\omega_Q(0.99M_c)\) | 3.084661397 | 3.084661397 |

The independent calculation used up to 383 interior radial nodes on \(0<r<20\).

The corrected kernel argument follows directly. Assuming invertibility of the unconstrained radial operator,

\[
PLP h=0,\quad h\perp\psi_0
\]

implies

\[
Lh=c\psi_0,\qquad
h=cL^{-1}\psi_0=c\,\partial_\mu\psi_0.
\]

At the turning point this vector belongs to the tangent space because \(M'(\mu_c)=0\).

The one-dimensional claim applies to the restriction of \(PLP\) to \(\psi_0^\perp\). On the full space, the projection also annihilates \(\psi_0\).

The numerical evidence for the coefficient is convincing. An unconditional continuum spectral theorem still requires separate analysis. The local qualification in the earlier [Round 5 Proposition 1.1](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round5_remediation.md#L42) must be retained.

---

### B7 — The five-run ladder passes the original spatial-resolution mandate

I independently recomputed the timing excesses, \(C(\nu)\), all reported minimum axial widths and peak-cell mass fractions from the [archived runs](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_results.json#L79).

| Protocol | \(t_5\) | Density at width measurement | Minimum FWHM | \(C(\nu)\) |
|---|---:|---:|---:|---:|
| Static | 1.56899 | 5.076 | 7.018 | — |
| 4.5 | 1.75368 | 5.079 | 6.222 | 2.38368 |
| 6.0 | 1.63783 | 5.004 | 6.739 | 1.57951 |
| 8.0 | 1.59633 | 5.139 | 6.967 | 1.11521 |
| 10.0 | 1.58438 | 5.142 | 6.910 | 0.98089 |

All five pass the six-cell test. All peak-cell percentages are consistent with the archived rounding.

One measurement distinction matters. [Lines 504–519](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout.py#L504) interpolate the crossing time but measure FWHM at the first subsequent recorded state. The \(4.5\omega_{\rm ref}\) minimum of \(6.222\) occurs at \(t=1.758\), compared with \(t_5=1.75368\).

That is credible sampled-onset evidence.

At \(10\times\), however, every run falls below six cells. The archived \(15\times\) widths range from approximately 4.27 to 4.57 cells.

The tide-off continuation to \(29.01\rho_0\) establishes continued concentration over the recorded interval. Physical irreversibility has not been demonstrated by that short, progressively under-resolved continuation.

#### New numerical finding B13 — The initial states fail the solver's own convergence test

I independently replayed the shooting-profile initialization and imaginary-time relaxation using a CPU implementation exploiting Cartesian reflection symmetry.

The reconstructed central densities agree with the submitted values to the quoted precision.

| Grid | Reconstructed \(\rho_0\) after 100 steps | Relative energy change at step 90 | Virial residual at step 90 |
|---|---:|---:|---:|
| \(96^3\) | 4.12503098 | \(8.60\times10^{-7}\) | \(1.359\times10^{-3}\) |
| \(160^3\) | 4.12757878 | \(1.69\times10^{-7}\) | \(4.936\times10^{-4}\) |

The author's [ground-state routine, lines 428–455](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout.py#L428) requires relative energy change below \(10^{-9}\) and virial residual below \(10^{-3}\). Tests occur every 30 steps.

Neither grid passes at steps 30, 60 or 90. The routine then returns the state at its hard cap of 100 steps regardless of convergence.

This matters particularly for a star deliberately initialized only 1% below its critical mass.

The five-run comparison still measures the evolution of a common prepared state. Its interpretation as evolution from an accurately converged discrete equilibrium requires an initial-condition sensitivity check.

---

### B8 — Exact Mathieu theory succeeds; threshold provenance remains defective

I independently calculated the characteristic exponent through a high-precision Fourier continued fraction, using truncations of 12 and 22 harmonics.

| \(\nu/\omega_{\rm ref}\) | Independent relative Floquet shift |
|---:|---:|
| 4.5 | 1.81690334% |
| 6.0 | 0.99900372% |
| 8.0 | 0.55499170% |
| 10.0 | 0.35318504% |

At \(q=10^{-7}\),

\[
\frac{\omega_{\rm Fl}/\omega_{\rm Kap}-1}{q^2}
=0.1953125000000011,
\]

confirming \(25/128\).

The nonlinear effective exponents recomputed from the archived timings are

\[
-3.43050,\quad -3.20991,\quad -2.57517.
\]

Their evolution supports the revised empirical interpretation. There is no established nonlinear asymptotic coefficient.

I also confirm the four-phase spread of \(1.635995\%\), the zero-integral ramp timings and the frequency normalization correction.

#### Matched HE brackets

I reconstructed every bisection step directly from the archived outcomes.

| Protocol | Lower endpoint | Upper endpoint | Midpoint |
|---|---:|---:|---:|
| Static HE | 0.338125 | 0.3390625 | 0.33859375 |
| AC HE, \(6\omega_{\rm ref}\) | 0.375000 | 0.3762500 | 0.37562500 |

Thus,

\[
\boxed{\frac{\kappa_{\rm AC,mid}}{\kappa_{\rm static,mid}}
=1.10936779.}
\]

Assuming the relevant local threshold is monotonic, interval propagation gives

\[
1.105991\leq
\frac{\kappa_{\rm AC}}{\kappa_{\rm static}}
\leq1.112754.
\]

This is a valid matched-spatial-grid, finite-window numerical comparison.

Three qualifications remain:

- Static and AC use different time steps, \(0.0030\) and \(0.0022\).
- Outcome classification uses the \(15\times\) threshold. The bracket records discard the corresponding resolution diagnostics.
- The [report, line 82](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout_report.md#L82) again assigns the old tight VGF threshold near \(0.296\) to \(96^3\).

The last point contradicts the [original solver](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round5_gpu_closure.py#L759) and [original results](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round5_gpu_results.json#L1840). The tight bisection was performed at \(64^3\). The \(96^3\) verification supplies only the wider bracket approximately \(0.2787\)–\(0.3134\).

The HE ratio is supported. The precise characterization of its displacement from the old VGF calculation remains unsupported.

---

### B9–B10 — Hill obstruction and Keplerian recount survive

Restoring the mass ratio gives

\[
\frac{R_H}{R}
=
\left[\frac{M_\star}{3q_m n^2R^3}\right]^{1/3}.
\]

At \(2n=2.2\omega_{\rm ref}\), enforcing \(a\geq5R\) gives

\[
q_m\geq1-\frac{M_\star}{125R^3n^2}.
\]

Using the independently reconstructed radial mass and radius, I obtain

\[
q_{m,\min}=0.9944421582,
\qquad
(R_H/R)_{\max}=0.6152313667.
\]

The original \(q_m=0.99\) counterexample gives \(2n/\omega_{\rm ref}=0.37619027\) with the more precise radial radius, or \(0.37611817\) with the GPU convention.

The obstruction is robust within the adopted Hill approximation.

My independent recount of [all 27 original runs](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round4_gpu_results.json) gives:

| Group | Runs | Reconstructed \(a/R_{\rm rms}\) | Collapse | Disrupted | Bound-labelled |
|---|---:|---:|---:|---:|---:|
| Tuned | 3 | 1.018–1.696 | 0 | 3 | 0 |
| Circular | 18 | 1.749–13.846 | 0 | 15 | 3 |
| Eccentric | 6 | 16.697–27.289 | 0 | 4 | 2 |
| **Total** | **27** | | **0** | **22** | **5** |

Four bound-labelled remnants have negative energies. The fifth has \(E_{\rm rem}=+0.05999\), with only \(18.59\%\) of its initial mass remaining in the box.

That fifth classification should remain explicitly labeled as a solver outcome.

The separation ranges are reconstructed from rounded archived orbital parameters. Reconstructing the unrounded generating parameters changes the eccentric upper endpoint slightly to \(27.2925\). This is immaterial to the physical conclusion.

---

### B11 — The HE kernel repair works; the purported exact diagnosis fails

**Severity — major numerical interpretation failure.**

The direct discrete convolution is correctly implemented using the double-padded HE kernel.

My independent cube integration gives

\[
I_{\rm cube}=2.3800773639795536.
\]

My Ewald calculation at three splitting parameters gives

\[
\alpha_{\rm sc}=2.83729747948062,
\]

and therefore

\[
\boxed{\alpha_{\rm sc}-I_{\rm cube}
=0.457220115501066.}
\]

The sign and magnitude of the leading contact correction are correct.

#### Independent opposite-corner test

| Quantity | Fresh calculation |
|---|---:|
| Expected potential | −0.08397822097303648 |
| Direct HE lattice sum | −0.08397822097332201 |
| HE FFT | −0.08397822097332201 |
| Absolute HE error | \(2.85535\times10^{-13}\) |
| Truncated VGF | \(-8.73\times10^{-16}\) |

The original counterexample is repaired.

#### New counterexample B14 — The claimed cube-wide accuracy is false

The [Round 6 report, line 53](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout_report.md#L53) asserts \(10^{-13}\) isolated accuracy across the entire cube.

Consider the same \(64^3,L=10,\sigma=0.25\) Gaussian, centered at the origin, with the potential evaluated at its center.

The exact continuum potential there is

\[
\Phi(0)=-\sqrt{\frac2\pi}\frac1{\sigma}.
\]

Independent direct HE summation gives

\[
\boxed{|\Delta\Phi(0)|=0.04011315984.}
\]

This exceeds the claimed accuracy by more than eleven orders of magnitude.

There is no paradox. The double padding removes the artificial distance cutoff. The finite-grid Coulomb quadrature still has discretization error.

#### Independent Madelung convergence test

For a normalized Gaussian with \(\sigma=0.5\), I obtain:

| Grid | HE gravitational-energy error | Inferred contact coefficient |
|---|---:|---:|
| \(64^3\) | \(9.88034\times10^{-4}\) | 0.450699 |
| \(96^3\) | \(4.42659\times10^{-4}\) | 0.454325 |
| \(128^3\) | \(2.49690\times10^{-4}\) | 0.455592 |
| \(160^3\) | \(1.60007\times10^{-4}\) | 0.456178 |

These approach \(0.4572201155\), confirming the stated leading-order correction for smooth localized densities. The distinction between the leading singular quadrature correction and higher-order errors is consistent with the established [three-dimensional Coulomb quadrature literature](https://www.sciencedirect.com/science/article/pii/S0898122105000556).

#### New counterexample B15 — A5's ground-state reference contains a central interpolation error

The [A5 verification script, lines 425–429](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_a5_verify.py#L425) assigns the first positive Chebyshev-node values to the origin.

That first node is at \(r=0.02281750027\).

My independent radial solution gives:

| Quantity | A5 assigned center | Independent center |
|---|---:|---:|
| \(\rho(0)\) | 4.12237357 | **4.13282526** |
| \(\Phi(0)\) | −6.97973552 | **−6.98423863** |

The potential reference bias is approximately \(0.00450310\).

I reproduced A5's reported \(160^3\) VGF maximum error of \(0.00440642\). It occurs **at the center**, despite the sign-off describing it as an outer-box error.

Using an even, independently interpolated radial reference instead gives approximately:

- VGF central potential error \(1.45\times10^{-9}\).
- VGF maximum error \(1.47\times10^{-3}\), located at the outer corner.
- HE maximum error \(7.30\times10^{-3}\), located at the center.

The leading HE energy-convergence conclusion survives. The claimed spatial diagnosis does not.

#### New finding B16 — The claimed 100% causal explanation lacks matched controls

The [A4 sign-off, lines 52–55](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_a4_redteam_signoff.md#L52) attributes the entirety of the timing and threshold differences to the contact correction.

Three independent objections remain.

1. **The proposed scaling does not reproduce the claimed shift.**  
   The sign-off's own estimate gives \(\sqrt{1.245}=1.11580\). The ratio \(0.33859375/0.2961=1.14351\). These differ appreciably.

2. **The static timing comparison mixes grids.**  
   The cited VGF \(t_5=1.55971\) is a \(96^3\) result, as established by [Round 5 lines 702–720](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round5_gpu_closure.py#L702). The new \(1.56899\) is \(160^3\). Round 6 performs a direct matched \(160^3\) kernel comparison only at \(4.5\omega_{\rm ref}\).

3. **No dynamical cancellation experiment exists.**  
   The Gaussian calculation demonstrates that replacing the origin coefficient removes the leading smooth-density contact error. No corresponding archived dynamical experiment establishes that the same replacement accounts for the entire threshold shift or cancels from the AC/static ratio.

The direct \(4.5\omega_{\rm ref}\) matched timing difference of \(0.01313\) is real. Its exclusive attribution remains unproven.

There is one further limitation. The 27 Keplerian disruption records still use the [old truncated VGF kernel](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round4_gpu_closure.py#L83). The corrected high-frequency runs cannot retrospectively validate the gravitational treatment of dispersed material in those earlier experiments.

---

# 4. Remaining blockers before journal submission

## Paper A-I — 87/100, Major Revision

Only three substantive revision packages remain.

1. **Repair the mathematical hypotheses.** Establish sufficient central brightness regularity for Theorems 3A–3B, specify the convergence representative for pointwise diagnostics, and protect all contributing branches in Theorem 1B(2).
2. **Correct the numerical benchmark.** Use independent high-order reference quadrature for the full seeded spline audit, disclose the \(u=12\) clipping, and minimize the actual dense-grid confusion objective with appropriately rounded results.
3. **Repair the independent verification evidence.** Reconcile the A4 endpoint integration failure and regenerate the claims of numerical agreement from the corrected results.

No further shell-threshold campaign, additional observational profiling or general Gaia exclusion analysis is warranted for this manuscript.

## B-Main — 85/100, Major Revision

Three substantive revision packages remain.

1. **Establish initial-state and threshold robustness.** Demonstrate sensitivity to further ground-state relaxation, preserve initialization convergence diagnostics, and distinguish finite-window numerical thresholds from continuum critical parameters.
2. **Correct the Poisson interpretation.** Remove the false uniform-accuracy guarantee, repair the A5 origin interpolation, eliminate mixed-grid comparisons, and either demonstrate the proposed dynamical contact-term cancellation with matched controls or withdraw that attribution.
3. **Restrict the physical conclusions to demonstrated evidence.** Preserve the local perturbative qualification, describe the tide-off result as continued concentration over the recorded interval, and qualify the legacy Keplerian disruption evidence unless its dispersed-mass gravitational accuracy is independently established.

No proof of finite-time singular blowup is required for a properly scoped focusing-onset paper.

---

# Final referee judgment

**Paper A-I remains the first submission priority.** Its main mathematical contribution survives, and its remaining defects admit relatively localized corrections.

**B-Main has now established a credible resolved high-frequency focusing experiment.** Its principal weakness has shifted toward equilibrium preparation, numerical error attribution and the interpretation of threshold comparisons.

The Round 6 work closes six of ten grouped mandates completely and four partially. I found no reason to reopen the original shell-threshold counterexample or the unconstrained-Hessian objection.

I do find sufficient evidence to reject the assertion that both manuscripts have already achieved unconditional submission readiness.