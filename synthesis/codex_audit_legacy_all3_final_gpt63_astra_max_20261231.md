# Final independent referee report — All three legacy manuscripts

## 1. Executive scoreboard

| Manuscript | Prior score | Final score | Δ | Publication decision | Target journal |
|---|---:|---:|---:|---|---|
| **Paper A-I — Microlensing Identifiability Theory** | 87 | **90 / 100** | +3 | **Major Revision** | MNRAS / PRD |
| **Track B-Main — Local Static Tidal Stability & 3D Focusing Onset** | 85 | **92 / 100** | +7 | **Minor Revision** | PRD |
| **Track B-Wild — Magnetized Overdense Plasma Transport & Hysteresis** | 69 | **80 / 100** | +11 | **Major Revision** | Physics of Plasmas / PRE |

**Final verdict — None of the three manuscripts earns unconditional acceptance as submitted. B-Main is the closest to publication.**

The revisions represent substantial scientific progress. Nevertheless, the unanimous internal `SURVIVED` verdicts overstate the evidence. I found a new mathematical counterexample in A-I, an invalid numerical precision claim in B-Main, and several surviving conservation and convergence defects in B-Wild.

Most importantly, my fresh B-Wild calculation at **192 points per wavelength reduces the advertised enhancement to \(215.90\times\)**.

### Audit conditions

- Strictly read-only. No workspace files modified.
- All fresh numerical calculations used the designated `.venv-astro` interpreter, the four requested thread limits of 2, CPU-only execution and memory-bounded implementations.
- Zero GPU use.
- Independent analytical derivations, independently implemented numerical checks, instrumented author-code replays and archival reconstruction were distinguished throughout.
- The scores give no credit for promised future corrections, forthcoming simulations or unpublished extensions.

I did not rerun every archived GPU trajectory. In particular, the complete B-Main bracket matrix and Keplerian comparisons were audited through their numerical records and implementation. I independently recomputed selected \(96^3\) and \(160^3\) equilibria, spatial errors and two full \(160^3\) focusing trajectories.

---

# 2. Paper A-I — 90/100

**Decision — Major Revision**

The central identifiability and regularity repairs are convincing. The numerical benchmark is substantially rehabilitated. However, the strengthened global shell proposition contains a new false implication.

[Manuscript closeout](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/round7_closeout/round7_ai_manuscript_closeout.md) · [Verification implementation](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/round7_closeout/round7_ai_verify.py)

## 2.1 One-to-one mandate closure

| ID | Final status | Independent finding |
|---|---|---|
| **A18** | **CLOSED for the principal limits** | The bounded-central-brightness and \(L^p(dr),p>1\) repairs defeat the original thin-annuli counterexample. The fixed-radius grazing formula survives. A secondary scaling qualification remains. |
| **A19** | **CLOSED** | The canonical derivative representative resolves the measure-zero modification counterexample. |
| **A20** | **CLOSED** | All-branch protection, positivity and the quantitative non-creation argument survive. The numerical support-ball extrema need relabelling. |
| **A10** | **PARTIALLY CLOSED** | Both 10,000-point empirical benchmarks reproduce. The claimed uniform 256-node implementation remains inaccurate. |
| **A11** | **CLOSED to reported precision** | All eight radii and both objectives reproduce. Tiny admissible improvements exist below published precision. |
| **A4** | **CLOSED** | Exact endpoint identity and singularity-split numerical reconciliation verified. |
| **A8** | **REOPENED — BLOCKER** | Global curvature factorization and no-fold threshold are correct. The newly generalized two-fold classification is false. |
| **A7** | **CLOSED** | The exact derivative infimum and origin-continuity qualification are correct. |

## 2.2 A18, A19 and A20 — Principal mathematical repairs

### A18 — The central regularity repair succeeds

The relevant uniform estimate is

\[
sK_A(s,u)\le C_\rho
\left(1+\log\frac{s+u}{|s-u|}\right).
\]

For \(p>1\), writing \(p'=p/(p-1)\), the right-hand side has \(L^{p'}([0,\delta])\) norm bounded by \(C\delta^{1/p'}\), uniformly for \(0<u\le\delta/2\). Hölder therefore supplies the missing uniform integrability. The angular cancellation in the first moment supplies the remaining domination.

I independently reconstructed the original annular profile and obtained

\[
D_I=10.208237483720425,\qquad
g_{\rm formal}=-0.213555445088065.
\]

Its resonant sequence still gives \(g(2^{-n})\to-1\), but the profile is excluded by every repaired \(L^p(dr)\) hypothesis with \(p>1\).

I found no counterexample to the principal limits of Theorems 3A–3B under the repaired hypotheses. All six reported grazing roots and their derivative signs survive.

**Minor qualification.** The small-\(\rho\) coefficient assertion at [line 170](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/round7_closeout/round7_ai_manuscript_closeout.md#L170) requires control of the family of brightness profiles. For example,

\[
I_\rho(r)=1-r/\rho+\rho\sqrt{1-r/\rho}
\]

has square-root limb behavior at every fixed radius. Its limb coefficient is \(\rho\), while \(D_I\sim\pi\rho\). The leading grazing coefficient consequently approaches a finite constant, approximately \(0.152552\), rather than growing as \(1/\rho\). The stated scaling holds for the intended fixed-shape limb-darkening family.

### A19 — Canonical representative succeeds

For the original isolated-point modification at \(x=2\), I recover

\[
\kappa_{\rm can}(2)=0,\quad
\bar\kappa(2)=\frac14,\quad
\mathcal N(3/2)=-\frac{32}{45}.
\]

The \(C^1\) branch assumptions make \(m(x)=x[x-u(x)]\) continuously differentiable there. The canonical representative is consequently well defined and unique among continuous representatives.

### A20 — All-branch protection succeeds

The Plummer construction reproduces the signed images

\[
1,\quad -0.7316624790,\quad -0.0683375210.
\]

The single-branch attack changes the second absolute magnification from \(2.501170986\) to \(2.504595747\).

For the repaired construction, my independent 601-point trajectory evaluation returned maximum magnification and centroid differences of approximately \(1.78\times10^{-15}\) and \(2.22\times10^{-16}\).

The proof of non-creation works through the positive separation outside the protected neighborhoods and the lower Lipschitz bound inside each neighborhood. Equation (8) should explicitly specify the global Hessian operator norm.

One numerical discrepancy survives. The reported ball minima \(0.10920\) and \(0.10694\) were calculated over an enclosing square in [lines 694–720](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/round7_closeout/round7_ai_verify.py#L694). Restricting the calculation to the ball gives roughly \(0.11872\) and \(0.16720\). The published values are conservative, so the construction remains valid.

## 2.3 A8 — New exact counterexample

**Severity — Blocker for Proposition 2A as written.**

The global polynomial identity is correct:

\[
P(q)=(o-q)^2(2q^2+4oq+3o^2)+2qi^3>0.
\]

I also recover

\[
\delta_{\rm crit}(1.5)
=0.22736487002693285095760721759966332050612779742676\ldots
\]

The defect occurs in the inference at [line 116](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/round7_closeout/round7_ai_manuscript_closeout.md#L116). A negative global minimum of \(u'\) does not guarantee two positive radial critical radii.

Choose

\[
\boxed{\xi=\frac23,\qquad\delta=\frac12.}
\]

This satisfies the proposition's stated domain, with

\[
i=\frac12,\qquad o=\frac56,\qquad
\delta_{\rm crit}(2/3)=1.7496515434370966\ldots
\]

Direct evaluation gives

| Quantity | Exact value |
|---|---:|
| \(\kappa(0)\) | \(54/49\) |
| \(u'(0^+)\) | \(-5/49\) |
| \(u'(i)\) | \(-99/49\) |
| \(u'(o)\) | \(61/25\) |

Since \(u'\) decreases throughout the cavity, it has **no zero inside the cavity**. Since \(u'\) increases throughout the wall, it has exactly one zero there.

My independent root is

\[
x_r=0.7343659900656547,\qquad
u(x_r)=-0.4439326521224016.
\]

There is exactly **one positive critical radius**.

The no-fold threshold, its uniqueness and the global inner-edge minimum all survive. The two-critical-radius conclusion needs the additional condition \(u'(0^+)>0\), together with the appropriate nondegeneracy conditions for interpreting the roots as folds.

This is a genuine counterexample to a published proposition in the submitted closeout. The 300-shell randomized test verifies the global minimum and polynomial identities without testing the disputed implication.

## 2.4 A10, A11 and A4 — Independent numerical attacks

### A10 — Successful numerical benchmark with inaccurate method disclosure

I replayed both seeded 10,000-point calculations and compared every sample through an independently implemented boundary-integration reference.

| Check | Independent result |
|---|---:|
| Seed | 20261231 |
| Samples clipped at \(u=12\) | **1,142 / 10,000** |
| Maximum unclipped \(u\) | 393.0610871 |
| Clipped maximum \(|\Delta A|\) | \(2.6860410\times10^{-6}\) |
| Clipped maximum \(|\Delta g|\) | \(6.7240043\times10^{-7}\) |
| Unclipped maximum \(|\Delta A|\) | \(2.6860410\times10^{-6}\) |
| Unclipped maximum \(|\Delta g|\) | \(6.7240043\times10^{-7}\) |
| Previously clipped subset, maximum \(|\Delta A|\) | \(6.182\times10^{-8}\) |
| Previously clipped subset, maximum \(|\Delta g|\) | \(4.016\times10^{-7}\) |

The numerical results pass.

However, [the quadrature implementation](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/round7_closeout/round7_ai_verify.py#L128) uses fixed 64-node rules on each split panel near the limb. **5,045 of the 10,000 samples** take this execution path. The `n_nodes=256` argument does not affect those samples.

Three of six reference self-audit probes therefore compare identical rules when switching from 256 to 512.

The appropriate description is a hybrid analytical-radial-primitive quadrature with ordinary GL256 and composite GL64 limb treatment. Its measured accuracy is independently supported.

### A11 — All eight radii attacked directly

I independently optimized both objectives on the full 48,001-positive-node grid, using a separate boundary-integral calculation, global scanning and local refinement.

| \(\rho_*\) | Anchored residual | Subinterval residual | Beaten at published precision? |
|---:|---:|---:|:---:|
| 0.25 | 0.50347590551 | 0.72658958980 | No |
| 0.50 | 0.56167264673 | 0.88433018388 | No |
| 0.80 | 0.61847959332 | 0.99165372733 | No |
| 1.00 | 0.64687383872 | 1.03502399408 | No |
| 1.50 | 0.67870716385 | 1.08086523795 | No |
| 2.00 | 0.63971904187 | 1.04033371280 | No |
| 3.00 | 0.20162612662 | 0.37389217577 | No |
| 4.00 | 0.01793157015 | 0.02798830090 | No |

Maximum disagreement across the sixteen results was below \(3.5\times10^{-13}\).

A literal improvement remains possible. At \(\rho_*=0.25\), the admissible value \(f_L=0.28100868364730713\) improves the archived anchored objective by approximately \(1.94\times10^{-13}\). The implementation stops its boundary search at \(f_{\min}+10^{-13}\).

This has no scientific significance at the stated precision. The boundary solutions should consistently be called numerical **infima**.

### A4 — Passed

The radial primitive derivation gives the exact endpoint identity \(g_{\rm FS}(\rho,\rho)=0\). This identity also appears in [Mao & Witt (1998), equations 14–15](https://arxiv.org/pdf/astro-ph/9804045#page=5).

My independent high-precision calculation at \(u=3+10^{-11}\) gives

\[
g=1.67450498742736745\times10^{-11}.
\]

The author value differs by \(7.41\times10^{-17}\). Both observables pass the requested \(10^{-14}\) tolerance.

### A7 — Passed

The corrected expression gives \(u'(x)>1\), with origin limit \(3/2\) and exact infimum \(1\).

**Publication recommendation for A-I.** Retain the identifiability results, regularity repairs, numerical confusion analysis and no-fold threshold. Correct Proposition 2A's classification and the quadrature disclosure before submission.

---

# 3. Track B-Main — 92/100

**Decision — Minor Revision**

This is the strongest manuscript in the package. Its principal numerical improvements survive independent reconstruction at the relevant resolutions.

[Closeout report](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round7_closeout/round7_bmain_closeout_report.md) · [GPU implementation](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round7_closeout/round7_bmain_gpu_closeout.py) · [Numerical archive](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round7_closeout/round7_bmain_results.json)

## 3.1 One-to-one mandate closure

| ID | Final status | Independent finding |
|---|---|---|
| **B13** | **PARTIALLY CLOSED** | Independent equilibria confirm the Madelung improvement and persistent cube-kernel virial discrepancy. The archived tighter-reconvergence claim fails its stated target. |
| **B14** | **CLOSED** | The false cube-wide accuracy claim is retracted. Three independent Ewald sums reproduce the Madelung constant. |
| **B15** | **CLOSED** | Independent radial boundary-value solution and full-grid Poisson calculation reproduce the origin and \(89.1\times\) improvement. |
| **B16** | **CLOSED for numerical accounting** | Both three-way decompositions reproduce from the matched brackets. Exclusive causal attribution has been withdrawn. |
| **B7** | **CLOSED for sampled onset** | All five ladder cases satisfy the six-cell criterion at the first recorded \(5\times\) state. Two fresh \(160^3\) trajectories reproduce the results. |
| **B8** | **CLOSED with minor typo** | Frequency keys and historical grid provenance corrected. One stale numerical value remains in a JSON note. |
| **B10** | **CLOSED within stated scope** | Legacy qualification, all 27 classifications and all three matched spot-check records verified. |

## 3.2 B13 — Independent ground-state reconstruction

I implemented an independent radial boundary-value solver and reflection-symmetric three-dimensional Sobolev-preconditioned relaxation, with separate full-grid FFT residual checks.

| Grid and kernel | Independent \(\rho(0)\) | Independent virial residual | Assessment |
|---|---:|---:|---|
| \(96^3\), HE(\(I_{\rm cube}\)) | 3.95414780 | \(-2.693296\times10^{-3}\) | Virial failure persists |
| \(96^3\), HE(\(\alpha_{\rm sc}\)) | 4.13517109 | \(+6.249207\times10^{-5}\) | Pass |
| \(96^3\), VGF | 4.13131567 | \(-3.92\times10^{-8}\) | Pass |
| \(160^3\), HE(\(\alpha_{\rm sc}\)) | 4.13181348 | \(+8.044953\times10^{-6}\) | Pass |

The \(96^3\) cube calculation reached a full-grid eigen-residual of approximately \(1.07\times10^{-11}\) while retaining the virial discrepancy. This independently establishes the discretization obstruction for that equilibrium and kernel.

There is an important qualification. The authors' own \(96^3\) cube solver ends at its 900-iteration cap with

\[
r_{\rm eig}=2.00501208\times10^{-10}>10^{-10}.
\]

That archived state fails two convergence criteria. Calling it a fully converged PBB state in the bracket table is inaccurate.

### Fresh \(160^3\) stretched-initialization test

I independently repeated the equilibrium solve with both the ordinary and \(1.02\)-stretched initial radial profiles.

| Starting profile | Final eigen-residual | Central density |
|---|---:|---:|
| Ordinary | \(3.86\times10^{-13}\) | 4.131813476476483 |
| Stretched | \(5.50\times10^{-13}\) | 4.131813476488885 |

The maximum absolute field difference was \(3.05\times10^{-12}\).

This is strong independent evidence that both initializations reach the same discrete equilibrium.

**Surviving defect.** The submitted [reconvergence implementation](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round7_closeout/round7_bmain_gpu_closeout.py#L1163) requests \(10^{-12}\). Its archived result stops after 1,200 iterations at \(7.8877\times10^{-10}\), compared with \(9.2756\times10^{-12}\) for the baseline.

The claimed \(0.000000\%\) sensitivity is calculated after rounding crossing times to five decimal places and widths to three decimal places. Equal archived values permit timing differences of approximately \(0.00064\%\) and \(0.00057\%\) for the two protocols.

The evidence establishes agreement at recorded precision. Exact zero sensitivity remains unverified.

## 3.3 B14 and B15 — Poisson kernel and origin

My grouped Ewald evaluations at \(\eta=1.6,2.0,2.4\) reproduce

\[
\boxed{\alpha_{\rm sc}=2.837297479480620}
\]

within approximately \(10^{-15}\).

The independent \(64^3\), \(\sigma=0.25\) Gaussian calculation reproduces the opposite-corner error of \(2.855\times10^{-13}\), alongside center errors of \(0.04011316\) and \(0.00524710\). This confirms the importance of the retraction.

My radial boundary-value solution at the spectral \(0.99M_c\) gives

\[
\rho(0)=4.132825260815957,\qquad
\Phi(0)=-6.98423862526736.
\]

The fresh \(160^3\) spatial calculation gives

| Kernel | Maximum absolute potential error |
|---|---:|
| HE(\(I_{\rm cube}\)) | \(7.29933959\times10^{-3}\) |
| HE(\(\alpha_{\rm sc}\)) | \(8.19527658\times10^{-5}\) |
| Truncated VGF | \(1.4699458\times10^{-3}\) |

The central improvement is **89.0676×**. B15 passes.

## 3.4 B16 — Matched three-way decomposition

I reconstructed all 48 archived bracket evaluations, including the 25 positive classifications, with the common base time step \(0.0022\) and window \(18.0\).

| Configuration | Static midpoint | AC6 midpoint | AC/static |
|---|---:|---:|---:|
| HE(\(\alpha_{\rm sc}\)) | 0.2955 | 0.3265 | 1.104907 |
| VGF | 0.2965 | 0.3275 | 1.104553 |
| HE(\(I_{\rm cube}\)), relaxed | 0.3305 | 0.3655 | 1.105900 |
| HE(\(I_{\rm cube}\)), legacy | 0.3385 | 0.3755 | 1.109306 |

The exact midpoint arithmetic reproduces the reported shares.

| Component | Static | AC6 |
|---|---:|---:|
| Madelung contact change | **83.33%** | **81.25%** |
| Initial-state relaxation | **19.05%** | **20.83%** |
| Remaining difference | **−2.38%** | **−2.08%** |

The \(-0.001\) Madelung–VGF residual is compatible with a difference in \([-0.002,0]\) given the brackets. Its precise sign and percentage deserve no additional causal interpretation.

A further limitation is that the classification uses a \(15\times\) stopping condition, while the saved width diagnostics are at \(5\times\), already only \(4.058\)–\(4.327\) cells in these \(96^3\) runs.

The decomposition is publishable as matched finite-window numerical evidence. It cannot establish a continuum critical threshold or uniquely identify the physical causes of every percentage.

## 3.5 B7 — Independent full \(160^3\) dynamical replay

My CPU split-step calculations returned

| Protocol | Independent \(t_5\) | Submitted \(t_5\) | Independent minimum sampled FWHM |
|---|---:|---:|---:|
| Static | **1.5595154551** | 1.55952 | **7.049014 cells** |
| AC \(4.5\omega_{\rm ref}\) | **1.7406756** | 1.74068 | **6.28824 cells** |

Both reproduce the submitted results.

All five archived ladder runs and fourteen controls meet the six-cell condition at sampled onset. All five ladder runs subsequently fall below six cells at \(10\times\).

The tide-off continuation from \(5.043\rho_0\) to \(25.37\rho_0\) over \(0.156\) time units supports the revised continued-concentration wording. Its terminal width is only \(3.606\) cells.

## 3.6 B8 and B10 — Provenance and legacy outcomes

The `nu4p5_*` corrections are genuine. The original tight VGF bracket belongs to \(64^3\), while the earlier \(96^3\) result was the wider interval.

A stale `[0.2937, 0.2984]` remains in the [JSON correction note](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round7_closeout/round7_bmain_results.json#L1915). The verified lower endpoint is \(0.2938\).

The Keplerian recount confirms:

- 27 archived trajectories.
- Zero collapse classifications.
- 22 disrupted classifications.
- Five bound-labelled classifications, including the positive-energy, heavily depleted edge case.
- Three matched HE/VGF spot-checks with preserved labels, maximum box-mass difference \(0.0005\) and maximum energy difference \(0.00101\).

The remaining 24 trajectories retain their legacy qualification.

**Publication recommendation for B-Main.** Proceed to PRD after correcting the convergence labels and numerical precision claims. Preserve the local constrained-Hessian scope, sampled focusing-onset criterion and finite-window interpretation. The central result survives without requiring a singular-collapse claim.

---

# 4. Track B-Wild — 80/100

**Decision — Major Revision**

This manuscript has made the largest improvement. The original catastrophic temporal-instability diagnosis is credible, the phase-referenced analysis is useful, and the restricted history-dependence result is reproducible.

The principal surviving defects concern the general conservation proof and the quantitative magnetic-enhancement interpretation.

[Closeout report](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_report.md) · [Solver implementation](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_upgrade.py) · [Results archive](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_results.json)

## 4.1 One-to-one mandate closure

| ID | Final status | Independent finding |
|---|---|---|
| **W7** | **CLOSED within finite-window scope** | The detuned-wave test, eight frozen runs, signed spectra, lock-in calculation and disclosed ranges reproduce. |
| **W8** | **PARTIALLY CLOSED — Major** | All 27 terminal balances reproduce. The original Euler amplification is repaired. The general stability proof and complete coupled momentum law remain defective. |
| **W9** | **CLOSED for finite-duration separation** | Both \(96\)-ppw unmagnetized author calculations are present and reproducible. Two prose claims overstate agreement. |
| **W10** | **PARTIALLY CLOSED — Major** | Exact-factor withdrawal is appropriate. The replacement lower bound fails literally and deteriorates substantially under additional refinement. |
| **W11** | **PARTIALLY CLOSED** | The vacuum-buffered slab passes. The tapered configuration retains plasma inside the switched sponge. |
| **W12** | **CLOSED** | Kaplan priority, archived ratios, nine RICS identities and conditional physical scope survive verification. |

## 4.2 W8 — Direct temporal-instability attack

I freshly reran all 27 Boris-first unforced configurations. Their archived conservation fields reproduced exactly.

First, I recovered the historical failure using the legacy ordering.

| \(w_c=0,\ E_0=0.8,\ 48\) ppw | Signed energy residual |
|---|---:|
| Euler, CFL 0.25 | **+496.3492%** |
| Euler, CFL 0.125 | **−6.3812%** |

The repaired ordering gives the following results at 48 ppw.

| Regime | CFL 0.25 | CFL 0.125 | CFL 0.0625 |
|---|---:|---:|---:|
| \(w_c=0,\ E_0=0.8\) | −9.1821% | −9.1712% | −9.1756% |
| \(w_c=0,\ E_0=3.0\) | −45.6253% | −49.2187% | −48.3039% |
| \(w_c=1000,\ E_0=3.0\) | −0.07026% | −0.01801% | −0.00495% |

The strong-field matched-CFL spatial-temporal energy orders are approximately \(1.977\) and \(1.972\). The finest tested cell gives

\[
|\delta E|=8.3022\times10^{-6},\qquad
|\delta P_x|=4.2722\times10^{-4}.
\]

The observed strong-field convergence is credible.

### W8-A — Positive transient counterexample

I shortened the same strong-field experiment to 13 cycles while keeping

\[
\alpha=8,\quad w_c=1000,\quad E_0=3,\quad
{\rm ppw}=48,\quad {\rm CFL}=0.25.
\]

The direct author-solver result was

\[
\boxed{\delta E=+0.74012762\%.}
\]

The 40-cycle result remains negative. This establishes positive transient energy error and defeats any general monotone-energy interpretation. I did not observe a recurrence of the original catastrophic secular blowup.

### W8-B — The claimed stability proof is incomplete

The leapfrog characteristic equation

\[
(z-1)^2+(\omega_p\Delta t)^2z=0
\]

correctly establishes linear oscillator stability when \(\omega_p\Delta t<2\).

The subsequent Jensen argument in [report lines 39–41](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_report.md#L39) is incorrect as written. The local Rusanov mixing coefficients sum to

\[
1+\frac{\lambda}{2}(v_{j-1}-v_{j+1}),
\]

which need not equal unity. For neighboring velocities \(+0.5,-0.5\) and \(\lambda=0.25\), the sum is \(1.125\).

An isolated advection-step dissipation inequality can be recovered using nonnegative conservative mixing and the positive homogeneity of the kinetic-energy functional. That argument does not provide a general stability theorem for the coupled field, Boris, advection and damping algorithm.

### W8-C — Boundary fluxes and energy attribution

I separately reconstructed the advected face fluxes during the evolution. They agree with the implemented unforced diagnostics to approximately \(6\times10^{-14}\).

For the active \(96\)-ppw, CFL \(0.125\), \(w_c=0,E_0=3\) subvolume:

| Quantity | Result |
|---|---:|
| Integrated fluid energy flux | −1.334 |
| Integrated longitudinal momentum flux | −16.21 |
| Momentum residual without fluid flux | +0.05752 |
| Momentum residual with fluid flux | −0.0005035 |
| Improvement | **114.24×** |

This correction is genuine. The corresponding weak-amplitude improvement is approximately \(44.03\times\).

However, the energy residual magnitude increases from \(0.08198\) to \(0.08953\) in the strong-amplitude unmagnetized subvolume when the missing term is included. Correct accounting does not guarantee smaller residuals.

I also instrumented the kinetic-energy change across the Rusanov advection step, including its face fluxes.

| Experiment, 48 ppw, CFL 0.25 | Total energy residual | Directly measured advection contribution |
|---|---:|---:|
| Unforced, \(w_c=0,E_0=0.8\) | −9.182% | −6.315% |
| Unforced, \(w_c=0,E_0=3\) | −45.625% | −32.693% |
| Unified KG, \(w_c=0\) | **−71.671%** | **−48.344%** |

The last case leaves **23.327 percentage points** outside the measured advection contribution. The attribution of the entire deficit to Rusanov shock dissipation is unsupported.

### W8-D — Missing coupled momentum source

The PDE momentum equation at [report line 32](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_report.md#L32) has a further problem.

The implemented KG coupling contains

\[
\partial_\tau E_z\supset-\kappa\pi,
\qquad g_x=E_yB_z-E_zB_y.
\]

Consequently,

\[
\partial_\tau g_x\supset+\kappa\pi B_y.
\]

The stated EM-plus-fluid momentum equation omits this term. The alternative is a properly derived combined KG momentum balance, including the appropriate external-profile contribution.

The implementation reports complete momentum residuals only for unforced mobile runs. The driven hysteresis records have `conservation = null`.

**W8 conclusion.** The old temporal failure is genuinely improved. The general coupled-system conservation and symplectic-stability claims still require substantive revision.

## 4.3 W10 — New high-resolution counterexample

This is the most consequential new numerical finding in the audit.

I reconstructed all ten archived efficiency ratios from the underlying integrated fluxes and normalizations. The smallest archived ratio is

\[
\boxed{384.89812899553\ldots}
\]

Consequently, both strict claims `>=385x` and `>=384.90x` are mathematically false even within the submitted table. The discrepancy at that level is only rounding.

The refinement attack is much more important.

I extended the same `sc_kg_mobile` calculation, retaining \(\alpha_{\rm bar}=16\), \(\rho_D=1.5\), \(\gamma_d=0\), 140 cycles and the \(44\lambda\) vacuum probe.

| ppw | CFL | \(\eta_O(0)\) | \(\eta_O(1000)\) | Enhancement | Weak-field energy residual |
|---:|---:|---:|---:|---:|---:|
| 96 | 0.250 | 0.04535% | 17.4562% | 384.898× | −64.04% |
| **128** | 0.250 | 0.06063% | 18.1118% | **298.709×** | −65.09% |
| **128** | 0.125 | 0.06571% | 20.8677% | **317.594×** | −62.71% |
| **144** | 0.250 | 0.07804% | 18.3873% | **235.618×** | −64.92% |
| **192** | 0.250 | 0.10856% | 23.4386% | **215.898×** | −63.40% |

The last four rows are fresh additional calculations beyond the submitted ten configurations.

From 96 to 192 ppw at fixed CFL, the ratio decreases by approximately **43.9%**. The strong-field numerator at 192 ppw also exceeds the published \(21.677\%\) upper endpoint of the original sample.

At 192 ppw the strong-field energy residual is only \(-1.443\%\), while the weak-field deficit remains \(-63.401\%\).

The evidence therefore supports a substantial qualitative magnetic enhancement in the tested cold-fluid model. It does not establish a grid-independent numerical floor, a converged enhancement factor, or a narrow converged interval for the numerator.

The internal L6 reviewer explicitly permits the nominal \(384.90\times\) test using `min_ratio_exact >= 384.89` and rounded comparison in [lines 881–886](D:/AIForMath/projects/astro-new-physics/synthesis/legacy_round7_reviewer/legacy_round7_final_audit.py#L881). The actual L3 gate requires only \(>200\times\). These differences matter when interpreting `7/7 CLOSED`.

## 4.4 W9 — Hysteresis

The newly included \(96\)-ppw unmagnetized author calculations reproduce.

| Scheme and field | Final pre-ignited flux | Final screened flux | Contrast |
|---|---:|---:|---:|
| Boris-first, \(w_c=1000\) | 132.245799 | \(2.51469\times10^{-10}\) | \(5.25893\times10^{11}\) |
| Boris-first, \(w_c=0\) | 0.230704 | \(2.39711\times10^{-9}\) | \(9.62426\times10^7\) |
| Legacy Euler, \(w_c=0\) | 0.014132 | \(9.863\times10^{-4}\) | 14.3273 |

The upper-branch flux reduction is \(99.82555\%\).

Two corrections remain.

1. The independent historical Euler verifier gave \(23.2738\), compared with the current author result of \(14.3273\). The qualitative suppression agrees. Exact reproduction fails.
2. The reported strong-field range \(102.77\)–\(132.25\) describes final windows. The first \(96\)-ppw window reaches \(237.9235\). The statement that flux remains inside the narrower interval throughout all 200 cycles is false.

The demonstrated result is finite-duration history-dependent separation under continued driving. The screened denominator dominates the enormous contrast.

## 4.5 W7 — Phase-referenced transport

The revised lock-in diagnostic defeats the original \(1.03m_a\) counterexample.

| Synthetic signal | Narrow-band fraction | \(\gamma^2_{\rm drive}\) |
|---|---:|---:|
| \(1.00m_a\) | 100% | 1.000000 |
| \(1.03m_a\) | 99.99878% | \(6.155497\times10^{-7}\) |

The finite-window interpretation remains essential. My closer-detuning probe at \(1.001m_a\) retains approximately \(0.98463\) squared coherence.

Independent analysis of all eight frozen calculations confirms:

- Maximum vacuum \(\gamma^2\) of approximately **0.01019**.
- Maximum phase-locked flux fraction of **1.0618%**.
- Absolute energy residuals of \(3.737\times10^{-4}\) to \(5.257\times10^{-3}\).
- Exit narrow-band fractions of **2.671%–25.494%**.
- Vacuum sub-cutoff fractions of **73.909%–83.247%**.

The withdrawal of the coherent-carrier terminology is justified.

## 4.6 W11 — Wall tests

I replayed the twelve vacuum-buffered slab configurations, nine tapered configurations and the linear boundary calibration.

The vacuum-buffered experiment passes.

| Diagnostic | Independent result |
|---|---:|
| Drive/sponge overlap | 0.00% |
| Plasma/sponge overlap | 0.00% |
| Mur reflection coefficient | \(2.85\times10^{-7}\) |
| Maximum sponge/Mur flux difference | 4.494% |
| Reflecting-wall flux increase | +18.78% to +51.06% |
| Narrow-band change | −6.92 to +1.48 pp |

The historical \(+62.314\) percentage-point jump is correctly qualified as confounded by \(99.67\%\) drive overlap.

**Surviving defect.** The tapered \(\alpha=125\) implementation at [lines 1277–1295](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_upgrade.py#L1277) sets the drive to zero inside the switched sponge while retaining \(\alpha=125\) throughout that region.

Approximately **68.04%–68.06% of the integrated squared plasma profile** lies inside the switched interval. The dossier's joint zero-plasma-overlap assertion is false for this geometry.

The vacuum-buffered experiment independently supports the restricted reflection conclusion.

## 4.7 W12 — Prior art and regime reconciliation

Passed.

[A. E. Kaplan's 2010 paper, arXiv:1003.2837](https://arxiv.org/abs/1003.2837), establishes the relevant prior nonlinear overdense-plasma transmission and multihysteresis result.

I recover the archived unrounded ratios:

| Archive | 48 ppw | 96 ppw |
|---|---:|---:|
| Author | 12,228.48487 | 3,030.03366 |
| Independent verifier | 12,286.44404 | 3,101.23113 |

All nine RICS timing identities reproduce, including the flagship \(1.21024613\)-cycle value.

**Publication recommendation for B-Wild.** Retain the measured strong-field transport, corrected spectral treatment, clean vacuum-wall experiment and finite-duration history dependence. Withdraw the numerical enhancement floor and unsupported dissipation attribution. Correct the coupled momentum law and narrow the stability theorem before submission.

---

# 5. Dossier integrity and zero-hype audit

[Dossier](D:/AIForMath/projects/astro-new-physics/synthesis/LEGACY_ALL3_CODEX_SUBMISSION_DOSSIER.md) · [Manifest](D:/AIForMath/projects/astro-new-physics/synthesis/LEGACY_ALL3_CODEX_SUBMISSION_MANIFEST.json) · [Builder](D:/AIForMath/projects/astro-new-physics/synthesis/build_legacy_all3_dossier.py)

## 5.1 Cryptographic and structural verification

| Check | Result |
|---|---|
| Dossier full SHA-256 | **PASS** |
| Manifest full SHA-256 | **PASS** |
| Builder full SHA-256 against manifest | **PASS** |
| Manifest's 18 artifact receipts | **18/18 PASS** |
| L6's 20-file receipt ledger | **20/20 PASS** |
| User-designated 20 files against supplied hashes/prefixes | **20/20 match** |
| Full independent/reference comparisons for user-designated files | **19/20 available** |
| Strict UTF-8 JSON parsing, finite numbers, duplicate-key rejection | **8/8 PASS**, including pre-arm archive |
| Reconstructed author reports, dossier and manifest | **5/5 byte-identical** |
| L5 Markdown-cell comparison | **1,181 checked, zero flagged drift** |
| Seven designated historical B-Wild preservation receipts | **7/7 PASS** |
| Literal banned-phrase scan | **Zero hits** |
| Universal semantic zero-drift guarantee | **FAIL** |
| Substantive zero-hype guarantee | **FAIL** |

### Important receipt-set discrepancy

L6's 20-file ledger covers the dossier, manifest and 18 artifacts. Three of those artifacts are the L4 **pre-arm** files. They replace L6's own three files relative to the user's requested list.

The L6 Markdown report contains full expected receipts for its Python and JSON files. I verified both. The report's own full expected digest was unavailable in the supplied references.

My computed L6 digests are:

```text
PY    e637e39c13536844a9e86e01718f6f08a953723dd0a14beac27e4727d0b6fa88
JSON  e44d9a34f2ab59f30a9a5faa71a36980eff733b6680607eb431301d80f715dec
MD    2f596ed8ff31e5d18fc3975320a22afa58ab810080d8197094c5f6b81ca13b21
```

The Markdown hash matches the supplied eight-character prefix. I cannot certify a full 64-character expected-value comparison for that particular file.

No hash mismatch was found.

## 5.2 The zero-drift guarantee fails an independent negative control

The dossier states that every number and verdict is rendered directly from the archived JSON.

I inspected and tested the builder in memory. Several substantive scientific assertions are literal strings, particularly [lines 244–250](D:/AIForMath/projects/astro-new-physics/synthesis/build_legacy_all3_dossier.py#L244).

I simultaneously altered the parsed in-memory inputs to represent:

- A 99% B-Main reconvergence shift.
- A positive 0.88 W8 maximum signed energy residual.
- Removal of the W9 runs.

The rendered dossier remained unchanged.

No disk files or receipts were altered during this test. It demonstrates that the renderer can preserve stale scientific statements when the corresponding parsed inputs change.

The cryptographic receipts remain valid. The universal claim of data-driven semantic synchronization fails.

## 5.3 Internal reviewer independence

The internal reviewers provide useful independent calculations, especially the alternative equilibrium checks and the corrected endpoint quadrature.

Their overall acceptance mechanism deserves less evidentiary weight.

The [L6 scoring implementation](D:/AIForMath/projects/astro-new-physics/synthesis/legacy_round7_reviewer/legacy_round7_final_audit.py#L998) explicitly assigns predetermined increments of \(+5,+5,+15\) when Boolean conditions pass.

Those increments are not an independent journal-level assessment. The present scores were determined from the surviving scientific evidence and defects.

---

# 6. Consolidated surviving defects

| Severity | Manuscript | Defect |
|---|---|---|
| **Blocker** | A-I | Proposition 2A falsely guarantees two positive critical radii throughout its entire subcritical parameter domain. |
| **Major** | B-Wild | General coupled momentum conservation equation misses the KG exchange contribution. |
| **Major** | B-Wild | Local convex-combination proof is invalid and full-system stability is overstated. |
| **Major** | B-Wild | Additional grid refinement reduces enhancement to \(215.90\times\), invalidating the replacement quantitative floor. |
| **Major** | B-Wild | Instrumented advection accounts for only part of the large weak-field energy deficit. |
| **Major** | Unified dossier | Universal data-driven zero-drift guarantee fails the independent negative control. |
| **Minor** | A-I | Hybrid GL256/composite-GL64 quadrature incorrectly described as uniformly GL256. |
| **Minor** | A-I | Boundary infima, support-ball extrema and small-radius brightness-family scaling need qualification. |
| **Minor** | B-Main | Archived stretched equilibrium misses its convergence target. Rounded equality is presented as exact zero sensitivity. |
| **Minor** | B-Main | Some \(96^3\) convergence labels, threshold precision and one provenance note require correction. |
| **Minor** | B-Wild | Hysteresis window range and historical Euler reproduction are overstated. |
| **Minor** | B-Wild / dossier | Zero plasma overlap is incorrectly extended to the tapered geometry. |
| **Minor** | Unified dossier | Requested receipt set and internal 20-file ledger differ. |

---

# 7. Final publication readiness

| Priority | Manuscript | Readiness | Recommendation |
|---|---|---|---|
| **1** | **B-Main — 92** | Near submission | Complete the limited reporting corrections and submit the scoped PRD manuscript. |
| **2** | **A-I — 90** | Strong contribution with a false proposition | Repair the global critical-radius classification and numerical-method disclosure before MNRAS/PRD submission. |
| **3** | **B-Wild — 80** | Promising restricted plasma study | Revise the conservation analysis and quantitative transport interpretation before Physics of Plasmas/PRE submission. |

**My independent final judgment is that all three projects retain publishable scientific contributions. The submitted package does not establish that all outstanding mandates have been closed.**

B-Main has crossed the threshold into Minor Revision. A-I remains mathematically vulnerable because of a specific, exactly reproducible counterexample. B-Wild has established meaningful numerical improvements, but its weak-field quantitative interpretation remains substantially less reliable than the internal closeout claims.