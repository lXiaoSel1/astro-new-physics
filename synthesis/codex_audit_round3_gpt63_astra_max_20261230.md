# Round 3 Independent Referee Report

**Program:** Astro-New-Physics  
**Audit date:** 30 December 2026  
**Evidence cutoff:** Round 5 submission artifacts  
**Standard:** Zero Future-Credit, independent adversarial verification

## 1. Executive scoreboard and publication decisions

I reject the submission dossier’s assessment that the principal Round 2 objections have been comprehensively closed.

Round 5 contains substantial scientific progress. It also contains new mathematical counterexamples, demonstrably suboptimal observational profiles, a statistically invalid coverage interpretation, and numerical claims that exceed the resolution and conservation evidence.

### 1.1 Independent scores

| Rank | Manuscript | Round 1 | Round 2 | Internal Round 5 | **Independent Round 3** | Journal decision |
|---:|---|---:|---:|---:|---:|---|
| **1** | A-I — Microlensing identifiability theory | 68* | 70* | 87 | **83/100** | **Major Revision** — MNRAS / PRD |
| **2** | B-Main — Tidal stability and AC focusing | 59 | 76 | 87 | **81/100** | **Major Revision** — PRD |
| **3** | B-Wild — Nonlinear plasma transmission | 39 | 62 | 78 | **69/100** | **Major Revision** — PoP / PRE |
| **4** | A-II — Gaia DR4 photometric inference | 68* | 70* | 78 | **60/100** | **Reject & Resubmit** — MNRAS / ApJ |

\* Track A received a combined score in Rounds 1 and 2. The dossier’s retrospective estimates of approximately 75 for A-I and 60 for A-II were never separately awarded Round 2 scores. Against those provisional estimates, A-I improves about eight points and A-II remains roughly stationary.

B-Main improves **five points** over Round 2. B-Wild improves **seven points**.

### 1.2 Principal findings

| Manuscript | Strongest surviving result | Most consequential failure |
|---|---|---|
| A-I | Explicit global three-image completion and exact single-image diagnostics | False numerical no-fold threshold and overstated grazing and confusion results |
| B-Main | Reproducible static tidal-response coefficient and resolved AC focusing onset | Incorrect radial-kernel argument and unresolved high-frequency convergence ladder |
| B-Wild | Strong-field finite-duration history dependence and substantial magnetic enhancement | Uncontrolled weak-field energy loss and severe time-step dependence of enhancement ratios |
| A-II | Real photometric degeneracies and reproducible saved solutions | Independent counterexamples invalidate claimed global profiles and numerical exclusion endpoints |

**None of the four manuscripts currently earns acceptance or minor revision. None supports a PRL submission.**

The strongest immediate manuscript has changed from B-Main to A-I because the latter’s most important surviving results can be established with substantially fewer computational assumptions.

### 1.3 What I independently verified

I read the [submission dossier](D:/AIForMath/projects/astro-new-physics/synthesis/ROUND3_SUBMISSION_DOSSIER_20261230.md), reconstructed the mandates from the [Round 2 audit](D:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_round2_gpt63_astra_max_20261230.md), and examined the specified reports, scripts, underlying JSONs, verifier outputs and Seat-6 assessments.

My independent work included:

- Three radial GPP resolutions and independent chemical-potential differentiation.
- Mathieu monodromy integration and small-\(q\) coefficient extraction.
- Recounting the underlying 27 Keplerian runs and rerunning the astrophysical screen.
- Polynomial analysis of the global lens completion and high-precision fold searches.
- Reproduction of the 5,000-point spline audit and additional adversarial quadratures.
- Direct replay of **all 3,386 Gaia profile solutions** against the observational data.
- **2,280 cross-regime solution transfers**, additional nonlinear optimization, and independent QCQP counterexamples.
- Recalculation of the statistics from all **1,400 archived calibration draws**.
- Live plasma reruns, including matched-grid spectral calculations and independent time-step experiments in both unforced and unified mobile-density systems.
- Recalculation of the signed conservation balances, hysteresis contrasts, unblocking ratios and factorial effects.

All calculations were read-only, using in-memory execution with CPU thread limits. The relevant A-I and A-II artifact hashes match the submitted versions.

**Verification limitation:** I did not rerun the full GPU simulation campaign or independently regenerate all 1,400 Monte Carlo optimizations. GPU evidence below is based on archived numerical records, method inspection and independent mathematical checks. I distinguish those from calculations I executed afresh.

---

# 2. One-to-one verification of Round 2 mandates

## 2.1 Track B-Main

### Priority 1 mandates

| ID | Round 2 requirement | Verdict | Independent finding |
|---|---|---|---|
| P1-1 | Local perturbative static result with functional assumptions and convergence | **PARTIALLY CLOSED** | Coefficient reproduced at three resolutions. The stated radial-kernel proof is false. |
| P1-2 | Correct 27-run Keplerian classification | **CLOSED** | Independently obtained 0 collapse, 22 disrupted and 5 bound-labelled runs. |
| P1-3 | Principal AC onset satisfying six-cell resolution criterion | **CLOSED** | Both independent \(160^3\) records satisfy the criterion at \(5\times\) for the two designated protocols. |
| P1-4 | Matched-resolution box, taper and phase controls | **CLOSED** | Requested controls exist and support the sampled focusing classifications. Generalized invariance claims require qualification. |
| P1-5 | Controlled frequency scaling and effective-potential comparison | **PARTIALLY CLOSED** | Direct comparison and analytic Floquet calculation survive. All four standard-ramp convergence runs fail the six-cell criterion. |
| P1-6 | Gaussian branch-selection correction and restricted shear interpretation | **CLOSED** | Independently recovered all three folds and verified the unrounded shear endpoint. |
| P1-7 | Remove or rebuild astrophysical population map | **CLOSED** | Rebuilt conditional screen reproduced, including separate ALP and QCD populations and corrected spherical normalization. |

**Priority 1 accounting — 5 CLOSED, 2 PARTIALLY CLOSED.**

### Counterexamples and qualifications B1–B5

| ID | Original objection | Verdict | Evidence |
|---|---|---|---|
| B1 | Spatial taper destroys global vacuum character | **CLOSED** | Matched-\(\Delta x\) box/taper tests preserve the designated onset times. The field remains nonharmonic in the taper region. |
| B2 | Finite ramp has residual temporal mean | **CLOSED** | Independent quadrature gives zero-integral ramp residuals at approximately \(10^{-16}\). Phase and envelope sensitivity are now experimentally exposed. |
| B3 | Gaussian volume-zero interpretation selects the wrong branch | **CLOSED** | Recomputed folds at \(1.438104735,\ 1.444985910,\ 1.456234596\), with numerical residuals below \(6\times10^{-15}\). |
| B4 | Astrophysical grid miscounted and misidentified | **CLOSED** | Reran the \(65^2=4,225\) ALP and 200-point QCD screen. Full generated output agrees with archived Module 3. |
| B5 | The \(100\,\mu\mathrm{eV}\) QCD amplitude counterexample | **CLOSED** | Independently obtained amplitude 0.549996, frequency ratio 1.12552 and coherence requirement 11.4049 orbital-frequency units, exceeding the assumed lifetime of 3. |

The previous B1–B5 objections have genuinely been addressed within their original scope. New objections arise from the broader Round 5 claims.

---

## 2.2 Track A — Paper A-I

### Priority 2 theory mandates

| ID | Round 2 requirement | Verdict | Independent finding |
|---|---|---|---|
| T1 | Area Closure becomes necessary consistency | **CLOSED** | Algebraically correct under the specified transparent, single-image positive-parity assumptions. |
| T2 | Three-image counterexample and independent branch identification | **CLOSED** | Explicit completion passes polynomial and numerical checks. Corollary 1C supplies valid sufficient conditions. |
| T3 | Repair grazing-occultation theorem | **PARTIALLY CLOSED** | Strict-transparency and standard linear limb-darkening formulae survive. Additional universal statements fail. |
| T4 | Explicit generic-fold requirements | **CLOSED** | \(C^2\), nonzero second derivative, isolation and signed-image qualifications are present. |
| T5 | Restrict confusion floor and spline-accuracy claims to demonstrated domains | **PARTIALLY CLOSED** | The domain restrictions improve the result, but I found counterexamples inside the stated numerical domain. |

### Counterexamples A1–A3

| ID | Original objection | Verdict | Evidence |
|---|---|---|---|
| A1 | Three-image lens passes Area Closure | **CLOSED** | Reproduced the mimic and verified both interpolating mass gaps independently. |
| A2 | Nonradial trajectory fails to certify axisymmetry | **CLOSED** | Cubic perturbation preserves the gradient and Hessian along the trajectory. Numerical check returned zero on-track perturbation and 0.0250 off-track. |
| A3 | Grazing occultation reverses the proposed sign | **CLOSED** | Reproduced the uniform-source reversal and all six tabulated limb-darkened roots. The original counterexample is absorbed by the repaired formula. |

**Theory accounting — 3 CLOSED, 2 PARTIALLY CLOSED.**

The new errors concern extensions beyond the original A1–A3 counterexamples.

---

## 2.3 Track A — Paper A-II

### Priority 2 observational mandates

| ID | Round 2 requirement | Verdict | Independent finding |
|---|---|---|---|
| O1 | Seed newly identified parallax and blending alternatives | **PARTIALLY CLOSED** | The ten documented regression cases are recovered within their implementation tolerance. Additional accessible solutions were missed. |
| O2 | Bidirectional continuation and preservation of distinct minima | **PARTIALLY CLOSED** | Bidirectional continuation exists. Only selected candidates survive exact evaluation, and the distinct competing minima are not fully archived. |
| O3 | Correct constrained harmonic-amplitude solver | **PARTIALLY CLOSED** | The original 25% injection now returns 15%. A new scale-dependent cap bypass and a separate flux-boundary optimization failure remain. |
| O4 | Save complete solution vectors | **CLOSED** | All 3,386 saved solutions replay successfully. |
| O5 | Demonstrate candidate-family and radius-specific coverage | **OPEN** | The repaired injections are useful, but the actual confidence construction still uses inconsistent numerical statistics and lacks demonstrated coverage. |
| O6 | Confront blending, variability and alternative trajectories | **PARTIALLY CLOSED** | Blend and ELL studies are materially improved. Alternative physical trajectory fits remain absent. |
| O7 | Incorporate real epoch astrometry before joint observational claims | **OPEN** | Zero real along-scan epoch measurements fitted. The authors correctly disclose this. |

### Counterexamples A4–A5

| ID | Original objection | Verdict | Evidence |
|---|---|---|---|
| A4 | Harmonic-amplitude cap can be bypassed | **PARTIALLY CLOSED** | Original example repaired. A rescaled synthetic example returns \(0.1504>0.15\) in both blending modes. |
| A5 | Alternative solutions invalidate global profile exclusions | **OPEN** | 152 cross-regime improvements exceeding 0.01 in \(\chi^2\), including 19 nominal contour reversals and a directly optimized solution outside a reported exclusion endpoint. |

**Observational accounting — 1 CLOSED, 4 PARTIALLY CLOSED, 2 OPEN.**

This materially contradicts the dossier’s assessment of six out of seven observational items passing.

---

## 2.4 Track B-Wild

### Priority 3 mandates

| ID | Round 2 requirement | Verdict | Independent finding |
|---|---|---|---|
| P3-1 | Matched-grid compact-support spectral convergence | **PARTIALLY CLOSED** | Four grids exist. The dominant sub-cutoff fraction survives, while important spectral fractions remain strongly variable. |
| P3-2 | Signed frequency-resolved Poynting flux at multiple probes | **CLOSED** | Independently checked the sign, FFT weighting, Parseval identity and live spectra. |
| P3-3 | Separate coherent fundamental transmission from broad-band transmission | **PARTIALLY CLOSED** | Spectral bands are separated. Carrier coherence remains unmeasured. |
| P3-4 | Repair vacuum mask and audit momentum and energy | **PARTIALLY CLOSED** | Original mask repaired. Strong-field convergence is credible. Weak-field signed balances remain unacceptable for quantitative inference. |
| P3-5 | Repeat hysteresis with mobile density and strong guiding field | **CLOSED** | Independently reconstructed the 200-cycle branch contrasts from the saved flux windows. |
| P3-6 | Separate boundary, source taper and density translation | **PARTIALLY CLOSED** | Factorial combinations exist. The purported wall effect remains confounded by source overlap with the absorbing region. |
| P3-7 | Conditional laboratory and magnetospheric estimates | **CLOSED** | All nine RICS timing identities pass. Application claims have been appropriately restricted. |

### Counterexamples W1–W6

| ID | Original objection | Verdict | Evidence |
|---|---|---|---|
| W1 | Spectral fractions change substantially under refinement | **PARTIALLY CLOSED** | Broad-band fractions still span 20.83–36.48% at \(\alpha_{\rm bar}=36\). |
| W2 | Broad fundamental power does not establish coherent transmission | **PARTIALLY CLOSED** | A deliberately detuned 1.03-frequency wave is classified as 99.9988% narrow fundamental. |
| W3 | Claimed independent agreement compared different grids | **CLOSED** | Correct same-grid comparisons give \(-1.93\%,+1.29\%,-25.11\%\) at 48, 96 and 128 ppw. |
| W4 | Shared initial-vacuum momentum reset | **CLOSED** | Across all 47 stored runs, maximum density with reset momentum is \(9.9999993\times10^{-13}\). |
| W5 | Reflecting-wall experiment is confounded | **PARTIALLY CLOSED** | Factorial arithmetic is reproducible. Some configurations place more than 99% of squared drive amplitude inside the switched sponge. |
| W6 | Magnetar timing contains an erroneous factor of \(2\pi\) | **CLOSED** | All nine corrected \(N_{\rm cyc}=f\tau\) identities hold, including 1.21025 cycles. |

**Priority 3 accounting — 3 CLOSED, 4 PARTIALLY CLOSED.**

---

# 3. Fresh adversarial counterexample hunt

## 3.1 B-Main

### B6 — The static coefficient survives an incorrect kernel argument

**Severity — Major mathematical correction**

The [Seat-4 remediation, line 49](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round5_remediation.md#L49) states that the unconstrained radial operator has a one-dimensional kernel spanned by \(\partial_\mu\psi_0\).

Differentiating the stationary equation directly gives

\[
\boxed{\mathcal L_{+,0}\partial_\mu\psi_0=\psi_0.}
\]

At the turning point,

\[
M'(\mu_c)=2\langle\psi_0,\partial_\mu\psi_0\rangle=0.
\]

Consequently, the chemical-potential derivative is a zero direction of the appropriately **constrained** Hessian. The unprojected operator acting on the same vector gives a nonzero right-hand side.

The actual [solver, lines 148–158](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round5_theory_and_astro.py#L148) implements the correct differentiated equation.

I independently evaluated the radial solutions and obtained:

| Radial resolution | \(M_c\) | \(\lambda_{\min}(L_{+,2})\) | \(c_{\rm rms}\) |
|---:|---:|---:|---:|
| 64 | 3.589205543 | 3.754838457 | 6.132142869 |
| 80 | 3.589205543 | 3.754838457 | 6.132142869 |
| 96 | 3.589205543 | 3.754838457 | 6.132142869 |

Additional independent checks gave

\[
\min|\lambda(L_{+,0})|\simeq1.8740,\qquad
M''(\mu_c)\simeq-0.128974.
\]

Finite differences of separately solved nearby equilibria reproduced the nonzero-right-hand-side identity to relative error below \(1.4\times10^{-10}\).

**Judgment.** The numerical coefficient is exceptionally stable within this radial discretization. The mathematical explanation requires correction through the projected Hessian or bordered turning-point system.

The defensible result remains

\[
\frac{\Delta M_c}{M_c}
 =0.02166736\frac{\operatorname{Tr}(T^2)}6
 +O(\|T\|^3)
\]

as a local formal perturbative result with a numerically evaluated coefficient. Global existence of a localized equilibrium branch in an indefinitely extended, saddle-shaped tidal potential has not been established.

### B7 — The \(160^3\) evidence does not resolve the claimed frequency ladder

**Severity — Major numerical and interpretation failure**

I verified the full-box convention, FP64 metadata, cell sizes and peak-cell mass fractions in the [B2 results](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round5_gpu_results.json) and [B5 independent results](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/round5_phase2_gpu_results.json).

| Protocol | B2 \(t_5\) | B5 \(t_5\) | B2 minimum FWHM | B5 minimum FWHM |
|---|---:|---:|---:|---:|
| \(4.5\omega_{\rm ref}\), ZI-3 | 1.96139 | 1.96100 | 6.628 | 6.612 |
| \(2.2\omega_{\rm ref}\), \(\phi=0\) | 7.36526 | 7.36534 | 6.285 | 6.333 |

These are credible resolved onset experiments. The corresponding tide-off restarts continue to approximately \(25\)–\(28\) times the initial density.

The principal frequency-scaling claim, however, uses a different set of \(96^3\) experiments.

| \(\nu/\omega_{\rm ref}\) | \(t_5\) | Excess over static | FWHM at \(5\times\) | Six-cell test |
|---:|---:|---:|---:|---|
| 4.5 | 1.74054 | 11.59% | 3.749 | **FAIL** |
| 6.0 | 1.62704 | 4.32% | 4.016 | **FAIL** |
| 8.0 | 1.58604 | 1.69% | 4.142 | **FAIL** |
| 10.0 | 1.57431 | 0.94% | 4.105 | **FAIL** |
| Static reference | 1.55971 | — | 4.220 | **FAIL** |

**All five members of the direct convergence comparison fail the manuscript's stated spatial-resolution requirement.**

The \(160^3\) result at 4.5 uses a different ramp. It cannot retrospectively resolve the standard-ramp timing sequence.

The \(160^3\) result itself falls below six cells at later density thresholds. Evidence establishes resolved focusing onset and subsequent continued concentration. Finite-time singular collapse remains unproved.

### B8 — The Mathieu identity is correct, but the proposed nonlinear correspondence is unproved

I independently integrated the fundamental matrix of

\[
y''-2q\cos(2\tau)y=0
\]

over a Mathieu period using DOP853.

All eight archived axial Floquet shifts were reproduced to approximately \(1.2\times10^{-10}\) percentage points.

The small-\(q\) expansion gives

\[
\beta^2=\frac{q^2}{2}+\frac{25q^4}{128}+O(q^6),
\]

hence

\[
\frac{\omega_{\rm Fl}-\omega_{\rm Kap}}{\omega_{\rm Kap}}
=\frac{25}{128}q^2+O(q^4).
\]

Independent extrapolation returned **0.19531249**, consistent with \(25/128=0.1953125\).

This part passes.

For the nonlinear timing sequence, define

\[
C(\nu)=
\left(\frac{\nu}{\omega_{\rm ref}}\right)^2
\left(\frac{t_5(\nu)}{t_{5,\mathrm{static}}}-1\right).
\]

The four observed values are approximately

\[
2.348,\quad1.554,\quad1.080,\quad0.936.
\]

There is no demonstrated asymptotic plateau. The authors’ own [Floquet addendum, lines 41–47](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round5_high_nu_floquet_addendum.md#L41) reports effective nonlinear exponents of \(-3.17\) and \(-2.63\).

The data support convergence toward the ponderomotive model. They do not independently identify the nonlinear leading-order coefficient or prove the onset-time asymptotic law.

Two further corrections are required:

- The four carrier phases were tested at 4.5. Their full timing spread is 1.64%. The approximately \(\pm0.8\%\) description uses the half-range convention. The zero-integral three- and six-cycle ramps give \(t_5=1.96140\) and \(2.78600\), respectively. The outcome classification survives, while the timing changes appreciably.
- The tight static bracket \(0.2938\)–\(0.2984\) comes from \(64^3\) bisection. The [actual \(96^3\) checks](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round5_gpu_closure.py#L759) establish only approximately \(0.2787\)–\(0.3134\). The advertised 15% AC threshold difference is a midpoint estimate.

The frequency normalization also needs explicit labeling. The GPU reference is 3.014, whereas the newer radial calculation gives approximately 3.08466 at \(0.99M_c\). The designation \(4.5\omega_Q\) depends on which quadrupole frequency is adopted.

### B9 — A counterexample to the claimed companion-mass-independent Hill bound

**Severity — Correctable analytical error**

The [Hill-radius derivation](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round5_remediation.md#L98) begins correctly:

\[
R_H^3=\frac{M_\star}{3q_m n^2}.
\]

The subsequent exact bound drops \(q_m\).

Consider

\[
q_m=0.99,\qquad
\frac aR=\left(\frac{24q_m}{1-q_m}\right)^{1/3}
=13.34388.
\]

This satisfies both \(a>5R\) and \(R_H=2R\). The submitted mass, radius and reference frequency give

\[
\boxed{\frac{2n}{\omega_{\rm ref}}=0.376190>0.3743.}
\]

The claimed universal numerical inequality fails even within its own Hill approximation.

The physically important obstruction survives. Enforcing \(a\ge5R\) at \(2n=2.2\omega_{\rm ref}\) gives \(q_m\gtrsim0.99444\), and retaining the mass-ratio factor yields

\[
R_H/R\lesssim0.61523<1.
\]

The manuscript should present an approximate Hill-scale obstruction with explicit mass-ratio dependence.

### B10 — Keplerian recount passes, but the dossier misstates the separation range

The underlying records give:

| Group | Collapse | Disrupted | Bound-labelled |
|---|---:|---:|---:|
| Circular | 0 | 15 | 3 |
| Eccentric | 0 | 4 | 2 |
| Tuned | 0 | 3 | 0 |
| **Total** | **0** | **22** | **5** |

Four bound-labelled runs have negative final energies. The fifth has approximately \(+0.05999\).

The quoted \(a/R=1.02\)–1.70 range applies to the three tuned configurations. Reconstruction of the other groups gives approximately 1.75–13.85 for circular cases and 16.71–27.30 for eccentric semimajor axes.

The dossier’s aggregate separation description must be corrected.

### B11 — The shared Poisson implementation has a finite-support counterexample

Both GPU implementations use a twice-padded Fourier kernel with truncation radius \(R_{\rm trunc}=L\). See [B2 lines 111–125](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round5_gpu_closure.py#L111).

I reconstructed that kernel on a \(64^3,L=10\) grid. I placed a normalized narrow Gaussian at

\[
(-3.4375,-3.4375,-3.4375)
\]

and evaluated its potential at the opposite point.

| Quantity | Result |
|---|---:|
| Separation | 11.9078 |
| Expected isolated potential | \(-0.0839782\) |
| Implemented truncated-kernel result | Approximately \(0\) |

The separation exceeds the truncation radius despite both points lying inside the computational box.

This disproves a uniform claim of exact free-space convolution across the entire cube. I have no evidence that this materially corrupts the centrally localized onset results. A central Gaussian test cannot establish accuracy for widely separated ejecta and remnant material.

### B12 — Astrophysical screen survives as a conditional illustration

I reproduced the complete rebuilt screen and its hydrostatic normalization.

For the unstable \(Q=0.70\) disk:

- \(\chi=5.151830\).
- The \(100\,\mu\mathrm{eV}\) example passes amplitude and frequency screening and fails the assumed coherence requirement.
- The strict QCD line contains 75 static embedded candidates.
- The successive resonant gates give \(14\rightarrow12\rightarrow0\).
- The continuous static threshold is approximately \(138.06\,\mu\mathrm{eV}\), with the first passing discrete grid point near \(138.26\,\mu\mathrm{eV}\).

The resonant threshold reduction also reproduces:

\[
5.43156,\qquad [5.01926,5.88526].
\]

Its interpretation remains conditional on the selected protocols, monotonicity assumption and differing observation windows.

**B-Main verdict.** The static coefficient and controlled onset experiments constitute a serious PRD submission after correction. The claimed resolved high-frequency mechanism proof presently exceeds the evidence.

---

## 3.2 Paper A-I — Mathematical theory

### A6 — The global three-image completion survives independent analysis

I reconstructed the Hermite interpolation gaps in the [theorem document, lines 70–91](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round5_identifiability_theorem.md#L70).

For a cubic mass interpolant \(m(x)\), the critical-point equation is

\[
x^2+m(x)-xm'(x)=0.
\]

I solved the polynomial in each gap and independently tested the minimum derivative of the mass interpolation.

| Quantity | Independent result |
|---|---:|
| Mimic Area Closure residual | \(1.24345\times10^{-14}\) |
| First-gap minimum mass derivative | 1.0200 |
| Second-gap minimum mass derivative | 3.7999 |
| Outer normalized caustic | 0.2019733322 |
| Inner normalized caustic | 0.1155892074 |
| Outer normalized critical radius | 0.47786005 |
| Inner normalized critical radius | 0.79833118 |

The positive mass derivatives, matching conditions and saturating exterior support the stated finite-mass completion.

**I found no counterexample to the principal existence construction.**

### A7 — Corollary 1C is sufficient but its claimed sharpness is false

The proper-map argument works for a transparent axisymmetric point-source lens with the supplied regularity and wing hypotheses.

The statement that \(u\in C^1(\mathbb R)\) at the origin is indispensable is stronger than the proof requires.

For \(u_0>0\), the relevant preimages cannot contain \(x=0\) if the map extends continuously with \(u(0)=0\). The inverse-function argument can therefore be restricted to nonzero image positions.

For example, take

\[
m(r)=\left(\frac r{1+r}\right)^{3/2}.
\]

This gives a nonnegative finite-mass lens with

\[
m(r)/r\rightarrow0,\qquad
\kappa(r)\sim\frac34r^{-1/2}.
\]

The odd lens map is continuous at the origin and fails to be differentiable there. The wing-continuation argument remains applicable on regular positive source intervals.

The authors’ point-mass and \(1/r\)-cusp examples demonstrate a real failure when origin continuity is lost. They do not establish the necessity of full \(C^1\) regularity.

I also found a smaller error in Lemma 1. Monotone non-increasing convergence is not equivalent to local absolute continuity with nonpositive derivative. A downward step supplies an immediate counterexample.

### A8 — Two genuine folds exist above the claimed no-fold threshold

**Severity — Direct mathematical counterexample**

The [theorem, line 109](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round5_identifiability_theorem.md#L109) claims

\[
\delta_{\rm crit}(1.5)=0.2273622379.
\]

The verifier estimates the minimum radial eigenvalue from an ordinary 50,000-point grid.

Choose

\[
\boxed{\xi=1.5,\qquad \delta=0.227363.}
\]

This lies above the claimed critical thickness.

The supplied grid method returns a positive minimum of approximately \(4.37\times10^{-6}\).

However, let \(i,o\) denote the shell’s inner and outer radii and define

\[
D=o^3-i^3,\qquad s=\sqrt{o^2-i^2}.
\]

At the inner edge the exact radial eigenvalue is

\[
u'(i)=1+\frac{1-s^3/D}{i^2}-\frac{3s}{D}.
\]

My evaluation gives

\[
u'(1.32947775)=-5.1259690\times10^{-6}.
\]

High-precision root searches independently recovered two simple critical radii:

\[
\begin{aligned}
x_1&=1.3294777499941310,\\
x_2&=1.3294800562674287.
\end{aligned}
\]

The associated source caustics are separated by only about \(5.91\times10^{-12}\). This explains how an apparently dense grid misses them.

The corrected inner-edge threshold is

\[
\boxed{\delta_{\rm crit}(1.5)\simeq0.227364870026933.}
\]

For \(\delta=0.35\), the corrected minimum remains safely positive at \(0.2407627136\).

This counterexample invalidates the quoted transition threshold while leaving the generic-fold theorem and the designated thick-shell example intact.

### A9 — The grazing formula survives, but two universal extensions fail

The central transparent-source expression and linear limb-darkening grazing formula pass independent quadrature.

I reproduced all six tabulated roots to within \(1.7\times10^{-14}\), including

\[
\rho_{\rm flip}(0)=0.313171217313.
\]

For a uniform source with \(\rho=0.1\), I obtain \(g_{\rm grazing}=+0.8238924\).

Two remaining claims fail.

**First, violating strict transparency need not produce positive polarity.**

The [theorem, line 120](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round5_identifiability_theorem.md#L120) asserts this sign change generally.

For a uniform disk with

\[
\rho=1,\qquad R_{\rm occ}=0.8>R_{\rm crit}(1),
\]

the partially occulted aligned image has an outer image radius \(x_+=(1+\sqrt5)/2\). Its exact first-order susceptibility is

\[
g=\frac{x_+\mu_+}{x_+^2-0.8^2}-1
=-0.04226762.
\]

The polarity remains negative under strict partial occultation.

**Second, an arbitrary circular profile needs a well-defined interior limb trace.**

Assign a uniform disk its usual brightness for \(r<\rho\), then redefine its brightness to zero exactly at \(r=\rho\). Every measurable flux and centroid remains unchanged. Equation (12), interpreted literally using the assigned point value, removes the grazing term.

The correct general formulation should use the interior trace \(I(\rho^-)\) under suitable regularity.

The uniqueness claim for the standard linear limb-darkening family appears repairable analytically. Opposite limiting signs alone establish existence. A monotonicity argument for the radial integral supplies the additional uniqueness step.

### A10 — The repaired spline has an in-domain adversarial failure

I reran the complete seeded 5,000-point verification and reproduced the reported sample maxima.

I then evaluated a new point,

\[
\rho=0.06,\qquad z=0.999998,
\]

using 512- and 960-point quadrature.

| Error | Submitted sample maximum | Independent adversarial point |
|---|---:|---:|
| \(|\Delta A|\) | \(1.0432\times10^{-5}\) | **\(1.8175\times10^{-5}\)** |
| \(|\Delta g|\) | \(7.8765\times10^{-7}\) | **\(8.325\times10^{-7}\)** |

The reference magnification converges to approximately 21.2464068971.

The spline is substantially improved. A universal accuracy bound at the quoted level is unsupported.

### A11 — The confusion floor is still overstated

The [confusion calculation, lines 545–565](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round5_theorem_verify.py#L545) starts its luminosity grid at \(f_{L,\min}+10^{-4}\).

That excludes physically admissible configurations.

For

\[
\rho=0.25,\qquad f_L=0.28105,
\]

the exact positivity threshold is approximately 0.28100868.

I obtained

\[
g(0)=4.8012\times10^{-5}>0,
\]

with a dip exceeding 99.9% and a dense 12,001-point anchored maximum of approximately

\[
\boxed{0.50356607<0.50386.}
\]

For \(\rho=3\), optimizing over luminosity gives approximately 0.20162614 at \(f_L=0.53804819\), improving the dossier’s claimed exact minimum of 0.20186.

These are numerical counterexamples to the quoted anchored floor and minimum. I have not independently refuted the separate 0.72453 subinterval floor.

**A-I verdict.** The global mimic, sufficient wing-continuation criterion and standard grazing law survive. The paper requires a precise mathematical rewrite and corrected numerical certification.

---

## 3.3 Paper A-II — Observational DR4

This manuscript contains the most serious remaining publication problems.

### A12 — Complete replay succeeds, and global optimality fails

The authors deserve credit for making this independently testable.

I loaded the actual three-target datasets, reconstructed the trajectory and lens calculations and evaluated every archived profile vector.

| Audit | Independent result |
|---|---:|
| Retained photometric epochs | \(99+92+84=275\) |
| Profile radii | 1,693 |
| Replayed flux/trajectory solutions | 3,386 |
| Maximum archived versus replayed \(\chi^2\) discrepancy | \(4.9991\times10^{-7}\) |
| Nesting violations | 0 |
| Replayed ELL solutions | 682 |
| Maximum first-harmonic amplitude | 0.129961 |
| Maximum second-harmonic amplitude | 0.150000 |

The [A4 sign-off](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round5_phase2b_v2_signoff.md) and [A5 sign-off](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/round5_phase2b_v2_signoff.md) accurately establish significant improvements in solution provenance and internal consistency.

A separate test exposes a fundamental optimization failure.

Regimes 1 and 2 use the same photometric observations and physical lens family. They differ through the parallax penalty. Every saved trajectory from either regime is therefore an immediately available trial solution for the other, subject to the same parameter bounds.

I transferred the saved solutions at matching radii and changed only the penalty.

| Cross-regime result | Count |
|---|---:|
| Directed transfers tested | 2,280 |
| Improvement exceeding \(0.01\) in \(\chi^2\) | **152** |
| Improvement exceeding \(1.0\) | **133** |
| Transfers crossing at least one nominal 3.841, 6, 9 or 25 contour | **19** |

These results require no hypothetical new solution family. The better candidates already exist within the submitted JSON.

The zero-nesting check is substantially weaker than an optimality test. The [implementation at lines 675–680](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4.py#L675) explicitly evaluates the free-blend model at the unblended incumbent and enforces nesting.

### A13 — Direct counterexample beyond a published exclusion endpoint

**Severity — Fatal to the current exclusion table**

Target ULENS-0826. Regime 2. Thick hollow shell. Free blending.

The [published table, line 116](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_report.md#L116) gives the nominal \(3.841\) endpoint near \(\xi=0.396\).

At

\[
\boxed{\xi=0.400}
\]

the saved solution gives

\[
\Delta\chi^2_{\rm PM}=5.85504.
\]

Simply transferring the other regime’s solution reduces this to 3.78828.

I then performed a direct nonlinear least-squares refinement against the observational data, retaining the submitted Regime-2 penalty.

| Parameter | Independent solution |
|---|---:|
| \(t_0\) | 2412.9563808558 |
| \(u_0\) | −0.4047457472 |
| \(t_E\) | 127.7816590460 |
| \(\pi_{E,N}\) | 0.0417913814 |
| \(\pi_{E,E}\) | −0.0745841278 |
| \(F_s\) | 296.120115 |
| \(F_b\) | 400.889212 |
| \(f_s\) | 0.424843834 |

The result is

\[
\chi^2_{\rm phot}=99.90358828,\qquad
\chi^2_{\rm prior}=2.48801783,
\]

\[
\boxed{\chi^2_{\rm total}=102.39160610.}
\]

Against the submitted point-mass reference \(100.38535\),

\[
\boxed{\Delta\chi^2_{\rm PM}=2.006256<3.841.}
\]

I independently reran the quadrature:

| Quadrature order | Total \(\chi^2\) |
|---:|---:|
| 32 | 102.3916061024 |
| 96 | 102.3916060998 |
| 192 | 102.3916061132 |

The counterexample is stable and satisfies the stated physical bounds.

This invalidates the reported outer endpoint under its own nominal statistic.

A second example occurs for Anubysia, Regime 1, thick shell, free blending, \(\xi=1.26\):

\[
\chi^2_{\rm stored}=81.98662,
\qquad
\chi^2_{\rm independent}=76.72991.
\]

The nominal point-mass difference falls from 6.94923 to 1.69252.

I have not established a replacement global contour. The existing contour has been falsified.

### A14 — The proclaimed parameter box differs from the implemented box

The dossier describes \(|\boldsymbol{\pi}_E|\le1.2\).

The [implemented objective, lines 393–396](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4.py#L393), permits separate component magnitudes up to 1.22.

Across the archived solutions:

- **53** have parallax magnitude exceeding 1.2.
- **32** have at least one component exceeding 1.2.
- The maximum magnitude is **1.72534055**.
- **91** have \(t_E>599.9\) days.

The large-radius branches are sensitive to the chosen trajectory domain. The actual search boundary must be specified consistently and boundary-limited solutions assessed explicitly.

### A15 — The advertised high-radius caustic-grazing branch has no caustic at its flagship radius

**Severity — Major physical interpretation error**

I independently reproduced the Anubysia thin-shell solutions at \(\xi=2.40\):

\[
\chi^2_{\rm R1}\simeq80.4958,\qquad
\chi^2_{\rm R2}\simeq82.0266.
\]

The degeneracy exists.

The [observational report, lines 85–88](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4_report.md#L85) attributes it to a caustic wall.

For \(\delta=0.05\), the shell boundaries are

\[
i=2.34,\qquad o=2.46.
\]

Using the exact shell formula yields

\[
\max\kappa=0.54889219<1,
\qquad
\min u'(r)=u'(2.34)=0.04635059>0.
\]

The shell is radially subcritical and has no tangential critical curve either.

The transition occurs near

\[
\xi_{\rm crit}=2.34371939.
\]

The high-\(\xi\) branch beyond that transition is a highly magnified, smooth shell-edge feature.

I traced the misidentification to the [lens segmentation code, lines 158–191](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round4_bulletproof_dr4.py#L158), which adds regular shell boundaries to the same collection used for caustic locations.

At \(\xi=2.40\), `caustic_u_list` consequently contains `[2.00272419, 2.05349593]` despite the absence of a critical curve.

This is scientifically important. The photometric degeneracy survives with a different physical explanation.

### A16 — The exact QCQP guarantee still fails

The original Round 2 synthetic injection now correctly returns 0.15 in both blending modes.

I constructed another example using the actual 84 timestamps:

\[
A_i=1+\exp[-((t_i-2950)/100)^2],
\]

\[
F_i=2\times10^{-9} A_i
[1+0.1504\cos(4\pi t_i/72.9)],
\qquad \sigma_i=10^{-12}.
\]

The solver returns:

| Mode | Requested cap | Returned amplitude |
|---|---:|---:|
| Unblended | 0.150000 | **0.150400** |
| Free blend | 0.150000 | **0.150400** |

The [early feasibility check, lines 143–149](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4.py#L143) adds an absolute \(10^{-12}\) tolerance in flux-coefficient units. This changes the physical relative cap under flux rescaling.

A separate non-ELL counterexample is even simpler:

\[
A=(1,2,3),\quad F=(3,2,1),\quad \sigma=(1,1,1).
\]

The free-blending solver returns

\[
F_s=0.714286,\quad F_b=0,\quad \chi^2=6.85714.
\]

A feasible alternative,

\[
F_s=0.1,\quad F_b=1.8,
\]

gives

\[
\chi^2=2.42.
\]

The fallback at lines 129–131 omits the competing low-source-flux boundary.

I found no cap violations among the 682 archived production ELL solutions. These examples invalidate the general solver guarantee.

### A17 — The repaired Feldman–Cousins calculation has not demonstrated coverage

**Severity — Fatal to calibrated confidence claims**

I reconstructed every tabulated 95th percentile from the archived 14 sets of 100 simulations.

The numerical summaries agree. The repaired Regime-2 example gives \(c_{95}=3.4558\) and 97 of 100 draws below 3.841.

The following problems remain.

#### Different numerical statistics are used for real and simulated data

The [Monte Carlo implementation, lines 838–910](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4.py#L838), generates and optimizes simulations using the interpolated magnification with a reduced candidate search. The real profiles use final direct finite-source quadrature and a different candidate selection procedure.

I found a concrete discrepancy for ULENS-0826, Regime 2, thin shell, unblended, \(\xi=1.15\).

At an actual observed epoch,

\[
u=0.50358913458,
\]

\[
A_{\rm PCHIP}=1.65107221,\qquad
A_{\rm direct}=1.58642437.
\]

At the same trajectory, the two objectives give approximately

\[
263.33811\quad\text{and}\quad356.61622.
\]

I also recovered a feasible directly evaluated trajectory with

\[
\chi^2=288.10204.
\]

Holding the archived denominator fixed would change the real calibration statistic from approximately 260.30 to 191.79.

This particular candidate remains strongly disfavored. The experiment demonstrates that the calibrated and evaluated statistics can differ materially.

#### Calibration quantiles do not independently establish coverage

Each row uses 100 simulations to estimate its own 95th percentile. Obtaining approximately 95 of those same simulations below that percentile is inherent in the estimator.

Independent coverage validation requires a separate evaluation sample and explicit nuisance treatment.

#### A pointwise threshold cannot establish a continuous exclusion interval

The [contiguity code, lines 923–940](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round5_global_dr4.py#L923) transfers a candidate’s critical value across other radii while applying an additional nominal \(\Delta\chi^2=9\) condition.

There is no demonstrated candidate-specific calibration at all those additional radii.

The resulting `contiguous_to_2.50` label cannot represent a demonstrated 95% confidence belt.

#### The catalog-informed penalty requires a dependence model

[Kaczmarek et al., Table A.1](https://arxiv.org/pdf/2612.06217#page=13) reports posterior medians from joint epoch photometry and astrometry.

The parallax summaries therefore contain information derived from the same photometric event data and an assumed point-mass model. Treating these summaries as statistically independent auxiliary Gaussian measurements risks information reuse and model-dependent bias.

They remain useful as conditional sensitivity assumptions. Resampling a Gaussian penalty does not establish frequentist coverage for the original joint data-generating process.

**A-II verdict.** The archive is reproducible. Its global optimization and confidence construction remain scientifically unreliable. The observational exclusion manuscript requires renewed analysis before submission.

---

## 3.4 Track B-Wild

### W7 — Signed cross-spectra pass, but coherence remains unidentified

I independently reran the compact-support frozen-density \(\alpha_{\rm bar}=36\) experiments at 48 and 96 ppw and reconstructed the two-sided FFT cross-spectrum directly.

The signed Poynting implementation is fundamentally correct.

Across the archived frozen simulations I obtain:

| Quantity | Independent result |
|---|---:|
| Maximum Parseval relative discrepancy | \(2.8232\times10^{-16}\) |
| Vacuum sub-cutoff fraction | 73.909–83.247% |
| Absolute energy residual range | \(3.737\times10^{-4}\)–\(5.257\times10^{-3}\) |
| Barrier-exit narrow fraction | 2.671–25.494% |

The dossier understates the maximum frozen energy error by approximately one order of magnitude. Its claimed 10–25% exit range omits several \(\alpha_{\rm bar}=36\) cases.

More importantly, the spectral estimator does not measure phase coherence.

I injected a pure traveling wave at frequency \(1.03m_a\). The [spectral estimator](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round5_plasma_closure.py#L36) assigns

\[
99.998779\%
\]

of its signed flux to the nominal narrow fundamental interval.

This wave is detuned from the carrier.

For the actual \(\alpha_{\rm bar}=36\), 96-ppw simulation:

| Probe | Narrow-band fraction | Exact carrier-bin fraction |
|---|---:|---:|
| Interior | 3.449% | −0.0953% |
| Vacuum | 2.878% | 0.2601% |

The carrier bin itself can have the opposite sign from the integrated narrow band.

The manuscript may report narrow-band net transmission. A coherent carrier claim requires phase-referenced measurements.

The broad-band convergence problem also persists:

| ppw | Broad fundamental | Sub-cutoff |
|---:|---:|---:|
| 48 | 32.194% | 80.342% |
| 72 | 21.224% | 73.909% |
| 96 | 20.833% | 77.402% |
| 128 | 36.480% | 83.247% |

The majority sub-cutoff result is credible for the tested windows. Precision claims about spectral partitioning are premature.

### W8 — Weak-field conservation is substantially more fragile than disclosed

I reconstructed the signed balance from initial energy, terminal field and fluid energies, and outgoing fluxes.

| Unforced experiment | 48 ppw | 96 ppw | 128 ppw |
|---|---:|---:|---:|
| \(\omega_c=0,\ E_0=0.8\) | +496.35% | +20.98% | −2.99% |
| \(\omega_c=0,\ E_0=3\) | +265.63% | +4.64% | −11.72% |
| \(\omega_c=1000,\ E_0=3\) | −0.07087% | −0.01816% | −0.01036% |

The strong-field empirical convergence orders are 1.964 and 1.953, accompanied by approximately second-order momentum convergence.

That is credible evidence of strong-field numerical improvement.

I then independently reran the weak-field \(E_0=0.8\) experiment while holding the spatial grid and physical duration fixed.

| ppw | CFL | Signed energy residual |
|---:|---:|---:|
| 48 | 0.250 | **+496.35%** |
| 48 | 0.125 | **−6.38%** |

Changing only the time step reverses the sign and removes most of the energy growth.

This demonstrates a severe temporal-discretization problem at the original coarse-grid setting. It also shows why the observed weak-field losses cannot automatically be attributed entirely to physical wave breaking or Rusanov dissipation.

The [energy-accounting implementation](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round5_plasma_closure.py#L609) also omits an explicit advected fluid-energy boundary term. The momentum audit accumulates Maxwell stresses without the corresponding general fluid momentum flux.

In the unforced test I instrumented, the omitted kinetic boundary contribution was too small to explain the enormous growth. A complete conservation audit should nevertheless include it.

### W9 — The \(5.28\times10^{11}\) hysteresis contrast survives

I independently recomputed the final-window ratio for the mobile-density strong-field run.

\[
\frac{132.7711966471}{2.5147154200\times10^{-10}}
=
\boxed{5.27977025\times10^{11}}.
\]

The independent verifier gives

\[
5.10999029\times10^{11}.
\]

The corresponding frozen calculation gives \(5.23993114\times10^{11}\).

This is substantial evidence for long-lived history-dependent transmission under the tested strong-field driven protocol.

The qualification matters. At 48 ppw the author calculation gives \(1.3540\times10^{11}\). The large contrast is dominated by an extremely small screened-branch denominator.

It establishes separation through 200 cycles. It does not establish an asymptotic bifurcation, a converged eleven-order-of-magnitude contrast, or hysteresis in the finite-energy unified KG experiment.

The reported unmagnetized 96-ppw contrast of approximately 23.3 comes from the independent verifier. The B3 author JSON contains that unmagnetized hysteresis experiment at 48 ppw only.

### W10 — The \(3,030\times\) unblocking ratio is arithmetically correct and numerically unstable

From the actual stored efficiencies, I obtain:

| Grid | \(\eta_O(0)\) | \(\eta_O(1000)\) | Ratio |
|---:|---:|---:|---:|
| 48 ppw | 0.0014495% | 17.7256% | **12,228.48** |
| 96 ppw | 0.0071686% | 21.7211% | **3,030.03** |

The corresponding independent verifier JSON gives **12,286.44** and **3,101.23**.

The dossier and [Seat-6 audit, lines 55–57](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-6/round5_bwild_audit.md#L55) quote 12,683 and 3,105. They repeat a rounded-denominator error while describing the results as unrounded.

I performed an additional adversarial experiment using the submitted unified `sc_kg_mobile` solver. I ran both field strengths at 48 ppw, 140 cycles, identical geometry and coupling, with the original and halved time steps.

| CFL | \(\eta_O(0)\) | \(\eta_O(1000)\) | Unblocking ratio |
|---:|---:|---:|---:|
| 0.250 | 0.00144953% | 17.725573% | **12,228.48** |
| 0.125 | 0.00371245% | 20.286734% | **5,464.51** |

The original run reproduced the submitted values exactly.

Halving the time step reduces the unblocking ratio by **55.3%**.

The corresponding signed energy residuals are:

| CFL | Zero field | Strong field |
|---:|---:|---:|
| 0.250 | −66.6622% | −2.7551% |
| 0.125 | −67.7261% | −2.7098% |

The weak-field energy deficit remains extreme.

**The qualitative magnetic enhancement survives this attack. The quoted enhancement factor has no demonstrated numerical convergence.**

This is the most consequential new Round 3 finding for B-Wild.

### W11 — The \(2\times2\times2\) factorial does not isolate a pure reflecting-wall effect

The factorial arithmetic is valid. The proposed physical identification is incomplete.

The [boundary implementation](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/round5_bc_factorial.py#L158) imposes \(E[0]=0\) in both nominal boundary conditions. The switch enables or removes a distributed absorbing sponge extending over eight wavelengths.

I computed the fraction of integrated squared drive amplitude inside that region.

| Density origin | Source taper | Drive overlap with switched sponge | Reflecting minus open |
|---|---|---:|---:|
| \(11\lambda\) | Tapered | 0.00% | −1.315 pp |
| \(11\lambda\) | Untapered | 68.07% | −1.969 pp |
| \(0\) | Tapered | 97.84% | −0.590 pp |
| \(0\) | Untapered | **99.67%** | **+62.314 pp** |

The factorial main effect over these four combinations is approximately **+14.610 percentage points**.

The quoted \(-1.31\) percentage points is a particular conditional effect. The 256-ppw extension verifies the baseline pair, while the complete eight-cell factorial is available at 64, 96 and 128 ppw.

The extreme transition changes the dissipation applied directly over nearly the entire drive. It cannot be attributed uniquely to electromagnetic reflection at the inner wall.

The original confounding has been reduced considerably. A clean wall experiment still requires an absorbing or outgoing boundary situated outside the driven region, with identical interior evolution.

### W12 — Regime corrections and novelty

The corrected RICS timing calculation passes.

The laboratory and magnetospheric estimates are now appropriately described as conditional. Their inclusion does not establish physical viability in a rotating, kinetic, oblique magnetospheric plasma.

The acknowledgment of [Kaplan’s nonlinear plasma multihysteresis work](https://arxiv.org/abs/1003.2837) is essential. The defensible novelty is the particular internally driven, compact-support, strongly magnetized numerical configuration and its demonstrated finite-duration behavior.

**B-Wild verdict.** The archival evidence supports a potentially publishable restricted nonlinear-plasma study. Quantitative unmagnetized energetics, exact enhancement factors, coherent-carrier transmission and pure-wall causality remain unsupported.

---

# 4. Final ranking and genuine submission blockers

## Rank 1 — A-I, 83/100

**Decision — Major Revision, MNRAS / PRD**

This manuscript has the cleanest route to submission.

Remaining blockers:

1. Correct the false no-fold threshold using the analytic shell-edge condition and robust root isolation.
2. Preserve Corollary 1C as a sufficient result and remove the unsupported necessity claim.
3. Correct the universal grazing-polarity statement and specify limb-trace regularity and uniqueness assumptions.
4. Replace the overstated confusion minima and spline bounds with corrected numerical results or properly certified bounds.
5. Specify that finite-source affine invariance requires the complete relevant image support to lie within the affine mapping region, with no additional contributing branches.

**Submission recommendation:** Prepare this manuscript first. Its core mathematical contribution does not depend on Gaia observational exclusions.

## Rank 2 — B-Main, 81/100

**Decision — Major Revision, PRD**

Remaining blockers:

1. Correct the unconstrained radial-kernel argument and state the local perturbative scope precisely.
2. Either resolve the matched standard-ramp static and AC frequency ladder to the stated six-cell criterion or restrict the paper to the actually resolved onset results and qualitative effective-potential evidence.
3. Separate the exact test-particle Mathieu asymptotics from the empirical nonlinear GPP timing comparison.
4. Correct the Hill-bound mass-ratio dependence, Keplerian separation range, frequency normalization and threshold-resolution provenance.
5. Establish that the common truncated Poisson kernel is adequate for the mass distributions relevant to the retained claims.

**Submission recommendation:** A strong static-response and controlled dynamical-onset paper is realistic. A general gravitational Paul-Trap collapse proof has not yet been established.

## Rank 3 — B-Wild, 69/100

**Decision — Major Revision, Physics of Plasmas / PRE**

Remaining blockers:

1. Resolve or quantitatively bound the weak-field temporal-discretization failure and complete the signed conservation accounting.
2. Establish reliable grid and time-step dependence for both numerator and denominator of the magnetic enhancement ratio, or withdraw quantitative enhancement-factor claims.
3. Replace coherent-line terminology with measured narrow-band transmission unless carrier-referenced coherence is actually established.
4. Correct the sponge/source confounding or restrict the factorial interpretation to the implemented damping and geometry interventions.
5. Correct the verifier ratios, frozen energy range and probe-specific spectral ranges.

**Submission recommendation:** Center the manuscript on finite-duration strong-field transmission and history dependence. Kinetic and oblique simulations become necessary if the authors retain quantitative magnetospheric or weak-field wave-breaking claims.

## Rank 4 — A-II, 60/100

**Decision — Reject & Resubmit, MNRAS / ApJ**

Remaining blockers:

1. Rebuild the profile optimization around cross-regime candidate sharing, direct-objective polishing and preservation of competing branches. Include every new counterexample as a regression case.
2. Enforce and document a consistent parallax domain, properly treat boundary solutions, and correct the flux solver’s scale-dependent and boundary-optimum failures.
3. Recompute every affected nominal contour and separate smooth shell-edge amplification from genuine caustics.
4. Rebuild the confidence calculation using the same statistic, numerical objective and search procedure for observations and simulations. Validate coverage independently at the radii actually claimed.
5. Treat the catalog-based penalty as conditional sensitivity information until its dependence on the original photometry and lens model is accounted for.
6. Address plausible alternative trajectories and variability before interpreting the fits as physical dark-lens constraints.

Real Gaia epoch astrometry remains mandatory for joint photometric-astrometric observational claims. A strictly photometry-only degeneracy paper can proceed without it once the other relevant defects are resolved.

---

## Final referee judgment

Round 5 has established three results that I consider genuinely worth developing into publications:

- **A-I:** A constructive global demonstration of the limits of microlensing identifiability.
- **B-Main:** A stable, ansatz-free local static tidal-response coefficient supported by resolved nonlinear focusing experiments.
- **B-Wild:** Persistent strong-field, mobile-density history dependence in the tested driven plasma model.

A-II has also uncovered interesting real-data degeneracies, but its current exclusion machinery fails direct independent optimization tests.

The most important lesson from this round is that archival reproducibility, agreement between implementations and successful regression tests can coexist with incorrect mathematical statements, missed solutions and invalid physical interpretations.

**My submission order is A-I → B-Main → B-Wild → A-II. All four require substantive revision.**