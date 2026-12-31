# Independent Referee Report — Topic N3, Round 2

**Submission:** Macroscopic Dark Matter / Antiquark Nuggets — Wave-3B First-Principles Rebuild  
**Review standard:** Physical Review D / JCAP  
**Audit date:** 31 December 2026  
**Editorial recommendation: REJECT — substantially improved, suitable for a focused resubmission after further work.**

## 1. Executive scoreboard

| Evaluation dimension | Round 1 | Round 2 | Δ |
|---|---:|---:|---:|
| Physics and microphysics | 10/25 | **16/25** | +6 |
| Real-data and observational reach | 13/25 | **16/25** | +3 |
| Statistical calibration and verification | 7/25 | **13/25** | +6 |
| Priority, honesty and reproducibility | 11/25 | **17/25** | +6 |
| **Total** | **41/100** | **62/100** | **+21** |

| Editorial assessment | Decision |
|---|---|
| Unified manuscript at PRD | **Reject** |
| Unified manuscript at JCAP | **Reject** |
| Focused AQN radiation and SPARC manuscript | **JCAP is a realistic target after major scientific revision** |
| Separate WD penetration and survival manuscript | PRD or ApJ after substantial additional work |
| Internal N3-6 assessment of 77/100 | Overestimates the present submission by 15 points |

**Wave-3B represents substantial scientific progress.** The magnetic Mie correction, spectral conservation, self-consistent FS22 calculation, mass-matched stellar structure, corrected catalog selections and several statistical repairs survive independent numerical examination.

Nevertheless, the submission still presents conditional calculations with stronger inferential language than the evidence supports. Several purportedly closed defects remain material.

The three most consequential findings of this re-audit are:

1. **The submitted SPARC simulation outputs contain an omitted foreground stress test with false-positive rates reaching 100%.** My independent simulations also establish substantial undercoverage at the physically important true fraction \(f_{\rm DM}=1\).
2. **The white-dwarf production exclusions still use a four-anchor ignition interpolation.** The newly implemented PDE is a separate diagnostic, and its own pressure-validity criterion fails at part of the production density range.
3. **Seven of my nine independent in-memory dossier corruption tests passed the overall readiness gate.** Six produced byte-identical dossier text despite materially corrupted underlying scientific results.

These findings prevent acceptance of the unified manuscript.

### Correction to the audit inventory

The Round-1 baseline contains **12 explicitly labeled BLOCKER defects**, 24 MAJOR defects and 4 MINOR defects. The ten-item count corresponds to the separate locked-gate framework.

I have retained the actual Round-1 severity labels and audited all 40 defects individually.

---

# 2. Independent verification and provenance

## 2.1 Execution discipline

The audit used the requested interpreter:

`D:\AIForMath\projects\astro-new-physics\.venv-astro\Scripts\python.exe`

All numerical work was CPU-only, with the four requested thread limits set to two. GPU access and Python bytecode creation were disabled. Production calculations and corruption experiments were executed in memory with filesystem-write protection.

**No workspace files were modified.**

## 2.2 Artifact authentication

| Verification | Independent result |
|---|---:|
| Dossier SHA-256 | PASS |
| Submission manifest SHA-256 | PASS |
| Dossier builder SHA-256 | PASS |
| Live-citation JSON SHA-256 | PASS |
| N3-2 artifacts | 3/3 exact |
| N3-3 artifacts | 3/3 exact |
| N3-4 artifacts | 3/3 exact |
| N3-5 artifacts | 3/3 exact |
| N3-6 artifacts | 3/3 exact |
| **All supplied SHA-256 receipts** | **19/19 exact** |
| Round-1 baseline against manifest | PASS |
| Raw-data manifest | PASS |
| Raw datasets, including byte counts | **17/17 exact** |
| Total authenticated raw data | 20,584,163 bytes |
| Strict JSON checks | PASS |

The authenticated Round-1 baseline digest is

`4aa849dd19acd63fe3f6c1dd2090446c094528b05152f30ed51762a7dfda976e`

The raw-data manifest digest is

`5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3`

## 2.3 Numerical replay

I executed the N3-2 and N3-3 scientific calculations through their final in-memory result construction, omitting only their filesystem-output stages.

| Production output | JSON leaves | Discrepancies |
|---|---:|---|
| N3-2 | 1,033 | Runtime only |
| N3-3 | 1,613 | Timestamp and runtime only |
| **Combined deterministic content** | **2,643** | **0** |

I also reran N3-5's V2–V5 verification suites and independently checked the V1 report comparisons and raw-data receipts.

The dossier was reconstructed at its recorded generation timestamp. Its **27,059 bytes matched exactly**.

Full historical N3-4, N3-5 V1 and N3-6 entrypoint execution is excluded from this certification because those entrypoints require artifacts outside the authoritative submission package. The dependency issue is addressed under defect #37.

**Verdict:** The two principal production calculations are reproducible. The stronger claim that the complete authoritative package is independently executable from raw data alone fails.

---

# 3. Priority-0 withdrawals

I inspected the dossier and all five submitted reports for surviving Wave-2D headline claims.

| Withdrawal or narrowing | Verdict | Residual issue |
|---|---|---|
| Leo T \(9.0449\times10^{-5}\) frequentist constraint | **Confirmed** | New conditional sensitivity language contains an incorrect exclusivity statement. |
| Observational diffuse eROSITA exclusions | **Confirmed** | No valid diffuse photon likelihood has been supplied. |
| Exact 560-fold O/Ne bias | **Confirmed** | Exploratory O/Ne calculations remain temperature-sensitive. |
| Universal WD mass-conservation no-go theorem | **Confirmed** | The replacement conditional theorem overstates the necessity of H3. |
| 402.16-fold and 514.61-fold exposure improvements | **Confirmed** | Published benchmark reproduction remains incomplete. |
| Murthy+2026 refutation and unconditional FS22 SPARC exclusion | **Confirmed** | Foreground-related calibration failures remain consequential for FZ08 as well. |

I found no surviving positive assertion of the specifically enumerated obsolete headline results. Historical references and explicit withdrawals are appropriate.

However, Round 1 §9 contained eight individual Priority-0 instructions. Two broader concerns have survived in modified form:

- N3-3 report line 56 still claims restoration of “exact nominal frequentist calibration.”
- Dossier lines 4–6 and 21 overstate the completeness of independent verification, standalone execution and raw-number rendering.

The previous universal precision claim and blind 10/10 GO claim have been removed. That is meaningful progress.

---

# 4. Independent physical and statistical findings

## 4.1 Electrosphere, Mie scattering and radiation

### Magnetic-mode correction confirmed

I independently evaluated the complex-index Bohren–Huffman solution using scaled Bessel functions and logarithmic derivatives, separately from the submitted downward recurrence.

The corrected magnetic impedance denominator agrees with [Flambaum & Samsonov, Eq. (30b)](https://arxiv.org/pdf/2112.07201#page=5).

At \(M=16.7\,\mathrm g\), \(x_M=0.01\):

| Calculation | \(Q_{\rm abs}\) |
|---|---:|
| Independent complex-index solution | \(4.329067562606\times10^{-6}\) |
| Corrected impedance approximation | \(4.329067607692\times10^{-6}\) |
| Relative discrepancy | \(1.04\times10^{-8}\) |

Across my independently sampled grid covering \(0.01\leq x_M\leq400\):

| Test | Maximum relative discrepancy |
|---|---:|
| Corrected impedance versus complex Mie, 16.7 g | \(2.2662\times10^{-8}\) |
| Corrected impedance versus complex Mie, 200 g | \(6.177\times10^{-9}\) |
| N3-2 complex solution versus independent solution | Approximately \(2.90\times10^{-13}\) |

**The original sign defect is closed.**

Three qualifications remain.

- N3-2 production still uses the corrected impedance approximation below the transition. Its full complex solution provides an accuracy check.
- The Mie-to-Fresnel transition near \(x_M=400\) has a roughly 0.4% discontinuity.
- Dossier line 51 incorrectly generalizes the \(1.96\times10^{-16}\) high-precision agreement at a particular point to the whole interval.

### N3-3 recurrence precision

I confirm N3-5's disclosed discrepancy.

| Test point | Independently recovered relative error |
|---|---:|
| \(16.7\,\mathrm g,\ x_M=0.01\) | \(1.7947\times10^{-5}\) |
| \(200\,\mathrm g,\ x_M=20\) | \(1.6973\times10^{-11}\) |

On a 121-point GALEX FUV wavelength grid, I obtain maximum discrepancies of approximately \(3.91\times10^{-11}\) at 200 g and \(8.89\times10^{-10}\) at 16.7 g.

The blanket assertion of \(<2\times10^{-11}\) throughout the FUV band is too strong. The discrepancy is scientifically negligible for the reported constraints.

### Spectral energy conservation

| Calculation | Maximum reported and reproduced residual |
|---|---:|
| N3-2 FZ08 | \(9.99\times10^{-15}\) |
| N3-2 FS22 | \(2.25\times10^{-13}\) |
| N3-3 FS22 | \(8.12\times10^{-13}\) |

An independently refined full-Mie energy-space integration confirms consistency between the disjoint band sums and the unpartitioned integral.

**The \(10^{-11}\) spectral accounting requirement is met.** This result establishes numerical integration consistency within the specified radiation models.

### Leo T equilibrium and EUV suppression

Using the submitted physical parameters but independently integrating the thermal kernels and solving the equilibrium condition, I recover:

| Quantity | Independent result |
|---|---:|
| Unsuppressed FZ08 temperature | 22.34918 eV |
| Unsuppressed FZ08 EUV fraction | 0.494485 |
| Fixed-power FS22 temperature | 8.13962 eV |
| Fixed-power FS22 EUV fraction | 0.92358 |
| Fixed-power fraction enhancement | 1.86776 |
| Self-consistent FS22 temperature | **2.224976 eV** |
| Self-consistent FS22 EUV fraction | 0.183147 |
| **EUV luminosity suppression** | **863.3619-fold** |

The 863-fold result is real for this specified equilibrium calculation. It is an EUV luminosity ratio. It cannot automatically be interpreted as the same ratio of observational exclusion strengths.

### Remaining capture problem

The dominant conceptual limitation survives.

Closure I uses an electrostatic enhancement proportional to a squared deflection scale. Physical collection requires establishing which incoming particles are actually captured and absorbed.

The ballistic alternative substantially changes the predicted equilibrium. At the representative Leo T point, the submitted alternatives produce temperatures of approximately 1.2473 eV and 0.4629 eV.

The numerical implementation now makes this dependence visible. It still does not establish the physical validity of the aggressive capture prescription.

### Sommer nonthermal fraction

Independent quadrature confirms

\[
\begin{aligned}
f_X
&=P\left(\frac43,\frac{2.3}{30}\right)
-P\left(\frac43,\frac{0.2}{30}\right)\\
&=\boxed{0.02513782166024118}.
\end{aligned}
\]

The correction factor of approximately 2.6716 is valid for the adopted spectrum in [Sommer et al., Eqs. (21)–(23)](https://arxiv.org/html/2406.17946v1).

---

## 4.2 Leo T contains a new reporting contradiction

Dossier line 12 states that exclusion survives only in the optimistic Closure I plus FZ08 corner.

The actual N3-2 results contradict that statement.

| Model and scenario | Ionization-grid points excluding unity |
|---|---:|
| Baseline Closure I, unsuppressed FZ08 | 4/6 |
| Perturbed Closure I, unsuppressed FZ08 | 2/6 |
| **Baseline Closure I, self-consistent FS22** | **2/6** |
| Perturbed Closure I, self-consistent FS22 | 0/6 |
| Baseline Closure II | 0/6 |

Specifically, N3-2 report lines 42–43 give the following baseline FS22 sensitivities:

\[
f_{\rm DM}^{\max}(0.01)=0.07488,
\qquad
f_{\rm DM}^{\max}(0.03)=0.0003064.
\]

The production code explicitly counts these cases at lines 964–968.

The correct conclusion is that **the perturbed FS22 scenario and ballistic capture remove the exclusion across the sampled grid, while baseline FS22 retains two conditional exclusions.**

The revised gas-state consistency itself checks out.

---

# 5. SPARC × Bouquin+2018 — the decisive statistical problem

## 5.1 Independent reconstruction of the estimator

I recovered 62 matched galaxies, 34 selected dwarfs and 1,056 radial measurements.

Both implemented passbands return exactly 1 CU for a uniform 1 CU input.

| Response | Unit-input output | Effective wavelength |
|---|---:|---:|
| `box268` | 1.000000 | 1528.000 Å |
| `morrissey07` | 1.000000 | 1536.604 Å |

The latter response is an analytic approximation implemented in N3-3 lines 342–359. Unit normalization is established. Equivalence to a tabulated measured instrument response is unestablished.

I independently reconstructed the projected per-galaxy statistics, normalized soft-capped weights and Wu variance.

| Model, 200 g | Independent \(U_{\rm pub}\) |
|---|---:|
| Closure I FZ08 unsuppressed, baseline | **0.000621079388** |
| FZ08, \(f_{\rm ion}=0.01\) | **0.0172450938** |
| FZ08, alternative bandpass | 0.000623302 |
| Closure I FS22 repaired, baseline | **0.247041855** |
| FS22, \(f_{\rm ion}=0.01\) | **2.751771834** |
| FS22, alternative bandpass | 0.249759911 |

The 14-variant FZ08 envelope is confirmed, subject to rounding. FS22 fails the corresponding robustness test.

The scientific advantage of the FZ08 calculation is its large conditional separation from unity. Its interpretation remains dependent on capture, radiation, gas and foreground assumptions.

## 5.2 KILL-6 — coherent-noise calibration

The estimator now correctly implements

\[
U_{\rm pub}=\max(0,\widehat\theta)
+t_{33,0.95}s_{\rm Wu}.
\]

Consequently,

\[
P_{\theta=0}(U_{\rm pub}\geq0)=1.
\]

The previous confusion between discovery false-positive probability and physical upper-limit coverage has been corrected.

I reproduce the submitted:

- 12 null-discovery checks spanning **3.67–6.50%**.
- Six physical interior-boundary checks spanning **93.50–97.00%**.
- Four of six two-sided Clopper–Pearson intervals containing 95%.

I additionally performed independent projected-Gaussian calculations using **30,000 fresh realizations per condition**, with seed 940207 and separately reconstructed estimator algebra.

| Model | Empirical-noise FPR | Long-correlation FPR | Empirical-noise coverage | Long-correlation coverage |
|---|---:|---:|---:|---:|
| FZ08, 200 g | 4.14% | 4.30% | 95.74% | 95.61% |
| FS22, 200 g | 4.68% | 4.64% | 95.30% | 95.25% |

**Conditional calibration under the prescribed Gaussian noise experiments is credible.**

The categorical claim of exact frequentist calibration remains unsupported.

## 5.3 Major adverse finding — omitted positive-projection foreground experiment

N3-3 lines 1198–1222 implement an additional experiment identified by the JSON field:

`part2_validation_and_kill7_negative_off_template.models.*.off_template_null_dusty_KS`

This experiment introduces a dusty, spatially structured star-formation foreground outside the fitted five-dimensional background basis, with true AQN amplitude equal to zero.

The results are in the authoritative JSON. They are absent from the principal report and the dossier's readiness assessment.

| Model | Submitted false detections | False-positive rate | Fraction exceeding score 3 |
|---|---:|---:|---:|
| FZ08 unsuppressed, 16.73 g | 600/600 | **100.00%** | 69.83% |
| FZ08 unsuppressed, 200 g | 600/600 | **100.00%** | 73.17% |
| FS22, 200 g | 569/600 | **94.83%** | 25.17% |
| Closure I consistent Bolt | 477/600 | 79.50% | 10.17% |
| Closure I consistent FZ | 382/600 | 63.67% | 4.67% |
| Closure II consistent Bolt | 593/600 | 98.83% | 45.83% |

My independent 30,000-realization experiment gives **99.963%** for FZ08 and **94.633%** for FS22.

These are simulated false-positive rates under the specified adverse foreground. They do not measure the actual frequency of such foreground contamination in the astronomical sample.

They establish that the submitted estimator can interpret plausible structured residuals as highly significant AQN signals.

Omitting this result while claiming successful foreground-related validation is a serious reporting deficiency.

## 5.4 KILL-7 — undercoverage at the physically relevant null

The published negative-projection results reproduce.

| 60% foreground stress | FZ08 coverage | FS22 coverage |
|---|---:|---:|
| Blitz–Rosolowsky | 503/600 = **83.83%** | 474/600 = **79.00%** |
| Dust attenuation gradient | 542/600 = 90.33% | 473/600 = **78.83%** |

The dossier misattributes the FS22 78.83% result to Blitz–Rosolowsky. It belongs to the dust-gradient experiment.

More importantly, the submitted defense of FZ08 emphasizes that \(P(U_{95}<1)=100\%\) in the adverse experiment.

That probability was evaluated at an injected true fraction of approximately \(0.000621\). It measures power against unity when the actual fraction is already extremely small.

I evaluated the missing experiment at **true \(f_{\rm DM}=1\)**.

| Independent experiment, 30,000 realizations | FZ08 | FS22 |
|---|---:|---:|
| Coverage at reported \(U_{\rm pub}\), 60% BR foreground | 84.37% | 76.94% |
| **Probability of incorrectly excluding true unity, 60% BR** | **15.58%** | **22.53%** |
| Probability of incorrectly excluding true unity, 60% dust | 8.62% | 20.95% |

The nominal 95% exclusion procedure should erroneously exclude a true value no more than approximately 5% of the time under the admitted generating assumptions.

The measured adverse-case failures are materially larger.

**Referee conclusion:** FZ08 retains a potentially valuable, highly sensitive conditional model test. A calibrated robust 95% astrophysical exclusion is unsupported by the submitted foreground experiments.

## 5.5 Remaining jackknife issue

The legacy adaptive estimator now genuinely recomputes its leverage cap within each deletion.

The new primary estimator fixes the full-sample 75th-percentile soft-cap parameter. Its algebra is valid conditional on those weights.

However, N3-3 lines 843–865 build the whitening covariance from measured FUV intensities. These weights are consequently not wholly independent of the observed response.

As a sensitivity diagnostic, I recomputed the soft-cap quantile inside each galaxy deletion, retaining the submitted Wu variance convention.

| Model | Published fixed-cap result | Recomputed-cap diagnostic |
|---|---:|---:|
| FZ08, 200 g | 0.000621079 | 0.000903368 |
| FS22, 200 g | 0.247042 | 0.270821 |

The FZ08 shift is **45.45%**.

This alternative calculation does not invalidate the conditional fixed-design estimator. It establishes that the distinction between fixed-design and fully refitted sampling uncertainty is material.

---

# 6. Galactic poles and X-ray catalogs

The independently reconstructed Murthy results agree with the submitted calculations.

| Quantity | Independent result |
|---|---:|
| Murthy+2010 catalog rows | 31,902 |
| Clean northern/southern samples | 343 / 374 |
| FUV medians | 329.98 / 360.715 CU |
| Unblocked Welch statistic | −6.416487 |
| Two-sided probability | \(2.74845\times10^{-10}\) |
| Equivalent Gaussian significance | **6.312342σ** |
| Twelve-sector statistic | **−2.849055** |
| Twelve-sector probability | **0.0110315** |

The aligned Murthy 2025 dust boxes also reproduce.

| Dust box | Grid points | \(p_{90}-p_{10}\) | Maximum minus minimum |
|---|---:|---:|---:|
| Full | 1,673 | 161.64 CU | 317.15 CU |
| Intermediate | 441 | 60.93 CU | 105.92 CU |
| Restricted | 165 | 30.92 CU | 73.51 CU |

The revised foreground-covariance interpretation is appropriate. A north–south difference cannot independently invalidate the isotropic component inferred in [Murthy et al. (2026)](https://arxiv.org/abs/2608.22231v2).

The X-ray catalog checks also reproduce:

- 12,247 Bulbul entries, 1,805 missing masses, 13 low-redshift missing-mass records, one Virgo boundary entry and 10,441 retained records.
- 888 Merloni rows corresponding to 847 unique sources.
- No cataloged source within 3 arcminutes of Leo T, with the nearest at approximately 6.0579 arcminutes.

The 10.71-count background estimate remains a diagnostic. The diffuse observational exclusions have been appropriately withdrawn.

---

# 7. White-dwarf physics

## 7.1 Independent mass-matched stellar structure

I implemented an independent integration using the dimensionless Fermi momentum as the thermodynamic coordinate, the submitted Coulomb-corrected equation of state and GR hydrostatic equilibrium.

| Quantity | Independent result |
|---|---:|
| Stellar mass | \(1.050000\,M_\odot\) |
| Central density | \(4.855189787\times10^7\ \mathrm{g\,cm^{-3}}\) |
| Central column | \(8.312906337\times10^{15}\ \mathrm{g\,cm^{-2}}\) |
| Radius | 4,993.69 km |
| Conditional submitted mass floor, \(f_{\rm dep}=0.58\) | **\(3.3156002\times10^7\) g** |

The original stellar mass mismatch is closed.

The final line uses the submitted four-anchor ignition prescription. Its designation as a directly calculated PDE mass floor is inaccurate.

## 7.2 KILL-1 — O/Ne and the isochoric approximation

I confirm the pressure ratios at \(10^7\,\mathrm{g\,cm^{-3}}\).

| Temperature | \(P_{\rm rad}/P_{\rm deg}\) | Including thermal electron–positron excess |
|---|---:|---:|
| 5.5 GK | 2.7278 | 6.525 |
| 6.5 GK | 5.3212 | 12.948 |

The isochoric approximation fails decisively in these cases.

At \(10^9\,\mathrm{g\,cm^{-3}}\), I recover the extreme temperature sensitivity.

| Calculation | O/Ne-to-C/O ratio at 4.5 GK | Ratio at 10 GK |
|---|---:|---:|
| N3-2, 32 radial cells | 1,942.14 | 1.05487 |
| N3-5, 44 radial cells | 1,936.96 | 1.05324 |
| My 64-cell calculation | **1,933.42** | **1.0528** |

The original exact 560-fold bias has been successfully withdrawn. The qualitative warning is well supported.

### The C/O calculation has its own validity problem

N3-2 line 1283 defines isochoric validity using

\[
P_{\rm rad}/P_{\rm deg}<0.5.
\]

Line 1712 describes the C/O calculation as isochorically valid over \(10^7\)–\(10^{10}\,\mathrm{g\,cm^{-3}}\).

Yet at \(10^7\,\mathrm{g\,cm^{-3}}\) and 4.3 GK, the report itself gives

\[
P_{\rm rad}/P_{\rm deg}=1.019.
\]

Including thermal electron–positron pressure gives approximately 2.647.

At the matched \(1.05\,M_\odot\) central density, photons alone give approximately 0.109. Including the thermal electron–positron excess raises the diagnostic to approximately 0.551.

The physical validity concern extends into the C/O calculation used to support the production constraints.

## 7.3 KILL-2 — conditional survival theorem

The conditional theorem has a defensible mathematical core.

Under H1 and H2,

\[
\frac{dR}{d\Sigma}
=-\frac{f_{\rm ann}}{4\rho_N}.
\]

Define

\[
x=\frac{R_c}{R_0},\qquad
\bar f=\frac{1}{\Sigma_c}
\int_0^{\Sigma_c}f_{\rm ann}\,d\Sigma.
\]

For a surviving object, the central deposition rate under H4 satisfies

\[
D_c=
\frac{6f_{\rm dep}c^2\rho_cM_0}{\Sigma_c}
\frac{f_c}{\bar f}
x^2(1-x).
\]

A non-increasing annihilation efficiency implies \(f_c\leq\bar f\).

Moreover,

\[
\max_{0\leq x\leq1} x^2(1-x)=\frac4{27}.
\]

This implies that the submitted central necessary mass inequality is conservative. Under the same monotonic assumptions and central pointwise threshold, it can be strengthened by \(27/4\), giving approximately

\[
\boxed{M_0\gtrsim2.238\times10^8\ \mathrm g}
\]

for the specified \(1.05\,M_\odot\), \(f_{\rm dep}=0.58\) example.

Two manuscript corrections follow.

1. **H3 is sufficient. Its stated strict necessity is false.** The weaker condition \(f_c\leq\bar f\) already suffices for the strengthened inequality.
2. The derivation concerns central deposition. Establishing a global no-ignition result requires controlling possible ignition throughout the trajectory.

### Independent crust-drag counterexample

Using a separately integrated stellar profile and drag trajectory:

| Initial mass and switch | Entry speed | Local deposition / threshold |
|---|---:|---:|
| \(10^4\) g, \(0.5\rho_c\) | 22.619 km/s | 0.7505 |
| \(10^4\) g, \(0.9\rho_c\) | 12.23 km/s | 6.176 |
| \(10^6\) g, \(0.5\rho_c\) | **48.892 km/s** | **16.3805** |

For the \(10^6\) g example I independently obtain an ablation distance of approximately 506.75 m after entering the high-coupling region.

**The counterexample is valid against the former universal argument.** It demonstrates penetration to the switch and local threshold crossing under the prescribed model.

It does not demonstrate survival to the stellar center or successful hydrodynamic detonation.

## 7.4 Pion stopping and EM containment

N3-2 lines 1410–1438 contain genuine Bethe–Bloch integration, a nuclear interaction estimate and an electromagnetic shower-length model.

I confirm:

- \(R_{\rm trig}/L_{95,\rm EM}\) approximately 938–3,107.
- Central deposition fractions approximately 0.90855 and 0.60570 under the two assumed axion partitions.

This is an improvement over the previous literal 0.58 assumption.

The following physical inputs remain prescribed:

- Escaping particle spectrum and energy partition.
- Charged-pion interaction and branching approximations.
- Conversion of internal color-superconducting excitations into escaping particles.
- Electromagnetic containment functional form.

In particular, the adopted expression \(1-\exp(-R/L_{95})\) gives 63.2% containment at \(R=L_{95}\), despite the parameter's 95% designation. The numerical effect here is negligible because the reported ratios are very large.

The uncomputed surface-conversion physics remains consequential. The results establish strong containment for the chosen standard-particle proxy.

**Defect #26 remains a blocker for a first-principles AQN deposition claim.**

## 7.5 The PDE and production exclusions remain disconnected

The cylindrical BDF reaction–diffusion calculation is genuine. The production ignition function at N3-2 lines 1442–1448 continues to interpolate four input numbers:

\[
3.86\times10^{22},\
9.06\times10^{19},\
5.91\times10^{18},\
2.42\times10^{17}
\quad \mathrm{erg\,cm^{-1}}.
\]

The threshold used for the survival theorem, chord calculations and adaptive anti-Macro calculation remains this interpolated function.

At the matched central density:

| Threshold | \(dE/dx\) |
|---|---:|
| Newly solved C/O PDE | \(7.7942\times10^{20}\) erg/cm |
| Production interpolation | \(6.0567\times10^{20}\) erg/cm |
| Ratio | **1.28687** |

Using the computed PDE threshold in the same original mass-floor formula would yield approximately \(4.267\times10^7\) g.

The conversion from the published trigger-length treatment in [Fedderke et al.](https://arxiv.org/pdf/1911.08883#page=7) to the submitted four numerical anchors also requires explicit documentation.

The registry's characterization of #27 as completely verified is premature.

---

# 8. White-dwarf catalogs, convergence and statistical inference

## 8.1 KILL-3 — corrected OB24 columns

Both corrected mass-age pairs are confirmed directly from the catalog.

| Star | Original mass | Corrected mass | Corrected age | Submitted \(\sigma_{\min}\) at \(10^{18}\) g |
|---|---:|---:|---:|---:|
| WDJ072251.38−304234.38 | 0.950 | **1.014** | **9.01 Gyr** | \(2.1596\times10^{-5}\) cm² |
| WDJ131924.74−214754.87 | 0.989 | **0.987** | **6.33 Gyr** | \(4.3920\times10^{-5}\) cm² |

Independent continuous-profile, weak-drag cross-checks give \(2.15899\times10^{-5}\) and \(4.39072\times10^{-5}\,\mathrm{cm^2}\).

The numerical repair is convincing.

The designation of Tier A as an **unconditional ascertainment-free limit**, particularly in N3-6 report line 37, remains unjustified. Individual survival calculations still depend on star selection, age, composition, encounter history and the assumed probability of destruction.

## 8.2 GF21 composition and Q-branch

| Catalog audit | Independent result |
|---|---:|
| Nominal candidate sample | 4,639 |
| Cross \(1.05\,M_\odot\) at \(+1\sigma\) | 4,290 |
| Better He-atmosphere fit | 1,219 |
| Hot extrapolated objects | 60 |
| Strict guarded subset | 305 |
| Q-branch mass window | 2,455 |
| Specified CMD strip | 1,076 |
| **Exact strip fraction** | **43.8289%** |
| Nominal sample after CMD removal | 3,032 |

The earlier Q-branch numerical error is closed.

Three of the guarded objects lack the necessary helium comparison for a positive claim that hydrogen is the better atmospheric fit. More generally, the mass cut and atmospheric fit cannot verify core composition.

The Tier-B age calibration still uses uncorrected OB24 mass and temperature against corrected age. My alternative corrected-column refit changes the calibration sample from 92 to 102 stars and the nominal summed age from approximately 10,858.23 to 10,810.43 Gyr. The aggregate difference is modest, but the intended mapping needs justification.

## 8.3 Independent extension of chord convergence

The advertised 40-versus-64-bin result is correct.

I continued the same production chord methodology to finer mass discretizations and an individual-star evaluation.

| Stellar mass discretization | \(\sigma_{\min}(10^{18}\,\mathrm g)\), cm² |
|---|---:|
| 40 bins | \(8.27699\times10^{-6}\) |
| 64 bins | \(8.17249\times10^{-6}\) |
| 160 bins | \(8.07243\times10^{-6}\) |
| 320 bins | \(8.04594\times10^{-6}\) |
| **Individual stellar masses** | **\(8.03091\times10^{-6}\)** |

The 40-bin estimate lies approximately **3.06% above the individual-star calculation**.

At the exclusion crossing, the binned calculation is dominated by one occupied mass bin. Eleven individual stars contribute in the unbinned calculation.

The maximum-mass reach is more stable, approximately \(3.515\times10^{23}\) g.

The original 27% convergence defect has been substantially reduced. The residual numerical uncertainty should be included in the published constraint.

## 8.4 Adaptive anti-Macro onset

Adaptive integration and event detection are implemented. The earlier 90-step failure is repaired.

| Mass | Independent assessment |
|---|---|
| \(10^{13}\) g | No ignition in the submitted model |
| \(2\times10^{13}\) g | Five of sixteen mass bins already active in my intermediate-mass check |
| \(3\times10^{13}\) g | Submitted \(f_{\rm DM}^{95}=2.8438\times10^{-10}\), independently supported |
| \(10^{14}\) g | \(2.9500\times10^{-10}\), confirmed |

The \(3\times10^{13}\) g point is the first nonzero sampled production point. Treating it as the exact onset is incorrect.

The onset also depends strongly on the imposed minimum ignition density of \(5\times10^6\,\mathrm{g\,cm^{-3}}\).

In a sensitivity experiment changing only that floor to \(10^7\,\mathrm{g\,cm^{-3}}\), the modeled sensitivity at both \(3\times10^{13}\) and \(10^{14}\) g disappeared.

This experiment exposes model dependence. It does not establish that the alternative floor is physically correct.

## 8.5 Matched-estimator calibration remains insufficient

I reproduce the common nuisance-marginalized threshold

\[
\mu_{95}=3.21386578655.
\]

The submitted boundary simulations give:

| Channel | Coverage |
|---|---:|
| Elastic | 574/600 = 95.67% |
| Anti-Macro | 566/600 = 94.33% |

The corrected belt is genuinely shared with production.

However, N3-2 lines 1916–1924 specify

\[
f_\star=1.0001\frac{\mu_{95}}{E},
\]

followed by

\[
N\sim\operatorname{Poisson}(f_\star E\nu)
=\operatorname{Poisson}(1.0001\mu_{95}\nu).
\]

The entire exposure cancels.

The coverage event reduces to

\[
\frac{\mu_{95}(N)}{E}\geq f_\star
\quad\Longleftrightarrow\quad N\geq1.
\]

I verified the cancellation numerically using 60,000 common-seed realizations for each exposure.

| Exposure supplied | Successful coverage trials |
|---:|---:|
| 1 | 57,041/60,000 |
| 1,129,556.15 | 57,041/60,000 |
| 10,894,424,919.37 | 57,041/60,000 |
| \(10^{30}\) | 57,041/60,000 |

The experiment validates the chosen marginal Poisson belt near its zero-event boundary.

It supplies no empirical validation of mass selection, age inference, trajectory integration, encounter exposure or historical survival sampling.

The disclosed fixed-nuisance coverage of approximately 89.46% at \(\nu=0.7\) is also confirmed.

**The production-belt mismatch is fixed. The broader Round-1 calibration objection remains.**

---

# 9. Independent engineering negative controls

## 9.1 Dossier-builder corruption experiments

The builder's eight supplied negative controls all passed.

I independently constructed nine additional tests using deep-copied in-memory scientific output dictionaries. I changed individual underlying measurements or simulation results while leaving their cached summary fields unchanged wherever applicable.

Each test was passed through the actual `render_dossier_from_data` function.

| Injected corruption | Overall gate | Dossier text unchanged |
|---|---|---|
| Central density changed to \(3.87\times10^7\) | Rejected | No |
| Baseline FZ08 limit changed to 2.5 | Rejected | No |
| FZ08 \(f_{\rm ion}=0.01\) systematic changed to 2.5 | **Passed** | **Yes** |
| Perturbed Leo T FS22 sensitivity changed to 0.1 | **Passed** | **Yes** |
| FZ08 empirical coverage changed from 581/600 to 0/600 | **Passed** | **Yes** |
| FS22 10 eV conservation error changed to \(7\times10^{-4}\) | **Passed** | **Yes** |
| Picker first stellar age changed to 123 Gyr | **Passed** | **Yes** |
| Anti-Macro \(3\times10^{13}\) g event count changed to zero | **Passed** | **Yes** |
| Conditional WD minimum mass changed to 1 g | **Passed** | No |

### Result

- **Independent controls detected: 2/9**
- **Corruptions accepted: 7/9**
- **Corruptions producing byte-identical Markdown: 6/9**

The builder checks selected stored summaries at lines 129–201. Several scientific assertions are encoded as literal prose. The 15-cell test uses string presence rather than a comprehensive numerical comparison with the underlying arrays.

These experiments leave the original SHA-256 receipts intact. They test the semantic integrity of reconstruction after the authenticated inputs have been loaded.

The hash checks themselves passed.

## 9.2 Independent attack on N3-5 report verification

I changed all eleven occurrences of `6.211e-04` in the in-memory N3-3 report to `0.000e+00`.

N3-5 returned:

- 305/305 checked cells.
- Zero mismatches.
- PASS.

The absolute numerical tolerance used for these comparisons permits an error larger than the entire stated FZ08 limit.

Thus the claim that 462 successfully parsed cells establish zero numerical drift is overstated.

## 9.3 Standalone isolation

| Component | Actual dependency assessment |
|---|---|
| N3-2 | Production calculations successfully reconstructed from raw data without cross-seat or old-wave imports. Records raw hashes but does not independently enforce the entire raw manifest. |
| N3-3 | Raw-data reconstruction succeeds with manifest verification. Retains an absolute workspace path. |
| N3-4 | Imports `aqn_data_loader`, `wave3_redteam_prearm` and `wave3_aqn_rebuild`. Reads older Wave-3 products. |
| N3-5 | Requires twelve historical Seat-5 artifacts for V1 and dynamically loads production implementations for certain tests. |
| N3-6 | Requires seven historical Seat-6 artifacts and uses a pre-dossier readiness check. |
| Dossier builder | Depends on seat outputs, including their stored summaries. |

The strongest standalone claim in dossier line 6 is false.

The raw-data manifest also lacks individual retrieval timestamps. Eleven of thirteen TSV files contain a `request_date` string. The combined Bouquin radial-profile and Merloni target-field TSVs do not.

---

# 10. Complete one-to-one Round-1 closure audit

The following classifications distinguish actual repair, withdrawal, conditional narrowing and unresolved defects.

## 10.1 Physics, Leo T and radiation — #1–#11

| # | Severity | R2 disposition | Independent finding |
|---|---|---|---|
| 1 | **BLOCKER** | **Scoped, open physics** | Capture alternatives are correctly bracketed. Physical collection under Closure I remains unestablished. |
| 2 | Major | **Closed** | Magnetic sign corrected. Independent complex-Mie comparison succeeds. Precision wording requires correction. |
| 3 | Major | **Closed** | Both implementations meet the requested spectral accounting tolerance. |
| 4 | Major | **Closed** | Self-consistent 863.36-fold EUV suppression independently recovered. |
| 5 | Major | **Partial** | Gould and \(c_1\) calculations corrected. Dossier line 25 incorrectly attributes the +3.614% correction to the Gould integral itself. |
| 6 | Minor | **Closed** | Universal extinction removed. Nonzero DDO154 FUV fraction of approximately 0.003633 confirmed. |
| 7 | **BLOCKER** | **Withdrawn** | Previous Leo T frequentist limit removed. Fixed-nuisance failures of 146/300 and 238/300 reproduce. |
| 8 | Major | **Closed calculation** | Consistent gas states implemented. The new claim that only FZ08 excludes unity contradicts the baseline FS22 table. |
| 9 | Major | **Partial** | Energy-dependent deposition and optical depth improve the calculation. Equilibrium ionization remains unresolved. The dossier's stated ±30% heating-efficiency audit lacks a corresponding demonstrated experiment. |
| 10 | Major | **Closed** | \(F_{\rm anti}=0.6\) is consistent across the relevant radiation and annihilating-Macro production calculations. |
| 11 | Major | **Closed within scope** | Common mass sweep completed. Interpretation remains a conditional model comparison. |

For #5, the independently recovered values are

\[
I_{\rm Gould}=59.963278319716,\qquad
I_{\rm pw}=62.168476010626.
\]

The piecewise integral exceeds 60 by 3.61413% and the Gould integral by 3.67758%. The Gould integral itself is approximately 0.0612% below 60.

The consistent FZ/Boltzmann comparison of 1.6530 at 1 eV also checks out.

## 10.2 SPARC, foregrounds and observational inference — #12–#22

| # | Severity | R2 disposition | Independent finding |
|---|---|---|---|
| 12 | **BLOCKER** | **Closed** | Clamped upper limit, null discovery size and interior coverage correctly separated. |
| 13 | Major | **Partial — consequential** | Independent streams and physical injection boundaries improve calibration. Observed covariance, sample and templates remain fixed. The omitted dusty-foreground failure prevents full closure. |
| 14 | Major | **Partial** | Legacy cap refitting is real. Primary design weights remain conditional on full-sample regularization and measured photometry. |
| 15 | Major | **Open — consequential** | Gas-richness subsets and dual passbands verified. Radial HI remains modeled. Structured foregrounds cause severe false detections and undercoverage. |
| 16 | Major | **Closed by narrowing** | Murthy refutation removed. Spatially blocked result independently reproduced. |
| 17 | Minor | **Closed** | Both dust-spread definitions and all three parameter boxes agree. |
| 18 | **BLOCKER** | **Withdrawn** | Leo T diffuse X-ray inference removed. No replacement observational likelihood. |
| 19 | **BLOCKER** | **Withdrawn** | Fornax catalog-background inference removed. |
| 20 | Major | **Withdrawn** | Nonlinear Fornax stress test no longer supports a constraint. |
| 21 | Major | **Closed** | Correct incomplete-gamma spectral fraction independently verified. |
| 22 | Minor | **Closed** | Catalog counts, missing masses, Virgo boundary and source deduplication verified. |

## 10.3 White dwarfs — #23–#34

| # | Severity | R2 disposition | Independent finding |
|---|---|---|---|
| 23 | **BLOCKER** | **Withdrawn and replaced** | Exact 560-fold claim gone. Temperature-dependent exploratory warning is supported. |
| 24 | Major | **Closed** | Stellar mass, central density and column independently recovered. |
| 25 | **BLOCKER** | **Partial** | Universal theorem withdrawn. Conditional central inequality survives. H3 necessity and whole-trajectory implications remain overstated. |
| 26 | **BLOCKER** | **Open** | Standard-pion stopping proxy implemented. Escaping CSC spectrum and physical deposition partition remain uncomputed. |
| 27 | Major | **Partial — consequential** | Genuine PDE exists. Production thresholds remain four-point interpolation, with additional low-density validity problems. |
| 28 | **BLOCKER** | **Open** | Tier-B historical risk set remains absent. Tier-A catalog repair succeeds, but unconditional ascertainment-free wording is unsupported. |
| 29 | Major | **Partial** | Nominal candidate qualification and strict subset implemented. Individual core composition remains uncertain. |
| 30 | Major | **Closed** | Exact \(1076/2455=43.8289\%\) verified. This establishes strip occupancy alone. |
| 31 | Major | **Partial** | Published 1.28% comparison correct. Individual-mass evaluation reveals approximately 3.06% remaining discretization error. |
| 32 | Major | **Substantially closed numerically** | Adaptive events repair the old stepping failure. Exact onset and minimum-density dependence remain unsettled. |
| 33 | **BLOCKER** | **Partial** | Production belt matched. Exposure cancellation prevents the simulation from validating the full estimator. |
| 34 | Major | **Closed factual correction** | Picker ages and conservative single-object criterion corrected. Comparative exposure multipliers withdrawn. |

## 10.4 Literature, engineering and audit integrity — #35–#40

| # | Severity | R2 disposition | Independent finding |
|---|---|---|---|
| 35 | Major | **Partial** | All five missing papers included. Substantive equation-level positioning remains incomplete. |
| 36 | Minor | **Partial** | Initial posting and audited revision dates separated. Two journal-status entries remain demonstrably wrong. |
| 37 | **BLOCKER** | **Partial** | N3-2 and N3-3 production isolation succeeds. The complete five-seat package still depends on historical files. |
| 38 | **BLOCKER** | **Partial** | Universal precision declaration removed. Original locked precision is unmet, and independent negative controls expose verification weaknesses. |
| 39 | Major | **Open** | Real scratch calculations exist. Two published constraint curves under matched inputs and error budgets remain unestablished. |
| 40 | Major | **Closed disclosure, unmet original gate** | N3-6 honestly identifies itself as unblinded. No independent anonymized assessment was performed. |

### Blocker disposition

Of the 12 original blocker headings:

- **One is cleanly repaired** — #12.
- **Four are removed through withdrawal or replacement** — #7, #18, #19, #23.
- **Five are partially repaired or conditionally scoped** — #1, #25, #33, #37, #38.
- **Two remain directly open** — #26, #28.

The three newly consequential findings concerning foreground stress, production PDE use and dossier verification must also be resolved before journal submission.

---

# 11. Literature and independent benchmark assessment

## 11.1 Five missing references

All five requested records are present.

| Reference | Inclusion | Remaining attribution issue |
|---|---|---|
| [Wadekar & Farrar](https://arxiv.org/abs/1903.12190v3) | Confirmed | Establish the relationship to established dwarf-gas calorimetry. |
| [Wadekar & Wang](https://arxiv.org/abs/2111.08025v2) | Confirmed | Compare deposition and heating assumptions explicitly. |
| [Graham et al.](https://arxiv.org/abs/1805.07381v2) | Confirmed | Establish the relationship to existing WD ignition and transport analyses. |
| [Raj](https://arxiv.org/abs/2306.14981v2) | Confirmed | Compare composition, ignition and survival likelihood assumptions. |
| [Tubín-Arenas et al.](https://arxiv.org/abs/2401.17305v1) | Confirmed | Explain the limits of applying the available X-ray products to diffuse sources. |

The bibliography is improved. The dossier's claim of completeness remains excessive. Several foundational papers used directly in the numerical calculations lack full entries, and registry rows #35–#36 still carry `PENDING_R2_DOSSIER` status.

## 11.2 Dates and journal status

I verified the initial-posting versus audited-version date distinction for the ten listed arXiv records.

Two publications are incorrectly characterized as preprints on the basis of absent arXiv `journal_ref` metadata.

- Raj was published in [Physical Review D 109, 123020 (2024)](https://journals.aps.org/prd/abstract/10.1103/PhysRevD.109.123020).
- Tubín-Arenas et al. was published in [Astronomy & Astrophysics 682, A35 (2024)](https://www.aanda.org/articles/aa/pdf/2024/02/aa46773-23.pdf).

Absence of an arXiv journal-reference field is insufficient evidence of preprint-only status.

## 11.3 Scratch benchmarks

### Wadekar & Wang 2023

The six-dimensional Monte Carlo and its analytic Maxwellian energy-transfer expression agree at approximately \(2.598\times10^{-3}\).

I recover the submitted conditional values of approximately 3.145 and 1.271 \(\mathrm{cm^2\,g^{-1}}\).

However, [Wadekar & Wang, Eq. (18)](https://arxiv.org/pdf/2211.07668#page=8) uses a spatial heating calculation. The submission checks its own homogeneous energy-exchange implementation against its corresponding analytic expression.

That is useful internal validation. A matched reproduction of the published constraint remains outstanding.

### Majidi et al. 2024

The neutral equilibrium calculation verifies the \(4/17\) temperature scaling to approximately \(2\times10^{-15}\), consistent with the model structure in [Majidi et al., Eqs. (3.5)–(3.6)](https://arxiv.org/pdf/2406.12122#page=9).

This establishes an algebraic limiting-case check. The numerical solution and analytic comparison share the same physical normalization.

### Picker et al. 2026

I independently confirm the nine ages in [Picker et al., Table I](https://arxiv.org/pdf/2609.05626#page=3):

\[
7.720+6.651+4.200+3.860+3.507+
3.396+3.390+3.360+3.112
=\boxed{39.196\ \mathrm{Gyr}}.
\]

Their conservative individual-star comparison uses approximately three Gyr and 2.3 expected destructive encounters.

The corrected factual description is accepted.

Using these ages and a separately implemented encounter model does not establish that the original published exclusion curve has been reproduced.

**G4 remains unmet under its original requirement of two independently regenerated literature benchmarks with matched inputs and documented numerical errors.**

---

# 12. N3-6 audit independence

The new audit explicitly describes its review mode as unblinded.

N3-6 lines 1006–1016 assign

\[
19+17+20+21=77.
\]

The prior Boolean-derived scoring procedure has been removed.

I accept the improvement in disclosure.

The score is nevertheless a manually specified internal assessment. It cannot satisfy the previous anonymized independent-review requirement or establish the dossier's description of the procedure as “non-gameable.”

The pre-audit also checks for the dossier under a different directory from the actual builder output, which helps explain the retained `HOLD_PENDING_WAVE3B_DOSSIER_BUILD` state.

The authenticated final dossier exists. Its existence does not retrospectively convert the earlier unblinded audit into an independent final gate.

---

# 13. Publication recommendation

## Paper A — AQN radiation and external-dwarf phenomenology

**Recommended first submission.**

**Suggested title**

*Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget Constraints from Ultraviolet Observations of Nearby Dwarf Galaxies*

**Realistic target:** JCAP, with PRD also plausible after the statistical issues are addressed.

The strongest elements are:

1. Corrected electrosphere radiation calculations.
2. Self-consistent FS22 thermal feedback.
3. Common mass and antimatter-fraction conventions.
4. Real SPARC × Bouquin surface-brightness measurements.
5. Explicit demonstration of sensitivity to the assumed capture prescription.
6. Quantitative identification of foreground degeneracies.

The paper should present the foreground failures prominently. The existing positive- and negative-projection stress tests already support a scientifically useful discussion of identifiability.

Before claiming calibrated astrophysical exclusions, the authors must either incorporate these foreground variations into the actual inference and demonstrate coverage, or restrict the published outputs to conditional sensitivities.

The large FZ08 separation from unity makes this the strongest research direction in the submission.

## Paper B — WD penetration, ablation and survival

**Develop separately.**

**Suggested title**

*Conditional Ignition and Survival Bounds for Annihilating Macroscopic Dark Matter in Mass-Matched White Dwarfs*

**Realistic target:** PRD for the microphysical and mathematical argument, or ApJ for a sufficiently developed stellar and population analysis.

The manuscript should concentrate on:

- The corrected conditional central-deposition inequality.
- The explicit coupling-transition counterexample.
- Mass-matched stellar structure.
- Controlled numerical penetration and ablation calculations.
- The relationship between ignition prescriptions and survival inference.

The remaining publication requirements are substantial:

1. Derive the theorem over its precise domain and remove the incorrect strict-necessity assertion.
2. Establish physically applicable ignition thresholds across the production density interval.
3. Propagate the selected PDE or validated literature thresholds through the actual exclusion calculation.
4. Establish a defensible deposition uncertainty model.
5. Develop a survival likelihood with an explicit sampling interpretation.
6. Validate the complete estimator under independently generated catalogs and nuisance realizations.

The present WD work supports a conditional methods study. The claimed general population limits remain premature.

## Material that should remain outside both main papers

- Withdrawn diffuse eROSITA limits.
- Unsupported exposure-improvement factors.
- Global-first or complete-priority declarations.
- Internal readiness scores and audit governance history.
- Precision O/Ne exclusions.
- Claims that the Galactic-pole diagnostic refutes Murthy et al.

---

# 14. Final editorial judgment

**Final independent score: 62/100. Improvement over Round 1: +21 points.**

The principal scientific accomplishment of Wave-3B is that several previously incorrect calculations are now independently reproducible and physically interpretable within explicitly identified assumptions.

The principal remaining weakness is the gap between numerical correctness and the strength of the published scientific claims.

In particular:

- The **863.36-fold self-consistent EUV suppression survives**.
- The **conditional SPARC FZ08 sensitivity survives**.
- The **mass-matched WD structure survives**.
- The **piecewise-coupling counterexample survives**.
- The **robust frequentist SPARC exclusion remains unestablished**.
- The **first-principles WD deposition and population-exclusion claims remain unestablished**.
- The **complete independent readiness certification fails adversarial verification**.

I would reject the current unified submission at PRD or JCAP. I would encourage a focused radiation and external-dwarf resubmission once the foreground inference and reporting defects are resolved.

**The project has crossed the threshold from a largely compromised constraint compilation to a credible research program containing several defensible results. It has not yet crossed the threshold for acceptance of the submitted manuscript.**