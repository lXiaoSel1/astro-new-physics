# Independent Referee Report — Topic N3, Round 3

**Paper A — *Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget Constraints from Ultraviolet Observations of Nearby Dwarf Galaxies***

**Review date** 31 December 2026  
**Review standard** Independent adversarial assessment, zero future credit  
**Primary target** JCAP  
**Secondary target** Physical Review D

---

# 1. Executive scoreboard

## **Final score — 72 / 100**

**Improvement over Round 2 — +10 points**

| Dimension | Round 2 | Round 3 | Change |
|---|---:|---:|---:|
| Physics and microphysics | 16/25 | **20/25** | +4 |
| Real-data and observational reach | 16/25 | **19/25** | +3 |
| Statistical calibration and verification | 13/25 | **15/25** | +2 |
| Priority, honesty and reproducibility | 17/25 | **18/25** | +1 |
| **Total** | **62/100** | **72/100** | **+10** |

The comparison requires one qualification. Round 2 evaluated the unified submission. Round 3 evaluates the deliberately narrower Paper A. Some improvement comes from removing scientifically unresolved material.

### Editorial recommendation

| Journal | Decision |
|---|---|
| **JCAP** | **MAJOR REVISION** |
| **Physical Review D** | **MAJOR REVISION** |

I would invite a substantially revised submission. I would not recommend acceptance or minor revision of the current package.

The split recommended in Round 2 was scientifically justified. The focused research question is coherent, the radiation calculation is substantially stronger, the foreground failures are now visible, and the central numerical results are reproducible.

However, my independent attacks uncovered **two new consequential statistical defects**.

1. **Changing the units of a foreground column changes whether FS22 excludes unity.** The underlying physical foreground space is unchanged. The numerical rank selection changes.
2. **Recomputing the primary measured-flux covariance under repeated synthetic observations approximately doubles the FZ08 erroneous-exclusion probability, from 4.96% to 10.48%, even with a foreground contained in the fitted basis.**

I also found a substantive literature-benchmark attribution error, a surviving historical-file dependency, and multiple semantic corruptions accepted by both verification systems.

These findings invalidate the dossier's declaration that all Paper A defects are closed.

## 1.1 Headline findings

| Claim | Independent verdict |
|---|---|
| All 18 authoritative receipts | **PASS** |
| All 17 raw datasets | **PASS** |
| Strict JSON and duplicate-key checks on delivered files | **PASS** |
| Zero cross-seat or historical-wave Python imports | **PASS** |
| Zero hardcoded drive paths | **PASS** |
| Complete historical-file independence | **FAIL** |
| White-dwarf scientific claims excluded | **PASS** |
| Withdrawn diffuse eROSITA exclusions absent | **PASS** |
| Internal N3-6 readiness score omitted | **PASS** |
| Full complex-index BH Mie in N3-2 | **PASS** |
| Claimed full-range Mie precision | **PARTIAL — shared truncation** |
| Spectral energy conservation | **PASS** |
| 863.3619-fold EUV suppression | **PASS** |
| Leo T conditional exclusion counts | **PASS** |
| Deterministic heating-efficiency sweep | **PASS** |
| SPARC matching and numerical limits | **PASS** |
| Previously omitted foreground failures | **PASS — disclosed** |
| B10 conditional simulation results | **PASS — reproduced** |
| B10 calibrated physical inference | **FAIL** |
| Matched published WW23/WF21 benchmark | **FAIL** |
| Hardened N3-5 semantic validation | **PARTIAL** |
| Dossier raw-leaf certification | **FAIL** |
| Bibliographic identities and corrected journal assignments | **Substantially verified** |
| Complete live Crossref re-query | **Unverified — access unavailable** |

---

# 2. Artifact authentication, isolation and numerical replay

## 2.1 Execution discipline

I used the specified `.venv-astro\Scripts\python.exe` with `-B`, disabled bytecode creation, disabled GPU visibility, and set all four requested thread variables to two.

| Execution property | Observed |
|---|---|
| Python | 3.12.10 |
| NumPy | 2.6.0 |
| SciPy | 1.18.1 |
| pandas | 3.1.2 |
| GPU | None |
| Largest reported individual Python peak RSS | 213.34 MiB |
| Workspace writes | **None** |
| Numerical mutations | In-memory copies only |
| Final receipt recheck | **Passed** |

I executed the computational portions of the production programs without invoking their file-writing entry points. The independent engineering review additionally examined the actual source and current artifacts.

No referee-report file has been written, in accordance with the read-only requirement.

## 2.2 Complete 18-file authentication

For the following table, paths beginning with `N3/` refer to `nobel-N3-aqn-skymaps/`.

Every comparison used the complete SHA-256 digest. All byte counts and digests matched.

| # | Artifact | Bytes | Verified SHA-256 |
|---:|---|---:|---|
| 1 | `synthesis/N3_PAPERA_CODEX_R3_SUBMISSION_DOSSIER.md` | 12,953 | `9a3358cf6c9c613fd1451f74d34ca23a943ffc0d02c64e8c6e89ac9a1f647055` |
| 2 | `synthesis/N3_PAPERA_CODEX_R3_MANIFEST.json` | 13,700 | `57fddd2b2f0a1113ad82d49e6db4defb08501bb35e8f83ff3bf440ff9f7f0e86` |
| 3 | `N3/synthesis/build_n3_paperA_r3_dossier.py` | 51,634 | `41cecd219daf6a60e42423d196a7380bf1c44b6976f8d94707c6fb87e8d0e8b6` |
| 4 | `N3/synthesis/wave4_paperA_citations.json` | 11,394 | `bcdf2a4e009b9e7ca04210198c98967d82caf7ec04d79b4f9c19133a2a3ad63c` |
| 5 | `synthesis/codex_audit_N3_round2_gpt63_astra_max_20261231.md` | 51,688 | `95ee97c9c04c4e664a0170efda874d60f00828d7b0ae197680bc6078ff1537f1` |
| 6 | `N3/data/manifest.json` | 15,238 | `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3` |
| 7 | `seat-2/wave4_paperA_radiation.py` | 108,289 | `0975c94f1bdc17fc3efdc633233fc1c3fa77c260ba2efa735edd4b91cdb9d174` |
| 8 | `seat-2/wave4_paperA_radiation.json` | 64,836 | `a027e9a2ced431c89340500d113f39be003119e2cbf48f8f32b10040fa0761ba` |
| 9 | `seat-2/wave4_paperA_radiation.md` | 14,563 | `4fb928293d76ed75881ab5d8f4c09a369a06514d6c2c20ade4bee991a571340c` |
| 10 | `seat-3/wave4_paperA_sparc.py` | 125,943 | `a33c028d8c67ae39158f0bd054f1f2a3976401ff7e0c4a61b95b8e8dfe9cd6b3` |
| 11 | `seat-3/wave4_paperA_sparc.json` | 216,405 | `4d882aa1066f3d5589031db04bfbde2a7418d967d3ac1f4c87b4ac466285051b` |
| 12 | `seat-3/wave4_paperA_sparc.md` | 19,043 | `a01f7bb6b07b2e8540cb4ad8349bdc43f3ae4e7df84a405402ac4488b2877d5a` |
| 13 | `seat-4/wave4_paperA_redteam.py` | 127,375 | `062dec1de6668fb6e6a697c3a72e1fa71407e631729c3a5078fc7f5e699e745a` |
| 14 | `seat-4/wave4_paperA_redteam.json` | 119,912 | `00effaf524c83dd9d2d2de528e2ed70b37e6435423a1d6d0f30fe0658468bf0e` |
| 15 | `seat-4/wave4_paperA_redteam.md` | 16,168 | `c38884f309fc85235813f5d489e3d92fa3864005fcd8cc1b1976bc1cddbdcbc0` |
| 16 | `seat-5/wave4_paperA_verify.py` | 125,899 | `07524d79ab16d86599315d62918f7fa2f2e9daf1d3ff402b9ccf5666a77f5740` |
| 17 | `seat-5/wave4_paperA_verify.json` | 12,804 | `c071336f2108d0e07e0092fe0651e655b4871389f74f18918fa16ae505598d11` |
| 18 | `seat-5/wave4_paperA_verify.md` | 6,837 | `1f39da586c611bead87f379c7d78f4362a85ae37e6eb3db42fca48ed5fec30c6` |

**Result: 18/18 matched, 1,114,681 bytes.**

All seven delivered JSON documents passed independent UTF-8 parsing with duplicate-key rejection, non-finite constant rejection and finite-number validation.

## 2.3 Raw public data

| Dataset | Exact bytes | Receipt |
|---|---:|---|
| SPARC Table 1 | 28,259 | PASS |
| SPARC mass models | 269,518 | PASS |
| Hunter LITTLE THINGS | 18,035 | PASS |
| McConnachie Local Group | 103,389 | PASS |
| Lee LVLS sample | 129,081 | PASS |
| Lee LVLS Table 3 | 21,764 | PASS |
| Gil de Paz GALEX atlas | 634,476 | PASS |
| Bouquin S4G master table | 453,604 | PASS |
| Bouquin matched radial profiles | 406,147 | PASS |
| Murthy 2010 diffuse sky | 2,331,838 | PASS |
| Murthy 2014 visit index | 5,502,320 | PASS |
| Murthy 2025 dust parameters | 251,986 | PASS |
| Bulbul eRASS1 clusters | 4,692,159 | PASS |
| Merloni target fields | 622,510 | PASS |
| GF21 massive-WD catalog | 3,854,695 | PASS |
| O'Brien 40 pc catalog | 427,083 | PASS |
| GF21 proper motions | 837,299 | PASS |
| **Total** | **20,584,163** | **17/17** |

The inherited manifest contains three white-dwarf datasets. Their presence as authenticated files does not reintroduce white-dwarf scientific claims into Paper A.

A remaining provenance limitation is the absence of individual acquisition timestamps. Eleven of thirteen TSV files include a `request_date` string.

The dossier also overstates the extent of clean-room replay. N3-5 authenticates all seventeen files but numerically consumes a subset. Its W4 routines explicitly read seven principal observational files. The Murthy FITS visit index is authenticated without a corresponding full map reconstruction.

## 2.4 Standalone isolation

| Component | Python imports | Historical dependency | Verdict |
|---|---|---|---|
| N3-2 | Independent | None found | PASS |
| N3-3 | Independent | None found | PASS |
| N3-4 | Independent implementation | Reads current N3-2/3 artifacts | PASS within declared comparison role |
| N3-5 | Independent implementation | **15 historical Seat-5 files** | **FAIL** |
| Builder | Independent validation code | Explicit current package and locked R2 report | PASS within declared role |

I found no hardcoded drive paths or historical/cross-seat Python imports in the five reviewed scripts.

### The surviving dependency is experimentally demonstrated

`wave4_paperA_verify.py:79–95,443–463,2133–2141` requires fifteen previous Seat-5 artifacts, covering Waves 1, 2, 2c, 2d and 3b.

I simulated their absence in memory while leaving all current artifacts accessible.

| W1 condition | Package-only result |
|---|---|
| Six current target receipts | PASS |
| Seventeen raw datasets | PASS |
| Strict JSON | PASS |
| Historical files | **0/15** |
| **PASS_W1** | **False** |

Therefore, the dossier's assertion of zero historical dependencies is demonstrably false.

This is a packaging and verification defect. It does not invalidate the independently reproduced scientific calculations.

## 2.5 Numerical replay

| Component | Independent execution result |
|---|---|
| N3-2 modules 1–4 | All scientific values matched. Only runtime changed |
| N3-3 parts 0–4 | All scientific values matched. Timestamp and runtime changed |
| N3-4 attacks 1–4 | All scientific values matched. Timestamp and runtime changed |
| N3-5 W2 | 3,604 checks reproduced |
| N3-5 W3 | Exact result-dictionary match |
| N3-5 W4 | Exact result-dictionary match |
| N3-5 W5 | 10/10 supplied controls reproduced |
| Builder | All 78 recomputed metrics matched |
| Builder supplied controls | 14/14 reproduced |
| Four seat Markdown renderers | 4/4 reproduced the submitted text |
| Dossier renderer | Exact submitted text reproduced |

I additionally traversed the binomial records independently.

| Artifact | Binomial blocks examined | Numerical discrepancies |
|---|---:|---:|
| N3-2 | 6 | 0 |
| N3-3 | 312 | 0 |
| N3-4 | 241 | 0 |
| **Total** | **559** | **0** |

All 64 mass-sweep Wu records satisfied the fixed-cap and refit-cap formulas using independently evaluated Student critical values.

**The delivered numerical package is genuinely reproducible. The weaknesses concern scientific interpretation, estimator behavior and verification completeness.**

---

# 3. One-to-one closure audit of Round-2 findings

The numbering follows the locked Round-2 report, including its retrospective defect registry.

## 3.1 Physics, radiation and Leo T — #1–#11

| # | R3 disposition | Independent assessment |
|---:|---|---|
| 1 | **Scoped, open physics** | Closure I electrostatic collection remains physically unestablished. The alternatives are useful and clearly consequential. |
| 2 | **Partial** | Magnetic-mode correction and full complex BH calculation survive. The precision reference shares the production truncation. |
| 3 | **Closed** | All reported spectral accounting residuals satisfy the requested \(10^{-12}\) threshold. |
| 4 | **Closed** | Independently recovered the 863.3619-fold EUV luminosity suppression. |
| 5 | **Closed** | Gould and piecewise normalization attribution corrected. Consistent \(c_1\) comparison also succeeds. |
| 6 | **Closed** | Nonzero DDO154 FS22 FUV fraction of approximately 0.0036334 survives. |
| 7 | **Withdrawn appropriately** | The prior-averaged Leo T frequentist exclusion remains withdrawn. The failures at 146/300 and 238/300 reproduce. |
| 8 | **Closed calculation** | Baseline and perturbed gas states are consistently calculated. The earlier FS22 exclusivity contradiction is repaired. |
| 9 | **Partial** | Deterministic heating sweep exists and reproduces. Coupled ionization remains unresolved, and the joint perturbation is mislabeled. |
| 10 | **Closed** | The relevant production calculations consistently apply \(F_{\rm anti}=0.6\). |
| 11 | **Closed within scope** | Common mass and radiation-model comparison is established. |

## 3.2 Observation and statistical inference — #12–#22

| # | R3 disposition | Independent assessment |
|---:|---|---|
| 12 | **Closed** | Discovery FPR, clamped upper-limit coverage and interior coverage remain correctly distinguished. |
| 13 | **Partial — consequential** | The missing foreground experiments are present. Re-estimating response-dependent covariance produces substantial undercoverage. |
| 14 | **Partial — consequential** | Both cap conventions are correctly implemented. Numerical rank and measured-flux weighting remain unstable. |
| 15 | **Open — major** | B10 improves selected foreground experiments. Mode retention depends on units, radial HI is modeled, and foreground misspecification survives. |
| 16 | **Closed by narrowing** | Murthy refutation is absent. Spatially blocked diagnostic reproduces. |
| 17 | **Closed** | All three dust boxes and both spread conventions reproduce. |
| 18 | **Withdrawn** | Leo T diffuse eROSITA inference remains excluded. |
| 19 | **Withdrawn** | Fornax catalog-background exclusion remains excluded. |
| 20 | **Withdrawn** | No nonlinear Fornax stress-test constraint is retained. |
| 21 | **Closed** | Sommer incomplete-gamma fraction reproduced independently. |
| 22 | **Closed** | Cluster cleaning, mass boundary, source deduplication and Leo T nearest-source distance reproduce. |

## 3.3 White-dwarf material — #23–#34

**Deferred in full.**

I assign no Paper A penalty for unresolved Paper B physics. I also assign no scientific credit for resolving those defects in Paper A.

No white-dwarf exclusion, ignition, transport, penetration or survival result enters the focused scientific conclusions.

## 3.4 Literature, engineering and audit integrity — #35–#40

| # | R3 disposition | Independent assessment |
|---:|---|---|
| 35 | **Partial** | Key literature is present. The WW23/WF21 equation and cooling comparison requires substantive correction. |
| 36 | **Substantially closed** | Journal assignments and arXiv revisions are substantially corroborated. Direct Crossref verification could not be completed through the available network interface. |
| 37 | **Partial — failed standalone gate** | Historical imports removed. N3-5 still requires fifteen historical files. |
| 38 | **Partial — failed semantic certification** | Considerable improvement, but independent negative controls still penetrate both validators. |
| 39 | **Open** | FS22 receives meaningful quantitative comparison. The second matched published constraint with controlled assumptions and discrepancy accounting remains unestablished. |
| 40 | **Removed from scope** | N3-6 omitted. No unsupported internal readiness score detected. This does not establish historical anonymized review. |

### Closure summary

The Round-2 recommendation to separate Paper A has been followed successfully.

The claim that every applicable Round-2 scientific and engineering defect has been closed is rejected.

---

# 4. Independent microphysics and Leo T attacks

## 4.1 Full complex-index Bohren–Huffman Mie

I inspected the actual numerical implementation in `wave4_paperA_radiation.py:252–331,548–608`.

The production calculation correctly employs complex Drude indices, logarithmic derivatives and the Wronskian absorption identity. Impedance and flat-surface Fresnel expressions are separate diagnostics in N3-2.

I constructed an independent 55-decimal-digit optical-theorem calculation using explicit complex electric and magnetic scattering amplitudes,

\[
Q_{\rm abs}=
\frac{2}{x^2}\sum_{\ell=1}^{L}(2\ell+1)
\left[
\Re(a_\ell+b_\ell)-|a_\ell|^2-|b_\ell|^2
\right].
\]

### Reproduction at the submitted truncation

| Test | Result |
|---|---:|
| Maximum discrepancy, 16.7 g | \(1.38418\times10^{-15}\) |
| Maximum discrepancy, 200 g | \(1.36955\times10^{-15}\) |
| \(Q_{\rm abs}(0.01)\), 16.7 g | \(4.329067562606355\times10^{-6}\) |
| \(Q_{\rm abs}(20)\), 200 g | \(1.194036147529636\times10^{-4}\) |
| Relative second difference around 400, 16.7 g | \(2.1818\times10^{-8}\) |

These agree with the supplied values.

**The N3-2 Fresnel discontinuity has been removed.**

### New finding — shared multipole truncation

The production and mpmath reference calculations both use essentially the same stopping prescription,

\[
L=\max\left(8,\left\lceil x+4.05x^{1/3}+6\right\rceil\right).
\]

The comparison therefore cannot establish the error contributed by omitted multipoles.

I repeated the independent optical-theorem calculation with 35 and 70 additional multipoles.

| \(x_M\) | Relative change after extending the sum, 16.7 g | 200 g |
|---:|---:|---:|
| 20 | \(1.21\times10^{-15}\) | \(1.48\times10^{-15}\) |
| 100 | \(2.39\times10^{-13}\) | \(2.39\times10^{-13}\) |
| 399.9 | \(3.84\times10^{-12}\) | \(3.84\times10^{-12}\) |
| 400.0 | \(4.20\times10^{-12}\) | \(4.20\times10^{-12}\) |
| 400.1 | \(4.59\times10^{-12}\) | \(4.59\times10^{-12}\) |
| 1000 | **\(1.116\times10^{-11}\)** | **\(1.114\times10^{-11}\)** |

The two extended sums agree at the displayed numerical precision.

The claimed \(1.384\times10^{-15}\) result is a valid implementation-agreement measurement at matched truncation. Its interpretation as a uniform accuracy guarantee over the entire interval is incorrect.

This is a minor scientific correction for the UV application and an important correction to the precision claim.

## 4.2 GALEX FUV and spectral accounting

I independently evaluated the FUV grid using exponentially scaled complex Bessel functions and exterior Hankel functions.

| Mass | Independent maximum relative discrepancy |
|---|---:|
| 16.7 g | \(2.22\times10^{-15}\) |
| 16.7262 g | \(1.33\times10^{-15}\) |
| 100 g | \(1.78\times10^{-15}\) |
| 200 g | \(2.00\times10^{-15}\) |
| 500 g | \(1.78\times10^{-15}\) |

**All 605 wavelength–mass evaluations pass \(10^{-12}\).**

The submitted N3-3 comparison of \(5.9581\times10^{-16}\) and N3-5 comparison of \(4.3021\times10^{-16}\) also reproduce.

The maximum relevant GALEX size parameter is \(32.66267\).

N3-3 retains its \(x_M=400\) transition, with a measured 0.37087% jump. N3-4's continuous calculation confirms a maximum SPARC limit effect of approximately \(1.975\times10^{-5}\).

The distinction is appropriately disclosed.

### Spectral conservation

| Calculation | Maximum reproduced relative residual | Verdict |
|---|---:|---|
| N3-2 FZ08 | \(9.9920\times10^{-15}\) | PASS |
| N3-2 FS22 | \(2.6645\times10^{-15}\) | PASS |
| N3-3 FZ08 | \(7.1202\times10^{-14}\) | PASS |
| N3-3 FS22 | \(1.4383\times10^{-13}\) | PASS |

All satisfy the requested tolerance.

Spectral accounting verifies integration consistency. It does not independently establish the absolute accuracy of the Mie series or electrosphere model.

## 4.3 Gould normalization and Sommer fraction

I independently integrated the Gould kernel after interchanging the energy integrals.

| Quantity | Independent result |
|---|---:|
| \(I_{\rm Gould}\) | 59.963278319716 |
| Difference from 60 | −0.0612028% |
| \(I_{\rm pw}\) | 62.168476010625 |
| Difference from 60 | +3.6141267% |
| Piecewise excess over Gould | +3.6775803% |
| Consistent FZ/Boltzmann flux ratio at 1 eV | 1.6529623 |
| Sommer \(f_X(0.2–2.3\,{\rm keV})\) | 0.0251378216602412 |

The Round-2 attribution error is repaired.

## 4.4 Independent Leo T equilibrium

I independently reconstructed the equilibrium using a separate energy-space quadrature, an extended Hankel-based Mie sum, the supplied capture prescription and an independent incomplete-gamma evaluation of the FZ08 EUV integral.

| Quantity | Independent result |
|---|---:|
| Unsuppressed FZ08 equilibrium temperature | 22.3491805814 eV |
| FZ08 EUV fraction | 0.4944846983 |
| FS22 equilibrium temperature | **2.2249764180 eV** |
| FS22 EUV fraction | **0.1831472775** |
| EUV luminosity suppression | **863.3618573** |

The fixed-power FS22 diagnostic also reproduces its approximately 8.13962 eV temperature and 0.92358 EUV fraction.

The equilibrium feedback is real within the specified model.

**This is the strongest surviving physical result of Paper A.**

The factor of 863.36 applies to the specified EUV luminosity comparison. The observational limit additionally depends on deposition, cooling, gas properties and capture.

## 4.5 Leo T exclusion grid

| Model | Baseline | Perturbed |
|---|---:|---:|
| Closure I, unsuppressed FZ08 | 4/6 | 2/6 |
| Closure I, self-consistent FS22 | **2/6** | **0/6** |
| Closure II, ballistic | **0/6** | **0/6** |
| Closure III, OML–Richardson | 0/6 | 0/6 |

My independent deposition integration gave the following comparison.

| \(f_{\rm ion}\) | Submitted baseline FS22 | Independently calculated |
|---:|---:|---:|
| 0.003 | 3,639.6192 | 3,639.6195 |
| 0.01 | 0.07488020 | 0.07488021 |
| 0.03 | 0.0003063931 | 0.0003063931 |

For the perturbed model, the FS22 value at 0.03 remains approximately 200.499.

The earlier reporting contradiction is resolved.

## 4.6 Heating-efficiency sweep

The previously missing sweep is genuinely present in N3-2 Markdown lines 90–98 and in the underlying JSON.

| Baseline FS22 \(f_{\rm ion}\) | \(\eta=0.7\) | \(\eta=1.0\) | \(\eta=1.3\) |
|---:|---:|---:|---:|
| 0 | \(>10^{30}\) | \(>10^{30}\) | \(>10^{30}\) |
| 0.0001 | \(5.6995\times10^{52}\) | \(3.9897\times10^{52}\) | \(3.0690\times10^{52}\) |
| 0.001 | \(3.6456\times10^{11}\) | \(2.5519\times10^{11}\) | \(1.9630\times10^{11}\) |
| 0.003 | 5,199.46 | 3,639.62 | 2,799.71 |
| 0.01 | 0.106972 | 0.074880 | 0.057600 |
| 0.03 | 0.00043770 | 0.00030639 | 0.00023569 |

The inverse scaling checks out.

### Remaining defect — the five-axis perturbation is mislabeled

The dossier describes a joint five-axis −30% perturbation.

The implemented scenario in `redteam.py:1549–1567` actually applies

| Parameter | Baseline | Implemented adverse corner |
|---|---:|---:|
| Heating efficiency | 1.00 | 0.70 |
| Gas density | 0.070 | 0.049 |
| DM density | 1.750 | 1.225 |
| Ionization multiplier | 1.00 | 0.70 |
| Gas temperature | 6,000 K | **7,800 K** |

Thus gas temperature increases by 30%. The nominal ionization labels 0.01 and 0.03 become 0.007 and 0.021.

I independently evaluated both interpretations.

| Perturbation | Nominal 0.01 | Nominal 0.03 |
|---|---:|---:|
| Implemented adverse corner | 276.9925 | 0.0821795 |
| Literal all-minus-30% corner | **3.41324** | **0.00303550** |

Both scenarios remove the first conditional exclusion, but their numerical strengths differ enormously.

This requires an explicit correction.

### Ionization and conditional coverage

The red-team Case-B comparison gives ionization-to-recombination ratios at unity of approximately 151 and 4,000 for the two relevant FS22 grid points.

At the respective thermal ceilings, the ratios remain approximately 11.32 and 1.23.

This is sufficient evidence that a self-consistent thermal-ionization solution has not been demonstrated.

The reported 93.2% fixed-efficiency coverage also needs more precise attribution. It comes from the FZ08 experiment at \(f_{\rm ion}=0.003\), \(\rho_{\rm DM}=1.10\) and \(v=17.5\) km/s. The principal physical grid uses 1.75 and 15 km/s.

**Leo T remains publishable as conditional thermodynamic sensitivity. No frequentist Leo T exclusion is established.**

---

# 5. SPARC × Bouquin — decisive statistical re-audit

## 5.1 Independent sample reconstruction

I separately parsed the SPARC mass-model files, the 1,931-object Bouquin master catalog, and the 2,704-row matched radial-profile extraction.

| Selection stage | Independent count |
|---|---:|
| SPARC galaxies | 175 |
| Bouquin master catalog | 1,931 |
| Matched galaxies under supplied naming conventions | **62** |
| Selected dwarfs | **34** |
| Retained FUV radial bins | **1,056** |
| Minimum bins per dwarf | 12 |
| Maximum bins per dwarf | 83 |

The selected galaxy identities agree with the production sample.

The independent AB-to-CU conversion agrees within \(2.22\times10^{-16}\) relative error.

The HI radial distribution remains a model inferred from integrated gas properties. The distinction between observed UV profiles and modeled radial gas structure is essential.

## 5.2 Passband audit

| Passband | Constant 1 CU output | Interpretation |
|---|---:|---|
| 268 Å boxcar | 1.000000 | Normalized |
| `morrissey07` | 1.000000 | Normalized analytic proxy |
| Legacy 442/268 construction | 1.649254 | Correctly rejected |

Independent adaptive quadrature gives an effective wavelength of 1536.601 Å for the analytic proxy, consistent with the production quadrature's 1536.604 Å for practical purposes.

The proxy is adequately identified. A measured instrument throughput curve would be needed for a stronger instrument-specific claim.

## 5.3 Fixed-cap and refit-cap Wu calculation

I independently reconstructed the projected regression, regularized weights, deletion matrices and Wu uncertainties.

The submitted estimator uses

\[
d_g=\|P_g^\perp L_g^{-1}t_g\|^2,
\qquad
w_g=\frac{d_g}{1+d_g/c_{0.75}},
\qquad
a_g=\frac{w_g}{\sum_jw_j}.
\]

With \(t_{33,0.95}=1.692360309\),

\[
U=\max(0,\widehat\theta)+t_{33,0.95}s_{\rm Wu}.
\]

### Independent numerical reconstruction

| Tier | Model, 200 g | Fixed cap | Refit cap |
|---|---|---:|---:|
| B5 | FZ08 unsuppressed | 0.000621080447 | 0.000903370014 |
| B5 | FS22 | 0.247043611 | 0.270825270 |
| B10 | FZ08 unsuppressed | **0.002244622516** | **0.002232269170** |
| B10 | FS22 | **0.741981521** | **1.031339846** |

Both definitions reproduce.

The approximately 45.45% Round-2 B5 FZ08 change is correctly disclosed.

### The physical model dependence is exceptionally strong

| B10, 200 g | Fixed-cap sensitivity |
|---|---:|
| Closure I FZ08 unsuppressed | **0.002245** |
| Closure I FZ08 consistent Boltzmann | 13.134 |
| Closure I FZ08 consistent FZ | 12.185 |
| Closure I FS22, \(c_1^{\rm FZ}\) | 0.742 |
| Closure I FS22, \(c_1^{\rm Bolt}\) | 30.229 |
| Closure II FZ08 consistent Boltzmann | \(1.268\times10^5\) |
| Closure II FS22 | \(3.271\times10^{18}\) |

Even within Closure I, changing the treatment of the electrosphere removes the FZ08 exclusion for both plasma-suppressed prescriptions.

The large separation from unity belongs specifically to the unsuppressed FZ08 model.

The complete fourteen-variant fixed-cap envelope within that prescription reaches 0.0589327. Its FS22 counterpart reaches 8.22375.

Both gas-rich subsamples also move fixed-cap FS22 above unity, to approximately 1.278 and 1.135.

This is scientifically valuable model dependence and should be central to the manuscript.

---

## 5.4 Reproduction of the previously omitted foreground experiments

I reproduced the original submitted Monte Carlo streams. I then performed a fresh 10,000-realization experiment using separately reconstructed projections, Wu operators and Gaussian projected-noise distributions, with seed 790313.

The table reports percentages. Each cell contains **submitted / independent fresh** values.

| Tier and model | Dusty KS null FPR | BR60 erroneous exclusion at unity | Dust60 erroneous exclusion at unity |
|---|---:|---:|---:|
| B5 FZ08 | 99.97 / 99.96 | 14.96 / 15.62 | 8.76 / 8.86 |
| B5 FS22 | 94.92 / 94.79 | 23.09 / 22.09 | 20.60 / 21.48 |
| B10 FZ08 | 4.40 / 4.43 | 4.46 / 4.23 | 1.80 / 2.04 |
| B10 FS22 | 4.53 / 4.65 | 4.46 / 4.59 | 3.99 / 3.86 |

N3-5's independent submitted seed also reproduces its 3.98% and 4.12% B10 dusty-KS rates.

The attribution of the BR and dust failures has been corrected.

**The B5 failure is real. The B10 improvement under these specified experiments is real.**

A key qualification is that the B10 foreground matrix explicitly includes the BR and dusty-KS functions used in those experiments. Their successful suppression is expected from projection algebra, subject to numerical rank retention.

The Dust60 case provides more informative evidence because it contains observed-flux structure outside the fitted basis.

## 5.5 Out-of-basis foreground attacks

### Reproduced N3-4 results

All percentages below are from independently replaying the supplied N3-4 calculations.

| B10 foreground | FZ08 null FPR | FZ08 unity error | FS22 null FPR | FS22 unity error |
|---|---:|---:|---:|---:|
| Steep dust, \(0.35R_d\), 60% | **7.49%** | 7.19% | 7.56% | **7.42%** |
| Broken power law, 60% | 2.67% | 2.63% | **10.83%** | **10.52%** |
| Bin-level \(t_4\) | 4.12% | 4.20% | 4.86% | 4.54% |
| Galaxy-level \(t_4\) | 3.86% | 4.01% | 3.93% | 3.92% |
| Galaxy-level \(t_4\) plus steep dust, 30% | 5.79% | **6.08%** | 5.76% | **6.24%** |

The pure heavy-tail results are reassuring.

The compound heavy-tail and foreground results deserve more prominence than the dossier currently gives them.

### Exact binomial uncertainty

| Failure | Observed rate | Independent 95% Clopper–Pearson interval |
|---|---:|---:|
| FZ08 steep-dust FPR | 7.49% | 6.98–8.02% |
| FS22 steep-dust unity error | 7.42% | 6.91–7.95% |
| FS22 broken-PL unity error | 10.52% | 9.93–11.14% |
| FZ08 compound \(t_4\) unity error | 6.08% | 5.62–6.57% |
| FS22 compound \(t_4\) unity error | 6.24% | 5.77–6.73% |

These discrepancies exceed ordinary Monte Carlo fluctuations around 5%.

### Additional independent attacks

I evaluated an additional radial attenuation family,

\[
\delta I_g(r)=
0.6\,\frac{I_g(r)}
{1+[r/(0.45R_{{\rm HI},g})]^3},
\]

using the same adverse projection-sign convention as N3-4.

I also tested a more compact \(0.25R_d\) screen and an intentionally adversarial galaxy-dependent sign choice.

| Additional B10 stress, 10,000 trials | FZ08 unity error | FS22 unity error |
|---|---:|---:|
| \(0.45R_{\rm HI}\), cubic attenuation | 3.37% | **10.00%** |
| \(0.25R_d\) screen | **8.32%** | **8.37%** |
| \(0.35R_d\), adverse sign per galaxy | **18.01%** | **13.64%** |

The final row is an intentionally pessimistic sensitivity experiment. It does not estimate the frequency of such configurations in real galaxies.

A separate 50,000-realization fixed-design run gave FS22 unity-error rates of 11.18% for the submitted broken-power-law family and 10.42% for my cubic extension.

**The disclosed 10.52% failure is not an isolated numerical accident.**

---

# 6. New blocker — numerical rank depends on foreground units

This defect was absent from the Round-2 discussion because the present B10 construction did not yet exist.

`wave4_paperA_sparc.py:958–977` constructs an SVD of the whitened foreground matrix and retains singular values satisfying

\[
s_j>10^{-10}s_{\max}.
\]

The ten foreground columns have very different physical dimensions and numerical magnitudes.

One column is proportional to

\[
\Sigma_{\rm HI}\sqrt{\rho_{\rm DM}}.
\]

Changing the density representation from solar masses per cubic kiloparsec to solar masses per cubic parsec multiplies this foreground column by \(10^{-4.5}\).

It leaves its mathematical span unchanged.

I applied precisely that change to the foreground column, keeping the physical AQN template, data, covariance and remaining columns unchanged.

## 6.1 Actual retained rank

| SVD treatment | Rank 8 | Rank 9 | Rank 10 | Minimum full residual DOF |
|---|---:|---:|---:|---:|
| Submitted | **2** | **20** | **12** | 2 |
| Density column expressed per pc³ | 0 | 2 | 32 | 1 |
| Whitened columns normalized to unit norm | 0 | 1 | 33 | 1 |
| Relative threshold \(10^{-12}\) | 0 | 3 | 31 | 1 |

Only **12 of 34 galaxies** retain all ten proposed foreground directions under the submitted primary calculation.

Consequently, the dossier's description of a ten-mode estimator requires qualification.

## 6.2 Effect on published limits

| Treatment | FZ08 fixed | FZ08 refit | FS22 fixed | FS22 refit |
|---|---:|---:|---:|---:|
| Submitted | 0.00224462 | 0.00223227 | 0.74198 | **1.03134** |
| Density unit conversion | 0.00266806 | 0.00272970 | 0.84960 | **0.85096** |
| Column normalization | 0.00266803 | 0.00273009 | 0.84904 | **0.85038** |
| Threshold \(10^{-12}\) | 0.00265174 | 0.00270770 | 0.82109 | **0.82239** |

The density-unit change alone moves the FZ08 fixed result by approximately 18.86% and the FS22 refit result by −17.49%.

**The FS22 refit-cap conclusion crosses unity under a physically irrelevant re-expression of a nuisance regressor.**

This is unacceptable for a published exclusion classification.

The original B10 calculation already retains a median of only 0.11535% of the raw FZ08 whitened signal norm squared and 0.10157% for FS22. The corresponding effective galaxy counts are approximately 12.34 and 15.32.

Both central B10 regression estimates are negative,

\[
\widehat\theta_{\rm FZ08}=-0.00073460,
\qquad
\widehat\theta_{\rm FS22}=-0.62963.
\]

The two upper limits therefore arise entirely from the uncertainty contribution after clamping.

Small decisions about foreground projection are particularly consequential in this regime.

### Required disposition

The authors must define a dimensionally invariant numerical rank convention, disclose per-galaxy singular spectra and retained ranks, and repeat the reported sensitivities and calibration under that convention.

The result obtained after normalization receives no advance acceptance credit. It requires its own calibration.

---

# 7. New blocker — end-to-end B10 undercoverage

This is the most consequential finding of my Round-3 audit.

## 7.1 The primary estimator remains response-dependent

The foreground columns themselves are constructed without measured FUV intensity.

However, `sparc.py:1036–1041` constructs the primary covariance using

\[
\sigma_{{\rm phot},i}
=
\max\left[
I_i\frac{\ln10}{2.5}\max(e_{\mu,i},0.01),1
\right],
\]

and

\[
\sigma_{{\rm sys},i}=\max(0.05I_i,30).
\]

The whitening matrix, projected templates, galaxy information weights and soft-cap consequently depend on the observed FUV response.

The submitted simulations at lines 1377–1459 freeze these operators and inject the true signal into the projected galaxy estimators.

That establishes a conditional fixed-design experiment.

The phrase **“strictly response-free estimator”** in the dossier is incorrect.

## 7.2 Independent repeated-photometry experiment

I constructed a deliberately simple, favorable foreground model that belongs to both fitted foreground spaces.

For each of the actual 34 galaxies, I used

\[
\mu_g(r)=A_g+f_{\rm DM}t_g(r),
\]

where

\[
A_g=\max[500\ {\rm CU},\operatorname{median}(I_g)].
\]

I retained the observed radial sampling, fitted halo and signal templates. I generated correlated Gaussian photometry with the submitted covariance prescription evaluated at the true mean, initially using \(e_\mu=0.05\) mag.

For each simulated observation, I compared two calculations.

- **Frozen** uses the covariance and projection evaluated at the true mean.
- **Reweighted** recomputes the covariance, whitening, SVD projection, galaxy information, 75th-percentile cap and Wu uncertainty from the simulated photometry.

This is a synthetic coverage experiment. It does not assert that constant backgrounds describe the actual galaxies.

I also checked my reconstruction against the original N3-3 estimator on a synthetic realization. The independently calculated and production fixed-cap results agreed to approximately \(2.4\times10^{-12}\) absolute precision.

## 7.3 Results at true unity

### FZ08, 200 g — two independent seeds

| Experiment | Fixed-cap erroneous exclusions | Refit-cap erroneous exclusions |
|---|---:|---:|
| Seed 718255, frozen | 461/10,000 | 448/10,000 |
| Seed 718255, reweighted | **1,001/10,000** | **982/10,000** |
| Seed 9044207, frozen | 530/10,000 | 522/10,000 |
| Seed 9044207, reweighted | **1,095/10,000** | **1,078/10,000** |
| **Pooled frozen** | **4.955%** | **4.850%** |
| **Pooled reweighted** | **10.480%** | **10.300%** |

The exact 95% binomial intervals are:

| Method | Fixed-cap interval | Refit-cap interval |
|---|---:|---:|
| Frozen | 4.66–5.26% | 4.56–5.16% |
| Reweighted | **10.06–10.91%** | **9.88–10.73%** |

The difference is substantial and reproducible.

**The nominal 95% FZ08 upper-limit procedure achieves approximately 89.52% coverage in this experiment.**

No out-of-basis foreground was required.

## 7.4 Mechanism isolation

With the second seed, I independently varied the dependence of the two noise components on measured brightness.

| Reweighting prescription | Fixed-cap unity error |
|---|---:|
| Frozen at true mean | 5.30% |
| Only systematic component recomputed | **8.29%** |
| Only photometric component recomputed | **7.23%** |
| Both recomputed | **10.95%** |
| Both recomputed, normalized foreground columns | **9.27%** |

The mean recovered FZ08 coefficient changed from 1.00010 in the frozen calculation to 0.98989 under full reweighting. The empirical standard deviation was approximately 0.02446.

The shift corresponds to approximately 0.41 standard deviations, sufficient to materially distort a one-sided 95% procedure.

Column normalization improves numerical invariance but does not remove the weighting bias.

## 7.5 Independent uncertainty-pattern replication

I repeated the calculation with a third seed, 2800249, using the observed radial pattern of magnitude errors clipped to 0.01–0.15 mag.

The clipping is my synthetic experimental choice, explicitly introduced to avoid excessively noisy or negative simulated photometry.

| Model | Frozen fixed | Reweighted fixed | Frozen refit | Reweighted refit |
|---|---:|---:|---:|---:|
| FZ08 | 5.22% | **10.83%** | 4.47% | **9.87%** |
| FS22 | 4.58% | 5.14% | 1.80% | 2.63% |

The FZ08 failure survives the altered uncertainty prescription.

The FS22 results do not exhibit the same magnitude of bias in these experiments. The conclusion is model-dependent.

## 7.6 Scientific interpretation

The dual-tier framework is now a useful identifiability study. The existing evidence does not justify the claim of calibrated inference throughout the stated foreground family.

Two distinct problems survive.

1. Foregrounds outside the selected span introduce residual template bias.
2. Measured-response weighting can distort repeated-sampling coverage even inside the nominal span.

The manuscript's strongest statistical assertion must therefore be withdrawn or re-established using a sampling model that recomputes the entire actual estimator.

A general expression makes the remaining identifiability limitation explicit. Under a fixed design, an omitted foreground \(\delta_g\) induces

\[
E[\widehat\theta]-f_{\rm DM}
=
\sum_g a_g
\frac{
\langle t_g^\perp,L_g^{-1}\delta_g\rangle
}{
\|t_g^\perp\|^2
}.
\]

A residual component proportional to the signal template shifts the estimate coherently while leaving the between-galaxy scatter unchanged.

The submitted nonlinear and linear DM-coupled foreground proxies do not exhaust this possibility. The claim of an exact degeneracy ceiling is consequently too strong.

---

# 8. Independent verifier and builder corruption attacks

## 8.1 Scope and method

All mutations were made on deep-copied dictionaries and Markdown strings in memory.

I tested the actual functions:

- `wave4_paperA_verify.py::audit_paperA_payload`
- `build_n3_paperA_r3_dossier.py::render_dossier_from_data`

The clean inputs passed before mutation.

The verifier accepts N3-2 and N3-3 scientific dictionaries and Markdown. The builder additionally accepts N3-4, N3-5, citation records and baseline receipts, but does not accept the individual seat Markdown documents as semantic inputs.

I scored only applicable attack interfaces.

## 8.2 Exact results

| Test suite | Rejected corruptions | Accepted corruptions | Detection rate |
|---|---:|---:|---:|
| Submitted N3-5 controls | 10/10 | 0 | 100% |
| Submitted builder controls | 14/14 | 0 | 100% |
| **Independent N3-5 suite** | **30/38** | **8** | **78.95%** |
| **Independent builder suite** | **23/47** | **24** | **48.94%** |

There were 55 distinct independent mutation cases.

| Independent test category | N3-5 | Builder |
|---|---:|---:|
| Thirty common scientific/semantic attacks | 24/30 | 15/30 |
| Eight Markdown-specific attacks | 6/8 | Outside interface |
| Seventeen red-team, citations, verifier and receipt attacks | Outside interface | 8/17 |

Of the builder's 24 undetected corruptions, **15 produced byte-identical dossier text** and nine changed the rendered claims while retaining a passing gate.

## 8.3 Representative results

| Injected corruption | N3-5 | Builder |
|---|---|---|
| Zero every `6.211e-04` occurrence | Caught | Outside interface |
| Zero every `2.2446e-03` occurrence | Caught | Outside interface |
| Zero one occurrence of each FZ08 headline value | Caught | Outside interface |
| Change first executive-summary FS22 `1.0313` to `0.0313` | **Missed** | Outside interface |
| Change displayed pole \(p\) to 1.01103 | **Missed** | Outside interface |
| Fractional binomial numerator | Caught | Caught |
| Fractional denominator | Caught | Caught |
| Impossible \(p_{\rm hat}=1.2\) | Caught | Caught |
| Negative sector Welch \(p=-0.125\) | **Missed** | **Missed** |
| Impossible greater-than-3σ rate 1.17 | Caught | **Missed** |
| Negative Wu refit standard deviation | Caught | Caught |
| Broken fixed or refit Wu limit formula | Caught | Caught |
| FS22 10 eV conservation residual \(7\times10^{-4}\) | Caught | Caught |
| Perturbed Leo T FS22 changed to 0.1 | Caught | Caught |
| B10 dusty-KS 93.17% with internally consistent CP | Caught | Caught |
| Raw B5 FZ08 \(f_{\rm ion}=0.01\) variant changed to 2.5 | Caught | **Missed** |
| Raw B10 FZ08 \(f_{\rm ion}=0.01\) variant changed to 2.5 | Caught | **Missed** |
| B10 stored systematic maximum changed to 2.5 | **Missed** | Caught |
| FS22 EUV fraction changed to 1.27 | **Missed** | **Missed** |
| Raw Mie efficiency increased by 30%, stored error retained | **Missed** | **Missed** |
| Corrupted \(\eta=1.3\) sweep entry | Caught | Caught |
| Raw N3-3 FS22 band residual \(7\times10^{-4}\) | Caught | **Missed** |
| Fractional dwarf count | Caught | **Missed** |
| Fractional retained cluster count | Caught | **Missed** |
| Wu \(z\)-score changed to 55 | **Missed** | **Missed** |
| \(F_{\rm anti}\) changed to 0.15 in a mass record | **Missed** | **Missed** |
| Impossible empirical \(p=10^{-5}\) at 10,000 trials | Caught | **Missed** |
| Negative empirical \(p\) | Caught | **Missed** |
| Leo T conditional coverage numerator zeroed | Caught | **Missed** |
| Gaussian coverage changed coherently to 0/10,000 | Caught | **Missed** |

The previously demonstrated Markdown-zeroing vulnerability has been substantially repaired.

## 8.4 Red-team, citation and receipt attacks

| Builder-specific corruption | Result |
|---|---|
| Broken-PL summary contradicted by raw counts | Caught |
| Broken-PL underlying rate coherently changed | Caught |
| FS22 steep-dust underlying rate coherently changed | Caught |
| FZ08 steep-dust FPR coherently changed to 0.87% | **Missed** |
| Impossible galaxy-\(t_4\) FS22 rate 111% | **Missed** |
| Raw galaxy-\(t_4\) FS22 failure rate changed to 78.9% | **Missed** |
| Tubín-Arenas reverted to preprint | Caught |
| Blaña reverted to preprint | Caught |
| Merloni reverted to preprint | **Missed** |
| Murthy 2010 reverted to preprint | **Missed** |
| Blaña DOI replaced with Tubín-Arenas DOI | **Missed** |
| Synthetic eight-byte R2 receipt | Caught |
| Synthetic matching-length R2 receipt with forged expected and actual digest fields | Caught |
| N3-5 fresh FS22 dusty-KS rate changed to 97% | **Missed** |
| N3-5 W1 status changed to failure | **Missed** |
| Impossible negative heating-coverage summary | **Missed** |
| Fractional red-team broken-PL numerator | Caught |

### Why the builder remains vulnerable

The root causes are directly visible in the source.

| Builder lines | Problem |
|---|---|
| 229–252 | Consumes stored Mie residuals and uses \(10^{-11}\) for N3-2 energy checks |
| 268–273 | Reads EUV fraction without enforcing its physical bounds |
| 358–379 | Checks selected Wu identities without comprehensive derived-variable consistency |
| 415–422 | Trusts the stored systematic envelope instead of reconstructing it from the fourteen variants |
| 425–429 | Integer conversion permits some fractional catalog counts |
| 463–488 | Validates selected red-team predicates while trusting others |
| 501–519 | Checks selected N3-5 leaves without enforcing the complete verification result |
| 521–529 | Checks publication status for a subset and accepts arbitrary nonempty DOI strings |

The raw-systematic attack is especially serious because it reproduces the substance of the Round-2 failure at report line 769.

The built-in NC03 now mutates the stored envelope. My independent attack mutates the underlying physical variant.

The second test remains undetected.

**The original files are authentic. The claim that the builder certifies every scientific raw leaf fails.**

The distinction matters because the mandatory digest checks would detect an unauthorized disk modification. My experiments evaluate the separate semantic-certification claim after authenticated inputs are loaded.

---

# 9. Literature benchmarks and live bibliography

## 9.1 FS22 — meaningful comparison, incomplete discrepancy accounting

I checked the primary paper, [Flambaum & Samsonov, PRD 105, 123011](https://arxiv.org/pdf/2112.07201#page=7), including its characteristic radius \(10^{-7}\) m and Table I.

At the matching \(10^{-5}\) cm radius:

| Temperature | FS22 Table I emissivity | Submitted full BH | Difference |
|---:|---:|---:|---:|
| 0.1 eV | \(2.8\times10^{-5}\) | \(2.8284\times10^{-5}\) | +1.01% |
| 1 eV | \(1.1\times10^{-4}\) | \(1.15134\times10^{-4}\) | +4.67% |
| 10 eV | \(2.5\times10^{-4}\) | \(2.50818\times10^{-4}\) | +0.33% |

The original values are rounded and employ their specified approximations. These discrepancies are reasonable candidates for an explicit approximation and rounding budget.

The submitted \(4.3538058\) finite-range temperature exponent also reproduces.

The paper should distinguish the finite-radius calculation from the published low-temperature asymptotic behavior and state the matching radius when quoting numerical discrepancies.

I award meaningful credit for this benchmark.

## 9.2 WW23/WF21 — incorrect benchmark attribution

This is a major outstanding literature problem.

`radiation.py:1014–1017` assigns

\[
\dot C_{\rm WF21,Cloudy}
=1.4\times10^{-30}
\ {\rm erg\,cm^{-3}\,s^{-1}}
\]

and describes it as the published Wadekar–Farrar cooling normalization.

The reported ratio of 3.35656 follows arithmetically from this assignment.

The primary papers give different values.

| Source | Cooling rate or prescription |
|---|---|
| [Wadekar & Farrar 2021, Sec. III](https://arxiv.org/pdf/1903.12190#page=3) | Region-1 average approximately \(3.8\times10^{-30}\) erg cm\(^{-3}\) s\(^{-1}\) |
| [Wadekar & Wang 2023, Sec. II](https://arxiv.org/pdf/2211.07668#page=2) | Approximate conventional calculation near \(4\times10^{-30}\), with \(7\times10^{-30}\) adopted for the analysis |
| Submitted N3-2 atomic calculation | \(4.69919\times10^{-30}\) |
| Submitted purported WF21 Cloudy normalization | \(1.4\times10^{-30}\) |

I could not substantiate the claimed WF21 attribution.

The comparisons also differ in spatial averaging, gas modeling and thermal assumptions. Simply replacing one scalar with another would not complete the benchmark.

### The velocity kernel differs as well

[WW23 Eqs. (17)–(18)](https://arxiv.org/pdf/2211.07668#page=8) use a hard-sphere energy-loss prescription proportional to \(v_{\rm rel}^3\), with a specified relative-velocity distribution and escape-velocity treatment.

The N3-2 collision experiment instead evaluates

\[
K_{\rm submitted}
=
8\sqrt{\frac{2}{\pi}}\,
m_p\sigma_\chi^2
\sqrt{\sigma_\chi^2+\sigma_H^2}.
\]

For comparison, the untruncated Maxwellian cubic-moment prescription would give

\[
K_{v^3}
=
8\sqrt{\frac{2}{\pi}}\,
m_p(\sigma_\chi^2+\sigma_H^2)^{3/2}.
\]

Their ratio is

\[
\frac{K_{\rm submitted}}{K_{v^3}}
=
\frac{\sigma_\chi^2}{\sigma_\chi^2+\sigma_H^2}.
\]

At the supplied temperature of 6100 K, I obtain ratios of approximately 0.4860 and 0.5277 for the two submitted DM velocity dispersions.

The difference is consequential.

The submitted \(2.5955\times10^{-3}\) Monte Carlo discrepancy validates its own collision kernel. It does not demonstrate matched replication of WW23 Eq. (18).

The spatial profile integrations are a genuine improvement over Round 2. They remain alternative model calculations.

**Finding #39 remains open.**

## 9.3 Majidi et al.

The disclosed shared-normalization caveat is correct.

The analytic neutral-gas expression and the numerical neutral solution share `F_TOT_FZ_1EV_CGS`. Their agreement verifies equilibrium implementation and scaling.

It provides limited independent evidence for the input radiation normalization. The appropriate comparison remains [Majidi et al., Eqs. (3.5)–(3.6)](https://arxiv.org/pdf/2406.12122#page=9).

## 9.4 Live bibliography

I independently accessed the arXiv records and checked titles, initial postings and audited revisions.

All sixteen titles and the supplied initial/revision timestamps were corroborated by the accessible arXiv histories.

| Record | Audited version | Publication assessment |
|---|---|---|
| [Forbes & Zhitnitsky](https://arxiv.org/abs/0802.3830) | v2 | PRD 78, 083505 |
| [Murthy et al.](https://arxiv.org/abs/1009.4530v1) | v1 | ApJ 724, 1389 |
| [Murthy](https://arxiv.org/abs/1406.5680v2) | v2 | ApJS 213, 32 |
| [Lelli et al.](https://arxiv.org/abs/1606.09251v1) | v1 | AJ 152, 157 |
| [Bouquin et al.](https://arxiv.org/abs/1710.00955v1) | v1 | ApJS 234, 18 |
| [Wadekar & Farrar](https://arxiv.org/abs/1903.12190v3) | v3 | PRD 103, 123028 |
| [Wadekar & Wang](https://arxiv.org/abs/2111.08025v2) | v2 | PRD 106, 075007 |
| [Flambaum & Samsonov](https://arxiv.org/abs/2112.07201v2) | v2 | PRD 105, 123011 |
| [Wadekar & Wang](https://arxiv.org/abs/2211.07668v2) | v2 | PRD 107, 083011 |
| [Merloni et al.](https://arxiv.org/abs/2401.17274v1) | v1 | A&A 682, A34 |
| [Tubín-Arenas et al.](https://cris.fau.de/publications/318370446/?lang=en_GB) | v1 | **A&A 682, A35** |
| [Bulbul et al.](https://cdsarc.cds.unistra.fr/viz-bin/cat/J/A%2BA/685/A106) | v1 | A&A 685, A106 |
| [Majidi et al.](https://arxiv.org/abs/2406.12122v2) | v2 | JCAP 09, 045 |
| [Sommer et al.](https://arxiv.org/abs/2406.17946v1) | v1 | A&A 691, A38 |
| [Blaña et al.](https://arxiv.org/abs/2411.08963v1) | v1 | **A&A 692, A183** |
| [Murthy et al.](https://arxiv.org/abs/2608.22231v2) | v2 | Preprint, no verified journal DOI |

The Blaña publication assignment is further supported by the [Max Planck Institute publication registry](https://www.mpe.mpg.de/3774464/publications_opinas?page=1&year=2024).

Thirteen of the fifteen journal DOIs were directly present in the accessible arXiv metadata. For Tubín-Arenas and Bulbul, independent institutional or catalog records support the submitted journal DOI.

**Verification limitation:** Direct requests for all fifteen Crossref records were inaccessible through the available web interface, including alternative Crossref query forms. I cannot independently certify that the package's entire claimed live Crossref transaction history is correct.

The current sixteen-record registry also remains narrower than the supporting scientific literature. The [Murthy 2025 dust analysis](https://arxiv.org/abs/2507.03322), relevant capture literature, atomic cooling, deposition, gas-profile and instrumental references need proper bibliographic treatment in the manuscript.

---

# 10. Galactic poles and eROSITA hygiene

## 10.1 Galactic poles

I independently recomputed the statistics from the raw Murthy catalog.

| Quantity | Independent result |
|---|---:|
| Catalog rows | 31,902 |
| North positive-FUV measurements | 343 |
| South positive-FUV measurements | 374 |
| North median | 329.980 CU |
| South median | 360.715 CU |
| Pixel Welch statistic | −6.416487 |
| Pixel Gaussian equivalent | 6.31234σ |
| Twelve-sector Welch statistic | **−2.849055** |
| Twelve-sector two-sided \(p\) | **0.01103148** |

I additionally rotated the longitude-sector origins.

| Sector count | Range of two-sided \(p\) across tested origins |
|---:|---:|
| 6 | 0.01598–0.06429 |
| 8 | 0.01452–0.04348 |
| 12 | 0.00653–0.01448 |
| 18 | 0.00135–0.00343 |
| 24 | 0.00040–0.00120 |

These are sensitivity diagnostics. The sector count and dependence assumptions influence the apparent significance.

The current foreground-covariance interpretation is appropriate. The [Murthy et al. 2026 analysis](https://arxiv.org/pdf/2608.22231#page=2) uses a different map construction and offset-modeling procedure. An isotropic contribution cancels from a north-minus-south statistic.

The submitted analysis does not refute that work.

## 10.2 Dust-scattering grid

| Box | Grid points | \(P_{90}-P_{10}\), CU | Full range, CU |
|---|---:|---:|---:|
| Full | 1,673 | 161.6419 | 317.1518 |
| Intermediate | 441 | 60.9342 | 105.9241 |
| Restricted | 165 | 30.9231 | 73.5133 |

All reproduce.

## 10.3 eROSITA

| Catalog result | Independent result |
|---|---:|
| Bulbul total | 12,247 |
| Missing \(M_{500}\) | 1,805 |
| High-mass Virgo boundary | 1 |
| Retained clusters | **10,441** |
| Merloni target-field rows | 888 |
| Unique IAU names | **847** |
| Unique detection identifiers | **847** |
| Leo T nearest catalog source | 6.0579 arcmin |

No withdrawn diffuse X-ray constraint has been reinstated.

**These sections pass within their narrowed diagnostic scope.**

For a focused JCAP manuscript, I would place the catalog hygiene in an appendix or reproducibility supplement.

---

# 11. Remaining blocker, major and minor findings

## 11.1 Publication blockers

| ID | Finding | Required disposition |
|---|---|---|
| **B1** | Measured-response B10 calibration fails in an in-basis synthetic experiment | Recalibrate the actual repeated-photometry procedure or restrict all outputs to explicitly conditional sensitivities |
| **B2** | Foreground units change numerical rank and the FS22 unity classification | Establish dimensionally invariant rank selection and repeat the affected inference |
| **B3** | The purported WF21 Cloudy normalization and matched WW23 benchmark are unsupported | Correct the source attribution and provide a genuinely matched comparison, or withdraw the matched-reproduction claim |

B1 is the leading scientific blocker.

B2 directly affects a headline classification.

B3 concerns the credibility of the paper's claimed external validation.

## 11.2 Major revisions

| ID | Finding |
|---|---|
| M1 | Closure I remains an unproved collection prescription. Preserve the explicit physical bracket. |
| M2 | Coupled Leo T photoionization and recombination have not been solved. Preserve conditional interpretation. |
| M3 | Fixed-\(\eta\) coverage and deterministic Leo T rows refer to different physical parameter choices. |
| M4 | The joint adverse perturbation changes temperature in the opposite direction from its label. |
| M5 | B10 out-of-basis and compound foreground failures preclude universal calibration language. |
| M6 | N3-5 requires fifteen historical artifacts. |
| M7 | The builder accepted 24/47 independent semantic corruptions. |
| M8 | N3-5 accepted 8/38 independent semantic corruptions. |
| M9 | The paper's claimed independent matched-benchmark coverage remains incomplete. |
| M10 | The submitted package is a dossier and supporting reports. A complete journal manuscript and figure set are outside the authenticated eighteen files and receive no assumed editorial credit. |

## 11.3 Minor revisions

1. Correct the distinction between matched-truncation Mie agreement and converged-series accuracy.
2. Describe B10 as containing ten candidate foreground columns and report the actual numerical ranks.
3. State the assumptions underlying the \(t_{33}\) critical value, particularly given effective galaxy counts near 12–15.
4. Preserve the measured-throughput versus analytic-proxy distinction.
5. Clarify the December 2026 bibliography verification date and retain direct publication evidence.
6. Add per-file acquisition provenance where available.
7. Distinguish authentication of seventeen datasets from numerically processing every dataset.
8. Harmonize the \(10^{-12}\) scientific energy requirement with the looser \(10^{-11}\) acceptance conditions still present in parts of the validators.
9. Remove verification-governance language from the eventual journal-facing scientific narrative.

---

# 12. Final editorial judgment

## What survives this audit

The following results deserve to be retained.

- **The self-consistent 863.3619-fold suppression of Leo T EUV luminosity.**
- **The continuous full complex-index Mie calculation in N3-2.**
- **The 62-galaxy match and 34-dwarf, 1,056-bin UV analysis.**
- **The large conditional FZ08 unsuppressed sensitivity across the fourteen tested variants.**
- **The substantial dependence of inferred constraints on electrosphere radiation and capture prescriptions.**
- **The quantitative failure of restricted foreground models and the partial improvement obtained through foreground expansion.**

Together, these constitute a defensible and potentially publishable scientific contribution.

## What does not survive

The following assertions cannot be accepted in their present form.

- B10 provides calibrated inference throughout its stated foreground family.
- The primary estimator is strictly response-free.
- FS22's refit-cap unity classification is numerically invariant.
- The published electricity-to-heating comparison with WW23/WF21 has been independently matched.
- All historical dependencies have been removed.
- Every scientific invariant has been semantically verified.
- Every applicable Round-2 defect is closed.

## Recommended scientific framing

The proposed title remains appropriate.

The strongest defensible manuscript would make its central result the dependence of external-dwarf AQN sensitivities on electrosphere emission, capture efficiency and foreground identifiability.

It should present the restrictive FZ08 calculation alongside the alternative plasma-suppressed and ballistic prescriptions, including the disappearance of exclusions under those alternatives.

The foreground failure analysis is sufficiently informative to become a substantive scientific result in its own right.

---

## **Final disposition**

| Assessment | Verdict |
|---|---|
| Physical calculation | Strong, conditional |
| Raw-data reconstruction | Strong |
| Numerical reproducibility | Strong |
| Foreground identifiability | Material unresolved weaknesses |
| Frequentist coverage | Failed independent stress testing |
| External benchmark validation | Partial |
| Standalone replication certification | Failed |
| **Independent Round-3 score** | **72/100** |
| **Change from Round 2** | **+10** |
| **JCAP** | **MAJOR REVISION** |
| **PRD** | **MAJOR REVISION** |

**Paper A has become a credible focused phenomenology paper. Its present statistical exclusion claims have not earned publication-grade confidence.**

The most important advance in Round 3 is the emergence of a reproducible physical result with a well-defined observational application. The most important remaining task is resolving the demonstrated covariance-induced undercoverage and foreground-rank instability.

I assign zero credit for either correction until it has been implemented and independently verified.