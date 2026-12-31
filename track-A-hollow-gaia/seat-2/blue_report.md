# Seat A2 (Blue Team Lead) Wave-1 Report — Track A: Hollow & Transparent Macroscopic Quantum Objects in Gaia DR4

**Date:** 2026-12-30  
**Workspace / Write Directory:** `d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2\`  
**Compute Policy:** CPU ONLY (`OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=4`, RAM < 1 GB, zero GPU usage).

---

## 1. Deliverables Produced

1. [`theory_hollow_lensing.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/theory_hollow_lensing.md): First-principles derivation of 3D hollow spherical shell ($\Delta R \to 0$) and finite-thickness Gaussian/uniform Q-shell gravitational lensing, critical curves, image multiplicity phase diagram ($1/3/5$ images), three joint $(A(t), \delta\theta(t))$ smoking-gun observables, and exact penetrating-orbit precession vs 1PN GR precession for Gaia DR4 `BhTwoBodyOrbit`.
2. [`hollow_lens_and_gaia_screen.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/hollow_lens_and_gaia_screen.py): Self-contained Python solver, automated 3-check pre-audit verification suite, Gaia DR4 catalog screener (`VariMicrolensing` 1,360 events + `BhTwoBodyOrbit` 126 binaries), and figure generator.
3. [`candidate_shortlist.csv`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/candidate_shortlist.csv): 15 ranked Round-2 Gaia DR4 targets (10 `VariMicrolensing` + 5 `BhTwoBodyOrbit`) with anomaly categories, fit-failure metrics, and targeted ESA DataLink `EPOCH_ASTROMETRY` + `EPOCH_PHOTOMETRY` tests.
4. [`numerical_audit_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/numerical_audit_results.json): Machine-readable log of all pre-audit assertions and catalog statistics.
5. Diagnostic Figures:
   - [`fig1_hollow_shell_lensing.png`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/fig1_hollow_shell_lensing.png): $A(u)$ and $\delta\theta(u)$ across $\xi \in \{0.3, 0.7, 0.85, 1.0, 1.5, 2.5\}$ comparing thin shell, Gaussian Q-shell ($\delta=0.05$), solid Gaussian boson star, FSPL ($\rho_*=0.35$), and PSPL.
   - [`fig2_joint_smoking_gun.png`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/fig2_joint_smoking_gun.png): M-shaped light curve + Z-cliff 2D loop ($\xi=1.5$), sign-reversing centroid snap ($\xi=0.7$), $(A-1,\delta\theta)$ smoking-gun phase portrait, and penetrating-shell precession ($\propto -\sqrt{\epsilon}$) vs GR.
   - [`fig3_gaia_dr4_screen.png`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/fig3_gaia_dr4_screen.png): Gaia DR4 `VariMicrolensing` and `BhTwoBodyOrbit` screening planes with the 15 shortlisted targets highlighted.

---

## 2. Prediction -> Evidence -> Judgment Update -> Next Action

### Prediction (Prior to Derivation & Screening)
1. **Lensing:** A 3D hollow spherical shell has zero 3D interior Newtonian force, yet non-zero limb-brightened 2D projected mass $M_{\rm cyl}(b) = M[1-\sqrt{1-(b/R_s)^2}]$ for $b \le R_s$, which should distort both $A(u)$ and $\delta\theta(u)$ relative to point-mass PSPL, FSPL, and centrally peaked solid boson stars.
2. **Precession:** Extended dark halos in `BhTwoBodyOrbit` might produce measurable non-GR apsidal precession over Gaia DR4's 66-month baseline.
3. **Catalogs:** Standard PSPL fits (`paczynski0/1/2/3`) in `gaiadr4_VariMicrolensing.csv` and Keplerian fits in `gaiadr4_BhTwoBodyOrbit.csv` should exhibit structured residuals if extended or non-point-mass dark objects exist.

### Evidence (Verified Mathematically & Computationally)
1. **Exact Hollow-Shell Lensing Topology & Three New Smoking Guns:**
   - **Exact Multiplicity Phase Diagram:** Contrary to solid boson stars (max 3 images for $\xi < 1$; strictly 1 image and 0 caustics for $\xi \ge 1$), a thin hollow shell produces **5 images and 2 concentric Einstein rings** ($x_{t,\rm in} = \sqrt{2-1/\xi^2}$, $x_{t,\rm out}=1$) for $\xi \in (1/\sqrt{2}, 1)$ (verified at $\xi=0.85$), and retains a **universal 3-image radial caustic ring** ($u \in [\xi-1/\xi, u_r(\xi)]$) for **all** $\xi > 1$ (provided finite wall thickness $\delta = \Delta R/R_s \lesssim \xi^{-4}$), with exact closed-form benchmarks at $\xi=1$ (Golden Ratio: $x_r = \varphi^{-1/2} = 0.786151377757$, $u_r = \varphi^{-5/2} = 0.300283106001$) and $\xi=1.5$ ($x_r = \sqrt{2}$, $u_r = 2\sqrt{2}/3$).
   - **Smoking Gun 1 (Exterior Achromatic 50%-Blend Degeneracy vs Astrometric Hyper-Shift):** For $u > u_{\rm out}$, $A_{\rm shell,ext}(u) - 1 = \frac{1}{2}[A_{\rm PSPL}(u) - 1] \equiv F_{\rm blend}(u; f_s=0.5) - 1$ **identically** (verified to $2.2\times 10^{-16}$), while $\delta\theta_{\rm shell,ext}(u) = \frac{\sqrt{u^2+4}-u}{2}$ **shatters the universal PSPL ceiling** $0.3536\,\theta_E$ (reaching $0.618\,\theta_E$ at $u=1$ and $0.861\,\theta_E$ at $\xi=1, u=u_r^+$). Standard PSPL fitting recovers exact achromatic $f_s = 0.500000$ in photometry while inflating $\theta_{E,\rm ast}/\theta_{E,\rm true} = 1.39\text{--}1.61$ (unblended astrometric template) or **$2.63\text{--}3.01$** ($f_s=0.5$ blended template), and $\theta_{E,\rm ast}/\theta_{E,\rm phot} = 1.81\text{--}2.21$ (`paczynski0`).
   - **Smoking Gun 2 (M-Shaped Light Curve + Inward Z-Cliff Loop for $\xi > 1$):** Twin symmetric caustic horns flank a flat central plateau $A(0)=(1-\frac{1}{2\xi^2})^{-2}$, while $\delta\theta(u)$ drops discontinuously inward at $u_r$ (by $-0.163\,\theta_E$ at $\xi=1.5$ and $-0.375\,\theta_E$ at $\xi=1.0$).
   - **Smoking Gun 3 (Sign-Reversing Astrometric Centroid Snap for $\xi < 1, \delta > 0$):** Inside the limb fold caustic $u \to u_{\rm cusp}^-$, the two merging negative-side images drive $\delta\theta \to -1/\xi < 0$ before snapping to $+\xi$ outside (total swing $\xi + 1/\xi \ge 2\,\theta_E$). Verified for smooth Gaussian Q-shell ($\xi=0.7, \delta=0.03$): $\delta\theta$ swings from **$-1.175\,\theta_E$ to $+0.734\,\theta_E$**.
2. **Honest Precession Verdict for `BhTwoBodyOrbit`:**
   - **1PN GR precession is astrometrically unobservable in Gaia DR4:** Across all 55 Conf 1+2 systems, max 5.5-yr GR astrometric shift is **$0.197\,\mu\text{as}$** (median **$0.0011\,\mu\text{as}$**), $>250\times$ below Gaia's $\sim 50\text{--}100\,\mu\text{as}$ single-transit precision.
   - **Shell penetration is violently observable:** Exact closed-form $\Delta\omega_{\rm shell} = 2\arccos\sqrt{\frac{p/R_s}{2-R_s/a}} - 2\arccos\frac{p/R_s-1}{e} \simeq -\frac{2\sqrt{2\epsilon}}{\sqrt{e(1+e)}}$ gives **$-18.69^\circ/\text{orbit}$** even at 1% penetration ($\epsilon=0.01, e=0.5$; verified by DOP853 ODE to $1.0\times 10^{-5}\,\text{rad}$). Thus clean Keplerian orbits immediately rule out $R_s > r_{\rm peri}$ (down to $0.019\,\text{AU} = 4.1\,R_\odot$ for `Gaia-BHOI-027`), while genuine extended-halo probes are **Keplerian breakdown (`gof`, `tuwe`, `astrometric_jitter`)** and **mass-gap ($2\text{--}5\,M_\odot$)** systems.
3. **Real Gaia DR4 Catalog Audit (1,360 ML + 126 BH):**
   - Crucial empirical audit finding on `gaiadr4_VariMicrolensing.csv`:
     - Median `paczynski2_chi2_dof = 0.1060` (so `> 1.5` is already $>14\times$ above catalog baseline!).
     - 84/1360 rows have failed/absent astrometry (`thE = err = chi2 = 0`); 1,276 have valid astrometry (median `paczynski3_chi2_dof = 1.794`).
     - `paczynski3_flag_negative` (634 True) tracks the negative-$u_0$ parallax branch (587/634 have `paczynski2_u0 < 0`), NOT directly $\hat{\theta}_E < 0$! Separately, **298/1,276** events actually have **negative fitted** `paczynski3_einstein_radius < 0` (many extreme $|\hat{\theta}_E| > 20\,\text{mas}$ outliers are crowded-field/binary contaminants, which we explicitly filtered out by requiring $|\hat{\theta}_E| < 10\,\text{mas}$ and $|\mu_{\rm rel}| < 30\,\text{mas/yr}$).
   - **Top Shortlisted Targets (15 total in `candidate_shortlist.csv`):**
     - **#1 `2032454944878107008`** ($G=15.61, t_E=276.5\,\text{d}, u_0=-0.046, f_{s,G}=0.468, \theta_E=1.77\pm0.07\,\text{mas}\,[25.6\sigma]$): massive joint failure (`p2=83.2`, `p3=65.1`).
     - **#2 `4042928139682133120`** ($G=17.04, t_E=107.9\,\text{d}, u_0=-0.088$): joint failure (`p2=10.16`, `p3=61.58`) with **$-7.8\sigma$ negative $\theta_E = -2.50\,\text{mas}$**.
     - **#3 `6059400613544951552`** ($G=13.61, t_E=49.5\,\text{d}, \theta_E=1.99\pm0.04\,\text{mas}\,[47.8\sigma]$): **achromatic $f_s \approx 0.54$** ($G=0.550, BP=0.530, RP=0.553$) with clean photometry (`p2=0.075`) and moderate astrometric shape residual (`p3=3.40`) — direct laboratory for Smoking Gun 1!
     - **#4 `Gaia-BHOI-027` (`1375023957225438976`)**: $e=0.9895, r_{\rm peri}=0.019\,\text{AU}\,(4.1\,R_\odot), m_2=3.65\,M_\odot$ (mass gap!), `gof=3.39`, `fluxratio=-0.23`.
     - **#5 `4050302358026285312`** ($G=14.52, f_s=1.000, t_E=60.5\,\text{d}$): clean photometry (`p2=0.23`) with **$-24.1\sigma$ negative $\theta_E = -1.27\,\text{mas}$** (`p3=17.34`).
     - Plus #6 `4053164279372999680` (deep $u_0=-0.092$, `p3=34.6`), #7 `4055680099471023616` (mass-gap $M=2.75\,M_\odot$, joint `p2=1.74, p3=4.58`), #8 `Gaia-BHOI-111` ($e=0.806$, `gof=18.86`, `tuwe=1.137`), #10 `Gaia-BH21` (WD+$10.2\,M_\odot$ dark companion, max Conf-1 `jitter=0.307` mas), #12 `Gaia-BHOI-123` ($m_2=4.46\,M_\odot, r_{\rm peri}=0.255\,\text{AU}$, 16 orbits in DR4), #13 `Gaia-BHOI-085` (max catalog `tuwe=1.268`), and #15 `4511290951726598656` (clean $6.07\,M_\odot$ isolated BH control).

### Judgment Update
- **Upgraded:** Hollow transparent Q-shells have **genuinely unique, non-degenerate smoking guns** in joint Gaia DR4 photometry + astrometry that CANNOT be mimicked by PSPL, FSPL, opaque spheres, or diffuse solid boson stars (specifically the achromatic $f_s=0.5$ exterior hyper-shift, the 5-image double-Einstein-ring regime $\xi\in(1/\sqrt{2},1)$, the diffuse M-curve + Z-cliff for $\xi > 1$, and the sign-reversing fold-caustic centroid snap for $\xi < 1$).
- **Downgraded / Corrected:** 1PN GR orbital precession in `BhTwoBodyOrbit` is **ruled out as an astrometric observable** ($\le 0.2\,\mu\text{as}$), and catalog-level `paczynski3_flag_negative` is a $u_0$-sign branch flag rather than a direct inverted-centroid indicator; extreme $|\theta_E| > 20\,\text{mas}$ anomalies in `VariMicrolensing` are predominantly astrometric binaries/crowding contaminants.

### Next Action (Wave 2)
1. **Targeted ESA DataLink Fetch:** Download `EPOCH_PHOTOMETRY` and `EPOCH_ASTROMETRY` for the top 15 `source_id`s in `candidate_shortlist.csv` (starting with Ranks #1–#7).
2. **Joint Hypothesis-Testing Fit (Red-Team Ready):** On actual epoch data, jointly fit **(H0)** binary-lens / binary-source / luminous-lens blend / parallax-sign flip (null astrophysical hypotheses!) vs **(H1)** finite-thickness hollow Q-shell $(\xi, \delta)$ and **(H2)** solid Gaussian boson star, computing $\Delta\chi^2$ and BIC directly on raw scan-angle AL residuals + G/BP/RP epoch fluxes.

---

## 3. Three Pre-Audit Checks (All Automated & Passed)

| Pre-Audit Check | Specific Tests Executed | Verified Numerical Result | Status |
| :--- | :--- | :--- | :--- |
| **(a) Leading terms, boundaries & smooth weights** | 1) Gaussian Q-shell mass integral $2\int_0^\infty \kappa(x)x\,dx = 1$ ($\delta=0.02,0.05,0.15$); 2) Small-$x$ leading slope $m(10^{-3})/(\kappa_0 x^2) - 1$; 3) Exact boundary $m(\infty)=1$; 4) Monotonic convergence $\delta=0.15\to0.05\to0.02\to 0$; 5) Exact Witt-Mao (1994) center FSPL check $A_{\rm FSPL}(0;\rho_*)=\sqrt{1+4/\rho_*^2}$ (singularity-free lens-centered 1D quadrature). *(Caught and fixed both an initial `natural` spline bug forcing $m''(0)=0$ and 2D FSPL ringing at $u<\rho_*$!)* | Mass norm err $\le 1.13\times 10^{-9}$; leading $x\to 0$ err $= 1.11\times 10^{-7}$; thin-limit rel err $A$: $1.40\times 10^{-1} \to 1.40\times 10^{-3} \to 2.24\times 10^{-4}$; FSPL $A(0)$ err $= 8.88\times 10^{-16}$ | **PASS** |
| **(b) Coefficient/normalization consistency & common-sample validity** | 1) Exact Golden-Ratio caustic ($\xi=1$) & rational caustic ($\xi=1.5$); 2) Exterior identities $A_{\rm ext}-1 = \frac{1}{2}(A_{\rm PSPL}-1)$ & $\delta\theta_{\rm ext} = (\sqrt{u^2+4}-u)/2$; 3) Burke's odd-number parity $\sum\operatorname{sgn}(\mu_i)=+1$ across all $\xi\in\{0.3,0.7,0.85,1.0,1.5,2.5\}$; 4) Max lens-equation root residual; 5) Common-sample filter removing 84 zero-error astrometry rows and unphysical $|\theta_E|>10\,\text{mas}$ / $|\mu_{\rm rel}|>30\,\text{mas/yr}$ crowding contaminants. | Caustic err $\le 2.22\times 10^{-16}$; exterior identity err $\le 1.78\times 10^{-15}$; parity sum $= +1$ identically (incl. 5-image $\xi=0.85$); max root resid $\le 3.65\times 10^{-13}$; smooth $\xi=0.7$ snap $-1.175$ to $+0.734\,\theta_E$ | **PASS** |
| **(c) Error margins, numerical convergence & conservation laws** | 1) Spline grid refinement ($N=800\to 2000\to 6000$) on Gaussian Q-shell ($\xi=1.5,\delta=0.05$); 2) Direct DOP853 2D ODE integration of penetrating hollow-shell orbit vs exact $\Delta\omega_{\rm shell}$ at 1% and deep penetration + $E, L$ conservation; 3) Simulated PSPL fit bias check on exterior passes. | Grid $2000\to 6000$: $\Delta A/A = 9.62\times 10^{-13}$, $\Delta(\delta\theta) = 1.96\times 10^{-13}$; ODE vs exact: err $= 1.03\times 10^{-5}\,\text{rad}$ (1% pen) & $5.37\times 10^{-8}\,\text{rad}$ (deep), $\Delta L/L \le 2.4\times 10^{-15}$, $\Delta E/E \le 4.6\times 10^{-14}$ | **PASS** |

---

## 4. Earliest Open Bottleneck & Honest Null-Hypothesis Risks

**Earliest Open Bottleneck:** Summary catalog columns (`paczynski0/1/2/3` and Keplerian `gof/jitter`) CANNOT distinguish a hollow-shell caustic crossing or centroid snap from **ordinary astrophysical confounders**:
1. **Binary lenses (2L1S) & binary sources (1L2S)** produce huge `paczynski2_chi2_dof` and `paczynski3_chi2_dof` (likely explaining many Rank #1–#2 type events unless the light curve exhibits circularly symmetric twin horns + flat central plateau + radial centroid jump!).
2. **Parallax-vector $180^\circ$ mis-orientation or luminous moving lenses** can produce negative fitted `paczynski3_einstein_radius` (such as Rank #5 `4050302358026285312`) without exotic lensing.
3. **Equal-color unresolved stellar binaries (twin blends)** can mimic achromatic $f_s \approx 0.5$ photometry (Rank #3 `6059400613544951552`), though their astrometric shift is suppressed by $\sim f_s$ rather than enhanced past $0.3536\,\theta_E$.

**Resolution path:** Directly fetching Gaia DR4 `EPOCH_ASTROMETRY` + `EPOCH_PHOTOMETRY` for the 15 shortlisted targets in Round 2 immediately breaks all three degeneracies.
