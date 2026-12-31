# Seat A5 Round 4 Phase 1 — Independent 2D-FSPL Reference & Nested-Statistics Audit Readiness

- **Seat**: A5 (Independent 2D-FSPL & Nested-Statistics Verifier), Track A (`track-A-hollow-gaia`)
- **Date**: 2026-12-30
- **Deliverables in `seat-5`**:
  - [`round4_2d_fs_benchmark.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/round4_2d_fs_benchmark.py)
  - [`round4_benchmark.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/round4_benchmark.json)
  - [`round4_prep.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/round4_prep.md)
- **Compute Policy**: CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=4`), RAM < 3 GB. Wave 1 and Wave 2 files remain untouched.

---

## 1. Independent 2D Finite-Source Lensing Quadrature Reference

To eliminate the caustic singularities and 1D disk-chord bias identified in Codex's referee report (Section 5.6), we built **three independent 2D finite-source magnification integrators** across $\rho_* \in \{0.01, 0.05, 0.15\}$ for point-lens (PSPL), thin hollow spherical shells ($\xi \in \{0.3, 0.85, 1.0, 1.5\}$), and uniform thick hollow shells ($\delta = 0.35$, $\xi \in \{0.3, 0.85, 1.0, 1.5\}$):

1. **Method G (Exact 2D Green's-Theorem Boundary Integral)**:
   Using the exact image-plane area measure $I(u) = \int_{r \ge 0,\, |u_{\rm signed}(r)| \le u} r\,dr = \int_0^u u' A_{\rm pt}(u')\,du'$ (which is continuous and bounded even across caustics) and $\nabla \cdot (I(u)\vec{u}/u^2) = A_{\rm pt}(u)$, the 2D source-disk integral reduces identically to a smooth 1D boundary integral over $\partial D(\vec{u}_0, \rho_*)$ split at caustic intersections:
   $$A_{\rm FS}(u_0; \rho_*) = \frac{1}{\pi\rho_*} \int_0^\pi 2\,\frac{I(u(\psi))}{u(\psi)^2}(\rho_* + u_0\cos\psi)\,d\psi.$$
2. **Method C (2D Adaptive Image-Plane Polar Quadrature)**:
   Integrates $2\,\Phi_{\rm disk}(|u_{\rm signed}(r)|; u_0, \rho_*)\,r\,dr / (\pi\rho_*^2)$ across exact level-crossing intervals of $|u_{\rm signed}(r)| = |u_0 \pm \rho_*|$ via adaptive Gauss-Kronrod (`scipy.integrate.quad`). The integrand is strictly bounded by $2\pi r$ everywhere (zero caustic divergence).
3. **Method P (2D Source-Centered Polar Composite Gauss–Legendre, $96 \times 96$)**:
   Evaluates $(s, \psi)$ quadrature over the source disk using vectorized monotone-branch Newton root-finding (no `detA >= 1e-2` clipping).
4. **Old Round-3 1D Chord Baseline**:
   Reproduces `round3_real_dr4_fit.py` lines 792–809 (`16-pt` Gauss–Chebyshev radial chord $u = |u_0 + \rho_* s|$), both unclipped and with Round 3's line-224 `detA >= 1e-2` magnification clipping.

### 1.1 Cross-Method Agreement & Exact Error of Old 1D Chord Approximation

| Lens Model | `max rel(G vs Adapt)` | `max rel(G vs 2D-GL)` | `Old 1D Chord (unclipped)` | `Old 1D Chord (clip 1e-2)` | Worst Case $(u_0, \rho_*)$ |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `point_mass` (PSPL) | `1.21e-11` | `1.74e-02` | **123.74%** | **123.21%** | $u_0=0.075, \rho_*=0.15$ ($A_{2\rm D}=12.50$ vs $27.90$) |
| `thin_shell_xi0.3` | `2.87e-09` | `1.21e-02` | **123.70%** | **122.74%** | $u_0=0.075, \rho_*=0.15$ ($A_{2\rm D}=12.55$ vs $27.95$) |
| `thin_shell_xi0.85` | `9.29e-07` | `4.35e-02` | **109.82%** | **88.65%** | $u_0=0.0, \rho_*=0.05$ ($A_{2\rm D}=92.04$ vs $173.64$) |
| `thin_shell_xi1.0` | `3.01e-06` | `5.50e-02` | **106.87%** | **79.63%** | $u_0=0.0, \rho_*=0.05$ ($A_{2\rm D}=25.64$ vs $46.05$) |
| `thin_shell_xi1.5` | `6.20e-05` | `7.15e-02` | **14.25%** | **14.25%** | $u_0=0.8333, \rho_*=0.15$ ($A_{2\rm D}=3.59$ vs $3.08$) |
| `thick_shell_d0.35_xi0.3` | `1.00e-06` | `1.21e-02` | **123.70%** | **122.73%** | $u_0=0.075, \rho_*=0.15$ ($A_{2\rm D}=12.55$ vs $27.95$) |
| `thick_shell_d0.35_xi0.85` | `2.08e-06` | `1.21e-01` | **255.91%** | **106.59%** | $u_0=0.0730, \rho_*=0.15$ ($A_{2\rm D}=44.64$ vs $92.23$) |
| `thick_shell_d0.35_xi1.0` | `1.03e-05` | `1.33e-01` | **154.24%** | **112.53%** | $u_0=0.2821, \rho_*=0.05$ ($A_{2\rm D}=16.69$ vs $35.47$) |
| `thick_shell_d0.35_xi1.5` | `7.20e-10` | `1.73e-03` | **2.83%** | **2.83%** | $u_0=0.8, \rho_*=0.15$ ($A_{2\rm D}=2.73$ vs $2.65$) |

**Key Numerical Findings**:
1. **Old 1D Chord Failure**: Collapsing the 2D source disk onto a 1D radial chord produces **79%–256% errors** near caustics and central Einstein rings (and **14.25%** even on $\xi=1.5$ thin shells, **2.83%** on caustic-free $\xi=1.5$ thick shells).
2. **Naive 2D Source-Disk Polar GL Warning**: Even a `96 x 96` 2D polar Gauss–Legendre grid in source coordinates $(s, \psi)$ incurs **1.2%–13.3% errors** when a caustic cuts through the source disk without caustic-aligned splitting.
3. **Green's-Theorem vs Image-Plane Adaptive Convergence**: Methods **G** and **C** completely avoid caustic singularities and agree to **`1.2e-11` (PSPL)**, **`2.9e-9`–`6.2e-5` (thin shells)**, and **`7.2e-10`–`1.0e-5` (thick shells)** — giving our Round-4 verifier an independent gold-standard precision of $\le 6\times 10^{-5}$ (and $\le 10^{-8}$ away from cusps).

---

## 2. Automated Round-4 Audit Checker (`Round4AuditChecker`)

`Round4AuditChecker` in [`round4_2d_fs_benchmark.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/round4_2d_fs_benchmark.py) is ready to audit A2's `round4_bulletproof_results.json` automatically along three axes:

1. **Nested-Model Ordering (`check_nested_ordering`)**: Recursively scans all `unblended_fs1` vs `free_blend` scalar best-fits and full `chi2_min + delta_chi2` / `chi2_grid` profiles for any $\chi^2_{\rm free} > \chi^2_{\rm fixed} + 10^{-6}$.
   - **Self-Test Verified on Round-3 JSON**: Tested against `seat-2/round3_real_dr4_results.json` (`tol=1e-2`), it automatically caught **all 13 nested violations out of 112 pairs**, including Codex's exact `ThinHollowShell_d0.05` $\xi=2.30$ failure (`931.008` fixed vs `3886.120` free) and `ThickHollowShell_d0.35` $\xi=0.25$ failure (`100.126` vs `100.296`).
2. **Independent Random-Point $\chi^2(\xi)$ Verification (`verify_excluded_interval_point`)**: Re-evaluates the 2D-FSPL $\chi^2(\xi_{\rm test})$ at random $\xi_{\rm test}$ points inside every claimed excluded interval using Method G/C (zero 1D chord, zero `detA` clipping) to verify that no missed local minimum beats $\chi^2_{\rm best} + \Delta\chi^2_{\rm crit}$.
3. **Precision-Label Hygiene (`check_precision_labels`)**: Flags any report asserting $< 10^{-12}$ precision on 2D FSPL quadrature or empirical $\chi^2$ fits, enforcing honest separation between analytic 1D limits ($10^{-14}$–$10^{-16}$) and 2D finite-source quadrature ($10^{-6}$–$10^{-10}$).
