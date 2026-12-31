# First-Principles Gravitational Lensing & Orbital Dynamics of 3D Hollow Transparent Macroscopic Quantum Objects (Q-Shells)

**Seat A2 (Blue Team Lead) — Track A: Hollow & Transparent Macroscopic Quantum Objects in Gaia DR4**  
**Code companion:** [`hollow_lens_and_gaia_screen.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/hollow_lens_and_gaia_screen.py)  
**Verified numerical log:** [`numerical_audit_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/numerical_audit_results.json)

---

## 1. Fundamental Weak-Field GR Lensing Equations

Consider a static, localized, spherically symmetric, optically transparent mass distribution $\rho(r)$ of total mass $M$ in the weak-field General Relativistic limit ($|\Phi|/c^2 \ll 1$, characteristic size $R_s \gg R_{\rm Schw} = 2GM/c^2$, and thin-lens hierarchy $R_s \ll D_L, D_{LS}$). The perturbed Minkowski metric is
$$ds^2 = -\!\left(1 + \frac{2\Phi}{c^2}\right)c^2 dt^2 + \left(1 - \frac{2\Phi}{c^2}\right)d\mathbf{x}^2, \qquad \nabla^2\Phi = 4\pi G\rho(r).$$
Integrating the transverse null geodesic equation along the unperturbed ray at 2D impact parameter $\mathbf{b}$ in the lens plane yields the Einstein deflection angle
$$\hat{\boldsymbol{\alpha}}(\mathbf{b}) = \frac{2}{c^2}\int_{-\infty}^{+\infty}\nabla_\perp\Phi(\mathbf{b}, z)\,dz = \frac{4 G M_{\rm cyl}(b)}{c^2 b}\,\hat{\mathbf{b}},$$
where the 2D projected surface mass density $\Sigma(b)$ and enclosed cylindrical mass $M_{\rm cyl}(b)$ are
$$\Sigma(b) = \int_{-\infty}^{+\infty}\rho\!\left(\sqrt{b^2+z^2}\right)dz = 2\int_b^\infty \frac{\rho(r)\,r\,dr}{\sqrt{r^2-b^2}}, \qquad M_{\rm cyl}(b) = 2\pi\int_0^b \Sigma(b')\,b'\,db'.$$

Normalizing angles to the point-mass angular Einstein radius
$$\theta_E = \sqrt{\frac{4GM}{c^2}\frac{D_{LS}}{D_L D_S}}, \qquad R_E = D_L\theta_E, \qquad \Sigma_{\rm cr} = \frac{c^2 D_S}{4\pi G D_L D_{LS}} = \frac{M}{\pi R_E^2},$$
we define dimensionless source position $\mathbf{u} = \boldsymbol{\beta}/\theta_E$, image position $\mathbf{x} = \boldsymbol{\theta}/\theta_E$ ($b = |x|R_E$), shell radius ratio $\xi \equiv R_s / R_E = \theta_s/\theta_E$, enclosed cylindrical mass fraction $m(|x|) \equiv M_{\rm cyl}(|x|R_E)/M$, and convergence $\kappa(|x|) \equiv \Sigma(|x|R_E)/\Sigma_{\rm cr} = \frac{1}{2|x|}\frac{dm}{d|x|}$.

Along the axis connecting the lens center and source ($u \ge 0$, allowing signed $x \in (-\infty, +\infty)$), the scalar lens equation, reduced deflection angle, Jacobian eigenvalues, signed image magnification, total photometric magnification, and flux-weighted astrometric centroid shift (in units of $\theta_E$) are:
$$u(x) = x - \alpha(x), \qquad \alpha(x) = \frac{m(|x|)}{x},$$
$$\lambda_t(x) = \frac{u(x)}{x} = 1 - \frac{m(|x|)}{x^2}, \qquad \lambda_r(x) = \frac{du}{dx} = 1 + \frac{m(|x|)}{x^2} - 2\kappa(|x|),$$
$$\mu_i = \frac{1}{\lambda_t(x_i)\lambda_r(x_i)}, \qquad A(u) = \sum_i |\mu_i|, \qquad \delta\theta(u) \equiv x_c(u) - u = \frac{\sum_i |\mu_i|\,\alpha(x_i)}{\sum_i |\mu_i|}.$$
For reference, the point-mass Paczyński (PSPL, $m=1$) solution has two images $x_\pm = \frac{u \pm \sqrt{u^2+4}}{2}$ with
$$A_{\rm PSPL}(u) = \frac{u^2+2}{u\sqrt{u^2+4}}, \qquad \delta\theta_{\rm PSPL}(u) = \frac{u}{u^2+2} \le \frac{1}{2\sqrt{2}} \approx 0.353553 \quad (\text{max at } u = \sqrt{2}).$$

---

## 2. Exact Theory of the Infinitesimally Thin 3D Hollow Spherical Shell ($\Delta R \to 0$)

### 2.1 Projected Surface Density $\Sigma(b)$ and Enclosed Cylindrical Mass $M_{\rm cyl}(b)$
For a 3D hollow spherical shell of mass $M$ and radius $R_s$,
$$\rho(r) = \frac{M}{4\pi R_s^2}\,\delta(r - R_s).$$
Even though the 3D Newtonian force inside the cavity ($r < R_s$) vanishes identically by Newton's Shell Theorem, a photon traversing the cavity at impact parameter $b < R_s$ pierces both the front and back shell walls. Its 2D projected surface density is **non-zero and limb-brightened**:
$$\Sigma(b) = 2\int_b^\infty \frac{M}{4\pi R_s^2}\frac{\delta(r-R_s)\,r\,dr}{\sqrt{r^2-b^2}} = \begin{cases} \dfrac{M}{2\pi R_s^2}\dfrac{1}{\sqrt{1 - (b/R_s)^2}}, & b < R_s, \\ 0, & b > R_s. \end{cases}$$
Integrating $\Sigma(b')$ over the cylinder of radius $b \le R_s$ (equivalently, taking the fractional area of two spherical caps of height $h = R_s - \sqrt{R_s^2 - b^2}$ via Archimedes' hat-box theorem):
$$M_{\rm cyl}(b) = 2\pi\int_0^b \Sigma(b')\,b'\,db' = \begin{cases} M\left[1 - \sqrt{1 - (b/R_s)^2}\right], & b \le R_s, \\ M, & b \ge R_s. \end{cases}$$

In dimensionless coordinates ($x = b/R_E$, $\xi = R_s/R_E$), using the cancellation-free rationalized form for $|x| \le \xi$:
$$m(x;\xi) = \begin{cases} 1 - \sqrt{1 - (x/\xi)^2} = \dfrac{(x/\xi)^2}{1 + \sqrt{1 - (x/\xi)^2}}, & |x| \le \xi, \\ 1, & |x| \ge \xi, \end{cases}$$
$$\kappa(x;\xi) = \begin{cases} \dfrac{1}{2\xi^2\sqrt{1-(x/\xi)^2}}, & |x| < \xi, \\ 0, & |x| > \xi, \end{cases} \qquad \alpha(x;\xi) = \begin{cases} \dfrac{x}{\xi^2\!\left(1 + \sqrt{1-(x/\xi)^2}\right)}, & |x| \le \xi, \\ \dfrac{1}{x}, & |x| \ge \xi. \end{cases}$$

**Key structural property:** Unlike any centrally peaked solid object (boson star, Plummer, or NFW profile), $\kappa(x)$ has its **minimum** at the center, $\kappa_0 \equiv \kappa(0;\xi) = \frac{1}{2\xi^2}$, and **diverges monotonically** as an integrable $(1 - x^2/\xi^2)^{-1/2}$ singularity at the shell limb $x \to \xi^-$. Consequently, $\alpha(x)$ is continuous at $x = \xi$ with peak $\alpha(\xi) = 1/\xi$, but exhibits a sharp **derivative cusp**:
$$\left.\frac{d\alpha}{dx}\right|_{x\to\xi^-} = +\infty, \qquad \left.\frac{d\alpha}{dx}\right|_{x\to\xi^+} = -\frac{1}{\xi^2}.$$

### 2.2 Exact Trigonometric Parametrization, Critical Curves, and Caustics
Inside the shell ($|x| \le \xi$), substitute $x = \xi\sin\phi$ with $\phi \in [-\pi/2, \pi/2]$ ($\sqrt{1-(x/\xi)^2} = \cos\phi$). Using $(1-\cos\phi)/\sin\phi = \tan(\phi/2)$, the interior lens equation and Jacobian eigenvalues simplify to:
$$u(\phi) = \xi\sin\phi - \frac{1}{\xi}\tan\!\left(\frac{\phi}{2}\right),$$
$$\lambda_t(\phi) = 1 - \frac{1}{\xi^2(1+\cos\phi)}, \qquad \lambda_r(\phi) = 1 - \frac{1}{\xi^2\cos\phi(1+\cos\phi)}.$$

Because $\cos\phi(1+\cos\phi)$ decreases strictly monotonically from $2$ ($\phi=0$) to $0$ ($\phi=\pi/2$), solving $\lambda_r = 0$ and $\lambda_t = 0$ yields **exact closed-form critical curves and caustics** across three topological regimes of $\xi$:

1. **Universal Smooth Interior Radial Caustic ($\xi > 1/\sqrt{2} \approx 0.707107$):**  
   Even when the central convergence is arbitrarily sub-critical ($\kappa_0 = \frac{1}{2\xi^2} \ll 1$), the limb divergence guarantees a unique radial critical curve $x_r(\xi) \in (0, \xi)$ solving $\cos\phi_r(1+\cos\phi_r) = \xi^{-2}$:
   $$\cos\phi_r = \frac{-1 + \sqrt{1 + 4/\xi^2}}{2}, \qquad x_r(\xi) = \xi\sin\phi_r, \qquad u_r(\xi) = x_r(\xi) - \frac{\tan(\phi_r/2)}{\xi} > 0.$$
   - **Exact Golden-Ratio Benchmark ($\xi = 1$):** $\cos\phi_r = \varphi^{-1} = \frac{\sqrt{5}-1}{2}$, yielding $x_r(1) = \varphi^{-1/2} = 0.786151377757$, $u_r(1) = \varphi^{-5/2} = 0.300283106001$ (verified numerically to $1.1\times 10^{-16}$).
   - **Exact Rational Benchmark ($\xi = 3/2$):** $\cos\phi_r = 1/3$, yielding $x_r(1.5) = \sqrt{2} = 1.414213562373$, $u_r(1.5) = \frac{2\sqrt{2}}{3} = 0.942809041582$ (verified to $2.2\times 10^{-16}$).

2. **Limb Cusp / Fold Caustic ($x = \pm\xi$):**  
   Maps to $u_{\rm limb}(\xi) = |\xi - 1/\xi|$. For $\Delta R = 0$ it produces a finite magnification step; for any finite wall thickness $\Delta R > 0$, it resolves into a smooth fold caustic $A(u) \propto |u - u_{\rm fold}|^{-1/2}$.

3. **Tangential Critical Curves (Einstein Rings at $u = 0$):**
   - Outer Einstein ring at $x_{t,\rm out} = 1$ exists iff $\xi \le 1$.
   - **Inner Einstein ring** at $x_{t,\rm in}(\xi) = \sqrt{2 - 1/\xi^2} < \xi$ exists iff $\frac{1}{\sqrt{2}} < \xi \le 1$.

### 2.3 Complete Phase Diagram of Image Multiplicity Across $\xi$

| Regime | $\xi = R_s/R_E$ | $\kappa_0$ | Einstein Rings ($u=0$) | Caustic Radii ($u>0$) | Image Multiplicity Zones ($u$ increasing from $0$) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Compact Shell** | $0 < \xi \le 1/\sqrt{2}$ | $\ge 1$ | 1 ($x_t = 1$) | $u_{\rm cusp} = \frac{1}{\xi}-\xi$ | **3 images** ($0 < u < u_{\rm cusp}$) $\to$ **1 image** ($u > u_{\rm cusp}$) |
| **Trans-Einstein Shell** | $1/\sqrt{2} < \xi < 1$ | $(0.5, 1)$ | **2 concentric** ($x_{t,\rm in}, 1$) | **2 concentric** ($u_r$ & $u_{\rm cusp}$) | **5 images** ($0 < u < \min$) $\to$ **3 images** $\to$ **1 image** ($u > \max$) |
| **Critical Shell** | $\xi = 1$ | $0.5$ | 1 degenerate ($x_t = 1$) | $u_r = \varphi^{-5/2} \approx 0.3003$ | **3 images** ($0 < u < u_r$) $\to$ **1 image** ($u > u_r$) |
| **Diffuse / Extended Shell** | $\xi > 1$ | $< 0.5$ | None | Annular ring $[u_{\rm in}, u_r]$, $u_{\rm in} = \xi - \frac{1}{\xi}$ | **1 image** ($0 < u < u_{\rm in}$) $\to$ **3 images (all $x>0$)** ($u_{\rm in} < u < u_r$) $\to$ **1 image** ($u > u_r$) |

*Table 1: Verified quantitatively for $\xi \in \{0.3, 0.7, 0.85, 1.0, 1.5, 2.5\}$ in `hollow_lens_and_gaia_screen.py`. Burke's odd-number parity sum $\sum_i \operatorname{sgn}(\mu_i) = +1$ holds identically at every non-caustic $u$ across all regimes.*

Notice the **topological impossibility theorem** separating a hollow shell from any centrally peaked solid boson star (e.g., 3D Gaussian sphere $\rho \propto e^{-r^2/R_s^2}$, $\kappa(x) = \xi^{-2}e^{-x^2/\xi^2}$):
- A solid Gaussian boson star has at most **1 Einstein ring** and **3 images** for $\xi < 1$, and **0 caustics / strictly 1 image** for all $\xi \ge 1$.
- A hollow spherical shell achieves **5 images & double concentric Einstein rings** for $\xi \in (1/\sqrt{2}, 1)$ (verified at $\xi = 0.85$: $x_{t,\rm in}=0.7848$, $x_{t,\rm out}=1.0$, $u_r=0.1183$, $u_{\rm cusp}=0.3265$), AND retains a **3-image caustic ring** arbitrarily deep in the diffuse regime $\xi > 1$!

---

## 3. Finite-Thickness Hollow Q-Shells & Critical Wall-Thickness Scaling

In a gauged $U(1)$ scalar soliton (Q-shell), Coulomb self-repulsion clears the interior while wall tension sets finite thickness $\Delta R$ ($\delta \equiv \Delta R/R_s$). We solve two explicit finite-thickness profiles:

1. **Smooth 3D Gaussian Q-Shell:**
   $$\rho_{\rm Gauss}(r) = \frac{M}{Z(\delta)\,4\pi R_s^2\sqrt{2\pi}\,\Delta R}\exp\!\left(-\frac{(r-R_s)^2}{2\Delta R^2}\right),$$
   with exact 3D normalization
   $$Z(\delta) = (1+\delta^2)\frac{1 + \operatorname{erf}\!\left(\frac{1}{\sqrt{2}\delta}\right)}{2} + \frac{\delta}{\sqrt{2\pi}}\,e^{-1/(2\delta^2)}.$$
   By Archimedes' shell superposition, substituting $r = \sqrt{b^2+z^2}$ removes all endpoint singularities:
   $$\kappa(x) = \frac{1}{2\xi^2 Z(\delta)\sqrt{2\pi}\,\delta}\int_0^\infty \exp\!\left(-\frac{\left(\sqrt{(x/\xi)^2+z^2}-1\right)^2}{2\delta^2}\right)dz, \qquad m(x) = 2\int_0^x \kappa(x')\,x'\,dx'.$$
2. **Uniform Thick Hollow Shell ($R_1 \le r \le R_2$, closed-form cross-check):**
   $$m_{\rm unif}(x) = \frac{\xi_2^3\left[1-(1-\min(1,x^2/\xi_2^2))^{3/2}\right] - \xi_1^3\left[1-(1-\min(1,x^2/\xi_1^2))^{3/2}\right]}{\xi_2^3 - \xi_1^3}.$$

Expanding the Gaussian limb integral around $b = R_s - \eta\Delta R$ ($z = \sqrt{2 R_s\Delta R}\,s$) yields the peak convergence at the shell limb:
$$\kappa_{\max}(\xi,\delta) \simeq \frac{I(\eta_*)}{2\sqrt{\pi}\,\xi^2\sqrt{\delta}} \approx \frac{0.511}{\xi^2\sqrt{\delta}}, \qquad I(\eta_*) = \max_\eta \int_0^\infty e^{-(s^2-\eta)^2/2}\,ds \approx 1.812.$$
Consequently, the radial caustic ($\min \lambda_r < 0$, requiring $2\kappa_{\max} - \bar{\kappa} > 1$) survives for wall thicknesses satisfying the dimensionless scaling law
$$\delta = \frac{\Delta R}{R_s} \lesssim \frac{1}{\xi^4}.$$
Even above this caustic threshold ($\xi^{-4} \lesssim \delta \lesssim 0.4$), $\kappa(x)$ remains **limb-peaked** ($\kappa_{\max} > \kappa_0$), so a diffuse thick Q-shell **still produces a smooth M-shaped (double-humped) light curve with a central dip**, unlike the single central dome of a solid boson star or finite-source PSPL.

---

## 4. Smoking-Gun Observables in the Joint $(A(t), \delta\theta(t))$ Plane

Our first-principles derivation reveals **three distinct, quantitatively sharp smoking-gun phenomena** that uniquely separate a hollow transparent shell from PSPL, finite-source PSPL (FSPL), opaque dark spheres, and solid boson stars:

### Smoking Gun 1: Exact Exterior 50%-Blend Photometric Degeneracy vs Astrometric Hyper-Shift ($u > u_{\rm out}$)
In the exterior 1-image zone ($u > u_{\rm out} = \max(u_r, u_{\rm cusp})$), the secondary negative-parity image $x_-$ is absent while the primary image $x_+ = \frac{u+\sqrt{u^2+4}}{2}$ is **exact**. Because $|\mu_+| - |\mu_-| = 1$ identically for a point mass,
$$A_{\rm shell, ext}(u) = |\mu_+(u)| = 1 + \frac{1}{2}\left[A_{\rm PSPL}(u) - 1\right] \equiv F_{\rm blended\ PSPL}(u;\; f_s = 1/2),$$
$$\delta\theta_{\rm shell, ext}(u) = x_+(u) - u = \frac{\sqrt{u^2+4} - u}{2} > \delta\theta_{\rm PSPL}(u) = \frac{u}{u^2+2}.$$
**Observable consequences (verified to $2\times 10^{-16}$):**
1. **Achromatic $f_s = 0.500$ Photometric Mimic:** A completely unblended, dark hollow shell produces photometry **mathematically identical to a 50%-blended PSPL across all passbands** ($f_{s,G} = f_{s,BP} = f_{s,RP} = 0.500$ — strictly achromatic!).
2. **Astrometric Hyper-Shift Violating the PSPL Ceiling:** Because no opposite-side image $x_- < 0$ drags the centroid back, $\delta\theta_{\rm shell, ext}(u)$ **never turns over at $u = \sqrt{2}$** and **shatters the universal PSPL astrometric ceiling** $\delta\theta_{\max,\rm PSPL} = 0.3536\,\theta_E$ — reaching $0.618\,\theta_E$ at $u=1$ ($1.85\times$ unblended PSPL; $3.24\times$ blended $f_s=0.5$ PSPL) and up to $0.861\,\theta_E$ at $u = u_r^+$ for $\xi=1$ ($2.44\times$ the PSPL ceiling!).
3. **Quantified $\theta_{E,\rm ast}/\theta_{E,\rm phot}$ Mismatch:** Fitting standard PSPL pipelines (`paczynski0/1/3`) to a simulated exterior pass gives:
   - $\xi = 1.5, u_0 = 1.05$: `paczynski1` recovers $f_s = 0.500000$ (residual $2.2\times 10^{-16}$), while `paczynski3` overestimates $\theta_{E,\rm ast}/\theta_{E,\rm true} = 1.386$ (unblended astrometric template) or **$2.633$** ($f_s=0.5$ blended template), and $\theta_{E,\rm ast}/\theta_{E,\rm phot} = \mathbf{1.810}$ (unblended `paczynski0`).
   - $\xi = 1.0, u_0 = 0.50$: $f_s = 0.500000$ (residual $6.7\times 10^{-16}$), $\theta_{E,\rm ast}/\theta_{E,\rm true} = 1.607$ (unblended) / **$3.012$** ($f_s=0.5$ blended), $\theta_{E,\rm ast}/\theta_{E,\rm phot} = \mathbf{2.210}$.

### Smoking Gun 2: M-Shaped Light Curve + Inward "Z-Cliff" Astrometric Loop ($\xi > 1$, Caustic Crossing)
When a source crosses a diffuse hollow shell ($u_0 < u_{\rm in} = \xi - 1/\xi$):
- **Photometry:** Symmetric twin caustic horns at $u \in [u_{\rm in}, u_r]$ flank a **flat central magnification plateau** $A(0) = (1 - \frac{1}{2\xi^2})^{-2}$ ($A(0) = 1.653$ for $\xi=1.5$; $1.182$ for $\xi=2.5$) — strictly lower than the horns (unlike FSPL or a solid boson star, which produce a single smooth central dome, and unlike an opaque sphere, which eclipses to $A=0$).
- **Astrometry:** Just outside $u_r^+$, the centroid rides the exterior hyper-shift $\delta\theta(u_r^+) = x_+(u_r) - u_r$ ($+0.634\,\theta_E$ at $\xi=1.5$; $+0.861\,\theta_E$ at $\xi=1.0$). Crossing $u_r^-$ ignites the interior radial-caustic pair at $x_r < \xi$ with infinite magnification, causing an **instantaneous inward cliff drop** to $\delta\theta(u_r^-) = \alpha(x_r)$ ($+0.471\,\theta_E$ at $\xi=1.5$, drop $-0.163\,\theta_E$; $+0.486\,\theta_E$ at $\xi=1.0$, drop $-0.375\,\theta_E$), creating a distinctive **Z-hooked 2D astrometric loop**.

### Smoking Gun 3: Sign-Reversing Astrometric Centroid Snap ($\xi < 1$, Finite-Thickness Fold Caustic)
For a compact finite-thickness Q-shell ($\xi < 1$, $\delta > 0$), the limb fold caustic near $x \approx -\xi$ merges two **negative-side** images ($x_2, x_3 < 0$) at $u \to u_{\rm cusp}^- \approx \frac{1}{\xi}-\xi$. Because $|\mu_2| \simeq |\mu_3| \to \infty$ dominate over the finite positive image $x_1 \approx 1/\xi$, the flux-weighted centroid snaps to the **opposite side of the lens** ($x_c \to -\xi$), driving the astrometric shift **violently NEGATIVE**:
$$\delta\theta(u_{\rm cusp}^-) \longrightarrow -\xi - \left(\frac{1}{\xi}-\xi\right) = -\frac{1}{\xi} < 0, \qquad \delta\theta(u_{\rm cusp}^+) = +\xi > 0.$$
Crossing $u_{\rm cusp}$ produces a **sign-reversing astrometric discontinuity of total amplitude $\Delta(\delta\theta) = \xi + \frac{1}{\xi} \ge 2\,\theta_E$**! Verified numerically for a smooth Gaussian Q-shell ($\xi=0.7, \delta=0.03$): $\delta\theta$ swings from **$-1.175\,\theta_E$** inside the caustic to **$+0.734\,\theta_E$** outside (analytic thin-limit bounds $-1.429$ to $+0.700\,\theta_E$). In a standard PSPL fit (`paczynski3`), sampling epochs concentrated inside the negative-shift window biases $\hat{\theta}_E$ **strongly negative** while inflating `paczynski3_chi2_dof`.

---

## 5. Exact Orbital Precession in Gaia DR4 `BhTwoBodyOrbit`: GR vs Penetrating Hollow Shell

### 5.1 1PN General Relativistic Prograde Precession (Honest Observability Audit)
For a binary of total mass $M_{\rm tot} = M_1 + M_2$, semi-major axis $a$, eccentricity $e$, and period $P$, 1PN GR gives prograde pericenter advance
$$\Delta\omega_{\rm GR} = \frac{6\pi G M_{\rm tot}}{c^2 a (1-e^2)} \quad [\text{rad/orbit}].$$
Evaluating this across all 55 Confidence-1 and Confidence-2 binaries in the frozen `gaiadr4_BhTwoBodyOrbit.csv` over Gaia DR4's 66-month (5.5 yr) baseline yields a maximum astrometric displacement $\delta\theta_{\rm GR} \sim a_1 e\,\Delta\omega_{\rm GR,5.5yr}$ of only **$0.197\,\mu\text{as}$** (median **$0.0011\,\mu\text{as}$**). Compare with Gaia's single-transit along-scan precision $\sigma_{\rm AL} \sim 50\text{--}100\,\mu\text{as}$: **1PN GR apsidal precession is $>250\times$ too small to be detected astrometrically in Gaia DR4.**

### 5.2 Exact Retrograde Precession of a Star Penetrating a Transparent Hollow Shell
By Newton's Shell Theorem, a static spherically symmetric extended object strictly inside periastron ($R_s < r_{\rm peri} = a(1-e)$) exerts an **exact** $1/r^2$ Keplerian force, giving $\Delta\omega_{\rm ext} = 0$ identically (modulo tidal quadrupole $\propto (R_s/r_{\rm peri})^5$).

However, if the visible star **penetrates** a transparent hollow spherical shell of radius $R_s \in (r_{\rm peri}, r_{\rm apo})$, it follows an exterior Keplerian arc outside $R_s$ and a **force-free straight-line chord** inside $r < R_s$ at constant speed $v_{\rm in} = \sqrt{GM_2(2/R_s - 1/a)}$ and chord impact parameter $b_{\rm chord} = R_s\sqrt{\frac{p/R_s}{2-R_s/a}}$ ($p = a(1-e^2)$). Matching entry and exit true anomalies $\pm\theta_s = \pm\arccos\!\left(\frac{p/R_s - 1}{e}\right)$ yields the **exact closed-form retrograde precession per orbit**:
$$\Delta\omega_{\rm shell} = 2\arccos\!\left(\sqrt{\frac{p/R_s}{2 - R_s/a}}\right) - 2\arccos\!\left(\frac{p/R_s - 1}{e}\right) < 0.$$
Expanding for tiny penetration depth $\epsilon \equiv (R_s - r_{\rm peri})/r_{\rm peri} \ll 1$ reveals a **non-analytic square-root onset**:
$$\Delta\omega_{\rm shell} \simeq -\frac{2\sqrt{2\epsilon}}{\sqrt{e(1+e)}} \qquad (\text{vs } \Delta\omega_{\rm solid} \propto -\epsilon^{3/2} \text{ for a solid uniform core}).$$
Even a **1% periastron penetration** ($\epsilon = 0.01, e = 0.5$) produces $\Delta\omega_{\rm shell} = -18.687^\circ/\text{orbit}$ (verified via direct DOP853 2D orbit integration to $1.0\times 10^{-5}\,\text{rad}$ with $\Delta L/L = 2.4\times 10^{-15}$, $\Delta E/E = 1.7\times 10^{-14}$) — **$10^5\times$ larger than GR precession**.

**Brutally honest conclusion for `BhTwoBodyOrbit`:**
1. Clean Keplerian Gaia BH binaries (`gof ~ 0`, `jitter ~ 0`) immediately place a hard upper limit $R_s < r_{\rm peri}$ (down to **$R_s < 0.019\,\text{AU} \approx 4.1\,R_\odot$** for `Gaia-BHOI-027` with $e = 0.9895$, $m_2 = 3.65\,M_\odot$!).
2. Rather than searching for unobservable sub-$\mu\text{as}$ GR precession, the physically sharp DR4 observables for extended/exotic dark companions are **Keplerian breakdown metrics (`gof`, `tuwe`, `astrometric_jitter`)**, **lower mass-gap masses ($m_2 \in [2, 5]\,M_\odot$)**, **tight eccentric periastra ($r_{\rm peri} < 0.5\,\text{AU}$)**, and **anomalous `fluxratio`**.
