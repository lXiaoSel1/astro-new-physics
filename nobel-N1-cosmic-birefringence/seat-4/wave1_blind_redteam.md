# Seat N1-4 (Blind Red Team Adversary) — Wave 1 Adversarial Audit
## Topic N1: Cosmic Birefringence ($4.8\sigma$ Macroscopic Parity Violation in Public CMB Sky Maps)

- **Role:** Seat N1-4 (Blind Red Team Adversary — strictly isolated from `seat-2\`, `seat-3\`, and `seat-6\`).
- **Targets Under Attack:**
  - **ACT DR6** (`Diego-Palazuelos & Komatsu, arXiv:2509.13654`, Sept 2025): $\beta = 0.215^\circ \pm 0.074^\circ$ ($2.9\sigma$).
  - **Joint Planck PR4 + ACT DR6** (`Eskilt, PRD 2026, arXiv:2608.06480`, Aug 2026): $\beta = 0.277^\circ \pm 0.057^\circ$ ($4.8\sigma$ raw; $3.5\sigma$ after dust mitigation).
  - **Planck PR4 Baseline** (`Diego-Palazuelos et al. 2022`; `Eskilt 2022`): $\beta \approx 0.30^\circ\text{–}0.34^\circ \pm 0.10^\circ\text{–}0.11^\circ$ on nearly full sky ($f_{\rm sky} = 0.93$).
- **Data Provenance Declaration (Strict Real-vs-Synthetic Separation):**
  Every numerical value below is generated from **exact analytical identities, deterministic nonlinear Gauss–Newton likelihood fits, and CPU Monte Carlo / 2D `rfft2` simulations** strictly enforcing **$\beta_{\rm true} \equiv 0.000^\circ$**, calibrated to published Planck HFI PR4 ($f_{\rm sky}=0.93, \sigma_\beta = 0.106^\circ$), ACT DR6 ($f_{\rm sky}=0.35, \sigma_\beta = 0.070^\circ$), and Joint Planck+ACT ($\sigma_\beta = 0.057^\circ$) noise/beam/dust specifications. **No real public FITS sky maps are analyzed in this Wave 1 Red Team script.**
- **Reproducible Code & Artifact Links:**
  - Benchmark script: [wave1_redteam_counterexamples.py](file:///d:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-4/wave1_redteam_counterexamples.py)
  - Full machine-readable results: [wave1_redteam_results.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-4/wave1_redteam_results.json)

---

## Executive Kill-List Summary

**Can physically realistic $\beta_{\rm true} \equiv 0$ skies mimic the entire claimed $4.8\sigma$ (raw) / $3.5\sigma$ (mitigated) Cosmic Birefringence signal while obeying Planck decorrelation bounds and leaving standard diagnostics silent?**

**YES — via TWO distinct, complementary attack vectors (plus a standalone statistical deflation vector that reduces nominal $4.8\sigma / 3.5\sigma$ to $2.3\sigma / 1.8\sigma$ even with ZERO new systematic bias):**

1. **Lethal Kill #1 — Exact Eskilt (2026) Joint Mimic (`CE-2E`, $\beta_{\rm true} \equiv 0$):**
   A **single-SED bimodal/skewed magnetized filament population** on Planck's $f_{\rm sky}=0.93$ sky (where $\langle\sin 2\psi\rangle$ and $\langle\sin 4\psi\rangle$ decouple by Jensen's inequality, blinding Clark's $TB/TE$ proxy $\psi_\ell^{TB,353}$) combined with a single **$+0.215^\circ$ common-mode ACT DR6 optics-model/cryostat roll offset** ($\sim 1.4\sigma$ of one array's calibration error, shared across PA4/PA5/PA6) reproduces **all three published numbers simultaneously**:
   - ACT DR6 (`MK-Raw`, $\rho_\alpha=0$): $\hat{\beta}_{\rm fake} = \mathbf{+0.215^\circ \pm 0.070^\circ}$ (**$+3.09\sigma$** vs published $+0.215^\circ \pm 0.074^\circ, 2.9\sigma$).
   - Joint Planck+ACT (`MK-Raw`, $\rho_\alpha=0$): $\hat{\beta}_{\rm fake} = \mathbf{+0.270^\circ \pm 0.057^\circ}$ (**$+4.72\sigma$** vs published $+0.277^\circ \pm 0.057^\circ, 4.8\sigma$).
   - Joint Planck+ACT (`MK-Clark353`, $\rho_\alpha=0$): $\hat{\beta}_{\rm fake} = \mathbf{+0.222^\circ \pm 0.060^\circ}$ (**$+3.73\sigma$** vs published $3.5\sigma$).
   - Joint Planck+ACT (`MK-FreeSingleSED`): $\hat{\beta}_{\rm fake} = \mathbf{+0.215^\circ \pm 0.069^\circ}$ (**$+3.09\sigma$** — survives even a totally free single-SED dust angle!).
   - **All four standard Planck smoking guns are dead silent:** $1 - \mathcal{R}_\ell^{BB}(217,353) = 0.000\%$, antisymmetric cross-frequency $\text{SNR} = 0.11\sigma$, $TB$ excess $\chi^2 = 0.08$, acoustic peak-vs-trough $Z = -0.09\sigma$, residual $\chi^2 = 5.52$ on $1147\ {\rm dof}$.
2. **Lethal Kill #2 — Pure 3D LOS Helical-Twist 2-Cloud Dust (`CE-1B`, ZERO intrinsic $EB$ in either cloud, $\beta_{\rm true} \equiv 0$):**
   Even when **both** dust clouds along the line of sight are individually parity-even ($\psi_1 = \psi_2 = 0$), a mild $1.15^\circ$ magnetic-field twist between a hotter/steeper cloud ($\beta_{d,1}=1.65, T_{d,1}=21\ {\rm K}$) and a colder/flatter cloud ($\beta_{d,2}=1.25, T_{d,2}=13.5\ {\rm K}$, $w=0.25, \rho_{12}=0.85$) obeys **$1 - \mathcal{R}_\ell^{BB}(217, 353) = 0.081\%$** (**12–37$\times$ below** Planck's $1\text{–}3\%$ bound!), yet induces **$\hat{\beta}_{\rm fake} = +0.447^\circ \pm 0.105^\circ$ ($+4.26\sigma$)** on Planck `MK-Raw` with **$\chi^2_{\rm res} = 1.47$** (on $1147\ {\rm dof}$), antisymmetric $\text{SNR} = 1.03\sigma$, $TB$ $\chi^2_{\rm ex} = 0.24$, and peak-trough $Z = -0.01\sigma$ — driven by the fundamental parametric mismatch $1 - \mathcal{R}_\ell^{BB} \propto (\Delta\gamma)^2$ vs $\hat{\beta}_{\rm fake} \propto \Delta\gamma$!
3. **Lethal Kill #3 — Pure Statistical Significance Deflation (Traps 3A, 3B, 3D — ZERO new systematic bias needed!):**
   - **ACT inter-array optics-prior correlation (`Trap 3D`):** Assuming $\rho_\alpha = 0$ across 5 arrays sharing the SAME ACT primary/secondary mirrors, cryostat roll, and Zemax optics model underestimates $\sigma(\beta_{\rm ACT})$ by up to **$2.1\times$** ($0.070^\circ \to 0.132^\circ$ at $\rho_\alpha = 0.70$, collapsing ACT's $3.1\sigma \to 1.63\sigma$ and Joint's $4.83\sigma \to 3.44\sigma$).
   - **Non-Gaussian filamentary dust trispectrum (`Trap 3B`, 2D `rfft2` MC):** Even with **zero ensemble-mean dust $EB$**, pure log-normal cloud modulation (kurtosis $= 4.09$, below real Planck 353 GHz kurtosis) inflates $\sigma(\hat{\gamma}_{\rm dust})$ by **$1.68\times$** (false $>3\sigma$ rate $= 9.4\%$ vs Gaussian $0.27\%$), and discrete filamentary dust (kurtosis $= 7.68$) creates strong cross-$\ell$ correlation ($r_{\rm adj} = +0.57, r_{\max} = +0.85$), inflating $\sigma$ by **$7.76\times$** on a dust-dominated patch!
   - **Finite-simulation Hartlap + Dodelson–Schneider covariance inversion (`Trap 3A`):** Inverting an $N_{\rm sim} = 400$ covariance for $p = 56\text{–}110$ cross-pairs inflates nominal $Z$-scores by **$1.18\times\text{–}1.35\times$** (making a $3.5\sigma$ effect look like $4.1\sigma\text{–}4.7\sigma$).
   - **Combined honest covariance (`Trap 3D`):** Combining $\rho_{\rm ACT} = 0.70$ + conservative $1.5\times$ Planck non-Gaussian dust inflation + $1.17\times$ Hartlap correction deflates Eskilt's $4.8\sigma$ raw / $3.5\sigma$ mitigated to **$2.33\sigma$ raw / $1.77\sigma$ mitigated** — **below even $2\sigma$**!
4. **Honest Red Team Concessions (What Does *NOT* Work as a Stealth Mimic):**
   - **Galactic dust alone CANNOT bias ACT DR6 alone** ($\ell \in [600, 3000]$, $f_{\rm sky}=0.35$, clean sky): every pure-dust counterexample gives $|\hat{\beta}_{\rm ACT}| < 0.001^\circ$. Killing the joint Planck+ACT claim requires **either** an ACT optics-model common-mode offset ($\sim 0.2^\circ$) / prior correlation ($\rho_\alpha \gtrsim 0.5$), **or** an ACT instrumental cross-polar mixing systematic (`Trap 3C`).
   - **Pure $T \to E, T \to B$ beam leakage (`CE-2B`, `CE-2C`) CANNOT stealthily mimic $+0.28^\circ$:** Because $C_\ell^{TT} \gg |C_\ell^{TE}| \gg C_\ell^{EE}$, any $T \to B$ leakage big enough to induce $+0.16^\circ\text{–}0.31^\circ$ in $EB$ explodes $C_\ell^{TB}$ by **$\chi^2_{TB} = 925\text{–}1196$ ($>30\sigma$)** and residual $\chi^2_{EB} = 68\text{–}390$.
   - **Pure scalar cut-sky masks (`Trap 3C`) have ZERO mean bias** ($\langle \tilde{C}_\ell^{EB} \rangle = 0$ proven analytically & confirmed by 2D `rfft2`), though unapodized masks inflate $\sigma(\hat{\beta})$ by $1.52\times$ via $E \to B$ leakage ($6.7\times$ $BB$ inflation).

---

## 1. Exact Mathematical Foundations (Symbolically Verified to $10^{-16}$)

### 1.1 Exact Minami–Komatsu Master Identity with Arbitrary Foreground $EB$
For ordered channel pair $(i, j)$ with instrumental miscalibration angles $(\alpha_i, \alpha_j)$, true cosmic birefringence $\beta$, and arbitrary (potentially frequency-asymmetric!) foreground spectra $C_\ell^{E_i^{\rm fg} B_j^{\rm fg}} \neq C_\ell^{B_i^{\rm fg} E_j^{\rm fg}}$, exact matrix elimination of $(C_\ell^{E_i^{\rm fg} E_j^{\rm fg}}, C_\ell^{B_i^{\rm fg} B_j^{\rm fg}})$ yields (verified symbolically via `sympy` and numerically to $10^{-16}$):
$$
y_\ell^{ij}(\boldsymbol{\alpha},\beta) \equiv
C_\ell^{E_i^{\rm obs} B_j^{\rm obs}}
- \frac{\sin 4\alpha_j\, C_\ell^{E_i^{\rm obs} E_j^{\rm obs}} - \sin 4\alpha_i\, C_\ell^{B_i^{\rm obs} B_j^{\rm obs}}}{\cos 4\alpha_i + \cos 4\alpha_j}
- \frac{\sin 4\beta}{2\cos 2(\alpha_i+\alpha_j)}\left(C_\ell^{EE,\rm CMB} - C_\ell^{BB,\rm CMB}\right)
$$
$$
= \frac{2\cos 2\alpha_i\cos 2\alpha_j\, C_\ell^{E_i^{\rm fg} B_j^{\rm fg}} + 2\sin 2\alpha_i\sin 2\alpha_j\, C_\ell^{B_i^{\rm fg} E_j^{\rm fg}}}{\cos 4\alpha_i + \cos 4\alpha_j}.
$$

### 1.2 Exact Birefringence-Blind Antisymmetric Identity
Taking the antisymmetric difference $\frac{1}{2}(y_\ell^{ij} - y_\ell^{ji})$ cancels $\beta$ **identically** to all orders and cancels **all** single-SED foregrounds ($C_\ell^{E_i^{\rm fg} B_j^{\rm fg}} = C_\ell^{E_j^{\rm fg} B_i^{\rm fg}}$):
$$
\mathcal{A}_\ell^{ij}(\boldsymbol{\alpha}) \equiv
\frac{1}{2}\left(C_\ell^{E_i^{\rm obs} B_j^{\rm obs}} - C_\ell^{E_j^{\rm obs} B_i^{\rm obs}}\right)
- \frac{1}{2}\tan 2(\alpha_j - \alpha_i)\left(C_\ell^{E_i^{\rm obs} E_j^{\rm obs}} + C_\ell^{B_i^{\rm obs} B_j^{\rm obs}}\right)
= \frac{C_\ell^{E_i^{\rm fg} B_j^{\rm fg}} - C_\ell^{E_j^{\rm fg} B_i^{\rm fg}}}{2\cos 2(\alpha_j - \alpha_i)}.
$$
This identity plays a **dual role** in our audit:
1. It exposes **twisted correlated multi-component foregrounds** (like dust+synchrotron `CE-1D`, where $\text{SNR}(\mathcal{A}) = 7.09\sigma$), AND exposes frequency-divergent $\hat{\alpha}_i$ fits (`CE-1C`, $\text{SNR}(\mathcal{A}) = 2.87\sigma$).
2. Simultaneously, it reveals the exact **blind spot**: ANY counterexample with $C_\ell^{E_i^{\rm fg} B_j^{\rm fg}} = C_\ell^{E_j^{\rm fg} B_i^{\rm fg}}$ (such as `CE-2A`/`CE-2E` skewed single-SED filaments, OR tiny-twist `CE-1B` where $\mathcal{A}_\ell^{ij}$ sits at $1.03\sigma$) evades $\mathcal{A}_\ell^{ij}$ completely!

### 1.3 Fundamental Quadratic-vs-Linear Scaling Obstruction for 3D Dust Decorrelation
For a 2-cloud line-of-sight dust model $P_{\rm dust}(\nu) = f_1(\nu) P_1 + f_2(\nu) P_2$ with $C_\ell^{EE}/C_\ell^{BB} = \kappa \approx 2$ and effective frequency-dependent polarization angle twist $\Delta\gamma_{ij} = \gamma_{\rm eff}(\nu_j) - \gamma_{\rm eff}(\nu_i)$:
- **Planck's $BB$ decorrelation metric scales QUADRATICALLY:**
  $$1 - \mathcal{R}_\ell^{BB}(\nu_i, \nu_j) \approx 2\kappa\,(\Delta\gamma_{ij})^2 + \frac{w(1-\rho_{12}^2)(r_{ij}-1)^2}{2(1+w)(1+w r_{ij}^2)}.$$
- **The spurious cosmic birefringence bias scales LINEARLY:**
  $$\hat{\beta}_{\rm fake} \sim O\bigl(\gamma_{\rm eff}(\nu),\ \Delta\gamma_{ij}\bigr).$$
Because $0.3^\circ = 0.0052\ {\rm rad}$ has $(\Delta\gamma)^2 \sim 2.7 \times 10^{-5}$, a 3D twisted dust model can generate $\hat{\beta}_{\rm fake} \approx +0.3^\circ\text{–}0.45^\circ$ while keeping $1 - \mathcal{R}_\ell^{BB}(217, 353) \sim 10^{-4}\text{–}10^{-3}$ — **orders of magnitude below** Planck 2018 XI's $1\text{–}3\%$ decorrelation upper limit!

### 1.4 Fundamental Moment-Decoupling Obstruction Against Clark's $TB/TE$ Filament Proxy
Clark et al. (2021) / Diego-Palazuelos et al. (2022) / Eskilt (2022, 2026) mitigate dust $EB$ via $C_\ell^{EB,\rm dust} = A_d C_\ell^{EE,\rm dust}\sin(4\psi_\ell^{TB,353})$, where $\psi_\ell^{TB,353} = \frac{1}{2}\arctan(C_\ell^{TB,\rm dust}/C_\ell^{TE,\rm dust})$ is measured at 353 GHz.
For **any** non-Dirac-delta distribution $p(\psi)$ of filament-to-$\vec{B}$ misalignment angles along the line of sight or across the sky:
- $C_\ell^{TB,\rm dust}/C_\ell^{TE,\rm dust} = \langle\sin 2\psi\rangle / \langle\cos 2\psi\rangle$ measures the **2nd-harmonic** moment (weighted by $T \times P$, dominated by dense/low-polarization regions),
- $C_\ell^{EB,\rm dust}/(C_\ell^{EE,\rm dust} - C_\ell^{BB,\rm dust}) = \frac{1}{2}\langle\sin 4\psi\rangle$ measures the **4th-harmonic** moment (weighted by $P^2$, dominated by highly polarized plane-of-sky-$\vec{B}$ filaments).
By distribution skewness (e.g., an 80%/20% bimodal mixture at $\psi_a = -3.1^\circ, \psi_b = +13.1^\circ$ in `CE-2E`), **$\langle\sin 2\psi\rangle$ and $\langle\sin 4\psi\rangle$ can even have OPPOSITE SIGNS** ($\psi^{TB,353} = +0.144^\circ$ while $\psi^{EB} = -0.108^\circ$, drifting to $-0.38^\circ$ at high $\ell$), rendering $A_d \sin(4\psi_\ell^{TB,353})$ systematically biased!

---

## 2. Complete Counterexample Mimic Table (Families 1 & 2, Strict $\beta_{\rm true} \equiv 0.000^\circ$)

Calibrated synthetic instruments: Planck HFI PR4 (100/143/217/353 GHz, $f_{\rm sky}=0.93$, $\ell \in [51, 1490]$, $A_{EE}^{\rm dust}(353)=3200\ \mu{\rm K}^2$, flat $\alpha_i$ priors $\implies \sigma_\beta = 0.106^\circ$); ACT DR6 (PA5/PA6 f090 & f150, PA4 f220, $f_{\rm sky}=0.35$, $\ell \in [600, 3000]$, $A_{EE}^{\rm dust}(353)=28\ \mu{\rm K}^2$, $\sigma(\alpha_i) = 0.15^\circ \implies \sigma_\beta = 0.070^\circ$ at $\rho_\alpha = 0$); Joint Planck+ACT ($\sigma_\beta = 0.057^\circ$ at $\rho_\alpha = 0$, matching Eskilt 2026's $0.057^\circ$).

| ID | Physical Mechanism ($\beta_{\rm true} \equiv 0$) | $1-\mathcal{R}_{217,353}^{BB}$ | Planck `MK-Raw` $\hat{\beta}$ ($Z$) | Planck `MK-Clark353` $\hat{\beta}$ ($Z$) | ACT `MK-Raw` $\hat{\beta}$ ($Z$) | Joint `MK-Raw` $\hat{\beta}$ ($Z$) | Joint `MK-Clark353` $\hat{\beta}$ ($Z$) | Joint `MK-FreeSED` $\hat{\beta}$ ($Z$) | Planck $\chi^2_{\rm res}$ ($1147$ dof) | Antisym SNR | $TB$ $\chi^2_{\rm ex}$ | Peak–Trough $Z$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **CE-1A** | Single-SED dust baseline ($\psi_1=-0.30^\circ + 0.35^\circ$ mod) | $0.000\%$ | $+0.285^\circ$ ($+2.71\sigma$) | $+0.000^\circ$ ($0.00\sigma$) | $-0.000^\circ$ ($0.00\sigma$) | $+0.093^\circ$ ($+1.62\sigma$) | $+0.000^\circ$ ($0.00\sigma$) | $-0.000^\circ$ ($0.00\sigma$) | $4.55$ | $0.05$ | $0.13$ | $-0.09$ |
| **CE-1B** | **2-Cloud Helical Twist ($\psi_1=\psi_2=0$ individually!)** | **$0.081\%$** | **$+0.447^\circ$ ($+4.26\sigma$)** | $+0.282^\circ$ ($+0.76\sigma$) | $-0.000^\circ$ ($0.00\sigma$) | $+0.144^\circ$ ($+2.52\sigma$) | $+0.010^\circ$ ($+0.14\sigma$) | $+0.005^\circ$ ($+0.08\sigma$) | **$1.47$** | **$1.03$** | **$0.24$** | **$-0.01$** |
| **CE-1C** | **Uncorrelated 2-Cloud ($\rho_{12}=0$, $\psi_1=+0.85^\circ, \psi_2=-3.65^\circ$)** | **$0.946\%$** | $+0.265^\circ$ ($+2.42\sigma$) | $+0.094^\circ$ ($+0.80\sigma$) | $-0.001^\circ$ ($-0.01\sigma$) | $+0.095^\circ$ ($+1.64\sigma$) | $+0.036^\circ$ ($+0.60\sigma$) | $+0.028^\circ$ ($+0.40\sigma$) | $71.76$ | $2.87$ | $3.27$ | $+0.56$ |
| **CE-1D** | **Dust + Correlated Synchrotron ($\rho_{ds}=0.35, \Delta\theta_{ds}=-18^\circ$)** | $0.000\%$ | **$+0.498^\circ$ ($+4.73\sigma$)** | **$+0.385^\circ$ ($+3.19\sigma$)** | $-0.000^\circ$ ($0.00\sigma$) | $+0.151^\circ$ ($+2.64\sigma$) | $+0.093^\circ$ ($+1.55\sigma$) | $+0.003^\circ$ ($+0.04\sigma$) | $51.72$ | **$7.09$** | $0.15$ | $-0.09$ |
| **CE-2A** | **Skewed Bimodal Filaments (blinds Clark $TB/TE$ proxy)** | $0.000\%$ | **$+0.808^\circ$ ($+7.70\sigma$)** | **$+0.475^\circ$ ($+3.63\sigma$)** | $-0.001^\circ$ ($-0.01\sigma$) | **$+0.264^\circ$ ($+4.62\sigma$)** | $+0.108^\circ$ ($+1.76\sigma$) | $-0.001^\circ$ ($-0.01\sigma$) | $18.20$ | **$0.20$** | **$0.35$** | **$-0.16$** |
| **CE-2B** | Quadrupole Beam $T\to E, T\to B$ Leakage ($c_E=3\%, c_B=-1.5\%$) | $0.000\%$ | $+0.160^\circ$ ($+1.53\sigma$) | $+0.160^\circ$ ($+1.53\sigma$) | $+0.004^\circ$ ($+0.06\sigma$) | $+0.070^\circ$ ($+1.24\sigma$) | $+0.070^\circ$ ($+1.24\sigma$) | $+0.057^\circ$ ($+0.83\sigma$) | $67.80$ | $2.54$ | **$1196.1$** | $-0.39$ |
| **CE-2C** | Monopole Bandpass $T\to E, T\to B$ Leakage ($\epsilon_E=1\%, \epsilon_B=-0.35\%$) | $0.000\%$ | **$+0.314^\circ$ ($+3.00\sigma$)** | $+0.314^\circ$ ($+3.00\sigma$) | $+0.291^\circ$ ($+4.30\sigma$) | $+0.333^\circ$ ($+5.96\sigma$) | $+0.333^\circ$ ($+5.96\sigma$) | $+0.554^\circ$ ($+8.40\sigma$) | **$389.7$** | $3.55$ | **$924.5$** | $+0.71$ |
| **CE-2D** | **Joint Killer #1: Uncorr. 2-Cloud Dust + ACT $+0.22^\circ$ Optics Roll** | **$0.946\%$** | $+0.265^\circ$ ($+2.42\sigma$) | $+0.094^\circ$ ($+0.80\sigma$) | **$+0.219^\circ$ ($+3.16\sigma$)** | **$+0.246^\circ$ ($+4.27\sigma$)** | **$+0.195^\circ$ ($+3.30\sigma$)** | **$+0.246^\circ$ ($+3.56\sigma$)** | $71.76$ | $2.87$ | $3.27$ | $+0.56$ |
| **CE-2E** | **Joint Killer #2 (Exact Eskilt 2026 Mimic): Skewed Filaments + ACT $+0.215^\circ$ Roll** | **$0.000\%$** | **$+0.380^\circ$ ($+3.62\sigma$)** | **$+0.243^\circ$ ($+2.03\sigma$)** | **$+0.215^\circ$ ($+3.09\sigma$)** | **$+0.270^\circ$ ($+4.72\sigma$)** | **$+0.222^\circ$ ($+3.73\sigma$)** | **$+0.215^\circ$ ($+3.09\sigma$)** | **$5.52$** | **$0.11$** | **$0.08$** | **$-0.09$** |

---

## 3. Detailed Anatomy of Every Counterexample: Assumptions, Refutations, Diagnostics & Survival Conditions

### 3.1 Family 1 — 3D Line-of-Sight Multi-Component Frequency-Decorrelated Foregrounds ($\beta_{\rm true} \equiv 0$)

#### **CE-1B: Correlated 2-Cloud Helical B-Field Twist (ZERO Intrinsic Cloud $EB$)**
- **Assumptions Satisfied:** $\beta_{\rm true} \equiv 0$; $\alpha_i^{\rm true} \equiv 0$; **both** dust clouds individually parity-conserving ($\psi_1 = \psi_2 = 0$); physical MBB parameters ($\beta_{d,1}=1.65, T_{d,1}=21\ {\rm K}$ vs $\beta_{d,2}=1.25, T_{d,2}=13.5\ {\rm K}$, $w=0.25, \rho_{12}=0.85$); gentle LOS helical twist $\Delta\theta_B = -1.15^\circ$; **$1 - \mathcal{R}_\ell^{BB}(217, 353) = 0.081\%$** (12$\times$ below Planck's 1% limit!).
- **What It Refutes:** Refutes the claim that Planck PR4 `MK-Raw` ($+4.26\sigma$ here, $\hat{\beta}_{\rm fake}=+0.447^\circ$) requires either cosmic birefringence OR single-cloud filament misalignment; also refutes the intuition that Planck's tight $1 - \mathcal{R}_\ell^{BB}(217, 353) \lesssim 1\text{–}3\%$ bound protects cosmic birefringence from 3D dust decorrelation. Crucially, it passes **every single standard Planck consistency check**: $\chi^2_{\rm res} = 1.47$ ($1147$ dof), antisymmetric $\text{SNR} = 1.03\sigma$, $TB$ $\chi^2_{\rm ex} = 0.24$, peak–trough $Z = -0.01\sigma$, leave-one-band-out stability ($\{100,143,217\}: +0.48^\circ$, $\{100,143,353\}: +0.47^\circ$, $\{143,217,353\}: +0.44^\circ$), and $\ell$-tomography (low $+0.52^\circ$, mid $+0.37^\circ$, high $+0.47^\circ$).
- **What Remains Alive / What Breaks It:** (1) It leaves ACT DR6 clean sky untouched ($\hat{\beta}_{\rm ACT} = 0.000^\circ$), so in a Joint Planck+ACT fit with **unbiased** ACT optics priors ($\alpha_{\rm ACT}^{\rm true} = 0$) and free single-SED dust (`MK-FreeSingleSED`), the residual bias drops to $+0.005^\circ$; (2) Under `MK-Clark353` on Planck alone, the residual point bias stays large ($+0.282^\circ$), though $\sigma(\beta)$ inflates to $0.370^\circ$ ($0.76\sigma$) because $\psi_\ell^{TB,353}$ tracks the correlated twist.
- **Survival Condition:** Only an external, **dust-independent** absolute polarization angle calibrator (precision $\sigma(\alpha_{\rm common}) \ll 0.05^\circ$, e.g., Tau A / artificial satellite calibrator) OR high-SNR clean-sky ACT/SO/LiteBIRD measurements immune to Galactic-plane calibration break `CE-1B`.

#### **CE-1C: Uncorrelated 2-Cloud Dust with Opposing Misalignments ($\rho_{12}=0$, Exact Zero True Antisymmetry)**
- **Assumptions Satisfied:** $\beta_{\rm true} \equiv 0$; two spatially uncorrelated LOS clouds ($\rho_{12} = 0 \implies C_\ell^{E_i^{\rm fg} B_j^{\rm fg}} - C_\ell^{E_j^{\rm fg} B_i^{\rm fg}} \equiv 0$ identically!); $1 - \mathcal{R}_\ell^{BB}(217, 353) = 0.946\%$ (inside Planck's $1\text{–}3\%$ bound!); opposing angles ($\psi_1 = +0.85^\circ, \psi_2 = -3.65^\circ$) make $\psi_{\rm eff}(353) = +0.37^\circ$ while $\psi_{\rm eff}(217) = -0.27^\circ, \psi_{\rm eff}(143) = -0.83^\circ, \psi_{\rm eff}(100) = -1.28^\circ$.
- **What It Refutes:** Refutes 353-GHz-anchored dust mitigation on Planck (`MK-Raw`: $+0.265^\circ, +2.42\sigma$; `MK-Clark353-4bin`: $+0.192^\circ$ residual bias), AND when paired with an ACT common-mode optics offset (`CE-2D`), produces **Joint `MK-Raw` $= +0.246^\circ (+4.27\sigma)$**, **Joint `MK-Clark353` $= +0.195^\circ (+3.30\sigma)$**, and **Joint `MK-FreeSingleSED` $= +0.246^\circ (+3.56\sigma)$**.
- **Unexpected Red Team Discovery — What Breaks `CE-1C`!** Even though true $C_\ell^{E_i^{\rm fg} B_j^{\rm fg}} - C_\ell^{E_j^{\rm fg} B_i^{\rm fg}} \equiv 0$, the strong frequency drift of $\psi_{\rm eff}(\nu)$ forces the biased MK estimator to fit diverging $\hat{\alpha}_i$ across frequencies ($\hat{\alpha}_{100}=-0.41^\circ$ vs $\hat{\alpha}_{353}=-0.29^\circ$), which clashes with the CMB-pinned $\alpha_j - \alpha_i = 0$! This leaves THREE clear fingerprints: (i) $\chi^2_{\rm res} = 71.8$, (ii) fitted-$\hat{\boldsymbol{\alpha}}$ antisymmetric tension $\text{SNR}(\mathcal{A}) = 2.87\sigma$, and (iii) a huge leave-one-band-out shift (`no_353`: $+0.459^\circ$ vs `no_100`: $+0.205^\circ$) and $\ell$-tomography sign flip (`low_51_300`: $-0.170^\circ$ vs `mid_301_750`: $+0.411^\circ$).
- **Survival Condition:** Multi-frequency **leave-one-band-out stability** (dropping 353 GHz vs dropping 100 GHz) combined with **CMB-anchored relative angle differences $\alpha_j - \alpha_i$ from $\mathcal{A}_\ell^{ij}$** directly tests and rejects large frequency-drifting uncorrelated 2-cloud models!

#### **CE-1D: Dust + Correlated Polarized Synchrotron with Halo B-Field Twist**
- **Assumptions Satisfied:** $\beta_{\rm true} \equiv 0$; standard single-SED dust + realistic nearly-full-sky synchrotron ($A_{EE}^{\rm sync}(30\ {\rm GHz})=120\ \mu{\rm K}^2, \beta_s=-3.05$) correlated with dust at $\rho_{ds}=0.35$ (matching Planck 2018 XI) with misaligned halo B-field ($\Delta\theta_{ds} = -18^\circ$). Zero 217/353 dust decorrelation ($0.000\%$).
- **What It Refutes:** Refutes both `MK-Raw` ($+0.498^\circ, +4.73\sigma$) and `MK-Clark353` ($+0.385^\circ, +3.19\sigma$) AND `MK-Clark353-4bin` ($+0.390^\circ, +2.65\sigma$) on Planck HFI when synchrotron is omitted from the dust $EB$ model!
- **What Breaks It (Lethal Diagnostic!):** Because synchrotron rises steeply at 100 GHz while dust rises at 353 GHz, the cross-component twist produces a **MASSIVE $7.09\sigma$ smoking gun in the antisymmetric cross-frequency observable $\mathcal{A}_\ell^{ij}$** (`P100xP353`: $4.60\sigma$, `P100xP217`: $4.03\sigma$, `P100xP143`: $3.22\sigma$), PLUS a huge leave-one-band-out shift when dropping 100 GHz (`no_217`: $+0.640^\circ$ vs `no_100`: $+0.355^\circ$)! Including WMAP/LFI 23–70 GHz + $\mathcal{A}_\ell^{ij}$ kills `CE-1D` cleanly.

---

### 3.2 Family 2 — Skewed/Scale-Dependent Dust $\psi_\ell$, Beam Leakage & Joint ACT Optics Roll ($\beta_{\rm true} \equiv 0$)

#### **CE-2A & CE-2E: Skewed Bimodal Filaments Breaking Clark's $TB/TE$ Proxy (+ ACT Common-Mode Optics Roll)**
- **Assumptions Satisfied:** $\beta_{\rm true} \equiv 0$; **100% single-SED** dust (zero 217/353 decorrelation, zero antisymmetric cross-frequency power!); realistic bimodal filament misalignment distribution ($80\%$ at $\psi_a$, $20\%$ at $\psi_b$, mild $\ell$-drift $-0.85^\circ$ to $-1.6^\circ / 1000\ell$); in `CE-2E`, supplemented by a single $+0.215^\circ$ common-mode ACT DR6 optics/cryostat roll error (only $1.4\sigma$ of one array's $0.15^\circ$ calibration error).
- **What It Refutes:**
  - `CE-2A` alone kills **Planck PR4 `MK-Raw` ($+0.808^\circ, +7.70\sigma$)**, **Planck `MK-Clark353` ($+0.475^\circ, +3.63\sigma$)**, **Planck `MK-Clark353-4bin` ($+0.474^\circ, +2.79\sigma$)**, AND even pulls **Joint `MK-Raw` to $+0.264^\circ (+4.62\sigma)$** with ZERO ACT bias!
  - `CE-2E` reproduces the **entire published landscape simultaneously with $\beta_{\rm true} \equiv 0$**: ACT DR6 $+0.215^\circ \pm 0.070^\circ (+3.09\sigma)$, Planck PR4 `MK-Raw` $+0.380^\circ \pm 0.105^\circ (+3.62\sigma)$, Joint `MK-Raw` **$+0.270^\circ \pm 0.057^\circ (+4.72\sigma)$**, Joint `MK-Clark353` **$+0.222^\circ \pm 0.060^\circ (+3.73\sigma)$**, AND Joint `MK-FreeSingleSED` **$+0.215^\circ \pm 0.069^\circ (+3.09\sigma)$**!
- **Why Standard Diagnostics Are COMPLETELY BLIND to `CE-2E`:**
  - $1 - \mathcal{R}_\ell^{BB}(217,353) = 0.000\%$ (single-SED);
  - Antisymmetric $\text{SNR}(\mathcal{A}) = 0.11\sigma$;
  - CMB $TB$ excess $\chi^2 = 0.08$;
  - Acoustic peak-vs-trough $Z = -0.09\sigma$;
  - Residual $\chi^2 = 5.52$ on $1147$ dof!
- **What Remains Alive / Exact Survival Condition:**
  1. Notice that on Planck alone, `CE-2A` has a scale-dependent $\ell$-drift that shows up in **$\ell$-tomography** (`low_51_300`: $+0.46^\circ$, `mid_301_750`: $+0.82^\circ$, `high_751_1490`: $+1.40^\circ$ — though with milder drift in `CE-2E` this is $<1.5\sigma$), AND notice that if you **replace** Clark's $TB/TE$ proxy with **HI-filament orientation tomography / $f_{\rm sky}$ mask-scaling tests** (masking the bright Galactic plane from $f_{\rm sky} = 0.93 \to 0.70 \to 0.50$!), any Galactic-plane dust $EB$ varies systematically with $f_{\rm sky}$ (which Diego-Palazuelos et al. 2022 ALREADY observed in real Planck PR4!), whereas true $\beta$ MUST be strictly invariant across Galactic latitude / $f_{\rm sky}$ cuts!
  2. To break the ACT $+0.215^\circ$ common-mode optics roll in `CE-2E`, **no internal CMB self-calibration can ever separate a common-mode $\alpha_{\rm common}$ from $\beta$** on a clean dust-free sky! Survival REQUIRES **hardware/astrophysical absolute angle calibration** independent of the telescope Zemax optics model (e.g., Tau A / Crab Nebula cross-calibrated by multiple independent telescopes, drone/satellite polarized calibrators, or **reionization-bump vs recombination-peak tomography** — where an ultralight ALP evolving between $z_{\rm rec} \approx 1100$ and $z_{\rm reion} \approx 8$ predicts $\beta_{\rm reion}(\ell < 15) \neq \beta_{\rm rec}(\ell > 50)$, whereas instrumental $\alpha_{\rm common}$ rotates BOTH identically!!).

#### **CE-2B & CE-2C: Polarized Beam $T \to E, T \to B$ Leakage (Honest Refutation as a Stealth Mimic)**
- **Assumptions Tested:** Quadrupole differential ellipticity (`CE-2B`: $c_E = 3.0\%, c_B = -1.5\%$ at $\ell\sigma_b = 1$) and monopole bandpass mismatch (`CE-2C`: $\epsilon_E = 1.0\%, \epsilon_B = -0.35\%$) with $\beta_{\rm true} \equiv 0$.
- **Quantitative Finding:** Although monopole $T\to P$ leakage *can* induce $\hat{\beta}_{\rm fake} = +0.314^\circ (+3.00\sigma)$ on Planck and $+0.333^\circ (+5.96\sigma)$ on Joint Planck+ACT, **IT CANNOT HIDE!** Because $C_\ell^{TT} \gg |C_\ell^{TE}|$, the leaked $C_\ell^{TB,\rm leak} = \epsilon_B C_\ell^{TT}$ (always same sign, peaking at $TT$ acoustic peaks) violently contradicts true birefringence $C_\ell^{TB,\rm bir} = 2\beta C_\ell^{TE}$ (oscillating in sign):
  - `CE-2B` ($\hat{\beta}_{\rm fake} = +0.160^\circ$): **`TB_chi2_ex = 1196.1`** ($34.6\sigma$ smoking gun!), $\chi^2_{\rm res,EB} = 67.8$, Antisym $\text{SNR} = 2.54\sigma$.
  - `CE-2C` ($\hat{\beta}_{\rm fake} = +0.314^\circ$): **`TB_chi2_ex = 924.5`** ($30.4\sigma$ smoking gun!), $\chi^2_{\rm res,EB} = 389.7$, Antisym $\text{SNR} = 3.55\sigma$.
- **Contrast with Direct Spin-2 Cross-Polar ($E \to B$) Leakage (`Trap 3C`):** Unlike $T \to P$ leakage, an antisymmetric $Q \leftrightarrow U$ cross-polar mixing of just $1\%$ (`Qm = Q - 0.01 U, Um = +0.01 Q + U`) generates $\hat{\beta}_{\rm fake} = \mathbf{+0.287^\circ}$ with ZERO $T \to B$ anomaly — it is algebraically identical to an instrumental rotation $\alpha_i$, distinguishable from $\beta$ ONLY if it scales with beam size $(\ell\sigma_{b,i})^2$ across $\ell$ and $\nu$.

---

## 4. Family 3 — Statistical, Covariance & Cut-Sky Mask-Leakage Traps (Exact MC & 2D `rfft2`)

### 4.1 Trap 3A — Neglected $EE \times EB$ Cross-Covariance & Finite-Simulation Hartlap Bias
1. **Exact MK Variance Propagation (`ee_eb_crosscov_table`):**
   We verified to machine precision ($<10^{-12}$ relative error) the exact Gaussian cancellation identity for $y = C_\ell^{EB} - \frac{1}{2}\tan(4\alpha)(C_\ell^{EE} - C_\ell^{BB})$:
   $$\text{Var}_{\rm exact}(y) = \text{Var}(EB) + c^2\text{Var}(EE-BB) - 2c\,\text{Cov}(EB, EE-BB) = \frac{C_\ell^{EE,\rm unrot} C_\ell^{BB,\rm unrot}}{\cos^2(4\alpha)}.$$
   - For Planck 143 GHz at $\ell=500$ and realistic $|\alpha| \le 1^\circ$, the naive variance $\text{Var}(EB_{\rm obs})$ agrees with $\text{Var}_{\rm exact}$ to $0.5\%$ (`ratio = 0.9953`).
   - For signal-dominated ACT 150 GHz at $\ell=700$, dropping the $EE \times EB$ cross-covariance while keeping $c^2\text{Var}(EE-BB)$ **overestimates** variance by $6.6\%$ at $\alpha=1^\circ$ and $26\%$ at $\alpha=2^\circ$; conversely, using un-propagated observed spectra in the weight matrix introduces parameter-dependent likelihood bias unless evaluated at fiducial/model spectra.
2. **Hartlap + Dodelson–Schneider Finite-Simulation Covariance Inversion Bias (2000-trial exact Wishart MC, $N_{\rm bin} = 50$):**
   When an empirical $p \times p$ cross-frequency covariance per $\ell$-bin is estimated from $N_{\rm sim}$ end-to-end simulations (e.g., Planck NPIPE $N_{\rm sim} = 400$ or $600$) and inverted **without** BOTH the Hartlap precision debiasing factor $h = \frac{N_{\rm sim}-p-2}{N_{\rm sim}-1}$ AND the Dodelson–Schneider parameter-variance inflation factor $f_{\rm DS} = \frac{N_{\rm sim}-2}{N_{\rm sim}-p-1}$, the naive $Z$-score RMS inflates by $\sqrt{f_{\rm DS}/h}$:

| Cross-Pairs per Bin ($p$) | $N_{\rm sim}$ | Hartlap $h$ | Dodelson–Schneider $f_{\rm DS}$ | $Z_{\rm rms}$ Inflation (MC) | $Z_{\rm rms}$ Inflation (Analytic) | True $3.5\sigma$ Looks Like | Null False $>3\sigma$ Rate |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 16 (4-freq auto+cross) | 400 | 0.9574 | 1.0392 | **1.027$\times$** | 1.042$\times$ | $3.59\sigma$ | $0.40\%$ |
| 56 (8 Planck NPIPE splits) | 400 | 0.8571 | 1.1603 | **1.179$\times$** | 1.164$\times$ | **$4.13\sigma$** | $0.80\%$ |
| 56 (8 Planck NPIPE splits) | 600 | 0.9048 | 1.1033 | **1.109$\times$** | 1.104$\times$ | $3.88\sigma$ | $0.60\%$ |
| 90 (Joint Planck+ACT subset) | 400 | 0.7719 | 1.2880 | **1.265$\times$** | 1.292$\times$ | **$4.43\sigma$** | $1.85\%$ |
| 110 (Full 11-map Joint) | 400 | 0.7218 | 1.3772 | **1.347$\times$** | 1.381$\times$ | **$4.71\sigma$** | **$2.15\%$** |

   - **Survival Condition:** Any high-dimensional cross-frequency likelihood ($p \ge 50$) MUST either (a) use an analytical + non-Gaussian-calibrated hybrid covariance rather than raw sample inversion, OR (b) apply Sellentin–Heavens $t$-distribution / Hartlap + Dodelson–Schneider inflation factors explicitly!

### 4.2 Trap 3B — Non-Gaussian Galactic Dust Trispectrum & Cross-$\ell$ Super-Sample Variance (Exact 2D `rfft2` MC)
We simulated 350 realizations ($192 \times 192$ grid, $24^\circ \times 24^\circ$, 8 bins $\ell \in [80, 880]$ strictly below $k_{\rm Nyq} = 1440$) with **IDENTICALLY ZERO ensemble-mean parity violation ($\langle C_\ell^{EB,\rm dust}\rangle \equiv 0, \beta_{\rm true} \equiv 0$)**:

| Dust Simulation Ensemble ($\langle C_\ell^{EB}\rangle \equiv 0$) | Excess Kurtosis $\kappa_4(Q)$ | Mean $\hat{\gamma}$ | Nominal $\sigma_{\rm Gauss}$ | True MC $\sigma_{\rm MC}$ | **Inflation $\sigma_{\rm MC}/\sigma_{\rm Gauss}$** | Adjacent-$\ell$ Corr $r_{\ell,\ell+1}^{EB}$ | Max Off-Diag $r_{\ell,\ell'}^{EB}$ | False $>3\sigma$ Rate | False $>4\sigma$ Rate |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Gaussian Control** | $-0.17$ | $-0.023^\circ$ | $0.391^\circ$ | $0.412^\circ$ | **1.05$\times$** | $-0.017$ | $0.115$ | $0.57\%$ | $0.00\%$ |
| **Mild Log-Normal Cloud Envelope ONLY** | **$4.09$** | $-0.081^\circ$ | $0.398^\circ$ | $0.668^\circ$ | **1.68$\times$** | **$+0.138$** | $+0.170$ | **$9.43\%$** | **$1.14\%$** |
| **Log-Normal + Discrete Magnetized Filaments** | **$7.68$** | $-0.032^\circ$ | $0.266^\circ$ | $2.062^\circ$ | **7.76$\times$** | **$+0.570$** | **$+0.853$** | **$51.4\%$** | **$40.9\%$** |

- **Physical Mechanism:** Real Milky Way dust on $f_{\rm sky} = 0.93$ is dominated by $\sim 10\text{–}20$ coherent Galactic-plane/spur structures spanning $\Delta\ell \sim 100\text{–}1000$ simultaneously. A **single** non-Gaussian random realization of the Milky Way (zero true parity violation!) produces a coherent cross-$\ell$ $EB$ fluctuation ($r_{\ell,\ell+1} \sim 0.14\text{–}0.57$) that **does not average down** as $1/\sqrt{N_{\rm bin}}$. Treating $\ell$-bins as independent Gaussian variables turns a routine $1.5\sigma\text{–}2\sigma$ Milky Way sample-variance fluctuation into a fake $3\sigma\text{–}5\sigma$ detection!
- **Calibrated Caveat (Anti-Hype):** The $7.76\times$ figure applies to a **pure-dust** patch; in a multi-frequency CMB+dust fit, the CMB+noise variance remains Gaussian while the **dust-calibration variance** on $\hat{\alpha}_{\rm Planck}$ receives the non-Gaussian trispectrum inflation. Even adopting a conservative **$1.5\times\text{–}2.0\times$** net inflation on $\sigma_{\rm Planck}$ (below even our mild log-normal control's $1.68\times$ per-dust-channel inflation!) drastically reduces joint significance (Section 4.4).
- **Survival Condition:** Covariance matrices for Planck $f_{\rm sky}=0.93$ MUST include **off-diagonal $\ell \times \ell'$ non-Gaussian dust covariance** estimated from non-Gaussian MHD/filamentary dust ensembles (e.g., PySM `d10`/`d12` rotated realizations or spatial jackknife across independent Galactic quadrants) — NOT Gaussian simulations or block-diagonal-in-$\ell$ analytic formulas!

### 4.3 Trap 3C — Cut-Sky $E \to B$ Mask Leakage & Anisotropic $Q/U$ Pixel Weighting (Exact Hermitian 2D `rfft2` MC)
250 realizations per case on a $160 \times 160$, $25^\circ \times 25^\circ$ CMB ($EE + BB_{\rm lens}, \beta_{\rm true} \equiv 0$) patch, $\ell \in [200, 950]$:

| Cut-Sky / Weighting Case ($\beta_{\rm true} \equiv 0$) | $BB$ Leakage Factor ($\tilde{C}^{BB}/C^{BB}_{\rm true}$) | Mean $\hat{\beta}$ Bias $\pm$ SE | True $\sigma_{\rm MC}/\sigma_{\rm naive,unleaked}$ | Verdict |
| :--- | :---: | :---: | :---: | :--- |
| Full-sky periodic control | $1.00\times$ | $-0.0002^\circ \pm 0.0011^\circ$ | $0.92\times$ | Clean control |
| **Unapodized strip + 15 point-source holes** | **$6.69\times$** | $-0.0001^\circ \pm 0.0029^\circ$ | **$1.52\times$** | Zero mean bias, **52% $\sigma$ inflation** if unpurified! |
| $1.2^\circ$-apodized scalar mask | $1.92\times$ | $-0.0024^\circ \pm 0.0020^\circ$ | $0.99\times$ | Apodization restores nominal $\sigma$ |
| Symmetric $1\%$ $w_{QU}$ shear ($W_{QU}=W_{UQ}=+0.01 W$) | $1.93\times$ | $+0.0026^\circ \pm 0.0018^\circ$ | $0.91\times$ | Parity-even shear $\implies$ zero mean bias |
| Unequal $Q/U$ weights ($W_Q = 1.05 W, W_U = 0.95 W$) | $2.17\times$ | $-0.0024^\circ \pm 0.0025^\circ$ | **$1.23\times$** | Zero mean bias, 23% extra $E\to B$ variance |
| **Antisymmetric $1\%$ $Q\leftrightarrow U$ cross-polar mixing** | $1.94\times$ | **$+0.2871^\circ \pm 0.0019^\circ$** | $0.94\times$ | **Exact $\frac{1}{2}\arctan(0.01) = +0.2865^\circ$ ($150\sigma$ bias!)** |

### 4.4 Trap 3D — Correlated ACT DR6 $\alpha_i$ Priors & Combined Statistical Deflation Matrix
ACT DR6's 5 array-bands (PA5/PA6 f090 & f150, PA4 f220) share the **same telescope mirrors, receiver cryostat mounting, encoder/pointing metrology, and Zemax optical modeling pipeline**. Writing $\mathbf{\Sigma}_{\alpha,\rm ACT} = \sigma_{\rm tot}^2[(1-\rho_\alpha)\mathbf{I} + \rho_\alpha \mathbf{1}\mathbf{1}^T]$ with $\sigma_{\rm tot} = 0.15^\circ$:

| Inter-Array Correlation $\rho_{\alpha,\rm ACT}$ | ACT $\sigma_\beta$ | ACT $Z$ (at $0.215^\circ$) | Joint $\sigma_\beta$ | Joint $Z$ (at $0.277^\circ$) |
| :---: | :---: | :---: | :---: | :---: |
| **$0.00$ (assumed independent!)** | **$0.0695^\circ$** | **$3.09\sigma$** | **$0.0574^\circ$** | **$4.83\sigma$** |
| $0.25$ | $0.0966^\circ$ | $2.23\sigma$ | $0.0701^\circ$ | $3.95\sigma$ |
| $0.50$ | $0.1175^\circ$ | **$1.83\sigma$** | $0.0770^\circ$ | $3.60\sigma$ |
| $0.70$ | $0.1319^\circ$ | **$1.63\sigma$** | $0.0806^\circ$ | $3.44\sigma$ |
| $0.85$ | $0.1417^\circ$ | **$1.52\sigma$** | $0.0827^\circ$ | $3.35\sigma$ |
| $0.95$ | $0.1478^\circ$ | **$1.45\sigma$** | $0.0839^\circ$ | $3.30\sigma$ |

**Combined Honest-Covariance Deflation (ZERO new systematic bias assumed!):**

| Statistical Covariance Scenario | Effective $\sigma_{\rm Planck}$ | Effective $\sigma_{\rm ACT}$ | Effective $\sigma_{\rm Joint}$ | Joint $Z_{\rm raw}$ ($0.277^\circ$) | Joint $Z_{\rm mit}$ ($0.210^\circ$) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Nominal Ideal ($\rho_{\rm ACT}=0, k_{\rm NG}=1.0, k_H=1.0$) | $0.106^\circ$ | $0.070^\circ$ | $0.058^\circ$ | $4.76\sigma$ | $3.61\sigma$ |
| $\rho_{\rm ACT}=0.50$ only | $0.106^\circ$ | $0.118^\circ$ | $0.079^\circ$ | $3.51\sigma$ | $2.66\sigma$ |
| **$\rho_{\rm ACT}=0.70$ + Mild NG Dust ($1.5\times$)** | $0.160^\circ$ | $0.132^\circ$ | $0.102^\circ$ | **$2.72\sigma$** | **$2.07\sigma$** |
| **$\rho_{\rm ACT}=0.70$ + Moderate NG Dust ($2.0\times$)** | $0.213^\circ$ | $0.132^\circ$ | $0.112^\circ$ | **$2.47\sigma$** | **$1.87\sigma$** |
| **$\rho_{\rm ACT}=0.70$ + Mild NG ($1.5\times$) + Hartlap ($1.17\times$)** | $0.187^\circ$ | $0.154^\circ$ | $0.119^\circ$ | **$2.33\sigma$** | **$1.77\sigma$** |

---

## 5. Pre-Armed Wave 2 Adversarial Stress-Test Deck (For Confronting Seats N1-2 & N1-3)

To survive Seat N1-4's Wave 2 confrontation audit, ANY positive claim or proposed estimator from `N1-2` (Blue Lead) or `N1-3` (Wild-Brain) MUST pass **ALL SIX** of the following quantitative falsification gates:

1. **Gate 1 — The `CE-2E` Eskilt-Mimic Challenge (Skewed Filaments + Common-Mode Optics Roll):**
   Show explicitly what observable (on **real public data**, not merely a synthetic prior assumption!) separates true $\beta = +0.277^\circ$ from `CE-2E` ($\beta_{\rm true} \equiv 0$, bimodal filaments $\psi_a=-3.1^\circ, \psi_b=+13.1^\circ$ + ACT common-mode $\alpha_{\rm comm}=+0.215^\circ$). Any estimator relying on Clark's $A_d \sin(4\psi_\ell^{TB,353})$ FAILS Gate 1 ($\hat{\beta}_{\rm fake} = +0.222^\circ, +3.73\sigma$).
2. **Gate 2 — The `CE-1B` Helical-Twist 2-Cloud Dust Challenge ($1 - \mathcal{R}_{217,353}^{BB} = 0.08\%$):**
   Show that your foreground-mitigation method recovers $|\hat{\beta}| < 0.05^\circ$ on `CE-1B` (two parity-even clouds twisted by $1.15^\circ$, zero intrinsic $EB$ per cloud) WITHOUT relying on Planck's $1 - \mathcal{R}_{217,353}^{BB} < 1\text{–}3\%$ bound!
3. **Gate 3 — The Galactic-Latitude / $f_{\rm sky}$ Invariance & Spatial-Jackknife Challenge:**
   True isotropic cosmic birefringence MUST be strictly invariant across sky cuts ($f_{\rm sky} = 0.93 \to 0.70 \to 0.50 \to 0.35$) and across Northern vs Southern Galactic hemispheres and independent Galactic quadrants! Any non-Gaussian Milky Way dust fluctuation (`Trap 3B`) or Galactic-plane 3D cloud twist (`CE-1B`/`CE-1C`/`CE-2A`) MUST show measurable sky-cut/quadrant drift.
4. **Gate 4 — Exact Birefringence-Blind Antisymmetric Null Test $\mathcal{A}_\ell^{ij} = 0$:**
   Compute $\mathcal{A}_\ell^{ij}$ across ALL Planck+ACT frequency pairs (especially $100\times 353$, $143\times 353$, $217\times 353$, $143\times\text{ACT}$). Reject any dust+synchrotron twist (`CE-1D`) or strong uncorrelated 2-cloud drift (`CE-1C`).
5. **Gate 5 — Honest Non-Gaussian + Correlated-Prior + Hartlap Error Budget:**
   Prove coverage calibration on non-Gaussian filamentary dust simulations (including off-diagonal $\ell \times \ell'$ covariance!), explicitly propagate ACT inter-array common-mode prior correlation $\rho_{\alpha,\rm ACT} \in [0, 0.9]$ as a sensitivity curve, and apply exact Hartlap / Dodelson–Schneider (or analytical-covariance) debiasing!
6. **Gate 6 — Multi-Probe Physical Survival Test (The Only Truly Degeneracy-Free Path):**
   Acknowledge candidly that **every** internal CMB-only calibration on a dust-free sky has a 100% algebraic degeneracy between $\beta$ and a common-mode instrumental roll $\alpha_{\rm common}$. Therefore, a genuine $>5\sigma$ discovery of macroscopic parity violation ultimately requires **either** (a) independent hardware/astrophysical absolute angle calibration across multiple telescopes (Tau A, polarized satellite/drone calibrators, Simons Observatory / LiteBIRD / BICEP / SPTpol cross-checks with independent optics!), **or** (b) a **non-constant physical signature** that instrumental $\alpha_{\rm common}$ CANNOT mimic — specifically **tomographic reionization-vs-recombination splitting** ($\beta_{\rm reion}(\ell < 15) \neq \beta_{\rm rec}(\ell > 50)$ for late-time ALP fields) or **anisotropic birefringence $C_L^{\alpha\alpha}$**!
