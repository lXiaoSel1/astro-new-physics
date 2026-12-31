# Topic N1 Charter — Cosmic Birefringence ($4.8\sigma$ Macroscopic Parity Violation in Public CMB Sky Maps)

- **Methodology:** `dot-six-agent-research` v2.3 (6 strictly isolated seats: `N1-1` Hunter/Data, `N1-2` Blue Lead, `N1-3` Blind Wild-Brain, `N1-4` Blind Red Team, `N1-5` Independent Verifier, `N1-6` Blind Priority & Value Reviewer) + `first-kill-check` (statement-level primary-source verification; zero keyword-count priority claims) + Zero-Hype Anti-Overclaim Standard (lessons locked from Codex Round 1 & Round 2 audits!).
- **Workspace Root:** `d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\` (STRICTLY isolated from Legacy Track A/B folders and legacy `d:\AIForMath` state!).
- **Hardware Safety:** CPU-only in Wave 1 (`OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`, RAM `< 2 GB/seat`, ZERO GPU).

## 1. Master Mother Question (From First Principles)
Recent analyses of public CMB polarization sky maps report an isotropic cosmic birefringence rotation angle $\beta$:
- **ACT DR6 (`Diego-Palazuelos & Komatsu, arXiv:2509.13654`, Sept 2025):** $\beta = 0.215^\circ \pm 0.074^\circ$ ($2.9\sigma$);
- **Joint Planck PR4 + ACT DR6 (`J. R. Eskilt, PRD 2026, arXiv:2608.06480`, Aug 2026):** $\beta = 0.277^\circ \pm 0.057^\circ$ ($4.8\sigma$ raw; $3.5\sigma$ after dust mitigation).

In a multi-frequency sky with instrumental miscalibration angles $\alpha_i$, cosmic birefringence $\beta$, and magnetized Galactic dust with scale- and frequency-dependent $EB$ correlation:
$$C_\ell^{E_i B_j,\text{obs}} = \mathcal{R}_{ij}(\alpha_i,\alpha_j;\beta)\, C_\ell^{\rm CMB} + C_\ell^{E_i B_j,\text{dust}}(\psi_\ell, \rho_{\rm decorr}(\nu_i,\nu_j), \dots) + C_\ell^{\rm sys}.$$

**Core Falsifiable Research Question:**
> *Using real, publicly downloadable Planck PR4 / PR3, WMAP, ACT DR6, and HI4PI polarization/filament dataproducts (plus exact analytical modeling and independent mock-sky verification), (1) what exact non-parametric, SED-invariant / filament-conditioned / multipole-tomographic conditions are necessary and sufficient to separate a true achromatic cosmological rotation $\beta$ from 3D line-of-sight frequency-decorrelated Galactic dust $EB$ and instrumental $\alpha_i$ systematics, AND (2) under adversarial multi-component dust-decorrelation & miscalibration stress tests on the real public data, what statistically coverage-calibrated bound or significance genuinely survives?*

## 2. Universal Research Ruler & Anti-Hype Rules (Codex-Hardened From Day 1!)
- **NO** `"bulletproof"`, `"referee-proof"`, `"irrefutable"`, `"global first"`, or `"Nobel discovery"` claims!
- **Strict Separation of Real Public Data vs. Synthetic Mocks:** Every number must state whether it comes from downloaded real public data (with exact URL, SHA-256, and column provenance) or synthetic simulation.
- **Zero-Counterexample Discipline:** Seat 4 (Blind Red Team) must actively try to construct explicit **$\beta_{\rm true} \equiv 0$** physical Galactic dust-$EB$ / decorrelation / instrumental counterexamples that mimic $\hat{\beta} \approx 0.25^\circ\text{–}0.30^\circ$ at $>3\sigma$ under standard Minami–Komatsu estimators, and Seat 2/3 must prove quantitatively what observable breaks (or fails to break!) every single counterexample.
- **Strict Blindness:** Seats 3, 4, and 6 MUST NOT read Seat 2's directory in Wave 1! Each seat writes ONLY inside its own `seat-<k>\` folder.
