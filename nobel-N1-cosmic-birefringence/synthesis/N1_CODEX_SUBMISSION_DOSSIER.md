# Topic N1 — Zero-Hype Submission Dossier for Independent Codex (`gpt-6.3-astra max`) Audit

**Title Candidate:** *Identifiability, Errors-in-Variables Calibration, and Multi-Experiment Forensic Stress Tests of Isotropic Cosmic Birefringence in Public ACT DR6.02 and Planck PR4 Polarization Spectra*  
**Date (UTC):** `2026-12-30` (literature priority cutoff `2026-12-30T19:51Z`)  
**Target Venue:** ***Physical Review D (PRD)*** or ***JCAP*** *(NOT PRL — see §1.2)*  
**Internal Blind Seat-6 Audit (`N1-6`):** **`GO — STANDARD HIGH-IMPACT`** (`6/10 UNCONDITIONAL PASS`, `4/10 CONDITIONAL-PASS`, `0/10 HARD FAIL`; Blind Deletion Test `78 / 100`; Honest Pre-Sync Codex-Calibrated Score `77 / 100` -> `80–82 / 100` with all 7 surgical dossier-sync items folded below).

---

## 0. `first-kill-check v1.9.1` Priority Header & Storage-Cap Scope Declaration

1. **Global first?** **No for the parent $4.8\sigma$ joint ACT+Planck claim or the pairwise $\beta$-blind differential estimator $D_{ij,\ell}=C_\ell^{B_iE_j}-C_\ell^{E_iB_j}$** (earliest claimants: J. R. Eskilt `arXiv:2608.06480` [`2026-08-06T18:18:46Z`, PRD 114, 043553] for joint ACT+Planck; A. I. Lonappan, B. Keating & K. Arnold `arXiv:2609.09149` [`2026-09-08T17:59:11Z`, ApJL 1009, L12] & `arXiv:2612.13768` [`2026-12-02T00:41:37Z`] for $D_{ij,\ell}$ differential calibration & ACT$\to$Planck calibration-transfer tensions; T. Louis et al. `2503.14452` & P. Diego-Palazuelos & E. Komatsu `2509.13654` for the ACT PA5 90-vs-150 anomaly). **Confirmed first (public search cutoff `2026-12-30T19:51Z`) on five distinct methodological & real-sky forensic axes** itemized in Table 1.
2. **First for which problem?** *Scoped problem:* Unified finite-angle Godambe EIV covariance theory, $U(1)^{N_\nu}$ Wilson-Loop holonomy & zero-dust-template acoustic-harmonic real-sky forensics, and executable $\beta_{\rm true}\equiv 0$ 3D-dust/optics adversarial auditing of public ACT DR6.02 + Planck PR4 + WMAP DR5 polarization spectra. *Parent problem:* Establishing or refuting macroscopic cosmological parity violation ($\beta\neq 0$) in CMB polarization.
3. **Problem caliber (out of 100):** Scoped methodological & real-data forensic problem: **~58–68 / 100** (PRD/JCAP caliber; parent discovery/refutation problem ~88–93 / 100 requires hardware-calibrated next-generation experiments).
4. **Bounty?** **None found** (cutoff `2026-12-30T19:51Z`).

### Explicit `< 1.5 GB` Public-Data Storage-Cap Boundaries
- **Verified On-Disk Real Public Data (`data/manifest.json` v1.1, `sha256: 93a66da8...`):** **584 / 584 real public files** (`1,355,626,386 B` = `1.2625 GB` excl. manifest; `1.2628 GB` incl. `285.6 KB` `manifest.json`), covering ACT DR6.02 full SACC (`dr6_data.fits`, `6,840` bandpowers + `6,840 × 6,840` cov + 120 windows) + calibrated ASCII `binning_50`, Planck PR4 HiLLiPoP v4.2 (`36` ordered `{100A/B, 143A/B, 217A/B}` pairs, all 6 modes `[TT,EE,BB,TE,TB,EB]`), Planck PR4 LoLLiPoP (`cl_lolEB_NPIPE.dat`, `897 × 897` cov), Eskilt 2023 stacked HFI `EB`, Planck PR3 RIMO & CAMB fiducial, WMAP DR5, and Planck-derived **PySM2 `d1`/`d4`/`beta`/`temp` `NSIDE=512` dust templates**.
- **Explicitly Outside Our `< 1.5 GB` Scope (Zero Overclaim):** We did **not** download raw `576 MB/map` NPIPE 353 GHz pixel maps, raw ACT CAR sky maps (hence we do **not** directly recompute Eskilt's `2608.06480` `4.8σ` or Lonappan's `2612.13768` `0.048°` ACT$\times$Planck cross-spectra from pixels), raw SRoll2 maps (`2510.18305`), or HI4PI cubes (`2512.11656`). Accordingly: (i) Joint Track B combines on-disk ACT DR6 with published Planck full-HFI summary constraints assuming inter-experiment independence (matching `2509.13654` §VI); (ii) `PySM2` results are strictly labeled **Planck-derived sky model templates**, not raw PR4 NPIPE 353 GHz maps.

---

## 1. Zero-Hype Headline Claim & Equation-Level Literature Overlap Matrix

### 1.1 Headline Claim
Using exact finite-angle rotation theory, a Godambe Errors-in-Variables (EIV) sandwich covariance framework, the $U(1)^{N_\nu}$ Wilson-Loop holonomy phase $\Phi^{(2)}_{ijk}(\ell)$, a zero-dust-template acoustic-harmonic BAO filter, and 15 executable $\beta_{\rm true}\equiv 0$ physical counterexamples applied to 584 SHA-256-verified public ACT DR6.02, Planck PR4 (HiLLiPoP v4.2, LoLLiPoP, Eskilt 2023 HFI), Planck PR3, WMAP DR5, and Planck-derived PySM2 data products, we show that:
1. On full-sky stacked Planck PR4 HFI (`f_sky = 0.92`), the observed `+0.29°` $EB$ rotation survives exact 5-mode smooth-foreground annihilation (`orth < 10^-15`) at **`+0.2904° ± 0.0714° (+4.07σ)`** (`ac - bb = +0.0031° ± 0.0636°`, `+0.05σ`, $\Delta\chi^2 = 0.45 / 5$ dof), demonstrating BAO-phase locking of $\alpha_{\rm HFI}+\beta$ without any Galactic dust template (while Theorem 0 proves sky-only acoustic ripples cannot split $\alpha_{\rm HFI}$ from $\beta$).
2. However, both instruments harbor concrete systematics directly visible in public spectra:
   - **ACT DR6.02 (`6,840 × 6,840` SACC cov):** An intra-wafer `90 vs 150 GHz` rotational angle offset (`PA5_f150 - PA5_f090`: `+0.209° ± 0.085°`, `+2.47σ` local / `+2.21σ` global; 5-array vs 3-wafer `Δχ² = 6.45 / 2, p = 0.0398`; $\beta$-blind 4-pair antisymmetric `90 × 150`: `+0.160° ± 0.081°`, `+1.99σ`, positive inside **both** dichroic optics tubes `PA5` and `PA6`; uniform $\ell_{\min}=600.5$: **`+0.1625° ± 0.0479°`**, `+3.39σ` local / **`+3.08σ` global**, physically explaining the `2.60σ` transfer split of Lonappan et al. `2612.13768`), while `8/8` ACT Wilson-Loop triangles confirm rotational $U(1)^{N_\nu}$ gauge closure ($p \in [0.44, 0.94]$).
   - **Planck PR4 (HiLLiPoP & LoLLiPoP):** Localized split systematics (`143A↔217A` `[850–1150]` split-null Wilson-Loop anomaly at `-4.00σ/+4.05σ` local / `~2.91σ–3.06σ` global, canceling in A/B coadd; `100A×100B` unfiltered odd-vs-even acoustic peak parity split at `-3.36σ` local / `-2.83σ` global, reinforced by `100A` `TB - EB = +0.35°–+0.37°` [`~1.7σ–2.2σ` hint with true per-pair FITS `ERR = ±0.212°`, strictly distinguished from `±0.020°` inter-partner scatter]); live **`1.58×–2.56×`** prior-free Godambe EIV inflation (`1.51×` on LoLLiPoP `[2,30]`); and an exact **rank-399 LoLLiPoP `897×897` Hartlap trap** where naive inversion over $\ell\in[2,300]$ manufactures a spurious `+1.28° (+11.3σ)` artifact.
3. Once correlated inter-tube ACT optics priors ($\rho_{\rm inter} \ge 0.50$ flips BIC in favor of $\beta \equiv 0$, $\Delta\text{BIC} = +1.63\text{ to }+2.28$, even under Murphy 2024's `0.09°/0.11°` widths), measured Godambe EIV, and non-Gaussian dust/Hartlap error budgets are enforced, joint ACT DR6 + Planck PR4 evidence deflates to a **systematics-limited `1.8σ–2.6σ` hint**, leaving definitive $>5\sigma$ adjudication contingent on hardware-calibrated next-generation polarimeters and cross-experiment ACT$\times$Planck + raw 353 GHz + SRoll2/HI4PI analyses.

### 1.2 Table 1 — Equation-Level Overlap & Attribution Matrix (`first-kill-check v1.9.1`)

| Component | Prior Art Explicitly Credited | Genuinely New Contribution (Verified Cutoff `2026-12-30T19:51Z`) |
| :--- | :--- | :--- |
| **Godambe EIV Sandwich & Unimodular Frobenius Determinant (`N1-2` Thm 2.1–2.2)** | Minami & Komatsu (`2006.15982`), Eskilt (`2205.13962`, `2608.06480`) | Exact frequentist score-unbiasedness proof (`+\ln\det\mathbf{M}_b` injects `+\mathrm{Tr}[\mathbf{M}_b^{-1}\partial_\alpha\mathbf{M}_b]` bias while Frobenius-orthonormal `\ln\det\mathbf{M}_{\rm frob}` removes MK's `\cos 4\alpha` Jacobian), exact EIV score covariance `\mathbf{V}_{\rm EIV}`, live `1.58×–2.56×` real HiLLiPoP EIV inflation, plus non-PD (`8.5%–32.8%`) & NG-Wick (`7.5%–13.2%` false `>3σ`) limits (`N1-4` Attack 3A). |
| **Antisymmetric Channel vs. 3-Point $U(1)^{N_\nu}$ Wilson-Loop $\Phi^{(2)}_{ijk}$ (`N1-3` Thm 1)** | **Explicitly credits** Lonappan, Keating & Arnold (`2609.09149` & `2612.13768`) & Rigouzzo (`2606.11300`) for pairwise $\beta$-blind $D_{ij,\ell}=C^{BE}-C^{EB}$ (we do **NOT** claim novelty for $D_{ij,\ell}$!). | (1) Leading non-separable 3D LOS twist bias $2[f_1(\nu_i)f_2(\nu_j)-f_2(\nu_i)f_1(\nu_j)]A_{\ell,12}^{EB}$ omitted in `2609.09149` Eq. A3; (2) 3-point gauge-invariant spin-2 Wilson-Loop holonomy $\Phi^{(2)}_{ijk} = \arg(H_{ij}H_{jk}H_{ki}) = 2\sum\Delta\psi_{ij}$ canceling ALL $\alpha_i, \beta$ + split-null identities; (3) first real-sky evaluation catching Planck `143A↔217A` `[850–1150]` & confirming ACT `8/8` gauge closure; (4) exact $\Phi\equiv 0$ blind spots (`CE-W2-1/2/3`) & Planck noise floor (`0.29σ` on `CE-1B`). |
| **Zero-Dust-Template Acoustic-Harmonic GLS Filter (`N1-3` Thm 2A)** | Qualitative BAO-tracking discussions in `2011.11254`, `2201.07682`, `2608.06480` | Exact 5-mode smooth-foreground-annihilating GLS projector (`orth < 10^-15`) delivering first real-sky `+4.07σ` Eskilt BAO lock-in (`ac - bb = +0.05σ`), real `100A×100B` `-3.36σ` unfiltered odd/even split (`-2.83σ` global), and acoustic-phase beam-leakage counterexample (`CE-W2-4`). *(Wave-1 unanchored Theorem 3B/3C is **formally retired** following `CE-W2-6/6b`!)* |
| **ACT DR6 Internal `90 vs 150 GHz` Forensics & $\rho_{\rm inter}$ BIC Flip (`N1-2`, `N1-4`)** | Louis (`2503.14452`), Murphy (`2403.00763`), Diego-Palazuelos & Komatsu (`2509.13654`, reproduced to `0.001σ`), Lonappan (`2612.13768`) | Unified `1590×1590` SACC decomposition: nested 5-array vs 3-wafer `Δχ²=6.45 (p=0.0398)`; $\beta$-blind `90×150` `+1.99σ` inside **both** `PA5` & `PA6`; uniform $\ell_{\min}=600.5$ `+3.39σ` (`+3.08σ` global) jump explaining `2612.13768`; and exact BIC flip favoring $\beta\equiv 0$ at $\rho_{\rm inter}\ge 0.50$ under Murphy's own `0.09°/0.11°` widths. |
| **15-Sky $\beta_{\rm true}\equiv 0$ Counterexamples, Rank-399 LoLLiPoP Trap & PySM2 N/S Tomography (`N1-4`, `N1-5`)** | Clark (`2105.00120`), Vacher (`2210.14768`, `2411.11649`), Hervías-Caimapo (`2408.06214`), Bracco (`2512.11656`), Sherwin & Namikawa (`2108.09287`) | Quadratic-vs-linear decorrelation obstruction (`1-R_BB ∝ (Δγ)^2 = 0.081%` vs `β_fake ∝ Δγ = +4.26σ`, `CE-1B`); Jensen harmonic decoupling (`CE-2E`); rank-399 LoLLiPoP `11.3σ` Hartlap trap; native `NSIDE=512` PySM2 `25.2×` N/S low-$\ell$ $D_\ell^{EB}$ asymmetry + `+0.621°` $(\beta_d, T_d)$ drift propagated into LoLLiPoP $C_\ell$ tomography (`+0.11°–0.45°`, `CE-W2-8`). |

*Why PRD / JCAP rather than PRL today:* `Lonappan, Keating & Arnold (2612.13768)` already published the Dec 2, 2026 calibration-tension Letter using actual ACT$\times$Planck cross-spectra, and without raw ACT$\times$Planck cross-spectra & raw PR4 353 GHz A/B maps we cannot directly re-adjudicate Eskilt's `4.8σ` vs Lonappan's `0.048°` transfer on the identical cross-experiment data block.

---

## 2. Consolidated Real-Data Forensics, Šidák Trials Factors & Unified Prior-Sensitivity Matrix

### 2.1 Exploratory Anomalies — BOTH Local and Exact Šidák Global Significances (Closing `N1-G7`)
| Real-Data Anomaly | Source & Exact Statistic | Local $Z$ | Trial Count $N_{\rm tr}$ | **Šidák Global $Z$ ($p_{\rm glob}$)** | Physical Interpretation |
|---|---|---:|---:|---:|---|
| ACT DR6 uniform $\ell_{\min}=600.5$ `f150 - f090` | `N1-2`/`N1-5`, `n=975` SACC `EB+BE`: `+0.1625° ± 0.0479°` | **`+3.39σ`** | `3` ($\ell_{\min}$ cuts) | **`+3.08σ`** (`0.0021`) | Explains why uniform-cut analyses (`2612.13768`) find stronger 90-vs-150 tension than Table 1 (`+2.17σ`). |
| Planck PR4 split-null WL `(143A,143B,217A)` `[850–1150]` | `N1-3`/`N1-5`, shared edge `143A↔217A` (`-2.12°±0.67°`) | **`-4.00σ / +4.05σ`** | `36` / `72` band-trials | **`3.06σ / 2.91σ`** (`0.0022/0.0036`) | Exact zero-sky control (`Φ≡0` for any sky); cancels in A/B coadd (`p=0.53`). |
| Planck PR4 `100A × 100B` odd-vs-even acoustic peaks | `N1-4`/`N1-5`, unfiltered symmetrized `EB` | **`-3.36σ`** (`-3.40σ` single) | `6` split pairs | **`-2.83σ`** (`0.0047`) | Reinforced by `100A` `TB-EB = +0.35°–+0.37°` (`~1.7σ–2.2σ`, true FITS `ERR = ±0.212°`); consistent with acoustic beam $I\to P$ leakage (`CE-W2-4`). |
| ACT DR6 intra-tube `PA5_f150 - PA5_f090` | `N1-4`/`N1-5`, `n=1590` SACC `EB+BE+TB+BT`: `+0.209° ± 0.085°` | **`+2.47σ`** | `2` dichroic tubes | **`+2.21σ`** (`0.0270`) | Reinforced by nested 5-array vs 3-wafer `Δχ²=6.45 (p=0.0398)` & $\beta$-blind `90×150` `+1.99σ`. |
| Planck PR4 LoLLiPoP `[101, 150]` raw excess | `N1-1`/`N1-4`, `C_ell` mode-major cov: `+1.44° ± 0.51°` | **`+2.79σ`** | `5` $\ell$-windows | **`+2.23σ`** (`0.0261`) | Above official low-$\ell$ `[2,30]` (`-2.46°±1.98°` HDS); rank-399 cov forbids full `[2,300]` inversion (`+11.3σ` artifact). |

### 2.2 Unified Joint ACT DR6 + Planck PR4 Prior & Kill #3 Sensitivity Matrix (Fixing `N1-6` Catch A)
*(Clarifying `N1-6` Catch A: `N1-2` properly applied `k_Hartlap=1.17` to ACT `stat`-only, NOT optics priors [`0.0727° -> 0.0757°`]; `N1-5`'s `2.80σ` vs `2.56σ` arose from evaluating `k_NG=1.25` instead of `1.50`. Below we also include the physically cleaner no-Hartlap-on-ACT row since ACT SACC is semi-analytic rather than an $N_{\rm sim}=400$ sample matrix!)*

| Scenario / Prior & Covariance Budget | $\hat\beta$ [deg] | $\sigma_\beta$ [deg] | $Z$-Score | Two-Sided $p$ | Note / Provenance |
|---|---:|---:|---:|---:|---|
| **ACT Standalone — Murphy (2024) Baseline** (`0.09°/0.11°`, $\rho_{\rm tube}=0.90, \rho_{\rm inter}=0$) | `+0.2119°` | `0.0727°` | **`+2.92σ`** | `0.0035` | Exact `0.001σ` match to `2509.13654` Table 2 (`+0.212°±0.072°`). |
| **ACT Standalone — Murphy Widths + Inter-Tube $\rho_{\rm inter}=0.50\text{–}0.85$** | `+0.208°` | `0.087°–0.092°` | **`+2.26σ–2.40σ`** | `0.016–0.024` | **Flips BIC in favor of $\beta\equiv 0$** ($\Delta\text{BIC}=+1.63\text{ to }+2.28$)! |
| **ACT Standalone — Conservative `0.15°`, $\rho_{\rm inter}=0.70$** (`N1-4`) | `+0.186°` | `0.136°` | **`+1.37σ–1.46σ`** | `0.144–0.171` | `f090`-only (Murphy) is `+1.10σ–1.34σ` vs `f150` `+2.49σ–3.06σ`. |
| **Joint Track A (100% On-Disk: Murphy ACT + HiLLiPoP H2)** — Kill #3 (`\rho=0.7, k_NG=1.5, k_H=1.17`) | `+0.21°` | `0.094°` | **`+2.23σ`** | `0.0258` | Drops from `+2.99σ` baseline; 100% on-disk files. |
| **Joint Track B (On-Disk ACT + Published Full-HFI, `1.065×` EIV, Murphy ACT)** — **No Hartlap on ACT** (`k_NG=1.5`, `k_H=1.17` on HFI) | `+0.2237°` | `0.0852°` | **`+2.63σ` raw / `+2.53σ` mit** | `0.0086 / 0.0114` | Physically cleanest ACT treatment (`N1-6` Catch A check). |
| **Joint Track B (Murphy ACT + `k_H=1.17` on ACT stat-only, `k_NG=1.5`)** (`N1-2`) | `+0.2243°` | `0.0867°` | **`+2.56σ` raw / `+2.46σ` mit** | `0.0103 / 0.0138` | Drops from `+3.73σ` raw / `+3.51σ` mit baseline. |
| **Joint Track B (Conservative `0.15°` ACT + `k_NG=1.5, k_H=1.17`)** (`N1-2`) | `+0.21°` | `0.108°` | **`+1.95σ` raw / `+1.81σ` mit** | `0.0516 / 0.0701` | Below $2\sigma$. |
| **Joint Real Null Fit (`N1-4`: ACT `0.15°, \rho=0.70` + Planck XLIX `0.28°`)** | `+0.20°/+0.28°` | — | **`+1.76σ`** (`Δχ²=3.11`) | `0.0777` | Drops to **`+1.38σ`** (`p=0.169`) at `0.20°, \rho=0.85, 0.31°`. |

---

## 3. Monte Carlo Coverage Ledger, Cross-Seat Reconciliations & Hygiene Disclosures

### 3.1 Exact Monte Carlo Coverage Calibration Scope (`N1-G6`)
- **Executed MC Suites:** `N_MC = 5,000 × 2` (`N1-5` exact spin-2 Knox coverage `cov95 = 0.9488`, proving diag-cov crash `74.4%` & `29×` $3\sigma$ FPR); `4,000` exact ACT SACC Cholesky draws (`N1-3` & `N1-5` 8/8 WL triangles null); `2,000` Hartlap Trap 3A draws (`N1-4`); `1,000` low-dust-SNR FC calibration (`N1-5`); `600` Godambe EIV Gaussian control (`MAD = 1.002`, `>3σ = 0.00%`) + NG-Wick breakdown (`7.5%–13.2%`, `N1-4`); `500` Complex Wishart `CE-1B` (`0.295σ`, `N1-4`); `350` 2D `rfft2` NG dust & `250` cut-sky (`N1-4`); `150` Wave-1 Wishart (`N1-3`, `cov95 = 0.93–0.99`); `40` Wave-1 `B1` (`N1-2`, Godambe pull `-0.075 ± 0.885` vs naive `1.894`).
- **Explicit Scoped Follow-Up:** End-to-end $N_{\rm MC} \ge 500$ Wave-2 HiLLiPoP `H1/H2/H3` and ACT DR6 coverage runs with simulated $\psi_\ell$ bandpower noise remain a pre-PRD-submission follow-up (no future credit claimed).

### 3.2 Consolidated Cross-Seat Protocol Reconciliations (`PATCH-5` & `N1-6` Hygiene Notes)
1. **ACT `n=795` (`EB+BE`, `p_eff`, `N1-2`) vs `n=1590` (`EB+BE+TB+BT`, raw, `N1-4`):** Identical to 6 digits when aligned (`Null χ² = 1686.633`; `p_eff` shifts `1-const` by `-0.0014°`).
2. **HiLLiPoP `c_mc = 1.200` (`N1-2`, $\chi^2/\text{dof}=1.09$) vs `1.00` (`N1-5`, `1.31`):** Pure `1.20×` normalization factor (`0` nested violations under both).
3. **LoLLiPoP `[2, 30]`:** Exact 5-digit agreement between `N1-4` linearized raw (`-2.4438° ± 1.8129°`) and `N1-2` exact finite-angle (`1/cos 4γ = 1.01488`) × Hartlap+DS (`1.07848`) (`-2.4558° ± 1.9843°`).
4. **`100A × 100B` Odd-vs-Even Split:** Unfiltered symmetrized `EB` is `-3.36σ` (`-2.83σ` global, verified by `N1-4` & `N1-5`); `N1-3`'s `+0.44σ` resulted from applying 5-mode smooth filtering first (`±0.88°/0.50°`).
5. **PySM2 353 GHz North/South `D_EB` Ratio (`[2, 15]`):** Native `NSIDE=512` spin-2 SHT (`N1-5`) gives **`25.2×`** (`+12.16°` vs `+1.02°`; `11.3×` on `[2,30]`) and `+0.621°` `353→143` drift (matching `N1-4`'s JSON `+0.624°`; `N1-4`'s downgraded `NSIDE=32` gave `15.2×`).
6. **Formal Retirements & Tiny Technical Notes:** (a) Unanchored Wave-1 **Theorem 3B/3C** (Chiral-Nulling Rayleigh Quotient) is **formally retired** after `CE-W2-6/6b` (chiral synchrotron & Galactic Faraday `RM=30` yield `±0.29°` with $\min\mathcal{R}=0$); (b) `N1-3`'s `pa4_f220` `-16.86°` acoustic value is a linearized GLS slope and `N1-3` HiLLiPoP `EB - TB` uses diagonal quadrature (no `Cov(EB,TB)` in FITS); (c) `data/manifest.json` L44's legacy `"~0.19%"` SACC-vs-ASCII note is superseded by the verified band-factorized scaling (`pa5_f090 EE +2.21%`, `pa4_f220 TT +3.62%`); (d) `N1-5` Phase 2B report hashes record pre-patch provenance while live post-patch SHA-256 receipts (`93a66da8...`, `92b0e5ad...`, `bffbb517...`, `de4c47ee...`, `f869b571...`) are verified in `seat-6/spotcheck_n1_final.json`.

---

## 4. Complete Verified Artifact Manifest (All Under `nobel-N1-cosmic-birefringence/`)
- `data/manifest.json` (`sha256: 93a66da8...`, 584 real public files, `1.2625 GB`)
- `seat-1/wave2_sign_unit_prior_audit.md` (`sha256: 92b0e5ad...`) & `cmb_data_loader.py`
- `seat-2/wave1_blue_theory.md`, `wave2_real_data_pipeline.py`, `wave2_real_data_results.json` (`1ced7c7a...`), `wave2_real_data_report.md` (`bffbb517...`)
- `seat-3/wave1_blind_wildbrain.md`, `wave2_real_wilson_acoustic.py`, `wave2_real_wilson_acoustic_results.json` (`8cf5a2d7...`), `wave2_real_wilson_acoustic_report.md` (`de4c47ee...`)
- `seat-4/wave1_blind_redteam.md`, `wave2_redteam_real_attack.py`, `wave2_redteam_results.json` (`77325d65...`), `wave2_redteam_report.md` (`f869b571...`)
- `seat-5/wave1_verifier_report.md`, `wave2_phase2a_raw_audit.md`, `wave2_phase2b_verification_report.md` (`ed1b3826...`)
- `seat-6/baseline_rubric_and_priority.md` (`74fb36f9...`, untouched blind Wave-1 rubric), `final_n1_pre_codex_audit.md` (`4009cebf...`), `spotcheck_n1_final.json`
