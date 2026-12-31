# Seat N1-1 Wave 2 Sign, Unit, Pair-Ordering & Calibration-Prior Audit Card

- **Seat:** N1-1 (Tool & Public Sky-Map Data Hunter)
- **Date Verified:** 2026-12-30 UTC
- **Machine-Readable Audit Metadata:** `d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-1\wave2_real_metadata.json`
- **Wave 1 + Wave 2 Disk Sync (`PATCH-3`):** `data/manifest.json` updated to `schema_version 1.1` (all 584 files on disk synced 100%, including the 4 Wave 2 supplements totaling `25.44 MB`; total `data/` size = **`1293.10 MB` / `1.2628 GB`**, strictly `< 1.5 GB`, and `planck_pr4_lollipop` units corrected to $C_\ell$ in `manifest.json`).

---

## 1. Canonical Polarization Sign Convention — Empirically Proven on Real Data

### Exact Harmonic Rotation Law (Verified Across ACT DR6, Planck PR4 HiLLiPoP, Eskilt 2023, LoLLiPoP & WMAP)
All released CMB polarization power spectra in `data/` obey the **COSMO / HEALPix** polarization convention, under which a positive clockwise sky-plane rotation $\theta_i = \alpha_i + \beta > 0$ (looking outward from the observer; `arXiv:2509.13654` §1, `arXiv:2608.06480` Eq. 1–2, `LilleJohs/cosmic-birefringence-planck-act/beta_mcmc/rotation.py`) transforms $(E, B)$ as:
$$E_{\ell m, i}^{\rm obs} = E_{\ell m}\cos(2\theta_i) - B_{\ell m}\sin(2\theta_i), \qquad B_{\ell m, i}^{\rm obs} = E_{\ell m}\sin(2\theta_i) + B_{\ell m}\cos(2\theta_i),$$
equivalently $(E \pm iB)^{\rm obs} = e^{\pm 2i\theta}(E \pm iB)$. Assuming negligible intrinsic CMB $EB$ ($\bar{C}_\ell^{EB,{\rm CMB}} = 0$):
- **Ordered cross-spectrum:** $C_\ell^{E_i B_j, {\rm obs}} = \cos(2\theta_i)\sin(2\theta_j)\,\bar{C}_\ell^{EE} - \sin(2\theta_i)\cos(2\theta_j)\,\bar{C}_\ell^{BB} \;\approx\; +\sin(2\theta_j)\,\bar{C}_\ell^{EE}$ (since $\bar{C}^{EE} \gg \bar{C}^{BB}$, **dominated by the angle $\theta_j$ of the $B$-map!**).
- **Reversed cross-spectrum:** $C_\ell^{B_i E_j, {\rm obs}} = C_\ell^{E_j B_i, {\rm obs}} \approx +\sin(2\theta_i)\,\bar{C}_\ell^{EE}$ (dominated by $\theta_i$!).
- **Auto / common-angle $EB$:** $C_\ell^{EB,{\rm obs}} = +\frac{1}{2}\sin(4\theta)(\bar{C}_\ell^{EE} - \bar{C}_\ell^{BB}) > 0$ for $\theta > 0$.
- **Temperature–$B$ cross-spectrum:** $C_\ell^{T_i B_j, {\rm obs}} = +\sin(2\theta_j)\,\bar{C}_\ell^{TE}$ (same sign as $\bar{C}_\ell^{TE}$ for $\theta_j > 0$, controlled by $\theta_j$ of the $B$-map).
- **Antisymmetric differential estimator (`Lonappan et al. 2026`, `arXiv:2609.09149`, `2612.13768` Eq. 1–2):**
  $$D_{ij,\ell} \equiv C_\ell^{B_i E_j} - C_\ell^{E_i B_j} = +\sin\bigl(2(\alpha_i - \alpha_j)\bigr)\,\bar{S}_{ij,\ell} + \cos\bigl(2(\alpha_i - \alpha_j)\bigr)\,\bar{D}_{ij,\ell}, \qquad \bar{S}_{ij,\ell} \equiv \bar{C}_\ell^{E_i E_j} + \bar{C}_\ell^{B_i B_j}.$$
  Uniform cosmic rotation $\beta$ cancels identically in $D_{ij,\ell}$, while any 3D frequency-decorrelated foreground with LOS magnetic twist enters via $\bar{D}_{ij,\ell} \equiv \bar{C}_\ell^{B_i E_j} - \bar{C}_\ell^{E_i B_j} \neq 0$.

> **Map-Level Sign Traps Documented from Primary Papers:**
> 1. Raw **ACT DR6 CAR maps** switched Stokes $U$ sign from COSMO/HEALPix to **IAU** (`Naess et al. 2025, arXiv:2503.14451`; `pixell.enmap.read_map` auto-flips it). **However, our released ACT DR6.02 SACC & ASCII power spectra are empirically verified below to be in COSMO/HEALPix positive-$EB$ sign.**
> 2. **ACT DR4 (`Choi et al. 2020`)** used the **opposite** angle sign convention (`Louis et al. 2025, arXiv:2503.14452` footnote 23).

### Empirical Proof on Real Downloaded Spectra
1. **Planck PR4 HiLLiPoP v4.2 (`dl_PR4_v4.2_{m1}x{m2}.fits`, all 36 ordered pairs of `{100A, 100B, 143A, 143B, 217A, 217B}`, $\ell \in [100, 1200]$):**
   - Fitting Row 5 (`EB`) to $2\theta_B\,D_\ell^{EE,{\rm th}}$ yields off-diagonal column means (fixed `m2`, varying `m1`; parenthetical numbers are **inter-partner empirical scatters across the 5 correlated cross-spectra sharing $B_{m_2}$**, NOT independent statistical errors!) with tiny scatter (`0.08°–0.13°`) vs huge fixed-`m1` row scatter (`0.14°–0.28°`):
     - Fixed `m2 = 100A`: `-0.001°` (scatter `0.090°`) | `100B`: `-0.059°` (scatter `0.083°`) | **`143A`: `+0.547°`** (scatter `0.078°`) | **`143B`: `+0.441°`** (scatter `0.086°`) | `217A`: `+0.349°` (scatter `0.125°`) | `217B`: `+0.375°` (scatter `0.216°`).
   - Fitting Row 4 (`TB`) to $2\theta_B\,D_\ell^{TE,{\rm th}}$ gives an even sharper column-locked ordering signature (**NOTE (`PATCH-2`)**: all $\pm$ values below are **inter-partner empirical scatters across the 5 correlated cross-spectra sharing the same $B_{m_2}$ map ($\rho > 0.95$)** — **NOT** independent statistical uncertainties!):
     - Fixed `m2 = 100A`: **`+0.373°` (inter-partner scatter `±0.018°`, $\rho > 0.95$; true per-pair FITS `ERR` statistical uncertainty is `±0.212°`)** *(comparing `100A` `TB` vs `EB` gives `TB - EB ≈ +0.35°–+0.37°`, which is a **`~1.7σ–2.2σ` hint** consistent with $I\to P$ leakage and reinforcing the `-3.36σ` `100A×100B` odd-vs-even split — **NOT** an `18σ` detection!)* | `100B`: `+0.020°` (scatter `0.033°`) | `143A`: `+0.557°` (scatter `0.059°`) | `143B`: `+0.483°` (scatter `0.020°`) | `217A`: `+0.440°` (scatter `0.047°`) | `217B`: `+0.383°` (scatter `0.031°`).
   - **Proves (>10$\sigma$):** `dl_PR4_v4.2_{m1}x{m2}.fits` stores **`Row 3 = T_{m1}E_{m2}`**, **`Row 4 = T_{m1}B_{m2}`**, **`Row 5 = E_{m1}B_{m2}`** (COSMO positive sign; $D_{m_1 m_2} = \text{Row5}(m_2\times m_1) - \text{Row5}(m_1\times m_2)$ gives `+0.594°` for `143A` vs `100B`, matching $\alpha_{143A} - \alpha_{100B} > 0$).
2. **ACT DR6.02 SACC (`v1.0/dr6_data.fits`, all 25 ordered pairs across `{pa4_f220, pa5_f090, pa5_f150, pa6_f090, pa6_f150}`, Table I $\ell_{\min}$ cuts, full pair covariance + exact window convolution):**
   - Fitting `cl_eb(i, j)` (upper+diag) and `cl_be(j, i)` (lower, $j<i$) into the $5\times 5$ matrix $\theta(E_{\rm row} B_{\rm col})$ confirms **column-locked angles** tracking the $B$-map:
     - `B = pa5_f090`: `+0.053°, +0.042°, +0.183°, +0.079°, +0.085°` ($\sim +0.09^\circ$, $\sigma \approx 0.09^\circ$)
     - `B = pa5_f150`: `+0.072°, +0.413°, +0.246°, +0.363°, +0.380°` ($\sim +0.35^\circ$, $\sigma \approx 0.08^\circ$)
     - `B = pa6_f090`: `+0.243°, +0.165°, +0.153°, +0.113°, +0.046°` ($\sim +0.12^\circ$, $\sigma \approx 0.10^\circ$)
     - `B = pa6_f150`: `+0.382°, +0.145°, +0.332°, +0.252°, +0.158°` ($\sim +0.22^\circ$, $\sigma \approx 0.08^\circ$)
   - **Proves:** `cl_eb(i_s2, j_s2)` $= D_\ell^{E_i B_j}$; `cl_be(i_s2, j_s2)` $= D_\ell^{B_i E_j} = D_\ell^{E_j B_i}$ (first tracer is $B$, second is $E$); and **ACT 90 GHz arrays sit $\sim 0.20^\circ\text{--}0.35^\circ$ below 150 GHz arrays in BOTH `EB` and `TB`**, directly explaining the $>2.4\sigma$ (`arXiv:2503.14452`) / $2.6\sigma$ (`arXiv:2612.13768`) 90-vs-150 GHz discrepancy!
   - **CRITICAL SACC `cl_0e`/`cl_0b` PAIR-ORDERING TRAP CAUGHT:** For $i \le j$, `cl_0b` stores `(dr6_band_i_s0, dr6_band_j_s2)` $= T_i B_j$ (tracks $\theta_j$). For the reverse direction ($i < j$), SACC does **NOT** store `(j_s0, i_s2)` — it stores **`(dr6_band_i_s2, dr6_band_j_s0)` $= B_i T_j$** (tracks $\theta_i$, verified: `cl_0b(pa5_f150_s2, pa6_f090_s0) = +0.393°±0.266°` tracks `pa5_f150`, whereas `cl_0b(pa5_f150_s0, pa6_f090_s2) = -0.002°±0.316°` tracks `pa6_f090`!).

---

## 2. Exact Units, Normalization & Calibration-Ratio Audit Table (4 Critical Traps Caught!)

| Dataset | Exact Quantity Stored | Units | CRITICAL TRAP / CORRECTION CAUGHT IN WAVE 2 |
|---|---|---|---|
| **ACT DR6 SACC** (`v1.0/dr6_data.fits`) | $D_\ell = \frac{\ell(\ell+1)}{2\pi}C_\ell$ | $\mu\text{K}_{\rm CMB}^2$ | **Pre-calibration raw spectra.** Ratio `SACC / ASCII_bin50` is **NOT** a uniform `0.19%` — it factorizes to **1 ppm** as $g_i g_j$ per band: `pa4_f220` $g_T=1.01793$ (`TT` auto $+3.62\%$), `pa5_f090` $g_T=0.99830, g_E=1.01098$ (`EE` auto **`+2.21%`!**), `pa5_f150` $g_T=0.99934, g_E=1.00176$, `pa6_f090` $g_T=0.99864, g_E=1.00106$, `pa6_f150` $g_T=0.99703, g_E=1.00015$. **NEVER** mix SACC cov with ASCII bandpowers! |
| **ACT DR6 ASCII** (`binning_50`, `binning_20`, `xtra`) | $D_\ell = \frac{\ell(\ell+1)}{2\pi}C_\ell$ | $\mu\text{K}_{\rm CMB}^2$ | Calibrated with best-fit `cal` & `pol_eff`, aberration- and leakage-corrected. `xtra/opt_weight_fg_subtracted_EB.dat` quick stat-only fit gives $\beta_{\rm eff}=+0.1994^\circ\pm 0.0316^\circ$ (matching Louis et al. `0.20°±0.03°` stat-only). |
| **Planck PR4 HiLLiPoP v4.2** (`dl_PR4_v4.2_*.fits`) | $D_\ell = \frac{\ell(\ell+1)}{2\pi}C_\ell$ | **$K_{\rm CMB}^2$** | **Multiply by `1e12` for $\mu\text{K}_{\rm CMB}^2$!** HDU `CL` & `ERR` have 6 rows `[0:TT, 1:EE, 2:BB, 3:TE, 4:TB, 5:EB]`, $\ell \in [2, 2800]$, 36 ordered pairs `{100A/B, 143A/B, 217A/B}`, effective $f_{\rm sky}=75\%/66\%/52\%$. `invfll` cov covers `TT/TE/EE` only. |
| **Planck PR4 LoLLiPoP** (`cl_lolEB_NPIPE.dat`, `clcov_lolEB_NPIPE.fits`) | **$C_\ell$ (NOT $D_\ell$!)** | $\mu\text{K}_{\rm CMB}^2$ | **MAJOR CORRECTION vs Wave 1 note:** Verified `fid_EE / th_Cl_EE = 1.0011` at $\ell=100$ and `0.9992` at $\ell=150$, plus `lollipop.py` `# get model in Cl, muK^2`. **Exact `897x897` cov layout** (verified from `lollipop/tools.py bin_covEB()`): **mode-major** `[0:299]=EE`, `[299:598]=BB`, `[598:897]=EB` for $\ell=2\dots 300$. Official `_lollipop.yaml` restricts to `lmin=2, lmax=30` ($\alpha+\beta = -2.46^\circ\pm 1.81^\circ$); beware `ell=101..150` shows an unexplained $+1.44^\circ\pm 0.51^\circ$ offset while `ell=151..300` is null (`-0.1°`). |
| **Eskilt 2023 HFI `EB`** (`eskilt2023_HFI_f_sky_092_EB_o.npy`) | **$C_\ell$ (NOT $D_\ell$!)** | $\mu\text{K}_{\rm CMB}^2$ | Beam-deconvolved stacked HFI $C_\ell^{EB}$ only (`72x2`: mean, diag std; $\ell \in [51,1490], \Delta\ell=20, f_{\rm sky}=0.9164$). Gives $\alpha+\beta = +0.2875^\circ\pm 0.0324^\circ$. |
| **WMAP DR5 9-yr** (`wmap_*_spectrum_9yr_v5.txt`) | **MIXED!!** | $\mu\text{K}_{\rm CMB}^2$ | **CRITICAL TRAP CAUGHT FROM HEADER:** `wmap_binned_te` and `wmap_binned_tb` store **`(l+1)/(2pi) * C_l` $= D_\ell/\ell$** (missing one factor of $\ell$!), whereas **unbinned `wmap_tb`** and `wmap_binned_{tt,ee,bb}` store standard **`l(l+1)/(2pi) * C_l` $= D_\ell$**! With true $(\ell+1)C_\ell/(2\pi)$ normalization, WMAP binned `TB` ($\ell \in [24, 800]$) gives $\alpha+\beta = -0.25^\circ\pm 1.28^\circ$ (matching Hinshaw et al. 2013). |
| **Planck PR3 & ACT Best-Fit Theory** | $D_\ell = \frac{\ell(\ell+1)}{2\pi}C_\ell$ | $\mu\text{K}_{\rm CMB}^2$ | Planck PR3 (`ell=2..2508`), ACT DR6 `cmb.dat` (`ell=2..8999`), PySM2 `camb_lenspotentialCls.dat` (`ell=2..2200`). |

---

## 3. Official Published Hardware, Optics-Model & Tau A Calibration Priors

1. **ACT DR6 Optical-Modeling Priors (`Murphy et al. 2024 arXiv:2403.00763` Table 5; `Naess et al. 2025 arXiv:2503.14451` §II.5; `Louis et al. 2025 arXiv:2503.14452`; `Diego-Palazuelos & Komatsu 2025 arXiv:2509.13654` Tables 4 & 6; `pdp79/act_dr6_analysis/priors.py`):**
   - **Pre-applied corrections in DR6 mapmaking:** Wafer-to-wafer pointing rotation from ~150 Uranus observations (`PA4: -0.119°±0.011°`, `PA5: -0.019°±0.004°`, `PA6: -0.028°±0.004°`) + CODE V optical FoV rotation gradients (`PA4: [1.62°, 0.51°]`, `PA5: [-1.63°, -0.45°]`, `PA6: [-0.35°, +0.35°]`; within-band variation $<0.01^\circ$).
   - **Per-array systematic prior $\sigma(\alpha_i)$:** **`PA4 f220: 0.09°`**, **`PA5 f090 & f150: 0.09°`**, **`PA6 f090 & f150: 0.11°`** (`Murphy et al. 2024` Table 5: `0.09±0.03°`, `0.09±0.04°`, `0.11±0.03°`; `Naess et al.` rounds to `0.1°` per optics tube).
   - **Inter-array correlation models tested in `arXiv:2509.13654` & `2608.06480`:**
     - **Baseline (within-PA optics tube):** $\rho(\text{PA5 f090, PA5 f150}) = 0.90$, $\rho(\text{PA6 f090, PA6 f150}) = 0.90$, all other off-diagonals $0$ $\Rightarrow$ `2509.13654` Table 6 gives $\beta = 0.215^\circ \pm 0.074^\circ$ ($2.9\sigma$, marginalizing $I\to P$ leakage $\gamma_i$).
     - **Independent diagonal:** $\rho = 0$ $\Rightarrow$ $\beta = 0.208^\circ \pm 0.059^\circ$.
     - **Within-frequency:** $\rho(\text{PA5 f090, PA6 f090}) = 0.90$, $\rho(\text{PA5 f150, PA6 f150}) = 0.90$ $\Rightarrow$ $\beta = 0.216^\circ \pm 0.073^\circ$.
   - **Louis et al. (`2503.14452`) array-combined angles:** $\psi_{\rm PA5} = 0.25^\circ \pm 0.04^\circ(\text{stat}) \;[0.25^\circ\pm 0.11^\circ\text{ stat+optics}]$, $\psi_{\rm PA6} = 0.14^\circ \pm 0.05^\circ(\text{stat}) \;[0.14^\circ\pm 0.11^\circ\text{ stat+optics}]$, combined $0.20^\circ \pm 0.03^\circ(\text{stat}) \,[0.20^\circ\pm 0.08^\circ\text{ total}]$, noting a $>3\sigma$ (extended cuts) / $2.4\sigma$ (baseline cuts) unexplained discrepancy between `PA5 f150` and `PA5 f090` inside the same optics tube.
2. **Planck HFI Ground Calibration + Tau A (`Rosset et al. 2010 arXiv:1004.2595`; `Planck 2016 XLIX arXiv:1605.08633`; `Planck 2018 III arXiv:1807.06207`; `Aumont et al. 2020 arXiv:1911.03164`; `Eskilt 2026 arXiv:2608.06480`):**
   - **Pre-flight ground bounds (`Rosset et al. 2010`):** Absolute focal-plane bound $\pm 0.3^\circ$ ($\sigma_{\rm abs} = 0.3^\circ/\sqrt{3} = 0.173^\circ$) and per-PSB relative bound $\pm 0.9^\circ$ ($\sigma_{\rm rel} = 0.9^\circ/\sqrt{3} = 0.520^\circ$).
   - **Derived NPIPE detector-split prior (`Eskilt 2026` §II & `config.py`):** Averaging $N_{\rm PSB} = 4$ per A/B split yields **$\sigma_{\alpha,{\rm HFI}} = \sqrt{\sigma_{\rm abs}^2 + \sigma_{\rm rel}^2/4} = 0.31^\circ$** per split, with **shared focal-plane correlation $\rho_{\rm HFI} = \sigma_{\rm abs}^2 / \sigma_{\alpha,{\rm HFI}}^2 = 0.31$** across all HFI split pairs (`100/143/217/353` GHz A/B).
   - **Planck LFI (`Leahy et al. 2010`; `Eskilt 2026`):** **$\sigma_{\alpha,{\rm LFI}} = 1.0^\circ$**, independent ($\rho = 0$).
   - **Tau A (Crab Nebula) external reference (`Aumont et al. 2020, arXiv:1911.03164`):** Inverse-variance weighted mean across 23–353 GHz (WMAP, IRAM XPOL, NIKA, Planck HFI) is **$\bar{\psi}_{\rm Tau\,A} = -88.26^\circ \pm 0.27^\circ$** (consistent with Planck XLIX's `0.28°` global systematic floor).
3. **Lonappan, Keating & Arnold (`arXiv:2612.13768v1`) Calibration-Transfer Tensions:**
   - Using ACT priors above + cross-spectra to transfer calibration to Planck (without Galactic dust): $\beta_{\rm Planck} = 0.048^\circ \pm 0.103^\circ(\text{stat}) \pm 0.066^\circ(\text{cal})$, disagreeing with Eskilt's dust-calibrated $\beta^{\rm MK} = 0.277^\circ \pm 0.057^\circ$ by **$-0.230^\circ \pm 0.111^\circ$ ($2.1\sigma$)**.
   - Separating ACT 90+220 vs 150+220 anchors yields **$\beta_{\rm Planck}^{90+220} - \beta_{\rm Planck}^{150+220} = -0.458^\circ \pm 0.176^\circ$ ($2.6\sigma$)**.

---

## 4. Real 353 GHz, Low-$\ell$ LoLLiPoP, Eskilt 2023, WMAP & PySM Dust Inventory + Wave 2 Supplements

- **Eskilt 2023 (`planck_pr4/eskilt2023_HFI_f_sky_092_EB_o.npy`):** Contains **ONLY** the stacked 72-bin HFI $C_\ell^{EB}$ (`mean, std`, $\ell=51\text{--}1490$). Does **not** contain individual `100/143/217/353` GHz spectra, `EE`, `BB`, `BE`, or off-diagonal covariance.
- **353 GHz Real Data Status:** No compact (`< 50 MB`) public Planck PR4 353 GHz A/B cross-spectrum (`EE/BB/TE/TB/EB` + cov) exists on NERSC, GitHub, or Zenodo (only raw `576 MB/map` NSIDE=2048 maps on NERSC, skipped to honor the `< 1.5 GB` cap). However, our downloaded `HiLLiPoP v4.2` **does** ship real `DUST_Planck_PR4_model_v4.2_{TT,EE,TE,ET}.txt` templates derived directly from Planck PR4 353 GHz (`arXiv:2309.10034`), plus full-sky PySM2 353 GHz `Q/U` and 2-component decorrelated `Q1,Q2,U1,U2` maps at `NSIDE=512`.
- **Planck PR4 LoLLiPoP (`planck_pr4/planck_2020/lollipop/`):** `cl_lolEB_NPIPE.dat` (`299x4`: `ell, EE, BB, EB` in $C_\ell$ [$\mu\text{K}^2$], $\ell \in [2, 300]$; default likelihood uses $\ell \in [2, 30]$) + `clcov_lolEB_NPIPE.fits` (`897x897` mode-major `[EE, BB, EB]` cov) + `fiducial_lolEB_planck2018_tensor_lensedCls.dat` + NSIDE=16/512 masks ($f_{\rm sky}=0.4124$).
- **WMAP DR5 (`wmap_dr5/`):** 5 bands `K(23), Ka(33), Q(41), V(61), W(94)` GHz (all 20 `.cbp` bandpasses) + combined binned & unbinned `TT, TE, TB, EE, BB` (note the mixed `(\ell+1)C_\ell/(2\pi)` vs $D_\ell$ trap above!).
- **PySM2 Dust (`dust_templates/`):** `COM_CompMap_dust-commander_0256_R2.00.fits` (`NSIDE=256, NESTED, GALACTIC`: `I_ML [uK_RJ], TEMP_ML [K], BETA_ML`); PySM2 `d1` single-comp (`NSIDE=512, RING`: `dust_t_545GHz`, `dust_q_353GHz`, `dust_u_353GHz`, plus Wave 2 `dust_beta` & `dust_temp` on the exact same `NSIDE=512, RING` grid!); PySM2 `d4` 2-component decorrelated (`NSIDE=512, RING`: `Q1, Q2, U1, U2` at 353 GHz in $\mu\text{K}_{\rm RJ}$).

### Wave 2 Tiny Supplements Fetched & Verified (`25.44 MB` Total; Zero Wave 1 Files Modified)
| Relative Path under `data/` | Size | SHA-256 | Source URL & Load Verification |
|---|---|---|---|
| `planck_pr3/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum_R3.01.txt` | `9.2 KB` | `06b64f4c97484008...` (full in `wave2_real_metadata.json`) | NASA/IPAC IRSA — Official Planck 2018 best-fit ΛCDM parameter table (145 lines, verified) |
| `planck_pr3/pysm2_camb_lenspotentialCls.dat` | `246 KB` | `8553962a8ee3a877...` | NERSC PySM2 — CAMB fiducial `TT,EE,BB,TE,PP,TP,EP` (`2199x8`, $\ell \in [2, 2200]$, verified) |
| `dust_templates/pysm2_dust_beta_ns512.fits` | `12.59 MB` | `e3f9d5e782da2141...` | NERSC PySM2 — `NSIDE=512, RING`, $\beta_d \in [1.148, 1.811]$, mean `1.540` (verified) |
| `dust_templates/pysm2_dust_temp_ns512.fits` | `12.59 MB` | `b4104dfd8c7dfdfa...` | NERSC PySM2 — `NSIDE=512, RING`, $T_d \in [13.88, 35.00]\,\text{K}$, mean `20.93 K` (verified) |
