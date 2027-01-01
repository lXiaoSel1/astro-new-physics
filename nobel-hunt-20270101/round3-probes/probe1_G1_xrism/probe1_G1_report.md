# Round-3 Live Feasibility Probe #1 (`G1`): XRISM Resolve `H1821+643` Photon–ALP Real-Data Kill-Gate

> **VERDICT: `KILLED_BY_GATEVALVE_AUMEDGE`**
> **Impact Tier Outcome:** Collapses from candidate `T2` (*PRL / Nature Astronomy* world-record ALP bound) to **`T3`** (*PRD / ApJ* independent-instrument verification). Cleanly **KILL `G1`** as a `T2` flagship track.
> **Execution Timestamp (UTC):** `2027-01-01` | **Mode:** CPU-only, single-threaded (`OMP/MKL/OPENBLAS/NUMEXPR=1`) | **Total Real HEASARC Download:** `24.900 MB` (`<= 35 MB` budget, `9/9` HTTP `200`)
> **Machine-Readable Receipt:** `d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe1_G1_xrism\probe1_G1_receipt.json`

---

## 1. Executive Summary & Three-Fold Empirical Kill Proof

Red Team (`R2_REDTEAM_SLAUGHTER_20270101.md`) gated `G1` on one decisive real-data question: *Do XRISM Resolve's closed Be gate valve and `2.2–3.5 keV` Au M-edge calibration systematics destroy photon–ALP oscillation sensitivity below Chandra HETG/LETG (`g_{a\gamma} < 6.3 \times 10^{-13}\,\mathrm{GeV}^{-1}` at `99.7%` CL; Sisk-Reynés et al. 2022, `arXiv:2109.03261`), or does `H1821+643` (`ObsID 201030010`) + `Perseus` genuinely crush Chandra?*

Using **actual NASA HEASARC XRISM Resolve flight photons** (`H1821+643` `ObsID 201030010`, `283.716 ks` science exposure; `Perseus` `ObsIDs 000155000 & 000156000`), official NASA 2025 Gate-Valve-Closed point-source ARF (`rsl_pntsrc_GVC_2025.arf`), official CALDB gate-valve transmission (`xa_rsl_gatevalv_20190101v002.fits`, HDU 2 `SURFACETRANSMISSION`), and an exact 3×3 density/transfer-matrix cluster ALP propagation simulator (`N_real = 150` magnetic-field realizations, calibrated directly against *Chandra* LETG/HETG on the identical `CL1821+643` `r = 10–1500 kpc` $\beta=100$ magnetic-field profile), we prove **three independent empirical failures** that kill `G1` as a `T2` paper:

1. **Closed Be Gate-Valve Parity Ceiling (Even at `0.00%` Systematics):** Below `1.8 keV` Resolve is effectively blind (`T = 0.00449`, `A_eff = 1.31 cm²` at `1.8 keV`; `T = 0.04587`, `A_eff = 14.08 cm²` at `2.2 keV`). Because plasma-mass detuning scales as $\Delta_{\rm pl} \propto E^{-1}$, eliminating `0.8–2.0 keV` sacrifices the highest-leverage oscillation cycles. Even assuming **zero** instrumental systematics across `2.0–10.0 keV`, `283.7 ks` of real `H1821+643` photons (`68,429` `Hp+Mp` counts) **only ties *Chandra*** on an apples-to-apples B-field basis (`99.7%` CL: `0.792` vs Chandra `0.768` under literal Eq. 4 `4π/100`; `0.545` vs Chandra `0.536` under standard `8π/100`, in units of `10^{-12} GeV^{-1}`).
2. **Genuine Instrumental `3.26%–4.11%` Au M-Edge Residual Floor (`2.2–3.5 keV`):** After modeling `H1821+643`'s real host-cluster `z = 0.299` Fe XXV triplet (`5.118/5.162 keV`), Fe XXVI (`5.366 keV`), Fe K$\alpha$ (`4.927 keV`), and instrumental NXB `Au Lα` (`9.713 keV`) / `Mn Kα` (`5.899 keV`), the clean `3.5–10.0 keV` band in `Core4` pixels (`35,505` photons, suppressing outer-pixel NXB/vignetting) is **textbook Poisson** (`chi2/bin = 0.989`, `sys_MLE = 0.000%`), whereas the **`2.2–3.5 keV` Au M-edge complex exhibits an irreducible `3.26%` (`Full35`) to `4.11%` (`Core4`) fractional residual floor** (`chi2/bin = 2.175` / `1.958`), with the **exact same 5 outlier bins and identical signs** (`3.35 keV` at `-8.24%/-8.95%`, `2.45 keV` at `+7.40%/+14.83%`, `2.65 keV` at `-6.14%/-7.84%`, `3.05 keV` at `-5.45%/-6.34%`, `2.95 keV` at `+4.76%/+6.45%`) in both `Full35` and `Core4`. Including this measured systematic floor pushes `H1821+643` **`17%` worse than *Chandra***; masking `2.2–3.5 keV` (`3.5–10.0 keV` only) pushes sensitivity **`36%–38%` worse than *Chandra*** (`25%–26%` worse even with a `NuSTAR` continuum-slope anchor).
3. **Fatal Resolve `1.3'` PSF Thermal-ICM Dilution in `Perseus` (`f_AGN = 15.2%–16.2%`), Exposing `arXiv:2507.22006v2`:** Comparing Zhou et al. (`arXiv:2507.22006v2`, updated 29 Oct 2026) pure-AGN NGC 1275 flux (`101,934` counts in `300 ks`, `108,729` in `320 ks`) directly against NASA's real `Perseus_CAL2` (`ObsID 000155000`) Resolve count rate (`2.2352 cts/s` -> `670,555` total counts in `300 ks`) proves that **NGC 1275 accounts for only `f_AGN(2–10 keV) = 15.20%` (`84.8%` thermal ICM dilution!)** inside Resolve's `1.3'` PSF (independently confirmed by Perseus Fe XXV `EW = 382.8–400.4 eV`, vs `24.4 eV` in `H1821+643`). Zhou et al.'s `fakeit` forecast simulated `0` ICM thermal emission and `0` Au M-edge systematics. Under real ICM dilution, `300 ks` of Perseus alone reaches only `g_95 = 1.79e-12` (`99.7% = 2.60e-12`) for `B0 = 10 μG` (`0.93e-12 / 1.35e-12` even for extreme `B0 = 25 μG` Model A), so adding `Perseus + Hydra A + M87` improves `H1821+643` by **`< 5%`**, still trailing *Chandra* by **`11%–25%`** across every realistic configuration.

**Direct Real-Data `H1821+643` Exclusion (Apples-to-Apples vs *Chandra* & CAST):**
- `H1821+643` real flight data (`2–10 keV`, measured sys, `m_a = 10^{-13} eV`): **`g_{a\gamma} < 0.804 (95%) / 1.038 (99.7%) × 10^{-12} GeV^{-1}`** (`4π/100` Eq. 4) or **`0.571 (95%) / 0.732 (99.7%) × 10^{-12} GeV^{-1}`** (`8π/100` standard $\beta=100$).
- **vs CAST:** Beats CAST (`6.6 × 10^{-11} GeV^{-1}` 2017 / `5.8 × 10^{-11} GeV^{-1}` 2024 at `95%` CL) by **`72×–116×`**.
- **vs *Chandra* HETG/LETG (`6.3 × 10^{-13} GeV^{-1}` at `99.7%` CL):** Trails *Chandra* by **`+35%` to `+37%`** in direct real data (and `+17%` to `+38%` in projected Asimov sensitivity) on identical B-field and CL definitions.

---

## 2. Live NASA HEASARC Download & Provenance Receipts (`24.900 MB` Total)

All 9 public files were downloaded directly from NASA GSFC HEASARC on `2027-01-01T23:27Z` (`24,899,519 bytes = 24.8995 MB <= 35 MB`, `9/9` HTTP `200`, zero proprietary embargoes).

| # | Tag | Filename | Exact Public HEASARC URL | HTTP | Server `Last-Modified` (GMT) | Size (MB) | SHA-256 |
|---|---|---|---|---:|---|---:|---|
| 1 | `h1821_px1000_evt` | `xa201030010rsl_p0px1000_cl.evt.gz` | `https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/2/201030010/resolve/event_cl/xa201030010rsl_p0px1000_cl.evt.gz` | 200 | `Tue, 23 Sep 2025 16:27:06 GMT` | 6.9540 | `b86ce261da2d6964ae5267cdf9038875df920f30c0bbf3242d060f2cb4ac5ed3` |
| 2 | `h1821_px5000_evt` | `xa201030010rsl_p0px5000_cl.evt.gz` | `https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/2/201030010/resolve/event_cl/xa201030010rsl_p0px5000_cl.evt.gz` | 200 | `Tue, 23 Sep 2025 16:27:09 GMT` | 13.0852 | `5d0155d0b7a0a50422d8d3d509d2094196330d5749b8cdb85e06a754d207e95d` |
| 3 | `h1821_px1000_pi` | `xa201030010rsl_p0px1000_src.pi.gz` | `https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/2/201030010/resolve/products/xa201030010rsl_p0px1000_src.pi.gz` | 200 | `Tue, 23 Sep 2025 16:27:11 GMT` | 0.1662 | `5d8d6f0537ff1aa3879aa28a81f3a3eeb79c24e6388d19efccb4a5a70565328a` |
| 4 | `h1821_px5000_pi` | `xa201030010rsl_p0px5000_src.pi.gz` | `https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/2/201030010/resolve/products/xa201030010rsl_p0px5000_src.pi.gz` | 200 | `Tue, 23 Sep 2025 16:27:12 GMT` | 0.1569 | `9f6dece222a67b64af8d9b6ce3537acd744c61a09e24546259f9be7851cf1e72` |
| 5 | `perseus_c1_px1000_pi` | `xa000156000rsl_p0px1000_src.pi.gz` | `https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/0/000156000/resolve/products/xa000156000rsl_p0px1000_src.pi.gz` | 200 | `Sun, 31 Aug 2025 18:17:26 GMT` | 0.1535 | `8502c0c4805c619bafb6f4e0d6b8524c0730f9343b8d9a219bc23ab69794a1c0` |
| 6 | `perseus_c0_px1000_pi` | `xa000155000rsl_p0px1000_src.pi.gz` | `https://heasarc.gsfc.nasa.gov/FTP/xrism/data/obs/0/000155000/resolve/products/xa000155000rsl_p0px1000_src.pi.gz` | 200 | `Sun, 31 Aug 2025 18:11:03 GMT` | 0.1558 | `a34c2c500ded7568116ccf56dcedb9d2bb05c821e2385bc3a826edb5511e4d00` |
| 7 | `rsl_pntsrc_GVC_2025_arf` | `rsl_pntsrc_GVC_2025.arf` | `https://heasarc.gsfc.nasa.gov/docs/xrism/proposals/responses/rsl_pntsrc_GVC_2025.arf` | 200 | `Tue, 08 Apr 2025 19:13:29 GMT` | 0.7315 | `5c4afbe64d633d2ee6ca784632397ca11d2071fc797aef74e843c5bf9fb81e31` |
| 8 | `rsl_extbeta_GVC_arf` | `rsl_extbeta_GVclosed.arf` | `https://heasarc.gsfc.nasa.gov/docs/xrism/proposals/responses/rsl_extbeta_GVclosed.arf` | 200 | `Thu, 08 Feb 2024 21:23:42 GMT` | 0.7315 | `2bd1066d07603282d8ca988ce76431e07efe93af58c1cff4c934ec74d433a921` |
| 9 | `caldb_gatevalv_v002` | `xa_rsl_gatevalv_20190101v002.fits` | `https://heasarc.gsfc.nasa.gov/FTP/caldb/data/xrism/resolve/bcf/quanteff/xa_rsl_gatevalv_20190101v002.fits` | 200 | `Mon, 13 Sep 2021 19:52:28 GMT` | 2.7648 | `034e80eed1e90d83541ed537222acb066dbe17a41c3f2f63f2905b84842a1e65` |

> **Data-Hygiene Note (Critical Trap Caught):** `px5000` (`13.085 MB`, `19.094 ks`, `196,832` `Hp` counts uniformly illuminating all 35 array pixels at `5–10 keV` with rate `11.0559 cts/s`) is the on-board **MXS calibration LED** interval, NOT extra science exposure. All science fits strictly use `px1000` (`283.716 ks`, `2024-09-04T03:19:14` to `2024-09-10T01:02:28`, `0` events on calibration pixel 12).

---

## 3. Real `H1821+643` Photon Census, Spatial Purity & Closed Be Gate-Valve Curve

### 3.1 Exact Flight Photon Counts (`ObsID 201030010`, `px1000`, `283.716 ks`, `pix != 12`)

Grade breakdown across all energies (`93,579` total rows): `Hp (ITYPE=0) = 81,271`, `Mp (1) = 170`, `Ms (2) = 168`, `Lp (3) = 2,027`, `Ls (4) = 9,943`. Thus `Hp+Mp` is **`99.78%` pure `Hp`** high-resolution primaries (`~4.5 eV` FWHM).

| Energy Band (keV) | `Hp` Only | `Hp + Mp` (Primary) | `Hp + Mp + Ms` | All Grades (`src.pi`) | Share of `2–10 keV` (`Hp+Mp`) |
|---|---:|---:|---:|---:|---:|
| `1.5–1.8` (dead below GV cutoff) | 246 | 246 | 246 | 403 | — |
| **`1.8–2.2` (GV turn-on edge)** | **1,335** | **1,338** | 1,344 | 1,574 | — |
| **`2.2–3.5` (Au M-edge complex)** | **14,250** | **14,286** | 14,315 | 15,521 | `20.88%` |
| **`3.5–5.0` (clean mid-band)** | **21,356** | **21,403** | 21,448 | 22,103 | `31.28%` |
| **`5.0–10.0` (hard band + Fe K)** | **31,726** | **31,792** | 31,855 | 32,091 | `46.46%` |
| **`2.0–10.0` (full science band)** | **68,277** | **68,429** | 68,571 | 70,801 | `100.00%` |
| **`3.5–10.0` (Au-M-masked clean)** | **53,082** | **53,195** | 53,303 | 54,194 | `77.74%` |
| `10.0–12.0` | 2,256 | 2,264 | 2,269 | 2,274 | — |

- **Spatial Concentration & Quasar Purity:** Core-4 pixels `(35, 18, 0, 17)` hold **`35,505` photons (`51.89%`)**, Core-12 hold **`50,601` (`73.95%`)**, and the lowest 12 outer pixels hold `5,628` (`Core4 / Outer12 = 18.93×` per pixel). Host-cluster `z = 0.299` Fe XXV (`5.16 keV`) equivalent width is only **`24.4 eV`** (`Fe Kα EW = 11.9 eV`), confirming `H1821+643` is genuinely quasar-continuum dominated (`~97%` AGN, unlike `Perseus`).

### 3.2 Official Closed Be Gate-Valve Transmission & Point-Source Effective Area

*(CALDB `xa_rsl_gatevalv_20190101v002.fits` HDU 2 `SURFACETRANSMISSION` — note HDU 1 `TRANSMISSION` is a unity placeholder — and `rsl_pntsrc_GVC_2025.arf`, peak **`175.61 cm²` at `6.300 keV`**.)*

| Energy (keV) | `1.5` | `1.8` | `2.0` | `2.2` | `2.5` | `3.0` | `3.5` | `4.0` | `5.0` | `6.0` | `6.3` (peak) | `7.0` | `8.0` | `10.0` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Be GV Transmission (`HDU 2`) | `0.00011` | `0.00449` | `0.01797` | `0.04587` | `0.11223` | `0.24821` | `0.37120` | — | `0.57352` | — | — | `0.65486` | — | `0.68515` |
| `rsl_pntsrc_GVC_2025.arf` (`cm²`) | `0.04` | `1.31` | `5.53` | `14.08` | `24.98` | `59.03` | `93.31` | `122.76` | `160.18` | `174.75` | `175.61` | `169.99` | `143.21` | `83.42` |

In addition to cutting off `E < 2.0 keV`, the mirror Au M-edges produce sharp steps inside `rsl_pntsrc_GVC_2025.arf` across `2.2–3.5 keV`: `Au M5 (2.206 keV): +1.45%`, **`Au M4 (2.291 keV): +9.24%`**, `Au M3 (2.743 keV): +4.98%`, `Au M2 (3.148 keV): +3.81%`, `Au M1 (3.425 keV): +3.27%`.

---

## 4. Real-Data Spectral Fit & Measured Au M-Edge Residual Floor

We fit `H1821+643` (`2.0–10.0 keV`, `Hp+Mp`) via Cash C-statistic using Galactic absorption (`N_H = 3.8 \times 10^{20}\,\mathrm{cm}^{-2}`), a smooth log-parabola continuum, astrophysical `z = 0.299` `Fe Kα (4.927 keV)`, `Fe XXV` triplet (`5.118, 5.162 keV`), and `Fe XXVI (5.366 keV)` folded through `rsl_pntsrc_GVC_2025.arf`, plus flat NXB and un-folded instrumental `Au Lα (9.713 keV)` and `Mn Kα (5.899 keV)`. For each energy band we compute the maximum-likelihood fractional systematic variance $\sigma_{\rm sys}$ satisfying $\mathrm{Var}_i = \mu_i + (\sigma_{\rm sys}\,\mu_i)^2$.

| Extraction & Binning | Best-Fit `Gamma`, `curv` | `C-stat/dof` (`red`) | `2.2–3.5 keV` (Au M-edge): `chi2/n` \| `RMS` vs `Pois` \| **`sys_MLE`** | `3.5–5.0 keV`: `chi2/n` \| **`sys_MLE`** | `3.5–10.0 keV` (clean): `chi2/n` \| `RMS` vs `Pois` \| **`sys_MLE`** |
|---|---|---:|---|---|---|
| `Full35`, `50 eV` (160 bins) | `1.977, -0.171` | `223.5/150 (1.490)` | `1.734` \| `5.70%` vs `4.50%` \| **`3.672%`** | `1.487` \| `2.643%` | `1.338` \| `6.97%` vs `6.11%` \| **`2.753%`** |
| **`Full35`, `100 eV` (80 bins)** | **`1.980, -0.164`** | **`122.1/70 (1.744)`** | **`2.175` \| `4.47%` vs `3.18%` \| `3.262%`** | **`1.005` \| `0.000%`** | **`1.427` \| `4.96%` vs `4.32%` \| `2.231%`** |
| `Full35`, `200 eV` (40 bins) | `1.977, -0.162` | `55.0/30 (1.834)` | `1.592` \| `2.77%` vs `2.27%` \| **`1.680%`** | `1.194` \| `0.850%` | `1.349` \| `3.58%` vs `3.04%` \| **`1.277%`** |
| `Core12`, `100 eV` (80 bins) | `1.966, -0.163` | `93.7/70 (1.338)` | `1.749` \| `4.85%` vs `3.71%` \| **`3.028%`** | `0.889` \| `0.000%` | `1.083` \| `5.07%` vs `5.01%` \| **`1.328%`** |
| **`Core4`, `100 eV` (80 bins)** | **`1.941, -0.175`** | **`89.0/70 (1.271)`** | **`1.958` \| `6.25%` vs `4.45%` \| `4.110%`** | **`0.969` \| `0.000%`** | **`0.989` \| `6.40%` vs `5.96%` \| `0.000%`** |

### Smoking-Gun Proof That the `3.26%–4.11%` Residual Is Instrumental (Au M-Edge)
When restricting to the central `Core4` pixels (`35,505` photons, eliminating outer-pixel NXB & off-axis vignetting), the entire **`3.5–10.0 keV` band collapses to pure Poisson noise (`chi2/bin = 0.989`, `sys_MLE = 0.000%`)**, while the **`2.2–3.5 keV` excess persists and sharpens (`sys_MLE = 4.110%`, `chi2/bin = 1.958`)** with the **exact same 5 outlier bins and identical signs** in both `Full35` and `Core4`:

| `E_mid` (keV) | Nearest Au M-Edge | `Full35` Resid (`z`) | `Core4` Resid (`z`) | Physical Diagnosis |
|---:|---|---:|---:|---|
| **`3.35`** | Below Au M1 (`3.425 keV`) | **`-8.24%` (`-3.15σ`)** | **`-8.95%` (`-2.45σ`)** | Coherent deficit in both Full35 & Core4 |
| **`2.45`** | Above Au M4 (`2.291 keV`) | **`+7.40%` (`+2.01σ`)** | **`+14.83%` (`+2.88σ`)** | Coherent excess just above `+9.24%` M4 jump |
| **`3.05`** | Below Au M2 (`3.148 keV`) | **`-5.45%` (`-1.99σ`)** | **`-6.34%` (`-1.66σ`)** | Coherent deficit just below M2 edge |
| **`2.65`** | Below Au M3 (`2.743 keV`) | **`-6.14%` (`-1.95σ`)** | **`-7.84%` (`-1.78σ`)** | Coherent deficit just below M3 edge |
| **`2.95`** | Between Au M3/M2 | **`+4.76%` (`+1.69σ`)** | **`+6.45%` (`+1.64σ`)** | Coherent excess between M3 & M2 |

At $g_{a\gamma} \approx 6 \times 10^{-13}\,\mathrm{GeV}^{-1}$, photon–ALP oscillations induce `~1%–3%` wiggles across `2–5 keV`. An uncalibrated `3.3%–4.1%` systematic structure spanning `2.2–3.5 keV` directly masks those oscillations (or forces masking `2.2–3.5 keV` altogether).

---

## 5. Audit of `Perseus` (`NGC 1275`) Real PSF Dilution & `arXiv:2507.22006v2`

Zhou et al. (`arXiv:2507.22006v2`, updated 29 Oct 2026) forecasted XRISM Resolve ALP bounds on NGC 1275 (`Perseus`) by running XSPEC `fakeit` on an **isolated absorbed power-law** (`F_{2-10} = 3.18 \times 10^{-11}\,\mathrm{erg\,cm^{-2}\,s^{-1}}`, `Gamma = 1.88`, `N_H = 1.32 \times 10^{21}\,\mathrm{cm}^{-2}`, `320 ks`) with **`0` ICM thermal emission** and **`0` Au M-edge systematics**.

Direct comparison against NASA's real public Perseus Resolve spectra reveals a fatal physical omission:
- Real `Perseus_CAL2` (`ObsID 000155000`, `53.279 ks`): `119,088` counts in `2–10 keV` (`2.2352 cts/s`) -> **`670,555` total counts in `300 ks`** (and `Fe XXV EW = 382.8 eV`; `Perseus_C1` `000156000` gives `EW = 400.4 eV`).
- Zhou et al.'s pure NGC 1275 AGN model folded through `rsl_pntsrc_GVC_2025.arf`: **`101,934` counts in `300 ks`** (`108,729` in `320 ks`).
- **True Empirical AGN Continuum Fraction Inside Resolve's `1.3'` PSF:** `f_AGN(2–10 keV) = 101,934 / 670,555 = 15.20%` (`84.80%` thermal ICM dilution!). In the Kill-Gate below we even granted XRISM a `+6.6%` generous `f_AGN = 16.21%` (`320 ks / 300 ks` ratio), which still suppresses ALP oscillation amplitude by `~6.2×` (`\Delta\chi^2 \propto f_{\rm AGN}^2 \approx 1/38`).

---

## 6. Exact 3×3 Transfer-Matrix ALP Kill-Gate Table

We solve the exact 3-state photon–ALP propagation matrix across `N_real = 150` random-domain cluster B-field realizations (`L \sim L^{-1.2}` on `[3.5, 10.0] kpc`) using the exact published `CL1821+643` radial profile (`r = 10–1500 kpc`, `n_e(r) = 2.63 r^{-1.16}\,\mathrm{cm}^{-3}`, `P_{\rm th}(r) = 1.85 \times 10^{-9} r^{-0.47}/[1 + (r/511)^{2.07}]\,\mathrm{erg\,cm^{-3}}`, $\beta = 100$; `arXiv:2109.03261` Eqs. 2 & 4). Because Eq. 4 of `2109.03261` writes `4\pi/\beta` whereas standard magnetic pressure is `P_B = B^2/(8\pi)` (`8\pi/\beta`), we run **BOTH** conventions alongside an exact *Chandra* LETG/HETG benchmark (`0.8–8.5 keV`, `80,000` photons) so every comparison is **100% apples-to-apples** (`B`-field marginalized via log-mean-exp likelihood at `95%` CL [$\Delta\chi^2 = 3.84$] and `99.7%` CL [$\Delta\chi^2 = 9.00$]).

*Units: `g_{a\gamma}` in `10^{-12} GeV^{-1}`. Published benchmarks: **Chandra LETG/HETG (`H1821+643`) = `0.63` (`99.7%` CL)**; **CAST = `66.0` (2017) / `58.0` (2024) (`95%` CL)**.*

| Configuration | `m_a = 1e-13 eV` `95%` | `m_a = 1e-13 eV` `99.7%` | `m_a = 1e-12 eV` `95%` | `m_a = 1e-12 eV` `99.7%` | `m_a = 1e-11 eV` `95% / 99.7%` | Ratio vs Matched *Chandra* (`99.7%`, `1e-13`) |
|---|---:|---:|---:|---:|---:|---:|
| **`0a` Chandra LETG/HETG Benchmark (`4π/100`)** | `0.592` | **`0.768`** | `0.593` | `0.774` | — | **`1.00×` (baseline)** |
| **`0b` Chandra LETG/HETG Benchmark (`8π/100`)** | `0.416` | **`0.536`** | `0.419` | `0.558` | — | **`1.00×` (baseline)** |
| `0c` Zhou+25 Idealized Pure-AGN Perseus (`0%` ICM, `0%` sys, `B=7.5`) | `0.852` | `1.123` | `0.848` | `1.138` | — | Unphysical (`0%` ICM) |
| **`A1` XRISM `H1821` (`4π/100`, `2–10 keV`, `0%` sys)** | `0.588` | `0.792` | `0.623` | `0.859` | `1.414 / 1.921` | `1.03×` (ties even at `0%` sys) |
| **`A2` XRISM `H1821` (`8π/100`, `2–10 keV`, `0%` sys)** | `0.413` | `0.545` | `0.427` | `0.575` | `1.001 / 1.323` | `1.02×` (ties even at `0%` sys) |
| **`B1` XRISM `H1821` (`4π/100`, `2–10`, MeasSys `3.26/2.23%`)** | **`0.667`** | **`0.900`** | `0.701` | `0.975` | `1.521 / 2.073` | **`1.17×` WORSE** |
| **`B2` XRISM `H1821` (`8π/100`, `2–10`, MeasSys `3.26/2.23%`)** | **`0.468`** | **`0.626`** | `0.486` | `0.654` | `1.065 / 1.421` | **`1.17×` WORSE** |
| `B3` XRISM `H1821` (`8π/100`, `2–10`, MeasSys + `NuSTAR` `nPoly=1`) | `0.449` | `0.600` | `0.456` | `0.613` | `1.028 / 1.362` | **`1.12×` WORSE** |
| **`C1` XRISM `H1821` (`4π/100`, Masked `3.5–10`, MeasSys)** | **`0.757`** | **`1.046`** | `0.814` | `1.148` | `1.547 / 2.108` | **`1.36×` WORSE** |
| **`C2` XRISM `H1821` (`8π/100`, Masked `3.5–10`, MeasSys)** | **`0.532`** | **`0.737`** | `0.552` | `0.763` | `1.080 / 1.445` | **`1.38×` WORSE** |
| `C3` XRISM `H1821` (`8π/100`, Masked `3.5–10` + `NuSTAR`) | `0.498` | `0.673` | `0.504` | `0.693` | `1.047 / 1.392` | **`1.26×` WORSE** |
| `D1` Perseus Real Dilution (`300 ks`, `f_AGN=16.2%`, `B=10`, `2–10`) | `1.794` | `2.598` | `1.829` | `2.683` | `>3.00 / >3.00` | `3.4–4.8×` WORSE |
| `D3` Perseus Real Dilution (`300 ks`, `f_AGN=16.2%`, `B=25` Mod A) | `0.934` | `1.351` | `0.948` | `1.401` | — | `1.8–2.5×` WORSE |
| `D4` Perseus Real Dilution (`300 ks`, Masked `3.5–10` + `NuSTAR`) | `1.805` | `2.696` | `1.835` | `2.788` | `>3.00 / >3.00` | `3.5–5.0×` WORSE |
| **`E1` Joint 4-Cluster (`H1821+Perseus+HydraA+M87`, `4π/100`)** | **`0.658`** | **`0.878`** | `0.687` | `0.941` | `1.481 / 2.003` | **`1.14×` WORSE** |
| **`E2` Joint 4-Cluster (`H1821+Perseus+HydraA+M87`, `8π/100`)** | **`0.466`** | **`0.622`** | `0.483` | `0.649` | `1.059 / 1.408` | **`1.16×` WORSE** |
| `E3` Joint 4-Cluster (`8π/100`, MeasSys + `NuSTAR`) | `0.447` | `0.596` | `0.454` | `0.608` | `1.021 / 1.349` | **`1.11×` WORSE** |
| `E4` Joint 4-Cluster (`8π/100`, Masked `3.5–10` + `NuSTAR`) | `0.496` | `0.669` | `0.503` | `0.687` | `1.042 / 1.381` | **`1.25×` WORSE** |
| `E5` Joint `H1821 (8π)` + `Perseus Model A (B=25 μG)` | `0.452` | `0.597` | `0.466` | `0.622` | — | **`1.11×` WORSE** |

*(Note: Geometric mean of Chandra `0a = 0.768` and `0b = 0.536` is `0.642`, matching Sisk-Reynés et al.'s published `0.63` to `1.9%`. Beware the confidence-level & convention bait-and-switch: quoting `B2 = 0.626` against published `0.63` would be dishonest because `0b` on the exact same `8π/100` B-field gives `0.536`!)*

### Direct Actual Real-Data `H1821+643` Exclusion (`283.7 ks` Flight Photons)

| Real-Data Test (`H1821+643` `px1000` `100 eV` bins) | `chi2_0` | `m_a = 1e-13 eV` `95%` | `m_a = 1e-13 eV` `99.7%` | `m_a = 1e-12 eV` `95%` | `m_a = 1e-12 eV` `99.7%` | vs Matched *Chandra* (`99.7%`) |
|---|---:|---:|---:|---:|---:|---:|
| **`4π/100`, `2–10 keV`, MeasSys, `nPoly=3`** | `72.35` | **`0.804`** | **`1.038`** | `0.878` | `1.112` | **`1.35×` WORSE** |
| **`8π/100`, `2–10 keV`, MeasSys, `nPoly=3`** | `72.35` | **`0.571`** | **`0.732`** | `0.616` | `0.778` | **`1.37×` WORSE** |
| `8π/100`, `2–10 keV`, MeasSys + `NuSTAR` (`nPoly=1`) | `81.24` | `0.759` | `0.870` | `0.729` | `0.817` | **`1.62×` WORSE** |
| **`8π/100`, Masked `3.5–10 keV`, MeasSys, `nPoly=3`** | `59.17` | **`0.662`** | **`0.880`** | `0.713` | `0.932` | **`1.64×` WORSE** |

*(In the actual flight data, the real `-8.24%` / `+7.40%` Au M-edge residuals prevent tighter exclusion than the Asimov expectation, pushing the direct real-data bound `35%–64%` worse than *Chandra*! Even in `Core4` where `3.5–10 keV` has `0.00%` sys, halving photons to `35,505` degrades Poisson noise by `\sqrt{2}` and leaves the `4.11%` Au M-edge intact, so `Core4` cannot rescue `G1` either.)*

---

## 7. Final Brutal Verdict & Exact Revival Condition

- **Verdict:** **`KILLED_BY_GATEVALVE_AUMEDGE`**.
- **Why `G1` Is Killed Cleanly:** Under closed Be gate valve + measured `3.26%–4.11%` Au M-edge systematics + `1.3'` PSF thermal-ICM dilution of `Perseus` (`f_AGN = 15.2%`), **no public 2024–2026 XRISM Resolve dataset (single-cluster or multi-cluster joint) beats *Chandra* HETG/LETG (`6.3 × 10^{-13} GeV^{-1}` at `99.7%` CL)** on an apples-to-apples basis. A real-data XRISM ALP paper today would be an honest `T3` systematics/audit note (including correcting `arXiv:2507.22006v2`'s missing Perseus ICM dilution), NOT a `T2` breakthrough bound.
- **Exact Revival Condition (Future AO3+):** XRISM ALP searches only regain `T2` viability if **(a)** the Be gate valve is successfully opened (restoring `0.5–2.0 keV` effective area), OR **(b)** XRISM secures a `>= 1 Ms` exposure of an unobscured quasar/blazar behind a rich cluster (`f_AGN > 90%`, e.g., `H1821+643` 4× deeper + next-generation CALDB Au M-edge recalibration below `0.5%`). Neither exists in the current public archive as of `2027-01-01`.
