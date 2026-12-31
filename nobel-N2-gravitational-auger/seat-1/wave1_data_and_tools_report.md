# Seat N2-1 Wave-1 Report: Real Black-Hole Catalogs, Primary Literature, Open-Source Tools & Discovery Coverage

- **Seat:** N2-1 (Data, Catalog & Literature/Tool Hunter)
- **Date (UTC):** 2026-12-30
- **Workspace Root:** `d:\AIForMath\projects\astro-new-physics\nobel-N2-gravitational-auger\`
- **Hardware Compliance:** Strictly CPU-only (`OMP_NUM_THREADS=2`, `MKL_NUM_THREADS=2`, `OPENBLAS_NUM_THREADS=2`, `NUMEXPR_NUM_THREADS=2`), RAM `< 2 GB`, zero GPU usage, `.venv-astro` (Python 3.12.10, NumPy 2.6.0, SciPy 1.18.1, Pandas 3.1.2, h5py 3.16.0).

---

## 1. Verified Real Public Black-Hole Datasets (`data/` + `data/manifest.json`)

- **Total Verified Files in `data/`:** **19 files** (10 untouched raw official downloads from Zenodo/GWOSC + 9 derived/curated primary-source CSV/JSON tables), plus `data/manifest.json`.
- **Total Disk Footprint:** **`1.1039 MB` (`1,157,509 bytes`)** — strictly `< 1.5 GB` cap (`0.07%` of budget; zero multi-GB strain files).
- **SHA-256 of `data/manifest.json`:** `51667588c2aa49ee84c8b97deecc99881ab2a9b84ae7b3b0b796ca045191a0da`
- **Loader Integrity Audit (`seat-1/bh_data_loader.py`):** **ALL PASSED (`0` SHA-256 mismatches, `0` unexpected NaNs, `0` schema/bounds violations)**.

### 1.1 Catalog Inventory & Event Counts

| Dataset / File (`data/...`) | Provenance (Exact DOI / arXiv / URL) | Format & Size | Verified Count | Key Physical Columns |
|---|---|---|---:|---|
| `lvk/gwosc_gwtc-1-confident.csv` | GWOSC (`arXiv:1811.12907`) | CSV, 3.8 KB | 11 events (10 BBH) | $m_1, m_2, M_f, \chi_{\rm eff}, z, \text{SNR}$ |
| `lvk/gwosc_gwtc-2p1-confident.csv` | GWOSC (`arXiv:2108.01045`) | CSV, 17.2 KB | 54 events (51 BBH) | Supersedes GWTC-1 on all 10 O1/O2 BBHs |
| `lvk/gwosc_gwtc-3-confident.csv` | GWOSC (`arXiv:2111.03606`) | CSV, 11.4 KB | 35 events (32 BBH) | O3b confident events |
| `lvk/gwosc_o4_discovery_papers.csv` | GWOSC (`arXiv:2507.08219`+) | CSV, 3.1 KB | 8 events (7 BBH) | Landmark O4 events (`GW231123`, `GW241011`, `GW241110`, `GW250114`) |
| `lvk/IGWN-GWTC4p0-...PESummaryTable.hdf5` | Zenodo `17602505` (`10.5281/zenodo.17602505`, MD5 verified) | HDF5, 200.9 KB | 86 events (372 WF rows) | O4a multi-waveform PE incl. `final_spin`, `final_mass_source` |
| `lvk/IGWN-GWTC4p1-...PESummaryTable.hdf5` | Zenodo `20275769` (`10.5281/zenodo.20275769`, MD5 verified) | HDF5, 204.6 KB | 88 events (379 WF rows) | Supersedes GWTC-4.0 (+2 events); 86 BBH |
| `lvk/IGWN-GWTC5p0-...PESummaryTable.hdf5` | Zenodo `20348005` (`10.5281/zenodo.20348005`, MD5 verified) | HDF5, 190.1 KB | 104 events (373 WF rows) | O4b; 104 BBH (all with unmasked `final_spin` in `IMRPhenomXPHM-SpinTaylor`) |
| `lvk/IGWN-GWTC6p0-...PESummaryTable.hdf5` | Zenodo `24406113` (`10.5281/zenodo.24406113`, MD5 verified, 2026-11-20) | HDF5, 198.8 KB | 68 events (345 WF rows) | O4c (**NEWEST**, post-`2607.01317` & post-`2609.02678`); 67 BBH |
| **`lvk/lvk_gwtc_unified_bbh.csv`** | Derived from above raw files (deduplicated) | CSV, 80.5 KB | **340 unique BBHs** | **257 O4a/b/c BBHs with unmasked `final_spin` & `M_f`** |
| `xray_bh/draghis2025_BH_XBs_NuSTAR_reflection.csv` | Zenodo `15801174` (`10.5281/zenodo.15801174`; `arXiv:2311.16225`, `2506.12121`, MD5 verified) | CSV, 105.2 KB + README | **245 obs / 36 XRBs** | Uniform NuSTAR `relxill` MCMC spins (`a`, `a_p`, `a_m`, `Incl`, `reflection_strength`) |
| `xray_bh/xrb_anchor_spins.{csv,json}` | Primary arXiv/ApJ/Science papers (see §1.2) | CSV+JSON | **12 fiducial XRBs** (15 rows w/ variants) | Dynamically confirmed masses + CF / Fe-K$\alpha$ spins + ages + systematics |
| `xray_bh/reynolds2021_smbh_spins.{csv,json}` | Reynolds 2021 (`arXiv:2011.08948`, ARA&A 59:117, Table 1 verbatim) | CSV+JSON | **32 SMBHs** | AGN X-ray reflection spins ($1.1\times 10^6$ to $4.5\times 10^9\,M_\odot$) |
| `eht/eht_m87_sgra_bounds.{csv,json}` | EHT `1906.11243`, `2311.08680`, `2311.09478`; GRAVITY `2112.07478`; Cui+ `2310.09015`; Fragione & Loeb `2008.11734` | CSV+JSON | **4 records (2 SMBHs)** | Separates direct shadow/S-star masses from model-dependent spin bounds |
| `binaries/gaia_dr4_and_xrb_binaries.{csv,json}` | Gaia DR4 Mazeh+ (`arXiv:2612.04279`, Table 1 verbatim) + DR3 (`2209.06833`, `2302.07880`, `2404.10486`) + 5 classic XRBs | CSV+JSON | **31 binaries** (26 Gaia DR4 + 5 XRBs) | $M_{\rm BH}, M_\star, P_{\rm orb}, e, d$; `spin_measured=False` for dormant Gaia BHs |

### 1.2 Regge-Plane Highlights & Critical Astrophysical/Schema Caveats

The unified Regge-plane sample in `bh_data_loader.load_regge_plane_sample()` spans **302 BHs** from $6.30\,M_\odot$ (`GRO J1655-40`) to $6.50\times 10^9\,M_\odot$ (`M87*`):

1. **Stellar-Mass XRB Anchors ($\mu \sim 10^{-13}\text{–}5\times 10^{-12}\,\mathrm{eV}$):**
   - `Cyg X-1` ($21.2 \pm 2.2\,M_\odot$, Miller-Jones+ 2021 `2102.09091`): Fiducial CF $a_* > 0.9985$ ($3\sigma$, Zhao+ 2021 `2102.09093`, $\mu_{\max,211}=2.98\times 10^{-12}\,$eV); Zdziarski+ 2024 (`2402.12325`) joint CF+refl gives $a_* = 0.87^{+0.04}_{-0.03}$ (free $i=39^\circ$) or $0.90\pm 0.01$ (fixed $i=27.5^\circ$), **BUT** adding a warm Comptonization atmosphere collapses inferred spin to **$a_* \lesssim 0.1$**! All three variants are stored explicitly in `xrb_anchor_spins.csv`.
   - `M33 X-7`: Classic Orosz+ 2007 ($15.65\pm 1.45\,M_\odot$) + Liu+ 2008/2010 Erratum (`0803.1834v3`, $a_*=0.84\pm 0.05$, revised upward from $0.77\pm 0.05$), **BUT** Ramachandran+ 2022 (`2208.07773`) revised $M_{\rm BH} \approx 11.4\,M_\odot, M_{\rm donor} \approx 38\,M_\odot, i\approx 65^\circ$ (spin not yet recalibrated).
   - `GRS 1915+105` ($12.4^{+2.0}_{-1.8}\,M_\odot$, Reid+ 2014 `1409.2453`; $a_*>0.95$ CF, $3\text{–}5\,$Gyr age; Draghis+ 2025 NuSTAR 17-obs weighted mean $0.950$), `LMC X-1` ($10.91\pm 1.41\,M_\odot$, $a_*=0.92^{+0.05}_{-0.07}$), `V404 Cyg` ($9.0^{+0.2}_{-0.6}\,M_\odot$, Fe-K$\alpha$ $a_*>0.92$), `GRO J1655-40` ($6.3\pm 0.5\,M_\odot$, CF $0.70\pm 0.10$ vs Fe-K$\alpha$ $>0.90$).
   - **Draghis+ 2025 NuSTAR Systematics Warning:** Multi-epoch reflection fits exhibit large epoch-to-epoch dispersion for certain sources (e.g., `LMC X-3` spans $a_* \in [-0.90, +0.96]$ across 5 NuSTAR epochs vs Steiner+ 2014 CF $0.21^{+0.18}_{-0.22}$), proving single-epoch reflection spins must not be blindly treated as Gaussian Regge bounds.
2. **LVK O1–O4c BBH Anchors (340 unique BBHs; 257 O4a/b/c remnants with unmasked `final_spin`):**
   - **Pair-Instability-Gap High-Spin Landmark `GW231123_135430` (`GWTC-4.1`, `arXiv:2507.08219`):** `C00:Mixed+XO4a` gives $m_1 = 137.20\,M_\odot$, $m_2 = 101.02\,M_\odot$, $M_f = 222.40\,M_\odot$, $\chi_{\rm eff} = +0.318$, $a_f = 0.845$, with published component spins $a_1 = 0.90^{+0.10}_{-0.19}$, $a_2 = 0.80^{+0.20}_{-0.52}$ (used by Caputo+ 2025 `2507.21788` to constrain $\mu \in [0.6, 5]\times 10^{-13}\,$eV; caveat: strong waveform-model systematics across `NRSur7dq4`, `SEOBNRv5PHM`, `IMRPhenomXPHM-SpinTaylor`, `IMRPhenomXO4a` — all 7 rows preserved in our raw HDF5!).
   - **Top $\chi_{\rm eff}$ Mergers Across O1–O4c:** `GW190403_051519` ($85.0+20.0\,M_\odot, \chi_{\rm eff}=+0.680$), `GW241011_233834` (`GWTC-5.0`, $19.54+5.96\,M_\odot, \chi_{\rm eff}=+0.504, a_f=0.845$), `GW241113_163507` (`GWTC-5.0`, $19.26+14.36\,M_\odot, \chi_{\rm eff}=+0.496, a_f=0.849$), `GW240515_005301` (`GWTC-5.0`, $37.05+18.54\,M_\odot, \chi_{\rm eff}=+0.473, a_f=0.840$), and brand-new **`GWTC-6.0` (O4c)** `GW250912_064008` ($73.11+48.66\,M_\odot, \chi_{\rm eff}=+0.405, a_f=0.830$).
   - **Critical LVK Schema Pitfall Discovered & Fixed:** (i) `GWTC-2.1` reanalyzes all 10 `GWTC-1` BBHs (only BNS `GW170817` is unique to `GWTC-1`); (ii) GWOSC v1 CSVs for O1–O3 omit `final_spin`; (iii) In Zenodo `IGWN-GWTC5p0-PESummaryTable.hdf5`, **`C00:SEOBNRv5PHM` masks `final_spin` and `final_mass_source` on all 103 events**, whereas `C00:IMRPhenomXPHM-SpinTaylor`, `C00:IMRPhenomXPNR`, and `C00:NRSur7dq4` provide unmasked remnant fits (`0` masked across all 257 O4 BBHs in `lvk_gwtc_unified_bbh.csv`).
3. **SMBH & EHT Anchors ($\mu \sim 10^{-21}\text{–}10^{-16}\,\mathrm{eV}$):**
   - `M87*`: EHT Paper VI (`1906.11243`) $M = (6.5 \pm 0.2_{\rm stat} \pm 0.7_{\rm sys})\times 10^9\,M_\odot$; conservative spin lower bound $|a_*| \gtrsim 0.5$ (Davoudiasl & Denton 2019 `1904.09242`, $\mu_{\max,211}=2.75\times 10^{-21}\,$eV); Cui+ 2023 (`2310.09015`) 11-yr Lense-Thirring jet precession dynamically confirms $a_* \neq 0$; Chen+ 2022 (`2105.04572`) EHT EVPA polarimetry probes axion-photon coupling at $10^{-21}\text{–}10^{-20}\,$eV.
   - `Sgr A*`: GRAVITY (`2112.07478`) pins $M = 4.297\pm 0.012\times 10^6\,M_\odot$, $R_0 = 8277\,$pc. EHT Paper I & V (`2311.08680`, `2311.09478`) disfavor $a_*=0$ and retrograde disks in GRMHD (while noting all models fail $\ge 1$ variability constraint), **DIRECTLY CONFLICTING** with Fragione & Loeb 2020 (`2008.11734`) S-star orbital-disk upper limit $a_* \lesssim 0.1$. Therefore `Sgr A*` is **excluded** by default from `load_regge_plane_sample()` as a high-spin anchor!
   - Reynolds 2021 Table 1 provides 32 AGN SMBHs spanning `NGC4051` ($1.91\times 10^6\,M_\odot, a_*>0.99$) to `H1821+643` ($4.5\times 10^9\,M_\odot, a_*>0.40$).
4. **Gaia DR4 Dormant BH Binaries (Dec 2026 `arXiv:2612.04279`, 26 systems):**
   - Expanded from 3 (`Gaia BH1, BH2, BH3` — DR4 refines `BH3` from $32.70\to 31.11\,M_\odot$ and `BH1` from $9.62\to 8.69\,M_\odot$) to **26 solid dormant BH binaries**, including **`Gaia BH15`** ($37.4\pm 1.7\,M_\odot$, heaviest Galactic astrometric BH), **`Gaia BH4`** ($8.89\,M_\odot$, **$P = 1.878\,$d** — ultra-short detached orbit ideal for binary tidal-ionization vs Gravitational Auger studies!), **`Gaia BH16`** ($e = 0.90$ — extreme periastron tides), and **`Gaia BH21`** ($10.24\,M_\odot$ BH + $0.37\,M_\odot$ WD at $d = 199\,$pc). Note: BH spin is **unmeasured** for all 26 dormant Gaia systems (`spin_measured=False`).

---

## 2. Primary Literature & Open-Source Tool Inventory (Verified 2015–Dec 2026)

### 2.1 Primary-Source Dissection of the Nov–Dec 2026 Gravitational Auger Papers

1. **Foster & Rodd (submitted `2026-11-13`, `arXiv:2611.18833v1`):** *"Black Hole Superradiance and the Gravitational Auger Effect"* (9+10 pp; no public GitHub repo linked in `main.tex`).
   - **Core Physics:** Purely Newtonian self-gravity (SG) + **black-hole recoil** mediates 2-to-2 bound-to-bound+horizon ($211+211 \to 322+\mathrm{BH}$, $\epsilon = -7/36$, $s$-wave $\ell=0$) and bound-to-bound+continuum ($322+322 \to 211+\infty$, $\epsilon = +1/72$, $\ell=3,5$) transitions even at $\lambda = 0$.
   - **Critical Recoil Sign Flip (Verified from `main.tex` Eq. 6 & Sec. S1/S3):** In the accelerating BH frame, the Schrödinger–Poisson equation acquires the dipole recoil term $-\mu\,\mathbf{r}\cdot\nabla\Phi_{\rm cl}(0)$, cancelling the uniform $L=1$ field by the equivalence principle and leaving only a tidal component of **opposite sign**:
     $$\mathcal{I}_G = -\frac{a_{\ell=0}}{2} \simeq -0.0914 \quad (\text{vs. } \mathcal{I}_G^{\text{no recoil}} \simeq +0.143), \qquad \mathcal{I}_\lambda \simeq +0.00184.$$
     Consequently, SG **destructively interferes** with an attractive quartic $\lambda = (\mu/f)^2$ at the crossover scale
     $$f_\times \simeq 0.25\,\alpha M_{\rm pl} \simeq 6.1\times 10^{16}\,\mathrm{GeV}\,(\alpha/0.1),$$
     and pure SG depletes saturated $211$ on $T_{\rm SG} \simeq 0.3\,\mathrm{yr}\,(M/10\,M_\odot)(0.5/\Delta\chi)^2(0.1/\alpha)^{11} \ll T_{\rm GW} \simeq 4\times 10^5\,\mathrm{yr}\,(M/10\,M_\odot)(0.5/\Delta\chi)(0.1/\alpha)^{15}$.
   - **Multi-Level Cascade:** A 33-level Markovian rate-equation network (`211`, `322`, `433`, `544`, `655`, `766`, $644\text{–}2044$, $988\text{–}2088$) regulates $322$ well below saturation ($\lesssim 10^{-4} M_{\rm BH}$), suppressing Advanced LIGO continuous GW lines by $\sim 10^5$.
   - **THREE EXPLICIT UNCLOSED GAPS ADMITTED IN `arXiv:2611.18833`:**
     1. *Neglected cloud self-energy frequency shifts:* Explicitly dropped in both the main text and Sec. S2 resonance regularization $\epsilon - e_N \to \Delta_N + i\Gamma_N/(2\mu\alpha^2)$. Yet for $M_c/M_{\rm BH} \sim \alpha\Delta\chi \sim 0.05$, the gravitational self-energy shift $\Delta E_{\rm SG} \sim (M_c/M_{\rm BH})\mu\alpha^2$ **exceeds** the $\mathcal{O}(\alpha^4)\mu$ relativistic fine-structure splitting for all $\alpha \lesssim 0.22$, potentially detuning or sweeping the $n44/n88$ resonances!
     2. *Purely incoherent occupation-number ODEs (no phases, no Landau–Zener, no 3D PDE):* Explicitly stated in Sec. S2 ("only evolving occupation numbers of the levels without their associated phases"). Zero 3D nonlinear Schrödinger–Poisson PDE simulations!
     3. *No population-level BH spin-down exclusion bounds computed:* Explicitly deferred to future work ("quantifying it would require a full population-level analysis of BH spins").

2. **Bošković, Gathercole, Spieksma & Witte (submitted `2026-11-19`, `arXiv:2611.26541`):** *"Self-gravity depletes superradiant clouds"* (linked directly to **`https://github.com/SamWitte/Axion_SR`**).
   - Independently derives the same SG + BH recoil depletion mechanism (`recoil` appears 20 times in LaTeX source) and exact crossover $f_a \gtrsim 6\times 10^{16}\,\mathrm{GeV}\,(\alpha/0.1)$, adds relativistic Kerr corrections & binary-companion competition (showing a binary companion can partly offset SG depletion).
   - **Verified Negative Audit on `2611.26541` LaTeX source:** `0` hits for `frequency shift`, `self-energy`, `Gross-Pitaevskii`, and `3D` — confirms NEITHER `2611.18833` NOR `2611.26541` has tested cloud self-energy detuning or full 3D nonlinear Schrödinger–Poisson PDE evolution!

3. **Benabou (submitted `2026-12-14`, `arXiv:2612.23131`):** *"A gravitational-wave background from the QCD axion: transition lines from self-gravitating superradiant clouds"* — predicts a $0.01\text{–}30\,$Hz stochastic GW background ($h^2\Omega_{\rm GW}\lesssim 2\times 10^{-10}$) from the SG-fed $n44\to 322$ cascade, detectable by DECIGO/BBO/ET/CE for $m_a \sim 2\times 10^{-13}\text{–}10^{-11}\,$eV.

4. **2026 GWTC-5 LVK Spin-Bound Controversy (BOTH predate `2611.18833`, `2611.26541`, AND `GWTC-6.0`):**
   - **Ning et al. (`2026-07-01`, `arXiv:2607.01317`):** *"No Evidence for Superradiant Axions in LIGO-Virgo-KAGRA GWTC-5 Binary Black Hole Spins"* ($N=257$ BBHs) — **excludes** $1.7\times 10^{-14} \lesssim m_a \lesssim 3.3\times 10^{-12}\,$eV at 95% CL.
   - **Kou, Mandic, Ding & Tian (`2026-09-02`, `arXiv:2609.02678`):** *"Ultralight Bosons Explain the Mass-Spin Correlations in the Merging Binary Black Hole Population"* — claims **$\ln B \approx 7.8$** favoring $m_b \sim 10^{-12}\,$eV in GWTC-5.0!

### 2.2 Open-Source Superradiance Code & Preceding Literature Table

| Tool / Paper | Exact Primary Source & Server Date | Language / License / Status | Key Capabilities & Limitations |
|---|---|---|---|
| **`SuperRad`** (`v0.3.0`) | `https://bitbucket.org/weast/superrad`, PyPI `superrad==0.3.0`; `arXiv:2211.03845` (PRD 2023), `arXiv:2410.21442` (PRD 2025); updated `2026-01-07` | Python (`>=3.4`), Bitbucket 30 MB | Relativistic scalar & vector SR growth rates, GW waveforms, axisymmetric GR self-gravity frequency shifts; does **not** implement multi-level SG Auger scattering. |
| **`Axion_SR`** (Witte+) | `https://github.com/SamWitte/Axion_SR`; `arXiv:2412.03655` (PRD 2025), `arXiv:2611.26541` (Nov 2026); pushed **`2026-12-21`** (856 MB — do NOT clone bulk tables!) | Julia + Python helpers | Full Kerr ODE quasi-bound modes, SI + SG scattering rates above $\alpha=0.28$ (5,039 channels), 19-spin N-level ODE emulator, XRB + `GW231123` data tables. No 3D nonlinear PDE, no self-energy resonance detuning. |
| Baryakhtar+ (2021) | `arXiv:2011.11646` (PRD 103, 095019) | Analytic + ODE | Foundational $\lambda\phi^4$ 2-level ($211, 322$) self-interaction scattering & small/moderate/large SI phase classification. |
| Omiya, Takahashi, Tanaka, Yoshino (2020–2026) | `2012.03473`, `2201.04382`, `2211.01949` (JCAP 2023), `2404.16265`, `2408.08349` (PRD 2024), `2604.21239` (Apr 2026) | Analytic + Green's function + RPT | Dynamical RG, multi-mode $\lambda\phi^4$ saturation, binary effects, Green's function formalism adapted by `2611.18833`, relativistic frequency shifts (`2604.21239`). |
| Baumann, Bertone, Stout, Tomaselli, Bošković (2021–2026) | `2112.14777` (PRD 2022), `2305.15460`, `2403.03147`, `2407.12908`, `2412.12526`, `2512.17887`, `2607.27174` (Dec 2026 v3) | Analytic + EFT | Binary ionization (photoelectric analog), dynamical friction, resonant history, negative Love numbers & shifted resonances (`2607.27174`). |
| Kim+ (2025) & Cannizzaro+ (2024) | `2508.08367` (Aug 2025); `2309.10021` (2024) | Perturbation theory | Cloud self-gravity + BH recoil frame (matching `2611.18833` Eq. S5) and relativistic perturbation theory for boson clouds. |
| Hoof+ (2024/2026), Caputo+ (2025), Cheng+ (2026) | `2406.10337` (MNRAS 2026), `2507.21788` (Jul 2025), `2610.40895` (Oct 2026) | Statistical / Analytic | Bayesian BH spin inference framework (`2406.10337`), `GW231123` SR bounds (`2507.21788`), stellar-environment quenching around SMBHs (`2610.40895`). |

---

## 3. Shared Canonical Unit Conventions (ALL 6 SEATS)

Implemented verbatim in `seat-1/bh_data_loader.py` (`UNITS = SRUnits()`), aligned with `arXiv:2611.18833`:
- **Natural units:** $\hbar = c = 1$ with **$G$ kept explicit** (and reduced Planck mass $M_{\rm pl} = (8\pi G)^{-1/2} = 2.43532346\times 10^{18}\,\mathrm{GeV}$; unreduced $M_P = G^{-1/2} = 1.220890\times 10^{19}\,\mathrm{GeV}$ — **NEVER conflate $M_{\rm pl}$ and $M_P$**, a factor of $\sqrt{8\pi} \approx 5.013$!).
- **Solar-mass gravitational scales (IAU 2015 nominal $GM_\odot = 1.3271244\times 10^{20}\,\mathrm{m^3\,s^{-2}}$):**
  $$r_g(M_\odot) = \frac{GM_\odot}{c^2} = 1476.625038\,\mathrm{m}, \qquad t_g(M_\odot) = \frac{GM_\odot}{c^3} = 4.925490948\times 10^{-6}\,\mathrm{s}.$$
- **Gravitational fine-structure constant:**
  $$\alpha \equiv \frac{G M \mu}{\hbar c} = 7.483138062\times 10^{9}\,\left(\frac{M}{M_\odot}\right)\left(\frac{\mu}{\mathrm{eV}}\right) \implies \alpha = 0.1000 \text{ at } M=10\,M_\odot,\; \mu = 1.3363\times 10^{-12}\,\mathrm{eV}.$$
- **Gravitational Bohr units (used in Schrödinger–Poisson PDEs and `2611.18833`):**
  - Bohr length: $a_0 \equiv \frac{\hbar}{\mu c \alpha} = \frac{r_g}{\alpha^2}$, dimensionless radius $x = r/a_0$.
  - Hartree energy: $E_H \equiv \mu \alpha^2$, dimensionless binding energy $e_n = -1/(2n^2)$, Hartree time $t_H = \hbar/(\mu\alpha^2) = t_g/\alpha^3$.
  - Mass ratio coupling: $q \equiv \mu/M = \alpha / (GM^2)$, horizon area $A_H = 8\pi (GM)^2 \tilde{r}_+$, $\tilde{r}_+ = 1 + \sqrt{1-a_*^2}$, $\tilde\Omega_H = r_g\Omega_H = a_*/(2\tilde{r}_+)$.
  - Quartic convention: $\mathcal{L} \supset +\frac{\lambda}{4!}\phi^4$ (attractive $\lambda > 0$, QCD axion $\lambda \simeq 0.35(\mu/f_a)^2$, $\bar\lambda = \alpha\lambda/8$ in Bohr units); Foster & Rodd crossover $f_\times(\alpha) = 0.25\,\alpha M_{\rm pl} = 6.0883\times 10^{16}\,\mathrm{GeV}\,(\alpha/0.1)$.

---

## 4. Discovery Coverage Ledger (`research-discovery-coverage`)

| Domain | Searched (Verified Primary Sources) | Not Searched / Deferred | Unavailable / Degraded | Concrete Scientific Gaps Identified |
|---|---|---|---|---|
| **Particle Pheno (Axions / ULBs)** | `2611.18833`, `2611.26541`, `2612.23131`, `2011.11646`, `2412.03655`, `2406.10337`, `2105.04572`, `1904.09242`, `2012.12790` | Spin-1 Proca / dark-photon self-gravity Auger rates; spin-2 massive gravity superradiance | None | Whether SG Auger affects dark-photon clouds (no quartic analog, vector dipole/quadrupole recoil differs); exact QCD axion Regge exclusion shift under `2611.18833` + `GWTC-6.0`. |
| **GR & Compact Objects** | `2211.03845`, `2410.21442`, `2309.10021`, `2508.08367`, `2604.21239`, `2607.27174`, `2408.08349`, `2112.14777`, `2403.03147`, `2610.40895` | Full 3+1D numerical-relativity (Einstein–Klein–Gordon) runs of multi-level clouds beyond East/Pretorius axisymmetric papers | None | Exact transition from Newtonian recoil ($\mathcal{I}_G=-0.0914$) to relativistic Kerr metric perturbations at $\alpha \gtrsim 0.2$; backreaction of cloud self-energy on multi-level resonance crossings. |
| **Observational Astronomy** | LVK `GWTC-1..6.0` (GWOSC + Zenodo HDF5), `2507.08219`, `2507.21788`, `2607.01317`, `2609.02678`; Draghis+ `2311.16225`/`2506.12121`; Reynolds `2011.08948`; Zdziarski+ `2402.12325`; Ramachandran+ `2208.07773`; EHT `1906.11243`, `2311.08680`, `2311.09478`; GRAVITY `2112.07478`; Fragione & Loeb `2008.11734`; Gaia DR4 `2612.04279` | Full per-event posterior `.h5` sample clouds (multi-GB; excluded by `<1.5 GB` cap); TDE BH spin catalogs; X-ray polarimetry (IXPE) spin constraints | GWOSC v1 bulk `/eventapi/csv/GWTC/` timed out at 45s (bypassed cleanly via per-catalog GWOSC CSVs + official Zenodo `PESummaryTable.hdf5` for O4a/b/c). `export.arxiv.org` rate-limited rapid queries (bypassed via `arxiv.org/abs/` & `e-print/`). | Resolving `2607.01317` vs `2609.02678` GWTC-5 tension using `GWTC-6.0` + Auger-modified Regge trajectories; testing systematics sensitivity (`Cyg X-1` warm corona, `M33 X-7` mass revision). |
| **Condensed-Matter / BEC / Fuzzy DM** | Atomic Auger (Meitner 1922, Auger 1925); gravitational cooling (Seidel & Suen 1994, PRL 72:2516); kinetic Bose-star condensation in Schrödinger–Poisson (Levkov, Panin & Tkachev 2017 PRL 118:011301, `1804.05857`) | Dipolar BEC autoionization experiments; multi-component Gross–Pitaevskii vortex-ring decay | None | Direct quantitative bridge between gravitational cooling / 2-to-2 Landau scattering in SP halos and bound-state Gravitational Auger ejection in a central Kepler+BH-recoil potential. |
| **Nonlinear PDEs** | Rigorous nonlinear Fermi Golden Rule & radiation damping of excited states in NLS/NLKG (Soffer & Weinstein 1999 Invent. Math.; Tsai & Yau 2002) | Rigorous spectral-stability theorems for Choquard / Schrödinger–Poisson excited states with angular momentum $m\ge 1$ | None | **OPEN FRONTIER:** Whether perturbative Markovian Fermi Golden Rule (`2611.18833`) holds in full 3D time-dependent Schrödinger–Poisson + BH recoil + Kerr horizon absorption, or saturates/detunes via self-energy shifts & coherent phase locking! |

---

## 5. Top 3 Concrete Findings & Top 3 Concrete Risks for Wave-2 Integration

### Top 3 Concrete Findings
1. **Uncontested Nonlinear 3D PDE + Self-Energy Detuning Frontier:** Primary-source verification of both `arXiv:2611.18833` (Foster & Rodd, Nov 13 2026) and `arXiv:2611.26541` (Bošković, Gathercole, Spieksma & Witte, Nov 19 2026) proves **neither** paper includes cloud self-energy frequency shifts in the $n44/n88$ resonance cascade, **neither** tracks coherent phases, and **neither** runs 3D nonlinear Schrödinger–Poisson PDE simulations! Furthermore, any Wave-2 3D PDE code **MUST** include the dipole BH-recoil term $-\mu\mathbf{r}\cdot\nabla\Phi_{\rm cl}(0)$ (or free BH motion $\ddot{\mathbf{X}} = -\nabla\Phi_{\rm cl}(\mathbf{X},t)$), because omitting recoil flips the sign of $\mathcal{I}_G$ from $-0.0914$ to $+0.143$ and destroys the interference physics!
2. **Fresh Public Real Data Beyond Every Published Superradiance Paper (`1.10 MB`, 100% SHA-256 Verified):** We acquired and verified **340 unique LVK BBHs through GWTC-6.0 (O4c, released 2026-11-20)** — post-dating BOTH conflicting GWTC-5 spin papers (`2607.01317` vs `2609.02678`) — alongside Draghis+ 2025 (245 NuSTAR obs / 36 XRBs), 12 fiducial XRB anchors (+ 3 explicit systematic variants), 32 Reynolds 2021 SMBHs, EHT M87\* & Sgr A\*, and all **26 Gaia DR4 dormant BH binaries (`2612.04279`, Dec 2026)** including 1.88-day `Gaia BH4` and 37.4-$M_\odot$ `Gaia BH15`.
3. **Active Competitor Radar (`SamWitte/Axion_SR`, pushed 2026-12-21):** Witte's group is already pushing perturbative relativistic Kerr ODE SI+SG rate tables (5,039 channels) + multi-level ODE spin emulators. Our highest-leverage scientific differentiation is **(a)** rigorous first-principles analytic + 3D FP64 nonlinear Schrödinger–Poisson + BH-recoil + Kerr-absorption PDE testing of Auger rate validity & self-energy resonance detuning, and **(b)** coverage-calibrated, systematics-explicit Regge-plane bounds across GWTC-6.0 + XRB + SMBH + EHT with Auger ON vs OFF.

### Top 3 Concrete Risks
1. **Astrophysical Spin Systematics Can Collapse Headline Bounds:** If `Cyg X-1` has a warm Comptonizing corona ($a_* \lesssim 0.1$, Zdziarski+ 2024), `M33 X-7` is recalibrated at $11.4\,M_\odot$ (Ramachandran+ 2022), and `Sgr A*` obeys Fragione & Loeb ($a_* \lesssim 0.1$), naive XRB/EHT bounds shrink dramatically. All Wave-2 exclusion plots must report **fiducial vs conservative-systematics** envelopes explicitly.
2. **LVK Summary Tables vs Full Posteriors:** `lvk_gwtc_unified_bbh.csv` contains exact medians & 90% credible intervals (plus `final_spin` for all 257 O4 BBHs, and multi-waveform rows in the 4 Zenodo HDF5s), NOT full multi-GB per-event MCMC chains (`a_1, a_2` joint posteriors). For hierarchical population likelihoods (resolving `2607.01317` vs `2609.02678`), either use parametric/approximate likelihoods transparently labelled as summary-level, OR selectively download targeted individual-event `.hdf5` posterior files for the top high-spin anchors (e.g., `GW231123`, `GW241011`, `GW250912` — ~10–30 MB each, easily inside the 1.5 GB cap).
3. **Free-Space Poisson Kernel & Recoil Numerical Fidelity in Wave-2 3D PDEs:** Because the gravitational Auger amplitude arises from a delicate partial cancellation between the $L=1$ cloud potential and the dipole recoil $-\mu\mathbf{r}\cdot\nabla\Phi_{\rm cl}(0)$ ($\mathcal{I}_G = +0.143 \to -0.0914$), any periodic-box image contamination or inaccurate $\nabla\Phi_{\rm cl}(0)$ evaluation at the origin will inject $\mathcal{O}(1)$ systematic errors into the 3D PDE Auger rate! Exact Hockney–Eastwood free-space Poisson convolution + high-order origin gradient evaluation is mandatory.
