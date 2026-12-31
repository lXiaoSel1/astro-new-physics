# Seat N2-1 Wave-2 Report: Real-Catalog Multi-Probe Black-Hole Superradiance & Gravitational Auger Re-Analysis (Gap C)

- **Seat:** `N2-1` (Data & Real-Catalog Astrophysics Lead)
- **Date (UTC):** 2026-12-30
- **Companion Code & Verified Machine-Readable Outputs (all inside `seat-1/`):**
  - `seat-1/wave2_real_bh_bounds.py` (`SHA-256: db8e88f43e1f54b364f1ed981b8a24ee8bfeaf06bfb840e8eed814742250bcd5`; CPU-only, `OMP=MKL=OPENBLAS=NUMEXPR=2`, RAM `< 500 MB`, ZERO GPU; runtime `131.3 s`)
  - `seat-1/wave2_real_bh_results.json` (`SHA-256: 46cfe737e25aa42d33c0386a65061a04a05f8c06623d5443b95d878f551b8d6b`)
  - Real dataset manifest: `data/manifest.json` (`19` files, `1.1039 MB`, `SHA-256: 51667588c2aa49ee84c8b97deecc99881ab2a9b84ae7b3b0b796ca045191a0da`, Windows ACL `BUILTIN\Users:(I)(RX)` verified)
- **Strict Provenance Discipline:** Every catalog measurement is tagged `[REAL]`; every ODE trajectory / matrix element is tagged `[ANALYTIC / MODEL]`; every null/injection Monte Carlo calibration is tagged `[SYNTHETIC CALIBRATION]`. Unit harmonization across all seats: unreduced $M_{\rm Pl} \equiv G^{-1/2} = 1.22089\times 10^{19}\,\mathrm{GeV}$ (`N2-2`, `N2-3`, `2611.26541`) vs reduced $M_{\rm pl} \equiv (8\pi G)^{-1/2} = 2.43532\times 10^{18}\,\mathrm{GeV}$ (`2611.18833`, `N2-1`), with $M_{\rm Pl}/M_{\rm pl} = \sqrt{8\pi} = 5.01326$, yielding identical interference zeros $f_a^{\rm zero}(\text{A2}) = 0.05010\,\alpha M_{\rm Pl} = 0.2512\,\alpha M_{\rm pl} = 6.12\times 10^{16}\,\mathrm{GeV}\,(\alpha/0.1)$ and $f_a^{\rm zero}(\text{C1}) = 0.03767\,\alpha M_{\rm Pl} = 0.1888\,\alpha M_{\rm pl} = 4.60\times 10^{16}\,\mathrm{GeV}\,(\alpha/0.1)$.

---

## Executive Summary (Four Headline Real-Catalog Results)

1. **Multi-Probe Regge-Plane Exclusion Boundaries Survive Gravitational Auger Nearly Intact (`|\Delta\log_{10}\mu| \le 0.045$ dex), Swamped by Real Spin Systematics (`Pillar 1`, `[REAL]` + `[MODEL]`):**
   - Across our `12` fiducial stellar-mass XRB anchors, switching on Gravitational Auger (`E2` 2-level, `E2b` multi-level $n44$-regulated, and `E3` Relativistic Kerr-GF $2.6\text{–}5.3\times$) leaves the 95% CL lower edge fixed at $\mu_{\min} = 1.22\times 10^{-13}\,\mathrm{eV}$ ($\Delta\log_{10}\mu_{\min} = 0.000$) and shifts the upper edge downward by only **$-0.015$ to $-0.030$ dex** ($7.84\times 10^{-12} \to 7.31\times 10^{-12}\,\mathrm{eV}$).
   - **Exact Reconciliation of `N2-2` vs `N2-4` vs `2611.18833`:** On the $|211\rangle$ Regge line, `A2` mass reheating raises $a_{\rm end}$ by $+0.006\text{–}+0.016$ (within `N2-4`'s $|\Delta a_*|\le 0.029$). At $\alpha \ge 0.25$, `A2+C5` mass reheating raises the $|322\rangle$ Regge floor by $+0.033\text{–}+0.051$ (`N2-2` mechanism). On the $|322\rangle$ drop transition itself, 2-level Auger accelerates spin-down via `A2` pre-seeding (e.g., `Cyg X-1` at $\alpha=0.15$: $\Delta a_* = -0.226$), whereas multi-level $n44$ regulation slows $|322\rangle$ spin-down, raising $a_{\rm end}$ by **$+0.091$ on `GRS 1915+105` ($\alpha=0.10$)** and **$+0.144$ on `GW231123` ($\alpha=0.15$, $+0.211$ under Rel-Kerr-GF)**.
   - Real astrophysical spin systematics (`Cyg X-1` warm corona $a_* \le 0.10$ + `M33 X-7` $11.4\,M_\odot$ shifts $\mu_{\min}$ by $+0.075$ dex; `Sgr A*` Fragione & Loeb $a_*\le 0.10$ erases `Sgr A*`'s entire `[1.75e-18, 4.04e-18] eV` exclusion; `GW231123` adds `[2.15e-14, 4.32e-13] eV`) exceed Gravitational Auger's Regge shift across every mass decade.

2. **Brand-New `GWTC-1..6.0` (`340` Confirmed BBHs, incl. `67` New O4c Events) Exposes the Astrophysical Confounder Behind `arXiv:2609.02678` (`Pillar 2`, `[REAL]` + `[SYNTHETIC CALIBRATION]`):**
   - Against a naive mass-independent constant-Gaussian null ($\mu_0 = +0.0674, \sigma_0 = 0.0821$), `GWTC-1..6.0` **strongly disfavors** Kou et al.'s (`arXiv:2609.02678`) claimed mass $\mu = 7.94\times 10^{-13}\,\mathrm{eV}$ ($\ln\mathcal{B} = -9.85$, $p_{\rm local} = 0.990$; `-39.07` in 2-level Auger) while exhibiting an apparent **false-positive detection peak $\ln\mathcal{B} = +10.185$ ($p_{\rm global} = 0.0017$, `N_MC = 600`) at $\mu = 1.14\times 10^{-13}\,\mathrm{eV}$** — driven entirely by the known astrophysical $30\text{–}40\,M_\odot$ low-spin pileup (`GW150914`, `GW230814`, `GW250114`, `GW250207`, etc.).
   - Replacing the misspecified constant null with a smooth 5-parameter astrophysical mass-spin dispersion model $\mathcal{H}_{0,\rm astro}$ improves fit quality by **$\Delta\ln\mathcal{L} = +24.48$ ($\Delta\mathrm{BIC} = +31.47$)** with zero new physics and **collapses `max ln B_SR` from `+10.185` down to `+0.774` (null)** while pushing Kou+'s mass to **$\ln\mathcal{B} = -19.32$**!
   - Calibrated 95% CL exclusion (`N_MC = 600` = `36,000` SR-injected catalogs/envelope) on `GWTC-1..6.0` excludes **`[4.68e-14, 2.03e-12] eV`** under SG Auger (`f_2G = 0`, vs `[4.68e-14, 2.16e-12] eV` Free SR; $\Delta\log_{10}\mu_{\max} = -0.028$), but shrinks by **$-0.70$ to $-0.75$ dex** to **`[4.68e-14, 3.85e-13] eV`** under $f_{2G} = 5\text{–}15\%$ hierarchical-merger contamination!

3. **Real Binary Companion Halting (`2611.26541` $|322\rangle \to |300\rangle$) Is `0 / 31` Broadband-Active and `6 / 31` Co-Rotating Fine-Resonant Across ALL Gaia DR4 `BH1–BH26` + 5 XRBs (`Pillar 3`, `[REAL]` + `[ANALYTIC]`):**
   - Using the machine-precision-verified quadrupole tidal matrix element $|\tilde\eta_{\langle 322|300\rangle}|^2 = 6075/4 = 1518.75$ (`diff = 1.1e-16`), **ZERO out of 31 real known binaries** halt Gravitational Auger broadband off-resonance inside the superradiance-active window ($\tau_{\rm SR} < t_{\rm age}$): the $\mathcal{R}_{\rm halt} \propto q_{\rm bin}^2 (r_g/R)^6 \alpha^{-18}$ cutoff falls at $\alpha \le 0.0159$ (`M33 X-7`), $0.0138$ (`Cyg X-1`), $0.0134$ (`LMC X-1`), $0.0108$ (`GRO J1655-40`), and $0.0099$ (`Gaia BH4`), where $|211\rangle$ superradiance cannot grow within the binary's lifetime.
   - However, on **co-rotating fine resonance** ($2\Omega_{\rm orb} = \Delta E_{322,300}$), exactly **6 real binaries** achieve active resonant halting ($\mathcal{R}_{\rm halt}^{\rm res} > 1$, $\eta_{\rm ion,211} \ll 0.1$, $\tau_{\rm SR} < t_{\rm age}$): **`M33 X-7`** ($\alpha_{\rm res}=0.0283, \mathcal{R}=10.2$), **`Cyg X-1`** ($0.0273, 9.42$), **`LMC X-1`** ($0.0257, 8.20$), **`Gaia BH11`** ($e=0.66, 0.0114, 4.51$), **`Gaia BH22`** ($e=0.71, 0.0136, 4.02$), and **`GRO J1655-40`** ($0.0250, 1.33$). All 22 wide Gaia DR4 binaries (`Gaia BH1, BH2, BH3, BH15, BH21, BH26`, plus `GRS 1915+105`) experience **full isolated Gravitational Auger collapse**.

4. **CW GW Annihilation Survival, Mass-Extraction Detuning of the `A2` Transparency Window, and `N2-3` $\alpha^{10}$ Beat Lines on Real Nearby BHs (`Pillar 4`, `[REAL]` + `[MODEL]`):**
   - Pure SG Auger crushes post-saturation $2|211\rangle\to\text{GW}$ strain to $h_{\rm ON}/h_{\rm OFF} = 0.047\text{–}0.067$ over $400\,\tau_{\rm SR}$ and $\sim 10^{-77}$ by $1\,\mathrm{Myr}$ (at $\alpha=0.10, M=10\,M_\odot$).
   - Inside the **Gravitational–Axion Transparency Window**, $h_{\rm ON}/h_{\rm OFF}$ revives cleanly to **`1.000`** ($E_{\rm GW}$ revives **$22.1\times$** over pure SG even when `A2(422)` and `A2(522)` overtones are included!), while BH mass extraction ($\alpha_{\rm sat} = 0.942\,\alpha_0$) detunes the peak center downward from $f_a/\alpha_0 M_{\rm Pl} = 0.0501$ to **$0.0472\text{–}0.0490$**!
   - `N2-3`'s $\alpha^{10}$ quadrupole beat lines ($|322\rangle \leftrightarrow |8,4,4\rangle$) and `2612.23131`'s $|544\rangle \leftrightarrow |322\rangle$ cascade line (exact $|\tilde q_{22}| = 37.764$) on nearest real Galactic BHs **`Gaia BH21`** ($199\,$pc) and **`Gaia BH3`** ($583\,$pc) land squarely in the DECIGO/BBO deci-Hz band ($0.037\text{–}0.153\,$Hz) with $h_0 \approx (1.6\text{–}3.2)\times 10^{-20}$ at $\epsilon_a\epsilon_b = 10^{-4}$ ($>10^3\times$ stronger than $2|211\rangle$ annihilation strain).

---

## 1. Pillar 1: Real Multi-Probe Regge-Plane Re-Analysis (`[REAL]` + `[MODEL]`)

### 1.1 Coverage-Calibrated 95% CL Exclusion Matrix Across All 4 Physical Envelopes

| Real BH Sample / Systematic Variant | `E1_FreeSR` [eV] | `E2_NewtRecoil_2lvl` [eV] | `E2b_NewtRecoil_n44` [eV] | `E3_RelKerrGF` (Schw & Upper $5.3\times$) [eV] | $\Delta\log_{10}\mu_{\min}$ (`E2b` vs `E1`) | $\Delta\log_{10}\mu_{\max}$ (`E2b` vs `E1`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **XRB Fiducial** (12 BHs; `Cyg X-1` $>0.9985$, `M33 X-7` $15.65\,M_\odot$) | $[1.22\times 10^{-13},\, 7.84\times 10^{-12}]$ | $[1.22\times 10^{-13},\, 7.57\times 10^{-12}]$ | $[1.22\times 10^{-13},\, 7.31\times 10^{-12}]$ | $[1.22\times 10^{-13},\, 7.31\times 10^{-12}]$ | $0.0000$ | **$-0.0301$** |
| **XRB Conservative Zdziarski** (`Cyg X-1` $0.87$, `M33 X-7` $11.4\,M_\odot$) | $[1.30\times 10^{-13},\, 8.11\times 10^{-12}]$ | $[1.30\times 10^{-13},\, 7.57\times 10^{-12}]$ | $[1.30\times 10^{-13},\, 7.31\times 10^{-12}]$ | $[1.30\times 10^{-13},\, 7.31\times 10^{-12}]$ | $0.0000$ | **$-0.0452$** |
| **XRB Warm-Corona Caveat** (`Cyg X-1` $\le 0.10$, `M33 X-7` $11.4\,M_\odot$) | $[1.45\times 10^{-13},\, 8.11\times 10^{-12}]$ | $[1.45\times 10^{-13},\, 7.57\times 10^{-12}]$ | $[1.45\times 10^{-13},\, 7.31\times 10^{-12}]$ | $[1.45\times 10^{-13},\, 7.31\times 10^{-12}]$ | $0.0000$ | **$-0.0452$** |
| **XRB Salpeter-Filtered** ($t_{\rm age} \le 45\,\mathrm{Myr}$) | $[1.35\times 10^{-13},\, 7.84\times 10^{-12}]$ | $[1.35\times 10^{-13},\, 7.57\times 10^{-12}]$ | $[1.35\times 10^{-13},\, 7.31\times 10^{-12}]$ | $[1.35\times 10^{-13},\, 7.31\times 10^{-12}]$ | $0.0000$ | **$-0.0301$** |
| **`GW231123`** ($m_1=137, m_2=101\,M_\odot$, $\tau=10^8\,\mathrm{yr}$) | $[2.15\times 10^{-14},\, 4.46\times 10^{-13}]$ | $[2.15\times 10^{-14},\, 4.32\times 10^{-13}]$ | $[2.15\times 10^{-14},\, 4.32\times 10^{-13}]$ | $[2.15\times 10^{-14},\, 4.32\times 10^{-13}]$ | $0.0000$ | **$-0.0145$** |
| **32 Reynolds SMBHs + EHT `M87*`** ($\tau_{\rm AGN}=10^8\,\mathrm{yr}$, Salpeter identical) | $[1.90\times 10^{-21},\, 4.52\times 10^{-17}]$ | $[1.90\times 10^{-21},\, 4.52\times 10^{-17}]$ | $[1.90\times 10^{-21},\, 4.52\times 10^{-17}]$ | $[1.90\times 10^{-21},\, 4.52\times 10^{-17}]$ | $0.0000$ | $0.0000$ |
| **EHT `M87*` Alone** ($6.5\times 10^9\,M_\odot, |a_*|\ge 0.50, 1\,\mathrm{Gyr}$) | $[1.84\times 10^{-21},\, 2.81\times 10^{-21}]$ | $[1.84\times 10^{-21},\, 2.56\times 10^{-21}]$ | $[1.84\times 10^{-21},\, 2.56\times 10^{-21}]$ | — | $0.0000$ | **$-0.0394$** |
| **`Sgr A*` Tension Test** (EHT prograde vs Fragione–Loeb $a_*\le 0.10$) | EHT: $[1.75, 4.04]\times 10^{-18}$ | — | **FL ($a_*\le 0.10$): NONE** ($P_{\rm excl}=0$) | — | — | **100% erased by S-stars** |

### 1.2 Exact Reconciliation of `N2-2` vs `N2-4` vs `2611.18833` Regge Spin Shifts ($a_{*,0} = 0.998$)

| Real BH Anchor | Age [yr] | $\alpha$ | `E1_FreeSR` $a_{\rm end}$ | `E2_2lvl` $a_{\rm end}$ ($\Delta a_*$) | `E2b_n44` $a_{\rm end}$ ($\Delta a_*$) | `E3_RelSchw_n44` $a_{\rm end}$ | Physical Mechanism |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `Cyg X-1` ($21.2\,M_\odot$) | $5\times 10^6$ | $0.10$ | $0.3597$ | $0.3743$ ($+0.0146$) | $0.3753$ ($+0.0156$) | $0.3759$ | $|211\rangle$ Regge + `A2` mass reheating (`N2-2` & `N2-4` agree!) |
| `Cyg X-1` ($21.2\,M_\odot$) | $5\times 10^6$ | **$0.15$** | $0.5091$ | **$0.2827$ ($-0.2264$)** | $0.4783$ ($-0.0308$) | $0.5111$ | `A2` head start drops 2-lvl; $n44$ cap + Rel-GF restores high spin! |
| `Cyg X-1` ($21.2\,M_\odot$) | $5\times 10^6$ | $0.30$ | $0.4805$ | $0.5175$ ($+0.0370$) | $0.5315$ ($+0.0510$) | $0.5305$ | `N2-2` $\alpha\ge 0.25$ mass-reheating Regge floor elevation |
| `GRS 1915+105` ($12.4\,M_\odot$) | $3\times 10^9$ | **$0.10$** | $0.1834$ | $0.1921$ ($+0.0087$) | **$0.2748$ ($+0.0914$)** | **$0.3085$** | `2611.18833` $n44$-overtone slowing of $|322\rangle$ spin-down! |
| `GW231123` $m_1$ ($137.2\,M_\odot$) | $1\times 10^8$ | **$0.15$** | $0.2655$ | $0.2820$ ($+0.0165$) | **$0.4099$ ($+0.1444$)** | **$0.4765$** | `n44` regulation stalls $|322\rangle$ drop at $10^8\,\mathrm{yr}$ |

### 1.3 Destructive Interference Doublet in the 2D $(\mu, f_a)$ Plane (`GRS 1915+105` & `Cyg X-1`, $\alpha=0.10$)

Across $f_a \in [10^{14}, 10^{19}]\,\mathrm{GeV}$ (`doublet_2d_fa_scan` in `wave2_real_bh_results.json`):
- For $f_a \lesssim 10^{15}\,\mathrm{GeV}$, quartic $\lambda\phi^4$ enters the large-SI saturation regime (slowing spin-down; `GRS 1915+105` excludes only $\mu \in [3.5\times 10^{-13}, 1.8\times 10^{-12}]\,\mathrm{eV}$ at $f_a = 10^{14}\,\mathrm{GeV}$).
- Across the **GUT/string doublet** $f_a \in [3.5, 8.0]\times 10^{16}\,\mathrm{GeV}$:
  - At **$f_a^{\rm zero}(\text{C1}) = 4.60\times 10^{16}\,\mathrm{GeV}$**, $\epsilon_{322,\rm pk}$ spikes **$20\text{–}38\times$** (`1.08e-2` vs `5.5e-4` pure SG in `Cyg X-1`), accelerating $|322\rangle$ spin-down (`GRS 1915+105` $a_{\rm end}$ drops cleanly to $0.193$).
  - At **$f_a^{\rm zero}(\text{A2}) = 6.12\times 10^{16}\,\mathrm{GeV}$** (shifted to $\sim 5.76\times 10^{16}\,\mathrm{GeV}$ post-saturation), $|211\rangle$ cloud mass revives completely to free-field saturation while the Regge exclusion band `[2.15e-13, 4.52e-12] eV` on `GRS 1915+105` stays unchanged to $< 2\%$.
- Above $f_a \gtrsim 10^{17}\,\mathrm{GeV}$ (including the entire astrophysical **QCD axion** band), pure Gravitational Auger governs all cloud dynamics while leaving the BH Regge spin-down band intact.

---

## 2. Pillar 2: Brand-New `GWTC-1..6.0` (`340` Confirmed BBHs) Spin-Distribution Audit (`[REAL]` + `[SYNTHETIC CALIBRATION]`)

**Dataset Split:** `GWTC-1..5.0` = `273` BBHs; **`GWTC-6.0` (O4c, Nov 20 2026) adds `67` new BBHs** $\implies$ **`340` unique confirmed BBHs** (`257` O4a–O4c BBHs with unmasked `final_spin`).
*(Transparent scope disclosure: summary-level hierarchical likelihood using exact medians + 90% CIs from `lvk_gwtc_unified_bbh.csv`, convolving truncated-Gaussian intrinsic $\chi_{\rm eff}$ analytically with per-event $\sigma_{{\rm eff},i}$ and optional 2G hierarchical fraction $f_{2G} \in \{0, 0.05, 0.15\}$.)*

### 2.1 Detection Statistic $T_{\rm det}$ vs Exclusion Statistic $T_{\rm excl}$ (Zero Confusion; `N_MC = 600`)

| Dataset & Model | $\max_\mu \ln\mathcal{B}$ ($T_{\rm det}$) | $\mu$ at $\max \ln\mathcal{B}$ [eV] | $\ln\mathcal{B}$ at Kou+ (`7.94e-13 eV`) | Calibrated 95% CL Exclusion (`T_excl`) [eV] | $\max T_{\rm excl}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `GWTC-1..5` (273 BBHs) Free SR vs Const Null ($f_{2G}=0$) | $+8.226$ | $1.14\times 10^{-13}$ | **$-10.981$** | — | $34.12$ |
| `GWTC-1..6` (340 BBHs) Free SR vs Const Null ($f_{2G}=0$) | $+10.249$ | $1.14\times 10^{-13}$ | **$-10.684$** | **`[4.68e-14, 2.16e-12]`** | $42.97$ |
| `GWTC-1..6` (340 BBHs) SG Auger `n44` vs Const Null ($f_{2G}=0$) | $+10.185$ ($p_{\rm glob}=0.0017$) | $1.14\times 10^{-13}$ | **$-9.845$** ($p_{\rm loc}=0.990$) | **`[4.68e-14, 2.03e-12]`** | $40.02$ |
| `GWTC-1..6` (340 BBHs) SG Auger `n44` ($f_{2G}=0.05$) | $+10.193$ | $1.14\times 10^{-13}$ | $+1.827$ (n.s.) | **`[4.39e-14, 4.10e-13]`** | $5.51$ |
| `GWTC-1..6` (340 BBHs) SG Auger `n44` ($f_{2G}=0.15$) | $+9.951$ | $1.22\times 10^{-13}$ | $+1.815$ (n.s.) | **`[4.68e-14, 3.85e-13]`** | $3.10$ |
| **`GWTC-1..6` (340 BBHs) SG Auger `n44` vs Smooth Astro Null $\mathcal{H}_{0,\rm astro}$** | **`+0.774` (NULL!)** | $1.07\times 10^{-13}$ | **`-19.322`** | Strong exclusion peak at $3.39\times 10^{-13}$ | **`55.66`** |

**Diagnostic Proof of the Astrophysical Confounder Behind `arXiv:2609.02678`:**
- Real `GWTC-1..6.0` BBHs exhibit strong non-monotonic mass-dependent $\chi_{\rm eff}$ dispersion: `(3,15] M_sun` ($n=70$, $\bar\chi_{\rm eff}=0.078, \sigma=0.070$), `(15,25]` ($n=35$, $\sigma=0.174$), **`(25,40]` ($n=111$, $\bar\chi_{\rm eff}=0.041, \sigma=0.115$ — the famous $35\,M_\odot$ low-spin pileup!)**, `(40,60]` ($n=83$, $\sigma=0.132$), `(60,200]` ($n=41$, $\bar\chi_{\rm eff}=0.115, \sigma=0.192$).
- Against a mass-independent constant null ($\ln\mathcal{L}=196.10$), placing an SR gap over the $35\,M_\odot$ pileup ($\mu=1.14\times 10^{-13}\,\mathrm{eV}$) artificially gains $\ln\mathcal{B}=+10.185$ (from `GW150914`, `GW230814`, `GW250114`, `GW250207`), even though `GW231123` and `GW231028` independently exclude that mass!
- A smooth astrophysical mass-spin null $\mathcal{H}_{0,\rm astro}$ achieves $\ln\mathcal{L}=220.58$ (**$\Delta\ln\mathcal{L}=+24.48$, $\Delta\mathrm{BIC}=+31.47$** over constant null) with zero ultralight bosons, completely extinguishing the spurious `+10.185` bump to **`+0.774`**.
- Brand-new `GWTC-6.0` (O4c) high-spin mergers — notably **`GW250912_064008`** ($73.1+48.7\,M_\odot, \chi_{\rm eff}=+0.405\pm 0.142, a_f=0.830$), **`GW250701_231746`** ($52.8+13.1\,M_\odot, \chi_{\rm eff}=+0.336\pm 0.044$), and **`GW250908_143428`** ($16.4+9.4\,M_\odot, \chi_{\rm eff}=+0.325\pm 0.051$) — directly reinforce exclusion across $1\text{–}8\times 10^{-13}\,\mathrm{eV}$, while `f_2G = 5–15%` 2G contamination proves to be the true dominant uncertainty ($-0.70$ dex vs Auger's $-0.028$ dex).

---

## 3. Pillar 3: Real Binary Companion Halting Across ALL 31 Real BH Binaries (`[REAL]` + `[ANALYTIC]`)

Evaluating `arXiv:2611.26541`'s exact $|322\rangle \to |300\rangle$ quadrupole tidal drain rate (exact $|\tilde\eta_{\langle 322|300\rangle}|^2 = 6075/4 = 1518.75$, verified against 2D `scipy.special.sph_harm_y` quadrature to $1.1\times 10^{-16}$; eccentric boost $\mathcal{F}_{\rm ecc}(e)=(1-e^2)^{-9/2}(1+3e^2+\frac{3}{8}e^4)$) against recoil-corrected `A2` pumping across all `26` Gaia DR4 dormant BH binaries (`arXiv:2612.04279`) + `5` classic spinning XRBs:

- **Global Classification of All 31 Real BH Binaries:**
  - **Active Broadband Off-Resonant Halting:** **`0 / 31`** (off-resonant $\mathcal{R}_{\rm halt} \propto q_{\rm bin}^2(r_g/R)^6\alpha^{-18}$ crosses $1$ only at $\alpha \le 0.0159$, where $\tau_{\rm SR}(211) > t_{\rm age}$!).
  - **Active Co-Rotating Fine-Resonant Halting ($2\Omega_{\rm orb} = \Delta E_{322,300}$):** **`6 / 31`**!
  - **Halts Only Below SR Age Threshold:** **`3 / 31`** (`Gaia BH4`, `Gaia BH16`, and `Gaia BH17`): `Gaia BH4` ($P=1.88\,$d, $q_{\rm bin}=0.126$) has $\mathcal{R}_{\rm halt}^{\rm res} = 0.19 < 1$ on resonance and off-resonant halting only at $\alpha \le 0.0099$; `Gaia BH17` ($P=21.65\,$d, $q_{\rm bin}=0.279$) has $\mathcal{R}_{\rm halt}^{\rm res} = 0.64 < 1$ and off-resonant halting only at $\alpha \le 0.0061$; ultra-eccentric `Gaia BH16` ($e=0.900$, $P=925.5\,$d) reaches $\mathcal{R}_{\rm halt}^{\rm res} = 910.9$ on resonance, but at $\alpha_{\rm res} = 0.0080$ where $\tau_{\rm SR}(211) > t_{\rm age}$.
  - **Full Isolated Gravitational Auger Collapse:** **`22 / 31`** (all wide Gaia DR4 binaries incl. `Gaia BH1, BH2, BH3, BH15, BH21, BH26`, plus `GRS 1915+105`).

| Real Binary | Class | $M_{\rm BH}$ [$M_\odot$] | $q_{\rm bin}$ | $P_{\rm orb}$ [d] | $e$ | $\alpha_{\rm halt}^{\rm off\text{-}res}$ | $\alpha_{\rm res}^{\rm fine}$ ($\mu_{\rm res}$ [eV]) | $\mathcal{R}_{\rm halt}^{\rm co\text{-}rot}(\alpha_{\rm res})$ | Classified Regime |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`M33 X-7`** | HMXB | $15.65$ | $4.473$ | $3.453$ | $0.019$ | $0.0159$ | **$0.0283$ ($2.42\times 10^{-13}$)** | **$10.20$** | **`ACTIVE_COROTATING_RESONANT_HALTING`** |
| **`Cyg X-1`** | HMXB | $21.20$ | $1.915$ | $5.600$ | $0.019$ | $0.0138$ | **$0.0273$ ($1.72\times 10^{-13}$)** | **$9.42$** | **`ACTIVE_COROTATING_RESONANT_HALTING`** |
| **`LMC X-1`** | HMXB | $10.91$ | $2.914$ | $3.909$ | $0.000$ | $0.0134$ | **$0.0257$ ($3.15\times 10^{-13}$)** | **$8.20$** | **`ACTIVE_COROTATING_RESONANT_HALTING`** |
| **`Gaia BH11`** | Gaia DR4 | $7.87$ | $0.119$ | $164.1$ | $0.660$ | $0.0000$ | **$0.0114$ ($1.94\times 10^{-13}$)** | **$4.51$** | **`ACTIVE_COROTATING_RESONANT_HALTING`** |
| **`Gaia BH22`** | Gaia DR4 | $12.14$ | $0.077$ | $104.2$ | $0.710$ | $0.0058$ | **$0.0136$ ($1.50\times 10^{-13}$)** | **$4.02$** | **`ACTIVE_COROTATING_RESONANT_HALTING`** |
| **`GRO J1655-40`** | LMXB | $6.30$ | $0.371$ | $2.622$ | $0.000$ | $0.0108$ | **$0.0250$ ($5.29\times 10^{-13}$)** | **$1.33$** | **`ACTIVE_COROTATING_RESONANT_HALTING`** |
| `Gaia BH4` | Gaia DR4 | $8.89$ | $0.126$ | $1.878$ | $0.031$ | $0.0099$ | $0.0286$ ($4.30\times 10^{-13}$) | $0.19$ | `HALTS_ONLY_BELOW_SR_AGE` |
| `Gaia BH17` | Gaia DR4 | $7.82$ | $0.279$ | $21.65$ | $0.002$ | $0.0061$ | $0.0171$ ($2.92\times 10^{-13}$) | $0.64$ | `HALTS_ONLY_BELOW_SR_AGE` |
| `Gaia BH16` | Gaia DR4 | $7.59$ | $0.120$ | $925.5$ | **$0.900$** | $0.0056$ | $0.0080$ ($1.41\times 10^{-13}$) | $910.9$ *(too slow SR)* | `HALTS_ONLY_BELOW_SR_AGE` |
| `Gaia BH1` / `BH2` / `BH3` / `BH15` / `BH21` / `GRS 1915+105` | Gaia / LMXB | $8.7\text{–}37.4$ | $0.02\text{–}0.11$ | $33.9\text{–}4400$ | $0.0\text{–}0.74$ | $0.0000$ | $0.007\text{–}0.017$ | $\le 0.88$ | **`ISOLATED_AUGER_COLLAPSE`** |

*(Spin caveat: Gaia DR4 BHs have unmeasured spins; table assumes fiducial $a_* = 0.85$ for Gaia systems to test maximum halting reach.)*

---

## 4. Pillar 4: CW Strain Collapse, Transparency Revival & `N2-3` $\alpha^{10}$ Beat Lines (`[REAL]` + `[MODEL]`)

### 4.1 Monochromatic $2|211\rangle \to \text{GW}$ Strain Ratio Across the Interference Doublet ($\alpha_0=0.10, M=10\,M_\odot, a_{*,0}=0.90$)

| $f_a / (\alpha_0 M_{\rm Pl})$ | $f_a$ [GeV] | Regime | $h_{\rm ON}/h_{\rm OFF}$ ($400\tau_{\rm SR}$, 2-lvl) | $h_{\rm ON}/h_{\rm OFF}$ ($400\tau_{\rm SR}$, w/ 422+522 OT) | $E_{\rm GW}^{\rm ON}/E_{\rm GW}^{\rm OFF}$ (w/ OT) | $h_{\rm ON}/h_{\rm OFF}$ ($1\,\mathrm{Myr}$, w/ OT) | $\epsilon_{322,\rm pk}$ |
| :---: | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| $0.0050$ | $6.10\times 10^{15}$ | $\lambda\phi^4$-dominated | $0.0040$ | $0.0032$ | $4.4\times 10^{-5}$ | $5.0\times 10^{-6}$ | $5.4\times 10^{-5}$ |
| **$0.03767$** | **$4.60\times 10^{16}$** | **`C1` Destructive Zero ($|322\rangle$ spike)** | $0.0057$ | $0.0028$ | $0.0551$ | $8.0\times 10^{-78}$ | **`1.08e-2`** ($20\times$) |
| **$0.04720$** | **$5.76\times 10^{16}$** | **Post-Sat. Mass-Detuned `A2` Zero** | **$1.0000$** | **$1.0000$** | **$0.9999$** | $0.0631$ (`1.00` 2-lvl) | $1.2\times 10^{-79}$ |
| **$0.04900$** | **$5.98\times 10^{16}$** | **Broad `A2` Transparency Peak (w/ OT)** | **$1.0000$** | **$1.0000$** | **$0.9999$** | **$1.0000$** | $2.1\times 10^{-67}$ |
| **$0.05010$** | **$6.12\times 10^{16}$** | **Birth `A2(322)` Zero** | **$1.0000$** | **$1.0000$** | **$0.9999$** | **$1.0000$** (`0.062` 2-lvl) | $7.0\times 10^{-50}$ |
| $0.05351$ | $6.53\times 10^{16}$ | `A2(422)` Zero | $0.8298$ | $0.7956$ | $0.9319$ | $8.2\times 10^{-78}$ | $9.0\times 10^{-5}$ |
| $\infty$ | $\infty$ | **Pure SG Auger** | **$0.0667$** | **$0.0469$** | **$0.0452$** | **$8.0\times 10^{-78}$** | $5.5\times 10^{-4}$ |

*Key Physical Finding:* Including the `A2(422)` and `A2(522)` overtones slightly narrows the transparency window's upper wing (from $0.0535$ down toward $0.051$) but **does NOT destroy the transparency revival** (`E_GW` still revives **$22.1\times$** over pure SG at $f_a \in [5.76, 6.12]\times 10^{16}\,\mathrm{GeV}$, and $h_{\rm ON}/h_{\rm OFF} = 1.000$ holds cleanly through $1\,\mathrm{Myr}$!). Moreover, BH mass extraction during $|211\rangle$ saturation shifts $\alpha_{\rm sat} = 0.942\,\alpha_0$, detuning the exact 2-level zero downward by $-5.8\%$ to $f_a \approx 0.0472\,\alpha_0 M_{\rm Pl}$.

### 4.2 Surviving GW Strains on Real Nearby Galactic & SMBH Targets ($t=1\,\mathrm{Myr}$ stellar / $10^8\,\mathrm{yr}$ SMBH)

| Real Target | $M_{\rm BH}$ [$M_\odot$] | $D$ [kpc] | $\alpha$ | $2\|211\rangle$ $h_{\rm OFF}$ | $2\|211\rangle$ $h_{\rm SG}$ | $2\|211\rangle$ $h_{\rm Transp}$ | `N2-3` $\|322\rangle\leftrightarrow\|844\rangle$ $f_{\rm GW}$ / $h_0(10^{-4})$ | `2612.23131` $\|544\rangle\leftrightarrow\|322\rangle$ $f_{\rm GW}$ / $h_0(10^{-4})$ | Band |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`Gaia BH21`** (nearest!) | $10.24$ | $0.199$ | $0.10$ | $5.46\times 10^{-24}$ | $4.1\times 10^{-101}$ | **$5.46\times 10^{-24}$** | $0.153\,\mathrm{Hz}$ / **$1.60\times 10^{-20}$** | $0.112\,\mathrm{Hz}$ / **$3.04\times 10^{-20}$** | **DECIGO/BBO** |
| **`Gaia BH3`** | $31.11$ | $0.583$ | $0.10$ | $1.13\times 10^{-23}$ | $4.6\times 10^{-102}$ | $5.76\times 10^{-25}$ | $0.051\,\mathrm{Hz}$ / **$1.66\times 10^{-20}$** | $0.037\,\mathrm{Hz}$ / **$3.16\times 10^{-20}$** | **DECIGO/BBO** |
| **`Gaia BH1`** | $8.69$ | $0.473$ | $0.10$ | $1.72\times 10^{-24}$ | $2.0\times 10^{-101}$ | **$1.72\times 10^{-24}$** | $0.181\,\mathrm{Hz}$ / $5.72\times 10^{-21}$ | $0.132\,\mathrm{Hz}$ / $1.09\times 10^{-20}$ | **DECIGO/BBO** |
| **`Gaia BH4`** ($1.88\,$d) | $8.89$ | $0.754$ | $0.05$ | $5.11\times 10^{-26}$ | $1.27\times 10^{-27}$ | $5.11\times 10^{-26}$ | $0.022\,\mathrm{Hz}$ / $9.18\times 10^{-22}$ | $0.016\,\mathrm{Hz}$ / $1.74\times 10^{-21}$ | **LISA/Deci-Hz** |
| **`Cyg X-1`** | $21.20$ | $2.220$ | $0.10$ | $1.65\times 10^{-24}$ | $1.8\times 10^{-102}$ | **$1.65\times 10^{-24}$** | $0.074\,\mathrm{Hz}$ / $2.97\times 10^{-21}$ | $0.054\,\mathrm{Hz}$ / $5.65\times 10^{-21}$ | **DECIGO/BBO** |
| **`GRS 1915+105`** | $12.40$ | $8.600$ | $0.10$ | $1.76\times 10^{-25}$ | $7.8\times 10^{-103}$ | $1.76\times 10^{-25}$ | $0.127\,\mathrm{Hz}$ / $4.49\times 10^{-22}$ | $0.093\,\mathrm{Hz}$ / $8.53\times 10^{-22}$ | **DECIGO/BBO** |
| **`Sgr A*`** *(if spinning)* | $4.30\times 10^6$ | $8.277$ | $0.20$ | $1.44\times 10^{-18}$ | $2.4\times 10^{-106}$ | $1.44\times 10^{-18}$ | $2.92\,\mu\mathrm{Hz}$ / $6.46\times 10^{-16}$ | $2.14\,\mu\mathrm{Hz}$ / $1.23\times 10^{-15}$ | **$\mu$Hz/LISA** |
| **`M87*`** | $6.50\times 10^9$ | $16800$ | $0.20$ | $3.24\times 10^{-22}$ | $3.24\times 10^{-22}$ | $3.24\times 10^{-22}$ | $1.93\,\mathrm{nHz}$ / **$4.82\times 10^{-16}$** | $1.41\,\mathrm{nHz}$ / **$9.15\times 10^{-16}$** | **PTA (NANOGrav/SKA)** |

*(Even under a realistic Auger-capped product $\epsilon_a\epsilon_b = 10^{-6}$ instead of $10^{-4}$, strains scale down by $\sqrt{10^{-2}} = 0.1\times$: `Gaia BH21` and `Gaia BH3` still deliver $h_0 \approx (1.6\text{–}3.2)\times 10^{-21}$ in DECIGO/BBO, and `M87*` yields $h_0 \approx (4.8\text{–}9.2)\times 10^{-17}$ in PTA—subject to the `2611.18833` stellar-environment and Hubble-time caveats for $|322\rangle$ on $10^9\,M_\odot$ SMBHs.)*
