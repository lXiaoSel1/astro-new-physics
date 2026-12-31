# Track A Discovery-Coverage Ledger (2020–2026)

**Track:** Hollow & Transparent Macroscopic Quantum Objects in Gaia DR4  
**Seat:** Seat A1 (Tool & Data Hunter)  
**Date:** 2026-12-30  
**Scope:** 2020–2026 primary arXiv literature (plus 2016–2019 foundational baselines) and frozen local Gaia DR4 datasets (`gaiadr4_VariMicrolensing.csv`, `gaiadr4_BhTwoBodyOrbit.csv`).

---

## 1. Coverage Boundary (Searched vs. Not Searched vs. Unavailable)

- **Searched:**
  1. **Observational Astronomy (Gaia DR4 Dec 2026 + precursors):** Official Gaia DR4 microlensing (`2612.04044`) and dormant BH binary (`2612.04279`) papers, Dec 2026 independent DR4 BH follow-ups (`2612.09953`, `2612.09854`, `2612.23196`, `2612.30798`, `2612.41239`), Gaia astrometric microlensing forecasts (`2609.10705`, `2611.24561`), and sub-$\mu$as astrometric weak lensing (`2608.27557`).
  2. **Particle Phenomenology (Solitons, Extended Lenses, Mirror Stars):** Extended-lens microlensing by Croon et al. (`2002.08962`, `2007.12697`, `2402.00107`), Fujikura et al. (`2109.04283`), Ansari/Bhandari/Verma et al. (`2302.11590`, `2511.21823`), Bai et al. (`1810.04360`, `1812.01427`), Proca Q-shells (`2107.10280`), and mirror stars / dissipative DM (`1909.04071`, `2012.07136`, `2112.05766`, `2311.18086`, `2604.00106`, `2611.03793`).
  3. **GR / Compact Objects:** Horizonless boson-star accretion in Gaia BH1 (`2504.09521`), retrograde periastron precession around Gaia BH1/BH2 (`2509.13319`), oscillating boson star lensing (`2511.19606`), and ultra-compact rotating boson stars (`2404.03853`).
  4. **Condensed-Matter / BEC Analogues:** 3D dark spherical shell solitons in Bose-Einstein condensates (`1601.02176`) for shell stability vs. snake/vortex-cage instability.
  5. **Nonlinear PDEs & Soliton Stability:** Nonrelativistic $\ell$-boson star radial linear stability (`2302.00717`) and gravitating/compact $\mathbb{C}P^N$ Skyrme–Faddeev Q-balls & Q-shells (`1812.08363`, `2201.09239`, `2602.15276`).
  6. **Frozen Local Gaia DR4 Data:** Full audit of `gaiadr4_VariMicrolensing.csv` (1,360 × 70) and `gaiadr4_BhTwoBodyOrbit.csv` (126 × 75) via `audit_gaia_dr4.py`.
- **Not Searched:**
  - Full PDF/LaTeX text of Dec 2026 preprints beyond verified arXiv metadata/abstracts.
  - Non-arXiv proprietary microlensing light-curve repositories (OGLE-IV, KMTNet, MOA raw epoch data) and private LAMOST DR12 spectra.
- **Unavailable Locally:**
  - Gaia DR4 epoch-level photometry, epoch astrometry, and RVS epoch radial-velocity time series (frozen CSVs contain catalog-level orbital/Paczyński fit summaries only).

---

## 2. Literature Matrix by Field

### 2.1 Gaia DR4 Primary Releases & Follow-Ups (Observational Astronomy)

| arXiv ID & Date | Authors | Title | Exact Assumptions | Relevance / Gap to Track A |
|---|---|---|---|---|
| [2612.04044](https://arxiv.org/abs/2612.04044) (2026-12) | Ł. Wyrzykowski et al. (Gaia Collab.) | *Gaia Data Release 4. Microlensing events from all over the sky with photometry, astrometry, and lens masses* | Fits 1,360 candidates strictly with point-lens `paczynski0/1/2/3` models; 336 reliable $\theta_E$, 192 mass posteriors (8 BD, 17 NS, 11 BH). | **Gap:** No extended/hollow/shell lens templates tested on the 26 events failing all point-lens models (`chi2/dof > 2`) or negative-$\theta_E$/mirror-branch fits. |
| [2612.04279](https://arxiv.org/abs/2612.04279) (2026-12) | Gaia Collab. (T. Mazeh, P. Panuzzo, K. El-Badry et al.) | *Gaia Data Release 4: Dormant black holes discovered in binaries* | Models 126 systems (26 conf=1, 29 conf=2, 71 conf=3) as point-mass Keplerian two-body orbits; excess motion absorbed into `astrometric_jitter`, `tuwe`, `gof`, `fluxratio`. | **Gap:** Does not test horizonless extended/hollow dark companions or non-Keplerian precession in conf=1 anomalies (`Gaia-BH4`, `BH21`, `BH8`, `BH9`, `BH19`) or conf=2/3 mass-gap systems. |
| [2612.09953](https://arxiv.org/abs/2612.09953) (2026-12) | Q.-Y. An, Z.-X. Zhang, J. Zhou, H.-B. Liu, J. Zhuang, W.-M. Gu | *Reassessing Gaia DR4 Dormant Black Hole Candidates with Independent Radial Velocities and Stellar Characterization* | Validates DR4 `bh_two_body_orbit` using Gaia RVS RVs and optical spectra; corrects photocentric dilution and Ca II–Paschen blends. | Assumes point-mass Keplerian companion; dark-sector extended mimickers untested. |
| [2612.09854](https://arxiv.org/abs/2612.09854) (2026-12) | S. Qi, X. Wang, T. Yi, W.-m. Gu, Z.-x. Zhang | *Mapping the Gaia DR4 Black Hole Candidates with LAMOST Spectroscopic Observations* | Joint astrometric-spectroscopic Keplerian fits (e.g., Gaia BH6 sdO star, Gaia-BHOI-027 lower-mass companion). | Point-mass Keplerian hypothesis only. |
| [2612.30798](https://arxiv.org/abs/2612.30798) (2026-12) | K. El-Badry et al. | *OpenOrbit: Four million binaries and 45 black hole candidates from Gaia DR4 astrometry* | Independent open-source Keplerian orbital solver on DR4 epoch astrometry. | Excludes non-Keplerian/extended-potential orbits by construction. |
| [2612.41239](https://arxiv.org/abs/2612.41239) (2026-12) | K. El-Badry et al. | *Twelve long-period black hole binaries from Gaia DR4 and archival astrometry* | Joint DR4 + archival imaging ($P = 4.5$–$26\,\text{yr}$); BH–WD binaries and 32–41 $M_\odot$ halo BHs. | Long baselines ideal for secular precession tests, not yet tested for extended DM/boson shells. |
| [2612.23196](https://arxiv.org/abs/2612.23196) (2026-12) | Z. Li | *A Mass-Gap Black Hole Candidate in a 63-Day Binary Identified with Gaia DR4* | Point-mass compact remnant interpretation of a 63-day mass-gap candidate. | Mass-gap objects ($2.5$–$5\,M_\odot$) are prime horizonless boson-star/Q-shell/mirror-star mimickers. |
| [2611.24561](https://arxiv.org/abs/2611.24561) (2026-11) | M. Wicker, Ł. Wyrzykowski, M. Hundertmark, K. Kruszyńska et al. | *Gaia Science Alerts microlensing events with mass estimates verifiable in Gaia Data Release 4* | Point-lens photometric + astrometric mass estimation for GSA alerts. | Point-lens geometry only. |
| [2609.10705](https://arxiv.org/abs/2609.10705) (2026-09) | Z. Kaczmarek, D. Sweeney, Ł. Wyrzykowski, U. Bastian | *Predictions for astrometric microlensing in Gaia* | Galactic simulation of point-mass compact remnants (`astromet`). | Point-lens population only. |
| [2608.27557](https://arxiv.org/abs/2608.27557) (2026-08) | K. Van Tilburg, D. E. Kaplan | *Discovering Substellar Dark Matter Halos with Astrometric Weak Lensing of Multiply Imaged Quasars* | Sub-$\mu$as ($0.1$–$1\,\mu\text{as}$) astrometric weak lensing of multiply imaged quasars. | Future sub-$\mu$as extragalactic quasar regime, not Gaia DR4 Galactic stars. |

### 2.2 Microlensing of Extended Macroscopic Dark Objects & Mirror Stars (Particle Pheno)

| arXiv ID & Date | Authors | Title | Exact Assumptions | Relevance / Gap to Track A |
|---|---|---|---|---|
| [2511.21823](https://arxiv.org/abs/2511.21823) (2025-11) | L. S. Bhandari, V. Rentala, A. M. Thalapillil, H. Verma | *Probing Exotic Astrophysical Dark objects through Astrometric Microlensing from Gaia* | Solid-core Q-balls and ground-state boson stars ($M \sim 1$–$10\,M_\odot$, $R \lesssim 10\,\text{AU}$); Gaia DR3-era 10-yr forecast ($\sim 6000$ events, $f_{\text{DM}} \le 10^{-3}$). | **Closest precursor, key gap:** Uses solid-core profiles (not hollow Q-shells / $\ell$-boson shells) and pre-dates actual Gaia DR4 `VariMicrolensing` residuals. |
| [2402.00107](https://arxiv.org/abs/2402.00107) (2024-02) | M. Crispim Romão, D. Croon | *Microlensing signatures of extended dark objects using machine learning* | Photometric-only (`MicroLIA`) classification of boson stars and NFW/axion subhalos ($0.8 \lesssim r/r_E \lesssim 3$). | No astrometric centroid jumps; monotonic core density profiles only. |
| [2302.11590](https://arxiv.org/abs/2302.11590) (2023-02) | A. Ansari, L. S. Bhandari, A. M. Thalapillil | *Q-balls in the sky* | Solid-core Q-balls beyond thin-wall limit; photometric bounds from EROS-2, OGLE-IV, Subaru-HSC. | No hollow Q-shells; no Gaia DR4 astrometry. |
| [2109.04283](https://arxiv.org/abs/2109.04283) (2021-09) | K. Fujikura, M. P. Hertzberg, E. D. Schiappacasse, M. Yamaguchi | *Microlensing constraints on axion stars including finite lens and source size effects* | Nodeless ground-state axion stars; photometric surveys with finite-source + finite-lens effects. | Ground-state solid cores only; no Gaia DR4 astrometric lensing. |
| [2007.12697](https://arxiv.org/abs/2007.12697) (2020-07) | D. Croon, D. McKeen, N. Raj, Z. Wang | *Subaru through a different lens: microlensing by extended dark matter structures* | Subaru-HSC M31 photometric bounds on asteroid-to-Earth-mass NFW subhalos and boson stars. | Low-mass photometric regime; centrally peaked profiles. |
| [2002.08962](https://arxiv.org/abs/2002.08962) (2020-02) | D. Croon, D. McKeen, N. Raj | *Gravitational microlensing by dark matter in extended structures* | Foundational extended-lens magnification framework for EROS-2 / OGLE-IV (boson stars, NFW). | Photometric-only; monotonic density profiles. |
| [1810.04360](https://arxiv.org/abs/1810.04360) (2018-10) | Y. Bai, A. J. Long, S. Lu | *Dark Quark Nuggets* | Uniform nuclear-density composite nuggets constrained via compact microlensing (cf. Bai & Orlofsky `1812.01427`). | High-density opaque/compact nuggets, not transparent AU-scale hollow shells. |
| [2012.07136](https://arxiv.org/abs/2012.07136) (2020-12) | H. Winch, J. Setford, J. Bovy, D. Curtin | *Using LSST Microlensing to Constrain Dark Compact Objects in Spherical and Disk Configurations* | Point-lens microlensing event-rate forecasts for mirror stars / dark disks in LSST. | Treats mirror stars as point lenses for LSST rates rather than Gaia DR4 anomalies. |
| [2112.05766](https://arxiv.org/abs/2112.05766) (2021-12) | A. Howe, J. Setford, D. Curtin et al. | *How to search for Mirror Stars with Gaia* | Searches isolated stars in Gaia HR diagram for faint optical/IR emission from captured baryon nuggets via kinetic mixing (see also `2311.18086`, `2604.00106`). | Focuses on single isolated mirror stars; if in a DR4 binary, a mirror star's faint nugget yields small nonzero `fluxratio` (cf. `Gaia-BH8` 0.228, `Gaia-BHOI-075` 0.308). |
| [2611.03793](https://arxiv.org/abs/2611.03793) (2026-11) | B. Bhalla, D. Dunsky, A. Ghalsasi, B. V. Lehmann, J. Lodman, K. Sinha | *Gaia's dark partners: A new signature of dissipative dark matter* | Dynamical exchange of dissipative DM compact objects into wide binaries matching Gaia BH1/BH2/BH3. | Point-like dark partners for population rates; ignores DR4 `astrometric_jitter` and `fluxratio`. |

### 2.3 Boson Stars & Dark Companions Mimicking Dormant BHs (GR / Compact Objects)

| arXiv ID & Date | Authors | Title | Exact Assumptions | Relevance / Gap to Track A |
|---|---|---|---|---|
| [2504.09521](https://arxiv.org/abs/2504.09521) (2025-04) | P. Passos, H. R. Olivares-Sánchez, J. A. Font, A. Onofre | *Observing boson stars in binary systems: The case of Gaia BH1* | Bondi-Michel ISM gas accretion onto horizonless boson star vs. Schwarzschild BH in Gaia BH1 only. | Single system (BH1) and X-ray accretion focus; neglects DR4 orbital jitter/fluxratio/precession across 126 binaries. |
| [2509.13319](https://arxiv.org/abs/2509.13319) (2025-09) | N. P. Branco, R. Z. Ferreira, J. G. Rosa, R. Vicente | *Constraints on Dark Matter Structures around Gaia Black Holes* | Retrograde apsidal precession induced by enclosed extended DM clouds/spikes/boson-like structures in Gaia BH1 & BH2. | Pre-DR4 (BH1/BH2 only); does not evaluate hollow/shell potentials or DR4 short-period/high-eccentricity/high-jitter systems (`Gaia-BH4`, `BH16`, `BH21`, `BH9`). |
| [2511.19606](https://arxiv.org/abs/2511.19606) (2025-11) | X.-Y. Yang, T. Chen, R.-G. Cai | *Periodic Gravitational Lensing with Oscillating Boson Stars* | Real-scalar oscillatons with time-periodic radial caustics producing periodic photometric + astrometric signatures. | Unchecked against long-timescale ($t_E > 100\,\text{d}$) high-$\chi^2$ Gaia DR4 events. |
| [2404.03853](https://arxiv.org/abs/2404.03853) (2024-04) | N. Sukhov | *A survey of ultra-compact rotating boson star spacetimes* | Solitonic rotating boson stars (toroidal/shell-like energy density) with light rings. | Strong-field EHT/GW regime, not weak-field Gaia lensing or binaries. |

### 2.4 Hollow/Shell Solitons, Stability & Analogues (Particle Theory, Nonlinear PDEs, BECs)

| arXiv ID & Date | Authors | Title | Exact Assumptions | Relevance / Gap to Track A |
|---|---|---|---|---|
| [2107.10280](https://arxiv.org/abs/2107.10280) (2021-07) | J. Heeck, A. Rajaraman, R. Riley, C. B. Verhaaren | *Proca Q-balls and Q-shells* | $U(1)$ scalar coupled to massive Proca vector field; Proca repulsion hollows out core into stable **Q-shells** with macroscopic/unbounded radii. | Pure field theory; lensing deflection & binary-orbit observables never derived. |
| [1812.08363](https://arxiv.org/abs/1812.08363) (2018-12) & [2602.15276](https://arxiv.org/abs/2602.15276) (2026-02) | P. Klimas, N. Sawado et al.; E. L. Colaço, P. Klimas, L. R. Livramento, N. Sawado, S. Yanai | *Gravitating compact Q-ball and Q-shell solutions in the $\mathbb{C}P^N$ nonlinear sigma model* & *Compact Q-balls and Q-shells within a $\mathbb{C}P^N$ Skyrme-Faddeev type model* | Self-gravitating compact-support hollow Q-shells (can also harbor central BHs); sharp inner and outer radial boundaries. | Compact-support hollow shells naturally generate **two** critical radii (inner + outer caustics) in gravitational lensing—completely untested! |
| [2302.00717](https://arxiv.org/abs/2302.00717) (2023-02) | A. A. Roque, E. Chávez Nambo, O. Sarbach | *On the radial linear stability of nonrelativistic $\ell$-boson stars* | Multi-state Schrödinger–Poisson $\ell$-boson stars; $\ell > 0$ modes vanish at $r=0$, forming radially stable hollow/shell mass profiles. | Provides a rigorous, radially stable self-gravitating hollow boson shell PDE foundation, unbridged to Gaia observables. |
| [1601.02176](https://arxiv.org/abs/1601.02176) (2016-01) | W. Wang, P. G. Kevrekidis, R. Carretero-González, D. J. Frantzeskakis | *Dark spherical shell solitons in three-dimensional Bose-Einstein condensates: Existence, stability and dynamics* | 3D Gross–Pitaevskii BEC analogue: naive single-component hollow spherical shells suffer snake/azimuthal instabilities and decay into vortex cages unless stabilized by trapping or multi-component filling. | **Critical physical constraint:** Any realistic hollow astrophysical object must rely on a proven stabilization mechanism (Proca repulsion, $\ell>0$ angular-momentum multiplicity, Skyrme–Faddeev terms, or multi-component core), not an unstable ad hoc thin shell. |

---

## 3. Where the Genuine Open Gaps Sit (Actionable for Track A)

1. **GAP-1 (Hollow-Lens Microlensing on Gaia DR4 `VariMicrolensing`):**  
   Existing extended-lens microlensing studies (`2002.08962`, `2109.04283`, `2302.11590`, `2402.00107`, `2511.21823`) exclusively analyze *centrally peaked/solid-core* objects and pre-date DR4, while Gaia DR4 (`2612.04044`) fits ONLY point-lens `paczynski0/1/2/3` models. Hollow shells (Proca Q-shells, $\mathbb{C}P^N$ compact Q-shells, $\ell$-boson shells) have *zero enclosed mass inside the inner cavity* ($R_{\text{in}}$), yielding a flat zero-deflection interior plateau, two radial caustics (inner/outer shell walls), suppressed/inverted central magnification, and anomalous/negative-branch `paczynski3` $\theta_E$ fits. Our audit found **26 events failing all photometric point-lens models at $\chi^2/\text{dof} > 2.0$** (15 at $> 5.0$), including bright, well-sampled, chromatic-blending or small-$u_0$/long-$t_E$ events like `2032454944878107008` ($g_0=15.61, t_E=449\,\text{d}, p_1\chi^2/\text{dof}=141.5, \theta_E=1.769\,\text{mas}$), `4041524608770222592` ($p_1=11.65, p_3=134.58, \theta_E=10.257\,\text{mas}$), and `4043708582491325184` ($g_0=15.61, t_E=535.6\,\text{d}, \theta_E=0.540\,\text{mas}$).

2. **GAP-2 (Hollow / Transparent Mimickers in Gaia DR4 `BhTwoBodyOrbit`):**  
   Neither `2504.09521` (BH1 accretion) nor `2509.13319` (BH1/BH2 retrograde precession) nor `2612.04279` / `2612.09953` / `2612.09854` has tested hollow/shell dark companions or mirror stars against the 126 DR4 binary solutions. Our audit isolates concrete, testable DR4 anomalies:
   - **High-jitter / high-GOF / short-period conf=1 systems:** `Gaia-BH4` ($P=1.88\,\text{d}$, $m_2=8.29\,M_\odot$, $\text{gof}=7.89$), `Gaia-BH21` (WD primary $m_1=0.37$, $m_2=10.24\,M_\odot$, `astrometric_jitter = 0.307 mas`), `Gaia-BH9` (`jitter = 0.102 mas`), `Gaia-BH19` (`jitter = 0.080 mas`).
   - **Nonzero `fluxratio` in conf=1/2:** `Gaia-BH8` (`fluxratio = 0.228`), `Gaia-BH15` (`0.056`), `Gaia-BHOI-075` (`0.308`), `Gaia-BH1` (`-0.101`, unphysical negative fit), `Gaia-BHOI-027` (`-0.231`). Positive `fluxratio` directly tests mirror-star nuggets (`2604.00106`) or transparent/partially luminous cores!
   - **Mass-gap ($m_2 < 5\,M_\odot$) conf=2/3 systems:** `Gaia-BHOI-099` ($2.67\,M_\odot$), `Gaia-BHOI-027` ($3.65\,M_\odot$), `Gaia-BHOI-123` ($4.46\,M_\odot$), plus 18 conf=3 mass-gap systems.

3. **GAP-3 (Stability-to-Observable Bridge):**  
   Condensed-matter BEC analogues (`1601.02176`) and nonlinear PDE studies (`2107.10280`, `2302.00717`, `2602.15276`) demonstrate that dynamically stable hollow shells require Proca repulsion, $\ell>0$ angular-momentum multiplicity, or higher-derivative/multi-component stabilization. Mapping *only* those physically stable hollow radial profiles into exact deflection $\alpha(b)$ and binary-orbit gravitational potential $\Phi(r)$ is an open, high-impact theoretical-to-observational bridge for Seats A2–A5.
