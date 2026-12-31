# Track B Discovery-Coverage Ledger (2020–2026 + Key Foundations)

- **Seat:** B1 (Tool & Data Hunter)
- **Date:** 2026-12-30
- **Companion JSON:** `coverage_ledger.json`
- **Scope:** Adjacent-field discovery scan for *Sub-Critical Tidal Bosenova & Periodic Burst Trains + CHIME Cat 2* across four pillars: (1) axion/boson star bosenova & remnants, (2) tidal disruption/compression/parametric resonance in compact binaries, (3) axion-NS/magnetar FRB engines & CHIME episodic repeaters, and (4) cold-atom BEC & nonlinear PDE analogues.

---

## 1. Central Novelty & Saturation Verdict

**Did anyone already publish sub-critical tidal bosenova burst trains? NO.**

Across 2020–2026 arXiv literature:
1. **Repeated-bosenova papers** (Maseizik et al. `2410.13082`, Wang & Gao `2508.14535`, Gómez Gómez & Eby `2610.20507`) rely exclusively on **slow secular mass accretion or superradiant growth** to push a subcritical remnant back above $M_{\rm crit}$. None invoke external tidal compression or tidal parametric resonance.
2. **Tidal-compression / disruption papers** consider either **single-pass plunges** with total tidal disruption (Bai, Du & Hamada `2109.01222`; Clough, Dietrich & Niemeyer `1808.04668`), **halo tidal stripping** where attractive self-interactions slow disruption without checking collapse (Glennon et al. `2205.10336`), **static linear Love numbers** (Chen et al. `2311.11830`; Zhao et al. `2607.27587`), or **BH-bound superradiant Kerr clouds** undergoing inspiral level transitions (e.g., `2408.08349`, `2607.14627`).
3. **Axion-star FRB papers** (Buckley et al. `2004.06486`, Di `2311.06860`) explicitly model **one-off / non-repeating FRBs** from single collisions or supercritical collapse.
4. **Cold-atom BEC experiments & GPE PDE theory** (`cond-mat/0105019`, `0710.5921`, `1703.04662`, `2012.02391`) *do* demonstrate both (i) oscillating subcritical remnants after partial bosenova and (ii) Mathieu parametric resonance driving subcritical condensates into instability/trains—providing the missing dynamical bridge to Gross-Pitaevskii-Poisson (GPP) axion stars.

---

## 2. Coverage Accounting (Searched vs. Not Searched vs. Unavailable)

| Status | Domain / Source | Notes |
|---|---|---|
| **Searched** | arXiv (via Google-grounded `search_web` targeting `arxiv.org`, `aps.org`, `nih.gov`) | 2020–2026 papers + pre-2020 BEC/FRB baselines across all 4 pillars; verified arXiv IDs, server dates, titles, authors, and abstract-level assumptions. |
| **Searched (Local)** | `d:\AIForMath\projects\astro-new-physics\data\chimefrbcat2.csv` | Full programmatic audit via `audit_chime.py` (results in `chime_audit.md`). |
| **Not Searched** | Full-text PDF equations of 2025–2026 preprints | Only titles, server dates, authors, and grounded summaries/abstracts inspected in Wave 1; full PDE/metric derivations in `2408.08349`, `2508.14535`, `2604.06312`, `2610.33549` are deferred to Wave 2 if needed. |
| **Not Searched** | Non-arXiv theses, proceedings, magnetar-only FRB clustering literature | Magnetar crust/starquake clustering models are out of scope for the DM mechanism scan, though noted as the competing astrophysical null hypothesis for FRB 20210601A. |
| **Unavailable** | Direct programmatic `export.arxiv.org/api/query` XML retrieval | Timed out (`TimeoutError: The read operation timed out`) from the local Windows shell; mitigated by targeted `arxiv.org` web queries. |

---

## 3. Literature Inventory by Pillar

### Pillar 1: Axion Star / Boson Star Bosenova, Remnants & Repeated Bursts

| arXiv ID / URL | Server Date (Pub) | Authors | Title | Exact Assumptions | Relevance & Gap |
|---|---|---|---|---|---|
| [`1609.03611`](https://arxiv.org/abs/1609.03611) | 2016-09 (PRL 2017) | D. G. Levkov, A. G. Panin, I. I. Tkachev | *Relativistic axions from collapsing Bose stars* | Isolated spherical Bose star above $M_{\rm crit}$ with attractive $\phi^4$ interaction; no external tide. | Foundational single bosenova; no external periodic trigger. |
| [`2104.00962`](https://arxiv.org/abs/2104.00962) | 2021-04 (PRD 104, 023504) | A. S. Dmitriev, D. G. Levkov, A. G. Panin, E. K. Pushnaya, I. I. Tkachev | *Instability of rotating Bose stars* | Isolated rotating Bose stars ($L \neq 0$); attractive vs non-interacting limits. | Relevant if tidal torque transfers angular momentum to remnant. |
| [`2109.05481`](https://arxiv.org/abs/2109.05481) | 2021-09 (IJMPD 30, 2130006) | Luca Visinelli | *Boson stars and oscillatons: A review* | Comprehensive taxonomy of dilute/dense/oscillon/Proca branches & stability bounds. | Baseline $M_{\rm crit}, R$ scalings; no tidal driving. |
| [`2211.13237`](https://arxiv.org/abs/2211.13237) | 2022-11 (PRD 107, 103503) | Pierre-Henri Chavanis | *Maximum mass of relativistic self-gravitating BECs with repulsive or attractive $\|\varphi\|^4$ self-interaction* | Static spherically symmetric GR equilibria with quartic self-interaction. | Static stability boundary; no time-dependent forcing. |
| [`2305.01005`](https://arxiv.org/abs/2305.01005) | 2023-05 (PRL 132, 091001, 2024) | A. S. Dmitriev, D. G. Levkov, A. G. Panin, I. I. Tkachev | *Self-similar growth of Bose stars* | Isolated Bose star condensing from ambient virialized boson gas via kinetic gravitational scattering. | Secular growth timescale only; no external compact-object field. |
| [`2410.13082`](https://arxiv.org/abs/2410.13082) | 2024-10-16 (PRD 111, 063017, 2025) | D. Maseizik, J. Eby, H. Seong, G. Sigl | *Detectability of accretion-induced bosenovae in the Milky Way* | Axion stars inside Milky Way miniclusters growing via ambient host accretion past $M_{\rm crit}$ (up to $\sim 10^{13}$ events/galaxy). | Accretion-induced repeated collapses; no tidal trigger or fast burst trains. |
| [`2508.14535`](https://arxiv.org/abs/2508.14535) | 2025-08-20 (v2 2026-04-18; Phys. Dark Univ. 52, 102290) | Zihang Wang, Yu Gao | *Axion Star Bosenova in Axion Miniclusters* | Dilute axion star in isolated minicluster accreting via gravity + self-interaction; leaves subcritical remnant that regrows. | Explicitly models subcritical remnant + regrowth, but wait time is slow accretion, not orbital/tidal resonance. |
| [`2509.02694`](https://arxiv.org/abs/2509.02694) | 2025-09 (PRD 112, 123533) | A. S. Dmitriev, D. G. Levkov, A. G. Panin, I. I. Tkachev | *Self-similar kinetics for gravitational Bose-Einstein condensation* | Homogeneous overpopulated boson gas kinetic condensation. | Kinetic growth framework; no external tide. |
| [`2610.20507`](https://arxiv.org/abs/2610.20507) | 2026-10-14 | Samuel Gómez Gómez, Joshua Eby | *Can bosenovae deplete the galactic dark matter?* | Repeated bosenova cycles in halo boson stars and stellar gravitational atoms regrowing via accretion/superradiance. | Bounds global DM depletion; cycles driven by accretion/superradiance, not tidal burst trains. |
| [`2610.33549`](https://arxiv.org/abs/2610.33549) | 2026-10-24 | F. V. Kusmartsev, J. J. F. Beek, J. C. M. Hughes | *Catastrophe Structure and Stability of Axion Stars* | Static spherical Einstein-Klein-Gordon with full cosine potential; fold-catastrophe classification. | Maps static fold bifurcation; invites non-static periodic forcing across the fold. |

### Pillar 2: Tidal Disruption vs. Compression & Parametric Resonance in Binaries

| arXiv ID / URL | Server Date (Pub) | Authors | Title | Exact Assumptions | Relevance & Gap |
|---|---|---|---|---|---|
| [`1808.04668`](https://arxiv.org/abs/1808.04668) | 2018-08-14 | K. Clough, T. Dietrich, J. C. Niemeyer | *Axion star collisions with black holes and neutron stars in full 3D numerical relativity* | Head-on relativistic collision of compact axion star with BH/NS. | Single impact/merger; no subcritical repeated orbit. |
| [`2109.01222`](https://arxiv.org/abs/2109.01222) | 2021-09-02 | Yang Bai, Xiaolong Du, Yuta Hamada | *Diluted Axion Star Collisions with Neutron Stars* | SPH + semi-analytic plunge of diluted axion star into NS; longitudinal stretch + **transverse tidal compression** + total disruption. | Proves transverse tidal compression enhances density near NS, but assumes single-pass destruction. |
| [`2205.10336`](https://arxiv.org/abs/2205.10336) | 2022-05 (PRD 2022) | Noah Glennon et al. | *Tidal disruption of solitons in self-interacting ultralight axion dark matter* | ULA soliton orbiting host halo potential; compares repulsive vs attractive $\phi^4$ disruption timescales. | Shows **attractive self-interaction decelerates tidal disruption**. Did NOT test bosenova collapse instead of stripping! |
| [`2303.04089`](https://arxiv.org/abs/2303.04089) | 2023-03 (PRD 2023) | Robin Fynn Diedrichs et al. | *Tidal Deformability of Fermion-Boson Stars: Neutron Stars Admixed with Ultra-Light Dark Matter* | Static admixed NS + scalar DM equilibria. | Static tidal deformability only. |
| [`2311.11830`](https://arxiv.org/abs/2311.11830) | 2023-11 | J.-R. Chen, S.-X. Sun, L.-X. Huang, Y.-Q. Wang | *Tidal Love numbers of Axion stars* | Linear static electric/magnetic quadrupolar perturbations on spherical axion stars. | Linear response only; misses nonlinear compression/resonance. |
| [`2408.08349`](https://arxiv.org/abs/2408.08349) | 2024-08 | (arXiv:2408.08349 authors) | *Self-interacting axion clouds around rotating black holes in binary systems* | Superradiant axion cloud bound to Kerr BH in binary inspiral with $\phi^4$ + tidal transitions; notes bosenova instability possible. | BH-bound superradiant cloud during secular inspiral, NOT self-gravitating subcritical axion star burst train. |
| [`2512.15242`](https://arxiv.org/abs/2512.15242) | 2025-12 (PRD) | Bo-Xuan Ge et al. | *Massive boson stars: Stability and GW emission in head-on mergers* | Quartic massive boson star head-on mergers in 3D NR. | Repulsive/massive quartic mergers; no attractive bosenova. |
| [`2604.06312`](https://arxiv.org/abs/2604.06312) | 2026-04 (PRD) | G. A. Marks, S. J. Staelens, U. Sperhake | *Black Hole-Boson Star Binaries: Gravitational Wave Signals and Tidal Disruption* | Full 3D NR of BH-boson star binaries; self-interaction suppresses tidal disruption. | Confirms self-interaction aids survival against disruption in binaries; does not test attractive bosenova trains. |
| [`2607.14627`](https://arxiv.org/abs/2607.14627) | 2026-07-16 | (arXiv:2607.14627 author) | *Relativistic Tidal Transitions of Saturated Kerr Boson Clouds* | Exact Kerr quasibound clouds ($\|211\rangle, \|322\rangle, \|433\rangle$) under $\Delta m = -2$ quadrupolar tide. | Kerr superradiant cloud level transitions, not self-gravitating axion star collapse. |
| [`2607.27587`](https://arxiv.org/abs/2607.27587) | 2026-07 | Xin-Lei Zhao et al. | *Tidal Love numbers of multi-state Boson stars* | Static linear quadrupolar perturbations of multi-state complex scalar boson stars. | Linear static response only. |

### Pillar 3: Axion-NS/Magnetar FRB Engines & CHIME Episodic Repeaters

| arXiv ID / URL | Server Date (Pub) | Authors | Title | Exact Assumptions | Relevance & Gap |
|---|---|---|---|---|---|
| [`1609.01694`](https://arxiv.org/abs/1609.01694) | 2016-09-06 | Stuart Raby | *Axion star collisions with Neutron stars and Fast Radio Bursts* | Dilute axion star hitting magnetar induces electric dipole radiation. | Single collision event. |
| [`2004.05179`](https://arxiv.org/abs/2004.05179) | 2020-04 | D. G. Levkov, A. G. Panin, I. I. Tkachev | *Radio-emission of axion stars* | Parametric instability of axion star into radio photons ($g_{a\gamma\gamma}$); requires dense/supercritical state. | Key radio emission physics once collapse/compression raises density. |
| [`2004.06486`](https://arxiv.org/abs/2004.06486) | 2020-04-14 (PRD 103, 043015) | J. H. Buckley, P. S. Bhupal Dev, F. Ferrer, F. P. Huang | *Fast radio bursts from axion stars moving through pulsar magnetospheres* | Axion star traversing pulsar magnetosphere converts resonantly at $\omega_p = m_a$. | Requires magnetosphere crossing; single-pass burst. |
| [`2302.11645`](https://arxiv.org/abs/2302.11645) | 2023-02-22 | Anirudh Prabhu | *Axion-mediated Transport of Fast Radio Bursts Originating in Inner Magnetospheres of Magnetars* | Magnetar-origin radio burst converts to axions & back to escape plasma. | Photon-transport helper for magnetar FRBs, not bosenova engine. |
| [`2311.06860`](https://arxiv.org/abs/2311.06860) | 2023-11 (rev 2024-03) | Haoran Di | *Stimulated decay of collapsing axion stars and fast radio bursts* | Supercritical axion star collapse triggers Bose-enhanced stimulated decay $a\to 2\gamma$ ($L \sim 1.6\times 10^{42}$ erg/s, ms–0.1 s). | Explicitly targets **non-repeating FRBs** from isolated collapse; no tidal/periodic repeater train. |
| [`2411.18378`](https://arxiv.org/abs/2411.18378) | 2024-11 (rev 2025) | H. Di, Z. Yi, H. Shi, Y. Gong | *Detecting dilute axion stars constrained by fast radio bursts in the Solar System via stimulated decay* | Parameter space anchored to `2311.06860`. | Inherits non-repeating collapse assumption. |
| [`2501.07176`](https://arxiv.org/abs/2501.07176) | 2025-01-13 | J. T. Acuña, K.-Y. Chou, P.-Y. Tseng | *Constraints on extended axion structures from the lensing of fast radio bursts* | Lensing of FRBs by extended axion stars. | Propagation constraint, not burst engine. |
| [`2601.09399`](https://arxiv.org/abs/2601.09399) | 2026-01 | CHIME/FRB Collaboration | *The Second CHIME/FRB Catalog of Fast Radio Bursts* | 4,539 bursts (3,641 sources; 981 bursts from 83 repeaters), 2018-07-25 to 2023-09-15. | Primary local dataset (`chimefrbcat2.csv`). |
| [`2610.31365`](https://arxiv.org/abs/2610.31365) | 2026-10-22 | R. Mckinven et al. (CHIME/FRB) | *FRB 20210601A: Extreme Temporal Clustering in a Repeating Fast Radio Burst Source as Evidence for a Hidden Class of Episodic Repeaters* | 9 bursts in 106.5 s (sidelobe transit), silent across ~320 hr / 7 yr. | Direct empirical benchmark for episodic ~100 s burst trains. |

### Pillar 4: Cold-Atom BEC Analogues ($^{85}\text{Rb}$ / $^7\text{Li}$) & Nonlinear PDEs

| arXiv ID / URL | Server Date (Pub) | Authors | Title | Exact Assumptions | Relevance & Gap |
|---|---|---|---|---|---|
| [`cond-mat/0105019`](https://arxiv.org/abs/cond-mat/0105019) | 2001-05 (Nature 412, 295) | E. A. Donley et al. (JILA) | *Dynamics of collapsing and exploding Bose-Einstein condensates* | $^{85}\text{Rb}$ harmonic trap quenched to attractive $a_s < 0$ via Feshbach resonance. | Experimental proof that bosenova leaves an **oscillating subcritical remnant**. |
| [`0710.5921`](https://arxiv.org/abs/0710.5921) | 2007-10-31 (PRA 76, 063609) | A. I. Nicolin, R. Carretero-González, P. G. Kevrekidis et al. | *Faraday waves in Bose-Einstein condensates* | 1D/cigar GPE with time-periodic modulation mapped to Mathieu instability. | Direct mathematical analogue for time-periodic tidal driving of GPP. |
| [`1703.04662`](https://arxiv.org/abs/1703.04662) | 2017-03-14 (Science 356, 422) | J. H. V. Nguyen, D. Luo, R. G. Hulet | *Formation of matter-wave soliton trains by modulational instability* | $^7\text{Li}$ waveguide BEC quenched to attractive regime -> soliton train. | Shows attractive nonlinearity + anisotropic trap breaks up into pulse trains. |
| [`2012.02391`](https://arxiv.org/abs/2012.02391) | 2020-12-04 (rev 2021-02) | K. Okazaki, J. Han, M. Tsubota | *Faraday waves in Bose-Einstein condensate: From instability to destabilization dynamics* | $^7\text{Li}$ pancake BEC under periodic Feshbach driving -> nonlinear destabilization. | Tracks parametric resonance into nonlinear collapse/turbulence in GPE without gravity. |
| [`2202.07446`](https://arxiv.org/abs/2202.07446) | 2022-02 | (arXiv:2202.07446 authors) | *Solutions of Gross-Pitaevskii Equation with Periodic Potential in Dimension Three* | 3D GPE with spatially periodic potential; non-resonant solution theory. | PDE existence context; lacks time-periodic quadratic tidal potential + Poisson self-gravity. |

---

## 4. Genuine Open Gaps & Concrete Questions for Seats B2–B6

1. **GAP-1 (Dynamical Trigger & PDE Mechanism):** Can a *subcritical* ($M < M_{\rm crit}$) self-gravitating axion star in GPP with attractive $\phi^4$ self-interaction be driven across its fold catastrophe into **repeated partial bosenovae** by (a) eccentric pericenter tidal compression or (b) tidal Mathieu parametric resonance of its breathing/quadrupole modes—without undergoing total tidal disruption?
2. **GAP-2 (Timescale & Energy Falsification vs. CHIME Cat 2 / FRB 20210601A):** In `chimefrbcat2.csv`, FRB 20210601A fires 9 bursts in **106.52 s** (median wait **9.053 s**, min wait **0.009 s**) with fluences 1.81–14.33 Jy ms and widths 0.85–6.56 ms, while remaining silent over `exp_up` ~ 180 hr (~320 hr total in `2610.31365`). Seats B2–B4 must test whether *any* physical axion mass $m_a$, decay constant $f_a$, and orbital/breathing timescale can simultaneously match ~1–30 s inter-burst waits, ~100 s train duration, years-long quiescence, and FRB radio luminosities without violating Galactic halo/lensing/plasma-opacity constraints.
3. **GAP-3 (Tidal Survival vs. Stripping Boundary):** Combine Glennon et al. (`2205.10336`), Marks et al. (`2604.06312`), and Bai et al. (`2109.01222`) into an explicit phase diagram in $(M/M_{\rm crit}, r_p/r_{\rm tidal}, e)$ separating smooth tidal stripping, elastic survival, and tidal-induced bosenova collapse.
