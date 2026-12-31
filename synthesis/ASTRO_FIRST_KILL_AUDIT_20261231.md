# `astro-new-physics` — Full-Repository Astrophysics First-Kill & Solved-Status Audit (`2026-12-31 UTC`)

- **Protocol**: `astro-first-kill-check` v1.0.0 (Four-Axis Astrophysics Priority + Four-Class Verification Firewall + INSPIRE-HEP Reverse-Citation Graph + `Astro-Score v1` + `7B/7C` Cross-Field Ratings)
- **Audited Public Repository**: [`lXiaoSel1/astro-new-physics`](https://github.com/lXiaoSel1/astro-new-physics)
- **Global Search Cutoff (UTC)**: `2026-12-31T20:48:26Z`
- **Public Sources Audited**:
  - **Part A (6 Research Tracks)**: `arXiv` (`18/18` queries OK, 0 throttled) · `INSPIRE-HEP` keyword (`6/6` OK) · **`INSPIRE-HEP refersto:recid:` reverse-citation graph** (`11/11` indexed baselines fetched with raw abstracts) · `OpenAlex` articles & dissertations (`6/6` initial sweep OK; second-pass IP burst rate-limited and logged honestly as error, never as 0-hit miss) · `Zenodo` (`6/6`) · `HAL` (`6/6`) · `GitHub` repos & code (`6/6`) · Web verification.
  - **Part B (43 Open Problems Catalog v3)**: `INSPIRE-HEP` (`43/43` OK) · `OpenAlex 2025-06–2026-12` (`43/43` OK) · exact `arXiv` `[vN]` server UTC timestamps · Web cross-verification.

---

## Executive Disposition Summary

> **Items removed as already solved / scooped: `0` (all 6 research tracks and all 43 scoped v3 open problems retained).**
>
> **Two catalog v3 updates applied following this audit:**
> 1. **`M3-10` (3D MHD Equilibria)**: Added Lean-4-certified **`arXiv:2609.24739v1`** (Gómez-Serrano, Liehr & Taylor, `2026-09-21T15:09:20Z`, *Counterexamples to Grad's conjecture*) to the pinned `v3` evidence library (`240 -> 241` arXiv `vN` records), confirming that Grad's 1967 existence conjecture itself is disproved while `M3-10`'s scoped dynamical-stability and lifetime question remains genuinely open.
> 2. **`M1-11` (Strong Cosmic Censorship)**: Added tracking note **`NONARXIV-ZENODO-SCC-2026`** ([DOI `10.5281/zenodo.25663790`](https://doi.org/10.5281/zenodo.25663790), `2026-12-26`, `15 -> 16` non-arXiv sources) logging the unrefereed $\Lambda > 0$ smooth Einstein–Maxwell disproof claim without altering `M1-11`'s `GENUINELY_OPEN` status pending arXiv posting, peer review, and independent verification.

---

## Part A — Complete Audit of All 6 Research Tracks

> **AI-Audit vs. Peer-Review Firewall**: All Codex `gpt-6.3-astra max` read-only scores (`96 / 94 / 89 / 82 / 72`) are **machine/AI adversarial checks**, NOT journal peer review. External adoption of this newly publicized repository (`artifact_adoption`) is `Pending (待查 / null)` across all items.

| # | Track | Class | Verification Status *(AI Check vs. Peer Review)* | 4-Axis Astro Priority *(Theory / Sim-Proof / Real-Data / Code)* | `Astro-Score v1` *(Scoped / Parent)* | Contribution · `L` · `C` | `T` Rating *(Result / Adoption)* | Repo Status |
| :-: | :--- | :---: | :--- | :--- | :---: | :---: | :---: | :---: |
| **1** | **[Paper A-I](../track-A-hollow-gaia/)** *(Microlensing Identifiability)* | `[THY]` | `verified_preprint_or_ai_checked`<br>Codex **`96/100`** *(Minor, 0 blockers; unrefereed)* | **Hold (`待核`)** · Parent occupied; exact scoped theorem has 0 prior hits (`2026-12-31T20:48Z`), awaiting peer review; Code `first` (`2026-12-31T20:19:36Z`) | **52/100** `(41–62)`<br>*Parent 80* | **`B+ (6.8)`** *(prov.)*<br>`L=6 · C=6(R)` | **`T4`** *(prov.)* / `Pending` | **KEEP** *(Not scooped)* |
| **2** | **[Track B-Main](../track-B-tidal-bosenova/)** *(3D Tidal Bosenova)* | `[THY]+[SIM]` | `verified_preprint_or_ai_checked`<br>Codex **`94/100`** *(Minor, 0 blockers; unrefereed)* | **No (`否`)** on parent (`Eby+ 1701.01476`, `2017-01-05`) · Scoped 3D near-critical competition unscooped, awaiting peer review; Code `first` | **57/100** `(46–66)`<br>*Parent 81* | **`B+ (6.6)`** *(prov.)*<br>`L=6 · C=6(R)` | **`T4`** *(prov.)* / `Pending` | **KEEP** *(Not scooped)* |
| **3** | **[Track B-Wild](../track-B-tidal-bosenova/)** *(1D Magnetized Plasma)* | `[SIM]` | `claimed_contested_or_major_revision`<br>Codex **`89/100`** *(1 localized `W8-C` Major)* | **No (`否`)** (RSIT & magnetar line splitting occupied by `Tushentsov 2000`, `Siminos 2012`, `Caputo+ 2023`, `Tolman 2609.28704`; `W8-C` open) · Axes won: `None` | **40/100** `(30–52)`<br>*Parent 77* | **`B (6.0)`** *(prov.)*<br>`L=4 · C=5(R/O)` | **`T5`** *(prov.)* / `Pending` | **KEEP** *(1D split unscooped, flagged Major)* |
| **4** | **[Topic N1 Track 2](../nobel-N1-cosmic-birefringence/)** *(Birefringence Methods)* | `[THY]+[DAT]` | `claimed_contested_or_major_revision`<br>Codex R4 **`82/100`** *(Major; Track 1 retired `50/100`)* | **No (`否`)** (Track 1 retired; Track 2 in Major Revision: `+0.5°` H3 boundary point & verifier leaks) · Axes won: `None` | **63/100** `(53–73)`<br>*Parent 87* | **Pending** *(pot. A-)*<br>`L=null · C=6(O/R)` | `Pending` / `Pending` | **KEEP** *(Not scooped; paused in Major Rev.)* |
| **5** | **[Topic N3 Paper A](../nobel-N3-aqn-skymaps/)** *(AQN Dwarf UV)* | `[THY]+[DAT]` | `claimed_contested_or_major_revision`<br>Codex R3 **`72/100`** *(Major; Paper B deferred)* | **No (`否`)** (MW UV occupied by `Zhitnitsky 2021`, `Sekatchev+ 2025`, `Murthy+ 2026`; `B_10` scale & `C_w2` defects open) · Axes won: `None` | **60/100** `(50–70)`<br>*Parent 83* | **Pending** *(pot. B+)*<br>`L=null · C=5(O/R)` | `Pending` / `Pending` | **KEEP** *(Not scooped; paused in Major Rev.)* |
| **6** | **[Topic N2](../nobel-N2-gravitational-auger/)** *(Gravitational Auger)* | `[THY]+[SIM]+[DAT]` | `unverified_draft`<br>**Pre-Codex** *(N2-2 GPU `8/9` gates PASS)* | **No (`否`)** (Effect discovered Nov 2026 by `2611.18833` & `2611.26541`; package pre-audit) · Axes won: `None` | **66/100** `(57–76)`<br>*Parent 86* | **Pending** *(pot. A-)*<br>`L=null · C=5(O)` | `Pending` / `Pending` | **KEEP** *(Gaps A/C/D completely unoccupied)* |

### Raw-Abstract Verification of Late-2026 Close Neighbors (Caught via INSPIRE Reverse-Citation Graph)

1. **Paper A-I vs. `arXiv:2612.48078v1` (`2026-12-30T09:24:42Z`, Croon & Roy Varier — *Galactic microlensing constraints on extended dark objects*)**: Develops the `EMC²` software recasting **photometric** OGLE-III+IV microlensing limits onto EDO profiles ($R_{90} \le 300\,R_\odot, f_{\rm DM} \lesssim 0.6\%$). **Zero overlap** with Paper A-I's analytical astrometric-photometric identifiability theorem ($\operatorname{sgn}[A-(1+g)^2]=\operatorname{sgn}g'(u)=\operatorname{sgn}[\kappa_{\rm can}-\bar\kappa]$), Theorem 1B obstructions, or 3D hollow spherical shell 4-regime phase classification. *(Must cite in future empirical Paper A-II.)*
2. **Track B-Main vs. `arXiv:2612.33216v1` (`2026-12-20T12:53:27Z`, Nigam & Rakshit — *Collective modes and tidal response of a self-interacting ULDM core around a fixed BH*)** and **`PRD 10.1103/lh1m-4zyz` (`2026-10-16`, Jamal Beek & Hughes)**: `2612.33216` analyzes **repulsive** ($\kappa = 300 > 0$) linear breathing/quadrupole crossing around a fixed central BH; `10.1103/lh1m-4zyz` treats isolated 1D spherical catastrophe stability. **Zero overlap** with Track B-Main's attractive near-critical 3D FP64 GPP vacuum quadrupole stiffening vs. super-resonant AC compression and tidal stripping boundary. *(Recommended citation before submission.)*
3. **Track B-Wild vs. `arXiv:2609.08840` (`2026-09-01`, Witte, Caputo, Stelzl, Chernoglazov)**: Studies *static* nuclear-sourced axion hair modifying pulsar polar-cap discharge via PIC simulations; distinct from Track B-Wild's 1D oscillating-current conservation/dissipation decomposition (broad magnetar nonlinear spectral splitting remains credited to `Caputo+ 2311.14795` and `Tolman 2609.28704`).
4. **Topic N1 Track 2 vs. all 15 recent citations of `Eskilt 2608.06480`**: Closest neighbors are `Lonappan+ 2611.31235` (`2026-11-23`, Simons Observatory simulated multi-instrument calibration transfer) and `Adak 2611.37678` (`2026-11-27`, ACT DR6 axion-mass shape bounds). **Zero overlap** with our real Planck PR4 HiLLiPoP 36-FITS rebuild fixed-vs-random calibration coverage split, Theorem 3.2 constant-rank proof, and Abelian closure-phase null diagnostics.
5. **Topic N3 Paper A vs. all 8 citations of `Sekatchev+ 2504.15382`, all 10 citations of `Flambaum & Samsonov 2112.07201`, and GitHub `msekatchev/nugget-emissions`**: **Zero prior work** on external SPARC × Bouquin dwarf-galaxy foreground-marginalized GALEX constraints or annihilating-AQN Leo T calorimetry.
6. **Topic N2 vs. all 11 citations of `Foster & Rodd 2611.18833` and all 10 citations of `Bošković+ 2611.26541` through `2026-12-28` (`2612.45448`, `2612.37309`, `2612.29257`, `2612.27360`, `2612.27354`, `2612.23131`, `2612.15656`, `2611.35084`)**: **Zero papers** have executed Gap A (3D full-FP64 nonlinear GPP + BH recoil + absorbing-horizon PDE verification), Gap D (zero-free-parameter relativistic reconciliation of `2611.18833` vs. `2611.26541`), or Gap C (`GWTC-1..6.0` + `26` Gaia DR4 real-catalog spin/halting re-analysis).

---

## Part B — Full 43-Problem Solved-Status Audit (`millennium-astro-problems-v3/`)

### Watch-List 4 Problems (Solved Sub-Conjecture or Late-2026 Claimed Breakthroughs)

| Problem ID | Title | v3 Status | Verified Audit Finding (`2026-12-31T20:48Z`) | Action Taken |
| :---: | :--- | :---: | :--- | :--- |
| **`M3-10`** | 3D MHD equilibria, topological constraints & lifetimes | `PARTIALLY_NARROWED_STILL_OPEN` | **Grad's 1967 existence conjecture is DISPROVED** by 4 independent 2026 works, led by Lean-4-certified **`arXiv:2609.24739v1`** (`2026-09-21T15:09:20Z`, Gómez-Serrano, Liehr & Taylor) + `Landreman 2609.26742v3` + `Issan+ 2610.07304v3` + `Enciso+ 2611.21574v1`. Because `M3-10` in v3 is explicitly scoped to **nonlinear dynamical stability & relaxation lifetime bounds**, the stated problem remains **OPEN**. | **RETAINED & UPDATED** (`2609.24739v1` added to v3 pinned evidence & `M3-10` record). |
| **`M3-01a`** | 3D incompressible Navier–Stokes regularity & breakdown | `CONTESTED_2026` | **Forced (Clay C/D)**: OpenAI (`2026-09-08`, Lean-verified) + `Zhen Lei 2611.41379v1` (`2026-11-30T15:18:33Z`), disputed over viscous-canceling forcing; Clay page remains **`Active`**. **Unforced (Clay A/B)**: Alpöge & Buckmaster (`2026-11-20`) public repo lacks Appendix B 128-bit Arb/FLINT certificates and final-patch rebuild (`claimed_contested_or_major_revision`). | **RETAINED** (already accurately documented in v3). |
| **`M3-01b`** | Euler & MHD singularities, turbulent dissipation | `CONTESTED_2026` | Two unrefereed Nov–Dec 2026 claims: `Alpöge 2611.26772v2` (`v1=2026-11-19`, `v2=2026-12-30T00:30:08Z`, periodic 3D Euler) and `Mimi Dai & Xiaotong Yang 2612.33520v1` (`2026-12-20T17:51:04Z`, axisymmetric 3D ideal MHD). Resistive MHD & turbulent intermittency remain fully open. | **RETAINED** (already documented in v3). |
| **`M1-11`** | Strong cosmic censorship & Cauchy horizons | `GENUINELY_OPEN` | Unrefereed `2026-12-26` preprint ([DOI `10.5281/zenodo.25663790`](https://doi.org/10.5281/zenodo.25663790), Nth Research Collective / Ian D'Ambrosio) claims symmetry-free $\Lambda > 0$ smooth Einstein–Maxwell $C^2/C^0$ SCC failure — not on arXiv, unrefereed, unverified (`unverified_draft`), and leaves $\Lambda = 0$ vacuum / Kerr / BKL fully open. | **RETAINED & UPDATED** (`NONARXIV-ZENODO-SCC-2026` tracking note added to `M1-11`). |

### Remaining 39 Problems (`M1-01a`–`M4-02`) — Verified Still Open / Contested (`43/43` INSPIRE + `43/43` OpenAlex)

All 39 remaining catalog problems were checked across INSPIRE-HEP (`43/43` OK), OpenAlex (`43/43` OK), and web verification up through `2026-12-31 UTC`. **Zero** have a confirmed complete resolution. Notable partial 2025–2026 advances verified without closing the stated open cores:
- `M1-03` ($S_8$): KiDS-Legacy matches Planck at `0.73σ`, while DES Y6 4-probe remains at `2.8σ`.
- `M1-10` (Kerr/WCC): `Hintz 2606.28253v2` and `Szeftel 2609.40068v2` address subextremal vacuum small perturbations; global Kerr–Newman (`2612.34877v1` covers asymptotic region only), extremal dynamics, and general WCC remain open.
- `M2-03` (r-process): Magnetar giant-flare ejecta claims (`Patel+ 2501.09181v3`) challenged by 3–4 dex lower hydro yields (`Pitik 2611.07022v1`).
- `M2-11` (Magnetar vacuum birefringence): IXPE `1E 1547.0−5408` yields two competing analyses (`65–80%` vs. `47.7 ± 2.9%`) with non-unique hotspot geometry.
- `M2-12` (Type Ia): VLT observation of SNR 0509−67.5 confirmed double detonation in one remnant; population channel fractions remain open.
- `M2-13` (PISN gap): High-spin secondary Bayes factor collapses upon single-event removal of `GW231123` (`Wang 2612.23941v1`).
- `M3-02` (Cosmic void magnetic fields): Oxford/CERN laboratory experiments (PNAS Nov 2025) suppress pair-beam instability, while primordial vs. galactic-outflow magnetization remains unresolved (`2611.35097v1` vs. `2510.26918v1`).
- `M3-09` (Cluster cooling flows): XRISM (Centaurus/Perseus) confirms gentle sloshing/turbulence; quantitative heat-partition closure remains open.
- `M4-01` (Wide binaries): Contested; `Boufourou 2608.24556v1` retracted its observational gravity claim on `2026-09-08` after identifying simulated input.
