# Topic N3 — Paper A (JCAP) Submission Dossier (Wave-4 Rebuild, Codex Round-3 Re-Audit)

- **Focused Manuscript (Following Codex Round-2 Sec. 13 Split Recommendation):** *Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget Constraints from Ultraviolet Observations of Nearby Dwarf Galaxies* (*JCAP*)
- **Explicit Scope Split:** **Paper A ONLY.** All White Dwarf penetration, ablation, ignition, and survival claims (`#23–#34`) are cleanly deferred to a separate future Paper B and excluded from Paper A. All withdrawn diffuse eROSITA limits, exposure multipliers, global-first claims, Murthy+2026 refutation claims, and internal unblinded readiness scores (`N3-6`) are omitted.
- **Prior External Referee Baseline (Locked Expected Receipt):** Codex Round-2 (`gpt-6.3-astra max`, read-only, `62 / 100`, `+21` over R1) — `synthesis/codex_audit_N3_round2_gpt63_astra_max_20261231.md` (`51688` B, SHA-256 `95ee97c9c04c4e664a0170efda874d60f00828d7b0ae197680bc6078ff1537f1`)
- **Dossier Readiness Gate:** **`PASS (ALL RAW-LEAF PAPER A INVARIANTS VERIFIED)`**
- **Generation Timestamp (UTC):** `2026-12-31T07:51:28Z`
- **Verification Scope Disclosure:** This builder programmatically audits raw JSON leaves and derived scientific identities (`544` strict-`int` binomial/CP blocks, `64` Wu estimator entries, Mie/energy-conservation/Leo T tables, S4 out-of-basis bounds, S5 clean-room outputs, and `16` live arXiv+CrossRef citations) plus cryptographic receipts. Full raw-TSV/FITS clean-room numerical replay (`17/17` raw datasets, `20584163` bytes) is performed independently by standalone Seat `N3-5` (`0` cross-seat imports, `0` historical wave dependencies). Scientific acceptance rests solely with external read-only review.

---

## 1. One-to-One Closure of All Paper A Defects from Codex Round 2

| Codex R2 Paper A Finding | Wave-4 Resolution (Recomputed From Raw Leaves) | Status |
|---|---|---|
| **§4.1 Production Mie & `x_M=400` Fresnel jump (`0.4%`) + N3-3 `1.795e-5` precision** | `N3-2` runs exact Wronskian complex-index Bohren–Huffman Mie everywhere: `max_err vs 50-digit mpmath = 1.384e-15`, `x_M=400` kink `2.182e-08` (`0%` step), `E_cons`: `FZ08 <= 9.992e-15`, `FS22 <= 2.665e-15`. `N3-3` fixes GALEX FUV 121-pt × 5-mass Mie to `5.958e-16` (`E_cons <= 1.438e-13`). `N3-4` proves `max x_M` in GALEX FUV (`500 g`) is `32.6627 << 400` (`SPARC U_pub` shift `<= 1.975e-05`). | `CLOSED` |
| **§10.1 `#5` Gould vs piecewise attribution** | Exact $I_{\rm Gould} = 59.963278$ (`-0.06120%` vs `60`) vs `FZ08` piecewise $I_{\rm pw} = 62.168476$ (`+3.61413%` vs `60`, `+3.67758%` vs $I_{\rm Gould}$); `Sommer+24` `f_X = 0.0251378217`. | `CLOSED` |
| **§4.2 & `#9` Leo T exclusivity contradiction & missing `±30%` `eta_heat` sweep** | `FS22` self-consistent `T = 2.224976` eV, `f_EUV = 0.183147`, **`863.3619x`** EUV suppression. Grid (`200 g, F_anti=0.6`): Baseline Cl.I `FZ08` `4/6`, **Baseline Cl.I `FS22` `2/6`** (`f_ion=0.01: 0.07488`, `f_ion=0.03: 0.000306`), Perturbed Blaña+24 `FS22` `0/6`, Ballistic Cl.II `0/6`. Deterministic `±30%` `eta_heat` sweep explicitly tabulated. | `CLOSED` |
| **§5.3–§5.4 SPARC omitted `dusty_KS` & `true f_DM=1` undercoverage (`#1` JCAP blocker)** | **Tier 1 (`B_5`)** prominently displays `dusty_KS` null FPR (`FZ08 99.97%`, `FS22 94.92%`) & `10,000`-trial `f_DM=1` erroneous exclusion (`BR60: 14.96% / 23.09%`; `Dust60: 8.76% / 20.60%` — attribution fixed!) and withdraws overclaimed calibration. **Tier 2 (`B_10` strictly response-free 10-mode foreground-marginalized estimator)** restores `dusty_KS` FPR to **`4.40%` (`FZ08`) / `4.53%` (`FS22`)** (Seat-5 fresh-10k: `3.98% / 4.12%`) and `f_DM=1` erroneous exclusion to **`4.46%/4.46%` (`BR60`)** and **`1.80%/3.99%` (`Dust60`)**. | `CLOSED` |
| **§5.5 Fixed-cap vs refitted-cap Wu jackknife & §5.1 Passband honesty** | Side-by-side fixed-cap vs refit-cap Wu limits (`200 g`): `B_5 FZ08 = 6.210804e-04 / 9.033700e-04`, `B_5 FS22 = 0.247044 / 0.270825`; **`B_10 FZ08 = 2.244623e-03 / 2.232269e-03`** (14-var max `5.89327e-02 < 1`), **`B_10 FS22 = 0.741982 / 1.031340`** (refit crosses unity; 14-var max `8.224`). `morrissey07` explicitly labeled as an analytic smooth proxy (unit-norm `1.000000 CU`). | `CLOSED` |
| **§6 Galactic poles & eROSITA hygiene** | `Murthy+2010` (`6.3123 sigma` -> 12-sector `t = -2.8491`, `p = 0.01103`) framed strictly as foreground-covariance diagnostic (does NOT refute `Murthy+2026`); `Bulbul+24` `10441` clean / `Merloni+24` `847` unique catalog hygiene ONLY. | `CLOSED` |
| **§11.1–§11.3 Matched benchmarks & live CrossRef bibliography** | Non-tautological equation-level benchmarks for `FS22` (curved slope `T^4.35381`) and spatial `WW23/WF21` Leo T (`6D MC err = 2.595e-03`, Dalgarno–McCray / Cloudy ratio `3.3566x`); `Majidi+24` shared-normalization caveat explicitly flagged by `N3-4`. Complete `16`-paper live arXiv+CrossRef table (`15` verified peer-reviewed DOIs, fixing `Tubín-Arenas+ A&A 682, A35`). | `CLOSED` |
| **§9.1–§9.3 Standalone isolation, strict `rel_tol` & semantic NCs** | All 4 Wave-4 Paper A seats (`N3-2..N3-5`) are 100% standalone (`0` old-wave/cross-seat imports, `0` hardcoded drive paths). `N3-5` executes `3604` semantic checks (`max 4sig+ MD rel_err = 4.268e-04 <= 1e-3`, clean-room BH err `4.302e-16`, SPARC err `3.528e-05`) and rejects `10/10` Codex-grade semantic NCs (incl. `6.211e-04 -> 0.000e+00`, fractional counts, impossible p-values). `N3-4` passes `4/4` NCs. This builder passes `14/14` semantic NCs including locked R2 baseline SHA-256 verification. | `CLOSED` |

---

## 2. Transparent Red-Team Boundaries & Open Limitations (Prominently Retained in Paper A)

Independent blind red-team (`N3-4`, `wave4_paperA_redteam.md`) established exact domain-of-validity boundaries that Paper A reports prominently alongside its positive results:

1. **`B_10` Out-of-Basis Foreground Breakdown Ceiling (`N_MC = 10,000`):**
   - Pure bin-level & galaxy-level heavy-tailed Student-t(`df=4`) residuals remain well-controlled under Wu jackknife (`FZ08` null FPR `3.86%`, `FS22` err-excl `3.92%`).
   - However, genuinely **unseen out-of-basis** foregrounds still exceed nominal 5% on fixed-cap `B_10`: broken-power-law radial attenuation (`60%`) reaches **`10.52%`** true-unity erroneous exclusion on `FS22`, and steep `0.35 R_d` dust screens reach **`7.49%`** (`FZ08` FPR) / **`7.42%`** (`FS22` err-excl). Furthermore, `B_10` has `min dof_full = 2` on the smallest dwarf (`12` bins) and pushes `FS22 200 g` refit-cap above unity (`1.0313`). Thus `B_10` provides **basis-calibrated inference within its 10-mode foreground family**, not universal immunity to arbitrary unmodeled foregrounds.
2. **Leo T Microphysical & Photoionization Open Assumptions:**
   - Closure I electrostatic capture efficiency remains an unproved microphysical assumption (bracketed against ballistic Closure II).
   - Joint `-30%` 5-axis perturbation pushes Baseline Cl.I `FS22` at `f_ion = 0.01` from `0.07488` to **`276.99`** (leaving only `f_ion = 0.03` at `0.08218`), fixed `eta_heat = 0.70` under-covers at `93.2%`, and coupled Case-B photoionization is far out of equilibrium at fixed `f_ion = 0.01–0.03`. Leo T is therefore presented strictly as a **conditional thermodynamic sensitivity**, never a frequentist exclusion.
3. **Minor Cross-Seat Implementation Caveats Disclosed:**
   - `N3-3` uses `x_M_switch = 400` (`0.371%` step; harmless in GALEX FUV where `max x_M = 32.66 << 400`, shifts `0.2–2.3 keV` by `<= 0.305%`), linear `lam_D/R` Closure II Debye cap (`4.81e-12` effect in diffuse SPARC, `-45.4%` in dense HII), and `10*T` Closure III approximation (`-3.46%` in SPARC). `N3-2`'s `Majidi+24` neutral comparison shares the `F_TOT_FZ_1EV_CGS` normalization (while `FS22` and spatial `WW23/WF21` are non-tautological). `data/manifest.json` verifies exact SHA-256 & bytes for all `17/17` datasets (`20584163` B) without per-file UTC download timestamps.

---

## 3. Raw-Leaf Invariant Audit Result

- **Overall Readiness Gate:** `PASS (ALL RAW-LEAF PAPER A INVARIANTS VERIFIED)`
- **Detected Failures:**
- None (`0` invariant violations).

---

## 4. Live arXiv + CrossRef Verified Paper A Bibliography (`16` Papers)

| arXiv ID (`vN`) | First Author | Initial Posting | Audited Revision | Publication Status | Verified Journal & DOI |
|---|---|---|---|---|---|
| `0802.3830v2` | Michael McNeil Forbes | `2008-02-26` | `2008-10-14` | `PUBLISHED_PEER_REVIEWED` | Physical Review D 78 083505 (`10.1103/PhysRevD.78.083505`) |
| `1009.4530v1` | Jayant Murthy | `2010-09-23` | `2010-09-23` | `PUBLISHED_PEER_REVIEWED` | The Astrophysical Journal 724 1389-1395 (`10.1088/0004-637X/724/2/1389`) |
| `1406.5680v2` | Jayant Murthy | `2014-06-22` | `2014-07-09` | `PUBLISHED_PEER_REVIEWED` | The Astrophysical Journal Supplement Series 213 32 (`10.1088/0067-0049/213/2/32`) |
| `1606.09251v1` | Federico Lelli | `2016-06-29` | `2016-06-29` | `PUBLISHED_PEER_REVIEWED` | The Astronomical Journal 152 157 (`10.3847/0004-6256/152/6/157`) |
| `1710.00955v1` | Alexandre Y. K. Bouquin | `2017-10-03` | `2017-10-03` | `PUBLISHED_PEER_REVIEWED` | The Astrophysical Journal Supplement Series 234 18 (`10.3847/1538-4365/aaa384`) |
| `1903.12190v3` | Digvijay Wadekar | `2019-03-28` | `2021-06-30` | `PUBLISHED_PEER_REVIEWED` | Physical Review D 103 123028 (`10.1103/PhysRevD.103.123028`) |
| `2111.08025v2` | Digvijay Wadekar | `2021-11-15` | `2022-10-11` | `PUBLISHED_PEER_REVIEWED` | Physical Review D 106 075007 (`10.1103/PhysRevD.106.075007`) |
| `2112.07201v2` | V. V. Flambaum | `2021-12-14` | `2021-12-18` | `PUBLISHED_PEER_REVIEWED` | Physical Review D 105 123011 (`10.1103/PhysRevD.105.123011`) |
| `2211.07668v2` | Digvijay Wadekar | `2022-11-14` | `2023-04-06` | `PUBLISHED_PEER_REVIEWED` | Physical Review D 107 083011 (`10.1103/PhysRevD.107.083011`) |
| `2401.17274v1` | A. Merloni | `2024-01-30` | `2024-01-30` | `PUBLISHED_PEER_REVIEWED` | Astronomy & Astrophysics 682 A34 (`10.1051/0004-6361/202347165`) |
| `2401.17305v1` | D. Tubín-Arenas | `2024-01-30` | `2024-01-30` | `PUBLISHED_PEER_REVIEWED` | Astronomy & Astrophysics 682 A35 (`10.1051/0004-6361/202346773`) |
| `2402.08452v1` | E. Bulbul | `2024-02-13` | `2024-02-13` | `PUBLISHED_PEER_REVIEWED` | Astronomy & Astrophysics 685 A106 (`10.1051/0004-6361/202348264`) |
| `2406.12122v2` | Fereshteh Majidi | `2024-06-17` | `2024-10-19` | `PUBLISHED_PEER_REVIEWED` | Journal of Cosmology and Astroparticle Physics 2024 045 (`10.1088/1475-7516/2024/09/045`) |
| `2406.17946v1` | Julian S. Sommer | `2024-06-25` | `2024-06-25` | `PUBLISHED_PEER_REVIEWED` | Astronomy & Astrophysics 691 A38 (`10.1051/0004-6361/202451316`) |
| `2411.08963v1` | Matias Blaña | `2024-11-13` | `2024-11-13` | `PUBLISHED_PEER_REVIEWED` | Astronomy & Astrophysics 692 A183 (`10.1051/0004-6361/202451649`) |
| `2608.22231v2` | Jayant Murthy | `2026-08-23` | `2026-11-10` | `ARXIV_PREPRINT_NO_VERIFIED_JOURNAL_DOI` | arXiv preprint   (`none`) |

---

## 5. Complete Authoritative Wave-4 Paper A Receipts (Full 64-Hex SHA-256 & Exact Bytes)

| Artifact Path (relative to `nobel-N3-aqn-skymaps/`) | Exact Bytes | Full 64-Hex SHA-256 | Check |
|---|---:|---|---|
| `data/manifest.json` | `15238` | `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3` | `MATCH` |
| `synthesis/wave4_paperA_citations.json` | `11394` | `bcdf2a4e009b9e7ca04210198c98967d82caf7ec04d79b4f9c19133a2a3ad63c` | `MATCH` |
| `seat-2/wave4_paperA_radiation.py` | `108289` | `0975c94f1bdc17fc3efdc633233fc1c3fa77c260ba2efa735edd4b91cdb9d174` | `MATCH` |
| `seat-2/wave4_paperA_radiation.json` | `64836` | `a027e9a2ced431c89340500d113f39be003119e2cbf48f8f32b10040fa0761ba` | `MATCH` |
| `seat-2/wave4_paperA_radiation.md` | `14563` | `4fb928293d76ed75881ab5d8f4c09a369a06514d6c2c20ade4bee991a571340c` | `MATCH` |
| `seat-3/wave4_paperA_sparc.py` | `125943` | `a33c028d8c67ae39158f0bd054f1f2a3976401ff7e0c4a61b95b8e8dfe9cd6b3` | `MATCH` |
| `seat-3/wave4_paperA_sparc.json` | `216405` | `4d882aa1066f3d5589031db04bfbde2a7418d967d3ac1f4c87b4ac466285051b` | `MATCH` |
| `seat-3/wave4_paperA_sparc.md` | `19043` | `a01f7bb6b07b2e8540cb4ad8349bdc43f3ae4e7df84a405402ac4488b2877d5a` | `MATCH` |
| `seat-4/wave4_paperA_redteam.py` | `127375` | `062dec1de6668fb6e6a697c3a72e1fa71407e631729c3a5078fc7f5e699e745a` | `MATCH` |
| `seat-4/wave4_paperA_redteam.json` | `119912` | `00effaf524c83dd9d2d2de528e2ed70b37e6435423a1d6d0f30fe0658468bf0e` | `MATCH` |
| `seat-4/wave4_paperA_redteam.md` | `16168` | `c38884f309fc85235813f5d489e3d92fa3864005fcd8cc1b1976bc1cddbdcbc0` | `MATCH` |
| `seat-5/wave4_paperA_verify.py` | `125899` | `07524d79ab16d86599315d62918f7fa2f2e9daf1d3ff402b9ccf5666a77f5740` | `MATCH` |
| `seat-5/wave4_paperA_verify.json` | `12804` | `c071336f2108d0e07e0092fe0651e655b4871389f74f18918fa16ae505598d11` | `MATCH` |
| `seat-5/wave4_paperA_verify.md` | `6837` | `1f39da586c611bead87f379c7d78f4362a85ae37e6eb3db42fca48ed5fec30c6` | `MATCH` |
