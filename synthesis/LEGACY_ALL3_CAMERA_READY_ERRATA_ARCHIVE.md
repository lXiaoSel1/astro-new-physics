# Legacy All-3 Final Archival Seal & Camera-Ready Errata Checklist (2026-12-31)

> **Archival Status:** **SEALED BY USER DECISION (`方案 A`)** following External Codex Job #8 (`gpt-6.3-astra max`, strictly read-only) audit [`codex_audit_legacy_all3_r8_accept_gpt63_astra_max_20261231.md`](file:///d:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_legacy_all3_r8_accept_gpt63_astra_max_20261231.md).
> **Surviving Mathematical Blockers Across All 3 Manuscripts:** **`0` (ZERO)**.

---

## 1. Final Verified Codex Scoreboard

| Manuscript | Initial Score | Final Codex R6 Score | Total Gain | Mathematical Blockers | Referee Decision | Target Journal |
|---|---:|---:|---:|---:|---|---|
| **Paper A-I (Microlensing Identifiability Theory)** | 68* | **96 / 100** | **+28** | **0** | **Minor Revision (Submission-Ready)** | *MNRAS / PRD* |
| **Track B-Main (3D Tidal Stability & Focusing Onset)** | 59 | **94 / 100** | **+35** | **0** | **Minor Revision (Submission-Ready)** | *PRD* |
| **Track B-Wild (1D Magnetized Overdense Plasma Transport)** | 39 | **89 / 100** | **+50** | **0** | **Major Revision (1 localized W8-C attribution split)** | *Physics of Plasmas / PRE* |

---

## 2. Authoritative Frozen Artifact Receipts (Full 64-Hex SHA-256)

### Paper A-I (`track-A-hollow-gaia/round8_closeout/`)
- `round8_ai_verify.py`: `f6d4450571fcb20ba2ca662f95f89d73967091e5a6532c62d8845fcae159e6b1`
- `round8_ai_results.json`: `aec5be95072c1a2a4f339e36c782063ef2a39fd09949340ef190aabc245f7507`
- `round8_ai_manuscript_closeout.md`: `cb38a82e9b57bcb8ef34aa9af22c8926f1cc485f5607165e03494d3f081b9387`

### Track B-Main (`track-B-tidal-bosenova/round8_closeout/` + `round7_closeout/` GPU archive)
- `round8_bmain_cpu_polish.py`: `6e526a0c93d6f9e07f485b411a8b1f70f917e13cd262da2c414b8f32b4b579ba`
- `round8_bmain_results.json`: `d6b39a5897f2565f770df0caf6ebd9711a17348635db14e89e78335ab6673afb`
- `round8_bmain_closeout_report.md`: `17f71af30f0dcdaaf8511ba61764bcfcfa55a426462f0bdbc5710e1b70b14995`
- `round7_bmain_gpu_closeout.py`: `218ef85366b0d5cd96add1aac165eb171d4b47fa618b47755c3846a15473a3c6`
- `round7_bmain_results.json`: `7c127fe8595ba1d261089fc6ee8127d580d659a39e2bcc91cdad268c69ed6682`

### Track B-Wild (`track-B-tidal-bosenova/round7_bwild_closeout/`)
- `round7_bwild_final.py`: `bad203560c50f444570217da54780e1bcf9d1649d4b611a8a98bc0821a3d250f`
- `round7_bwild_results.json`: `fbd1f1f962c51fcd5c3151557a4b5e81eb109e38f7dda89894d0c89a22e2c2da`
- `round7_bwild_report.md`: `e8d001efa8f707051060329a80ba994b6e71010e17c031faae263ca5eb6e1571`

---

## 3. Exact Camera-Ready Errata Notes to Apply During LaTeX Typesetting

1. **Paper A-I (`96/100` — 1 Minor disclosure in `A20`):**
   - Replace polar-grid/single-circle numerical extrema with verified continuous interior lower bounds on the global maxima: Hessian operator norm `>= 0.1292982414` (vs sampled `0.12928`) and global `max |\delta\kappa| >= 0.0086492104` (vs single-circle `0.00041443`). Note exact-limb shortcut tolerance `|u/\rho_* - 1| <= 1e-14` in `A10`. All theorems, positivity bounds (`0.1187165`, `0.1672035`), and Proposition 2A 4-regime classification stand completely intact.
2. **Track B-Main (`94/100` — 1 Minor precision rounding in `B13`):**
   - Round the three relative archival decimal upper bounds outward (`0.00064% -> 0.00065%` static timing, `0.00057% -> 0.00058%` AC timing, `0.0159% -> 0.0160%` AC FWHM), and state that all three coordinate boundary planes (`x, y, z = -L/2`) contribute `~6.083e-12` each to the odd full-grid residual (not exclusively `x = -L/2`).
3. **Track B-Wild (`89/100` — 1 Localized Major in `W8-C`):**
   - In the flagship 48-ppw unmagnetized 4-channel energy decomposition (`-71.671%` total = `-48.344%` advection + `-23.374%` net electrostatic exchange + `+0.072%` transverse EM + `-0.025%` KG), explicitly sub-split the `-23.374%` net electrostatic exchange into **`-25.449%` Rusanov density-diffusion work** and **`+2.075%` centered-current / longitudinal-Boris exchange mismatch** (rather than attributing the full `-23.374%` solely to diffusion), and qualify the diffusion identity for nonuniform background density and variable face speeds.
4. **Future Engineering Standard (Learned from Codex §5.2):**
   - All future dossier builders (starting with `N1`, `N2`, `N3`, `N4`) MUST recompute every closure gate directly from raw underlying data arrays rather than cached summary dicts, and test array-level negative-control mutations.
