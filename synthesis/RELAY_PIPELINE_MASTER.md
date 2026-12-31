# Master 3-Squad × 6-Agent (18-Seat Max) Auto-Relay Pipeline & Codex Queue

- **Updated:** `2026-12-31T00:45Z` (reflecting explicit user directive: **advance ALL THREE legacy papers — `Paper A-I (87)`, `Track B-Main (85)`, AND `Track B-Wild (69)` — alongside `N1–N4`**!)
- **Hard Concurrency Cap:** **Strictly $\le 18$ active subagents** = **3 Squads × 6 `dot-six-agent-research` Seats**.
- **Hardware Safety:** Exclusive single-seat RTX 5080 GPU lock (`VRAM < 5.5 GB`, currently FREE `3.3 GB` idle); CPU scripts strictly capped at `OMP=MKL=OPENBLAS=NUMEXPR=2`, RAM `< 2 GB/seat`; **strictly ONE `codex exec -m gpt-6.3-astra -c 'model_reasoning_effort="max"'` audit at a time** (serialized!).
- **Ironclad Verification Laws (Learned Across Codex R1–R4 & N1 R1–R2):**
  1. Direct-disk SHA-256 verification before advancing any deliverable;
  2. Windows `icacls` `BUILTIN\Users` & `Everyone` read access on all `data/` trees;
  3. Zero cached-intermediate reliance + row-specific numeric cell auditing (`0` drift) + mandatory in-memory negative-control poison suites (`N/N` caught) + zero `.get()` silent fallbacks + zero hardcoded `PASS`/`True` booleans + strict RFC-8259 JSON;
  4. Actual-estimator end-to-end MC coverage (zero tautological/proxy loops) + exact `scipy.stats.beta.ppf` Clopper–Pearson 95% CIs on exact `k/n_denom`.

---

## Live 3-Squad Allocation Table (`18 / 18` Active Seats)

| Squad | Seat Count | Current Assignment | Live Status | Next Auto-Relay Assignment (User-Approved!) |
| :--- | :---: | :--- | :--- | :--- |
| **Squad 3 (`N1-1..N1-6`)** | 6 | **Topic `N1` — Cosmic Birefringence (`62 -> 69 -> Wave 4` `9/9` closed, `N1-6` Track-2 `83/100`)** | **CODEX JOB #5 (`N1` Round 3 Max Audit, `task-1308`) RUNNING NOW** | As soon as Codex R3 clears `N1` (`83–87+`) -> **retire Squad 3 cleanly & launch Legacy All-3 Closeout Squad (`Paper A-I 87->92+`, `Track B-Main 85->92+`, `Track B-Wild 69->83+`)!** |
| **Squad 2 (`N2-1..N2-6`)** | 6 | **Topic `N2` — BH Superradiance "Gravitational Atoms" & Gravitational Auger (`arXiv:2611.18833`)** | **`N2-5` `6/6` STRICT PASS (GPU released `0.00 MB`) -> `N2-6` STRICT BINARY 10-GATE AUDIT RUNNING NOW** | `N2-6` audit -> polish any caught items -> **Codex Job #6 (`N2` Round 1)** -> once cleared -> **retire Squad 2 & launch Topic `N4` (Trap-Free 3D Quantum-Droplet Hopfions & Hall-MHD Ball-Lightning Knot Bound)!** |
| **Squad 1 (`N3-1..N3-6`)** | 6 | **Topic `N3` — Macroscopic DM / Axion Quark Nuggets (AQNs) Multi-Wavelength Sky Maps & Gaia WDs** | **WAVE 2D SURGICAL CLOSEOUT** (`N3-1` & `N3-3` DONE & SHA-256 verified; `N3-2` finishing real-estimator `N_MC=600` + `FS22` + `DOP853`) | `N3-2` -> `N3-5` `<1e-6` clean-room verify -> `N3-6` (`10/10 PASS`, `89–90/100` projected) -> **Codex Job #7 (`N3` Round 1)**! |

---

## Priority Legacy All-3 Closeout Plan (User Directive: "老 1–3 号全部推进")

Queued immediately for the first freed 6-agent squad (expected right after Codex Job #5 finishes `N1` Round 3!):

1. **老 1 号主力 — `Paper A-I` (Microlensing Identifiability Theory, `87 -> 92+ / 100`, MNRAS/PRD Accept/Minor-Rev):**
   - Close all 3 Codex Round-4 residual items: (a) `A9` add explicit $I \in L^\infty$ central-boundedness hypothesis ruling out Codex's integrable singularity counterexample; (b) `A10` align advertised 256-pt reference calculation identically with implemented 10,000-pt spline loop; (c) `A11` tighten open-domain dense-grid confusion optimization + exact endpoints.
2. **老 2 号主力 — `Track B-Main` (3D Tidal Boson-Star Focusing, `85 -> 92+ / 100`, PRD Accept/Minor-Rev):**
   - Close all 3 Codex Round-4 residual items: (a) relax numerical initial ground states cleanly past the implemented convergence residual gate (upgraded with exact 3D simple-cubic Madelung `G(0) = -2.8372974795/dx`!); (b) withdraw 100% causal attribution of HE–VGF differences & fix `B8` resolution provenance; (c) explicitly qualify legacy Keplerian VGF records.
3. **老 3 号狂想 — `Track B-Wild` (1D Magnetized Overdense Plasma Hysteresis & Magnetic Unblocking, `69 -> 83–87+ / 100`, PoP/PRE):**
   - Close Codex Round-3 blockers: (a) clean matched CFL convergence ladder (`cfl = 0.25 -> 0.125 -> 0.0625` at `ppw = 96, 128`) resolving the `12,228x -> 5,465x` step-size sensitivity; (b) strict separation of conservative strong-field magnetized O-mode (`wc = 1000`, 2nd-order energy/momentum conservation, `5.28e11` mobile-density hysteresis & magnetic unblocking) from dissipative unmagnetized (`wc = 0`) cold-fluid wave-breaking (explicitly scoping unmagnetized weak-field energy loss & kinetic PIC boundary honestly); (c) zero-drift programmatic report + hardened negative-control verifier + blind Seat-6 audit -> **Codex Final Audit**!

---

## Serial Codex `gpt-6.3-astra max` Audit Queue (Strictly 1 Concurrent Process)
- **Completed:**
  1. Legacy R1 (`codex_audit_gpt63_astra_max_20261230.md`)
  2. Legacy R2 (`codex_audit_round2_gpt63_astra_max_20261230.md`)
  3. Legacy R3 (`codex_audit_round3_gpt63_astra_max_20261230.md`: A-I `83`, B-Main `81`, B-Wild `69`, A-II `60`)
  4. Legacy R4 (`codex_audit_round4_ai_bmain_gpt63_astra_max_20261230.md`: A-I **`87`**, B-Main **`85`**)
  5. Topic `N1` R1 (`62/100`) & R2 (`69/100` Major Revision)
- **Running Now:** **Codex Job #5 — Topic `N1` Round 3 Re-Audit (`task-1308`, targeting `83–87 / 100`)**
- **Queued Next (Strictly Serial):**
  - **Codex Job #6:** Topic `N2` Round 1 Independent Audit (once `N2-6` clears)
  - **Codex Job #7:** Topic `N3` Round 1 Independent Audit (once `N3-2D -> N3-5 -> N3-6` clear)
  - **Codex Job #8:** Legacy All-3 Final Re-Audit (`Paper A-I`, `Track B-Main`, `Track B-Wild`)
  - **Codex Job #9:** Topic `N4` (Trap-Free 3D Quantum-Droplet Hopfions & Hall-MHD Ball-Lightning) Round 1 Audit
