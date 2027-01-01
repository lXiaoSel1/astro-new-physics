# `astro-new-physics` — Astrophysics & Macroscopic New-Physics Research Workspace

> **Public Open-Science Research Repository** · First-principles theoretical, numerical (3D FP64 GPU PDEs), and public-sky-map astrophysics research, combined with a rigorously audited **2026 Millennium Astrophysics Open Problems Catalog (v3)** and adversarial independent refereeing (`gpt-6.3-astra max`, read-only).

---

## 1. Quick Navigation for Collaborators（协作者快速入口）

如果你刚受邀进入本仓库，建议按以下顺序浏览：

1. **选题总目录（已核验定稿 v3 + 2026-12-31 天文首杀补录）**：
   - 中文总览：[`millennium-astro-problems-v3/天体物理世界级未解难题简明总览_v3_20261231.md`](millennium-astro-problems-v3/天体物理世界级未解难题简明总览_v3_20261231.md)
   - 结构化总表 CSV（43 题）：[`millennium-astro-problems-v3/millennium_astrophysics_open_problems_2026_v3.csv`](millennium-astro-problems-v3/millennium_astrophysics_open_problems_2026_v3.csv)
   - v2 → v3 逐条修订回复：[`millennium-astro-problems-v3/逐条修订回复表_v2_to_v3.md`](millennium-astro-problems-v3/逐条修订回复表_v2_to_v3.md)
   - 全仓库 49 项天文首杀与查重审计报告：[`synthesis/ASTRO_FIRST_KILL_AUDIT_20261231.md`](synthesis/ASTRO_FIRST_KILL_AUDIT_20261231.md)
2. **老三线终审封存与勘误归档（Codex 96 / 94 / 89）**：
   - [`synthesis/LEGACY_ALL3_CAMERA_READY_ERRATA_ARCHIVE.md`](synthesis/LEGACY_ALL3_CAMERA_READY_ERRATA_ARCHIVE.md)
   - 终审报告：[`synthesis/codex_audit_legacy_all3_r8_accept_gpt63_astra_max_20261231.md`](synthesis/codex_audit_legacy_all3_r8_accept_gpt63_astra_max_20261231.md)
3. **新三线最新外部盲审报告（Codex `gpt-6.3-astra max`, read-only）**：
   - **N1 Round-4 (`82 / 100`, Major Revision)**: [`synthesis/codex_audit_N1_round4_gpt63_astra_max_20261231.md`](synthesis/codex_audit_N1_round4_gpt63_astra_max_20261231.md)
   - **N3 Paper A Round-3 (`72 / 100`, Major Revision)**: [`synthesis/codex_audit_N3_round3_paperA_gpt63_astra_max_20261231.md`](synthesis/codex_audit_N3_round3_paperA_gpt63_astra_max_20261231.md)
   - **N2 Wave-2.5 3D GPU Report (`8/9` gates PASS, checkpointed)**: [`nobel-N2-gravitational-auger/seat-2/wave2b_3d_gpu_report.md`](nobel-N2-gravitational-auger/seat-2/wave2b_3d_gpu_report.md)
4. **原始大体积天文数据来源与复现说明**：
   - [`DATA_PROVENANCE.md`](DATA_PROVENANCE.md)（解释为何排除 1.42 GB 原始 FITS/SACC/TSV 数据，以及如何通过 `manifest.json` 校验还原）

---

## 2. Portfolio Status & Honest Audit Scoreboard（真实状态与审稿分数）

所有分数均来自**外部只读盲审**（`codex exec -m gpt-6.3-astra -c model_reasoning_effort="max" -s read-only`），不做美化、不藏扣分。

| Track / Module | Directory | Status (2026-12-31) | Latest External Audit | Core Scientific Scope |
|---|---|---|---|---|
| **2026 Open Problems Catalog (v3)** | [`millennium-astro-problems-v3/`](millennium-astro-problems-v3/) | **FINALIZED & VERIFIED** | `build --check` PASS · `10/10` unit tests PASS | 43 millennium-scale astrophysics open problems (`241` pinned arXiv `vN` + `20` non-arXiv refs, incl. `2609.24739v1` Lean-4 Grad counterexample, `NONARXIV-ZENODO-SCC-2026`, `NONARXIV-BUCKMASTER-NS-DEC31`, and `2026-12-31 22:34 UTC` `openai/math` Families `388`/`390` tracking notes; Top 6: `#1 M1-09` Cosmic Dipole, `#2 M2-04`, `#3 M1-08`, `#4 M4-01`, `#5 M3-03`, `#6 M2-07`). |
| **Paper A-I** | [`track-A-hollow-gaia/`](track-A-hollow-gaia/) | **SEALED (Camera-Ready)** | **`96 / 100`** (*MNRAS / PRD*, Minor Revision; 0 Blockers, 0 Majors) | Exact 4-regime analytic + photometric/astrometric microlensing identifiability theory for hollow/macroscopic dark-matter lenses, screened on Gaia DR4 (`8` figures included). |
| **Track B-Main** | [`track-B-tidal-bosenova/`](track-B-tidal-bosenova/) | **SEALED (Camera-Ready)** | **`94 / 100`** (*PRD*, Minor Revision; 0 Blockers, 0 Majors) | 3D full-FP64 Gross–Pitaevskii tidal bosenova / axion-cloud focusing collapse (`160³` verification, boundary & uniqueness checks). |
| **Track B-Wild** | [`track-B-tidal-bosenova/`](track-B-tidal-bosenova/) | **SEALED** | **`89 / 100`** (+50 gain; 0 Math Blockers; *PoP / PRE*) | 1D strong-field relativistic plasma hysteresis & numerical dissipation attribution (1 localized `W8-C` attribution split documented in errata archive). |
| **Topic N1 (Track 2)** | [`nobel-N1-cosmic-birefringence/`](nobel-N1-cosmic-birefringence/) | **PAUSED AT CLEAN CHECKPOINT (Wave-5 / Codex R4)** | **`82 / 100`** (`62→69→77→82`, *PRD / JCAP* Major Revision; Track 1 retired `KILL/NO-GO`) | Cosmic birefringence multi-frequency identifiability (Theorem 3.2), unified zero-init production optimizer (`13,000/13,000` MC replayed, `246/246` CP, `36`-FITS rebuild `6.66e-16`), `CE-1B`, Percival `1.979275°`. Remaining: verifier semantic hardening & nearby `H3` boundary counterexample. |
| **Topic N3 (Paper A)** | [`nobel-N3-aqn-skymaps/`](nobel-N3-aqn-skymaps/) | **PAUSED AT CLEAN CHECKPOINT (Wave-4 / Codex R3)** | **`72 / 100`** (`41→62→72`, *JCAP / PRD* **Major Revision** — upgraded from Reject; Paper B WD deferred) | Focused AQN electrosphere radiation (`863.36x` FS22 EUV suppression, continuous full BH Mie) & SPARC × Bouquin external-dwarf foreground identifiability (`B_5` vs `B_10`, `18/18` receipts, `559/559` binomials replayed). Remaining: unit-invariant `B_10` column scaling, response-free weighting (`C_rf`), WF21 cooling attribution. |
| **Topic N2** | [`nobel-N2-gravitational-auger/`](nobel-N2-gravitational-auger/) | **PAUSED AT CLEAN CHECKPOINT (Wave-2.5 GPU Done)** | Pre-Codex (`N2-2` 3D FP64 GPU `8/9` gates PASS, `5.142 GB < 5.5 GB`, `100.36`-cycle unitary conservation) | Black-hole superradiance gravitational Auger ionization & binary-perturbed 3D cloud dynamics (ready for `N2-5` clean-room verification + `N2-6` + Codex R1). |

---

## 3. Repository Layout（仓库目录结构）

```text
astro-new-physics/
├── README.md                         # This overview
├── DATA_PROVENANCE.md                # Public datasets manifest & excluded binary map (~1.42 GB)
├── MASTER_CHARTER.md                 # Project methodological charter
├── requirements.txt                  # Core Python 3.12 scientific dependencies
├── docs/
│   ├── 2026天体物理世界级未解难题目录_独立终审报告_Gemini修订交接_20261231.md
│   └── sync_from_workspace.py        # Clean incremental sync helper from live research workspace
├── millennium-astro-problems-v3/     # Self-contained v3 open-problems catalog (17 verified files)
├── track-A-hollow-gaia/              # Sealed Paper A-I (96/100) + 8 PNG figures
├── track-B-tidal-bosenova/           # Sealed Track B-Main (94/100) & Track B-Wild (89/100)
├── nobel-N1-cosmic-birefringence/    # Topic N1 (Codex R4: 82/100 Major Revision)
├── nobel-N2-gravitational-auger/     # Topic N2 (Wave-2.5 3D GPU checkpoint complete)
├── nobel-N3-aqn-skymaps/             # Topic N3 Paper A (Codex R3: 72/100 Major Revision)
├── synthesis/                        # All Codex audit reports (R1–R8), submission dossiers, manifests, summaries
└── data/                             # Public catalog download scripts & Gaia DR4 manifest
```

---

## 4. Quick Verification（克隆后立刻可跑的离线验证）

```bash
python -m pip install -r requirements.txt

# Verify 2026 Millennium Astrophysics Open Problems Catalog v3 (byte-exact manifest + 10 unit tests)
cd millennium-astro-problems-v3
python build_millennium_catalog_v3.py --check
python -m unittest test_catalog -v
```

For full sky-map / survey pipelines (`N1`, `N3`, Gaia DR4 screen in `Track A`), restore the public FITS/SACC/TSV files listed in [`DATA_PROVENANCE.md`](DATA_PROVENANCE.md) and check their SHA-256 digests against each track's `data/manifest.json`.

---

## 5. Research & Verification Standards

- **Six-Seat Isolation**: Data acquisition (`seat-1`), primary modeling (`seat-2`), blind wild-brain (`seat-3`), adversarial red-team (`seat-4`), cleanroom independent verifier (`seat-5`), and blind governance/value reviewer (`seat-6`).
- **Adversarial External Refereeing**: Every score in the table above comes from read-only `gpt-6.3-astra max` independent replay and semantic corruption testing.
- **Zero-Hype Policy**: Negative results, formally retired hypotheses (`N1 Track 1`), deferred scope (`N3 Paper B`), and referee-discovered statistical flaws are preserved transparently in `synthesis/` rather than hidden.
