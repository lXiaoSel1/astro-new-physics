# `astro-new-physics` — Astrophysics, Mathematical Physics & Macroscopic New-Physics Research Workspace

> **Public Open-Science Research Repository** · First-principles theoretical, computer-assisted (zero-float exact-integer interval arithmetic & Lean 4.37.1), GPU FP64 PDE, and public-sky-map astrophysics research, combined with multi-round priority-audited open-problem dossiers and adversarial independent refereeing (`gpt-6.3-astra max`, read-only).

---

## 1. Quick Navigation（快速入口 — `2027-01-01` 更新）

### A. 2027-01-01 三轮纯 `T1 / T2` 诺奖级难题海选与实弹探针终榜（43 题 → 5 路实测探针 → 3 项绿灯）
- **三轮总决选主报告（含硬件/NASA FITS 实测裁决与墓碑表）**：[`nobel-hunt-20270101/FINAL_MULTIROUND_PURE_T1_T2_MASTER_DOSSIER_20270101.md`](nobel-hunt-20270101/FINAL_MULTIROUND_PURE_T1_T2_MASTER_DOSSIER_20270101.md)
- **Round-2 盲审红队大屠杀与 43 题跨轮去重**：[`nobel-hunt-20270101/R2_REDTEAM_SLAUGHTER_20270101.md`](nobel-hunt-20270101/R2_REDTEAM_SLAUGHTER_20270101.md)
- **Round-1 盲审红队守门总榜**：[`nobel-hunt-20270101/NOBEL_T1_T2_REDTEAM_MASTER_SHORTLIST_20270101.md`](nobel-hunt-20270101/NOBEL_T1_T2_REDTEAM_MASTER_SHORTLIST_20270101.md)
- **Round-3 五大实弹可行性探针报告与代码**（均在本地 `RTX 5080` / 24 核 / NASA HEASARC 实测）：
  - `Probe #2`（`F1` 3D 非径向 Larson–Penston 塌缩 — **🟢 `GO_T1_T2`**）：[`nobel-hunt-20270101/round3-probes/probe2_F1_larson_penston/probe2_F1_report.md`](nobel-hunt-20270101/round3-probes/probe2_F1_larson_penston/probe2_F1_report.md)
  - `Probes #3/#4/#5`（`F2` Bernstein–Landau **🟢 `GO`** · `A4+E5` 2+1 扭转引力波 **🟢 `GO`** · `H1` QCD 轴子世界面 EFT **🟡 `CAUTION`**）：[`nobel-hunt-20270101/round3-probes/probe_gpu_A4_H1_F2/probe_gpu_A4_H1_F2_report.md`](nobel-hunt-20270101/round3-probes/probe_gpu_A4_H1_F2/probe_gpu_A4_H1_F2_report.md)
  - `Probe #1`（`G1` XRISM Resolve `H1821+643` 真 FITS 实测 — **❌ `KILLED_BY_GATEVALVE_AUMEDGE`**）：[`nobel-hunt-20270101/round3-probes/probe1_G1_xrism/probe1_G1_report.md`](nobel-hunt-20270101/round3-probes/probe1_G1_xrism/probe1_G1_report.md)

### B. 2027-01-01 三大已封板旗舰成果（手稿 + 零浮点证书 / Lean 4 / 独立复现代码）
1. **`M1-NL`（3D 引力 Vlasov–Poisson 星系非线性径向轨道不稳定性）**：
   - 封板终稿：[`t1-M1-nonlinear-vp-roi/M1_NL_FINAL_SUBMITTABLE.md`](t1-M1-nonlinear-vp-roi/M1_NL_FINAL_SUBMITTABLE.md)
   - Codex Wave-5 盲审（`95/100`，数学与计算全签 `ACCEPT`）：[`t1-M1-nonlinear-vp-roi/codex_audit_M1_NL_wave5_gpt63_astra_max_20270101.md`](t1-M1-nonlinear-vp-roi/codex_audit_M1_NL_wave5_gpt63_astra_max_20270101.md)
   - 零浮点整数区间认证器与基元校验：[`t1-M1-nonlinear-vp-roi/seat-5/certify_m1nl_linear_mode_w4.py`](t1-M1-nonlinear-vp-roi/seat-5/certify_m1nl_linear_mode_w4.py) · [`verify_certifier_primitives_final.py`](t1-M1-nonlinear-vp-roi/seat-5/verify_certifier_primitives_final.py)
2. **`M2`（空间四体 Saari 猜想、虚时间刚性与十五阶消失阻塞）**：
   - 封板主文（Wave-8）：[`t1-M2-spatial-4body-saari/M2_WAVE8_CAMERA_READY_MANUSCRIPT.md`](t1-M2-spatial-4body-saari/M2_WAVE8_CAMERA_READY_MANUSCRIPT.md)
   - 封板复零补篇（Wave-8）：[`t1-M2-spatial-4body-saari/M2_WAVE8_COMPLEX_NULL_SUPPLEMENT.md`](t1-M2-spatial-4body-saari/M2_WAVE8_COMPLEX_NULL_SUPPLEMENT.md)
   - Codex Wave-8 终审（**无条件 `ACCEPT`，主文 `97` / 补篇 `95` / 综合 `96.4`**）：[`t1-M2-spatial-4body-saari/codex_audit_M2_wave8_gpt63_astra_max_20270101.md`](t1-M2-spatial-4body-saari/codex_audit_M2_wave8_gpt63_astra_max_20270101.md)
   - Lean 4.37.1 四文件（63 项声明，全公理审计通过）与精确区间/秩验证套件：[`t1-M2-spatial-4body-saari/seat-5/`](t1-M2-spatial-4body-saari/seat-5/) · [`seat-4/certify_k15_interval_w5.py`](t1-M2-spatial-4body-saari/seat-4/certify_k15_interval_w5.py)
3. **`D2 Paper B`（CatWISE2020 × Quaia 选择函数版本敏感性、联合模板重拟合与共享源协方差）**：
   - 推荐主稿（已诚实引用并同口径对照 `Chen 2026 PC-1798` 与 `Mukherjee & Bhattacharya 2026 arXiv:2612.50140`，盲审红队 `PASS`）：[`t2-D2-cosmic-dipole/D2_PAPER_B_FINAL_PC1798_PATCHED.md`](t2-D2-cosmic-dipole/D2_PAPER_B_FINAL_PC1798_PATCHED.md)
   - 原始冻结对照稿：[`t2-D2-cosmic-dipole/D2_PAPER_B_FINAL_SUBMITTABLE.md`](t2-D2-cosmic-dipole/D2_PAPER_B_FINAL_SUBMITTABLE.md)
   - 100% 独立复现脚本与确定性补充 JSON：[`t2-D2-cosmic-dipole/seat-4/reproduce_catwise_quaia_dipole.py`](t2-D2-cosmic-dipole/seat-4/reproduce_catwise_quaia_dipole.py) · [`catwise_quaia_dipole_supplement.json`](t2-D2-cosmic-dipole/seat-4/catwise_quaia_dipole_supplement.json)

### C. 2026-12-31 既定目录与早期封存成果
1. **2026 天体物理世界级未解难题目录（v3 + 天文首杀审计）**：
   - 中文总览：[`millennium-astro-problems-v3/天体物理世界级未解难题简明总览_v3_20261231.md`](millennium-astro-problems-v3/天体物理世界级未解难题简明总览_v3_20261231.md) · CSV（43 题）：[`millennium_astrophysics_open_problems_2026_v3.csv`](millennium-astro-problems-v3/millennium_astrophysics_open_problems_2026_v3.csv)
   - 全库 49 项首杀查重审计：[`synthesis/ASTRO_FIRST_KILL_AUDIT_20261231.md`](synthesis/ASTRO_FIRST_KILL_AUDIT_20261231.md)
2. **老三线封存与新三线检查点（Legacy All-3 & N1/N2/N3）**：
   - [`synthesis/LEGACY_ALL3_CAMERA_READY_ERRATA_ARCHIVE.md`](synthesis/LEGACY_ALL3_CAMERA_READY_ERRATA_ARCHIVE.md) · [`synthesis/codex_audit_legacy_all3_r8_accept_gpt63_astra_max_20261231.md`](synthesis/codex_audit_legacy_all3_r8_accept_gpt63_astra_max_20261231.md)
   - **N1 R4 (`82/100`)**: [`synthesis/codex_audit_N1_round4_gpt63_astra_max_20261231.md`](synthesis/codex_audit_N1_round4_gpt63_astra_max_20261231.md) · **N3 Paper A R3 (`72/100`)**: [`synthesis/codex_audit_N3_round3_paperA_gpt63_astra_max_20261231.md`](synthesis/codex_audit_N3_round3_paperA_gpt63_astra_max_20261231.md) · **N2 Wave-2.5**: [`nobel-N2-gravitational-auger/seat-2/wave2b_3d_gpu_report.md`](nobel-N2-gravitational-auger/seat-2/wave2b_3d_gpu_report.md)
3. **原始大体积天文数据来源**：[`DATA_PROVENANCE.md`](DATA_PROVENANCE.md)（已排除约 `1.42 GB+` 原始 FITS/SACC/TSV/XRISM 二进制，均可通过官方公开档案按 SHA-256 还原）。

> **透明边界声明**：正在攻关中的未完稿（`M1` 一般二元 $f_0(\mathcal{E},\mathcal{J})$ `T3 → T2` 升级线、`F1` 三维非径向 Larson–Penston 塌缩 12 席攻关、以及 `D2 Paper A` 终审收口版）暂留本地私密工作区，待全部内部红队与 Cleanroom 门禁清零后再另行决定公开节奏。

---

## 2. Portfolio Status & Honest Audit Scoreboard（真实状态、外部审稿分与反通胀 `T0–T7` 段位）

**严格区分「审稿/工程完成分」与「真实学术突破段位（`T0–T7`）」**：所有外部审稿分来自只读盲审（`gpt-6.3-astra max`）；`T0–T7` 学术段位严格按反通胀标准标定（`T1` 世界级核心障碍突破、`T2` 国际顶级决定性推进、`T3` 国际一流专业进展、`T4` 优秀专业发表成果；目前均无外部人类期刊同行评审确认）。

| Track / Module | Directory | Status | External Referee Audit | Honest `T0–T7` Tier | Core Scientific Scope & Honest Boundaries |
|---|---|---|---|---|---|
| **Pure `T1/T2` Multi-Round Hunt (2027-01-01)** | [`nobel-hunt-20270101/`](nobel-hunt-20270101/) | **3 ROUNDS COMPLETE** | 2 blind red-team slaughters + 5 live hardware/FITS probes | Selection & Kill-Gate Dossier | 43 candidates screened → 5 live probes: **`F1` 3D non-radial LP collapse (`GO_T1_T2`)**, **`F2` nonlinear Bernstein–Landau (`GO`)**, **`A4+E5` 2+1 twist GR (`GO`)**, `H1` QCD axion EFT (`CAUTION`), **`G1` XRISM ALP (`KILLED` by real NASA FITS)**. |
| **`M1-NL` (3D Vlasov–Poisson Nonlinear ROI)** | [`t1-M1-nonlinear-vp-roi/`](t1-M1-nonlinear-vp-roi/) | **SEALED (`2027-01-01`)** | **Wave-5: `95 / 100`** (`ACCEPT` math & compute; 4 final copyedits sealed) | **`T3` (`7.9 / 10`)** (*CMP / ARMA* target) | Proves logarithmic-time modulo-translation nonlinear orbital instability of anisotropic OM–Plummer galaxies with zero-float exact-integer interval certificates at $r_a = 1, \sqrt{5/6}$. Restricted to OM–Plummer baseline (general two-variable upgrade in progress privately). |
| **`M2` (Spatial 4-Body Saari Conjecture)** | [`t1-M2-spatial-4body-saari/`](t1-M2-spatial-4body-saari/) | **SEALED (`2027-01-01`)** | **Wave-8: `96.4 / 100`** (Main `97` / Supp `95`, **UNCONDITIONAL `ACCEPT`**) | **`T4+` (`7.1 / 10`)** (*CMDA / Nonlinearity* target) | Imaginary-time rigidity in arbitrary dimension (zero angular momentum + time-reversal symmetry), full spatial antipodal parallelogram rigidity, and 15th-order vanishing obstruction (`4` Lean 4.37.1 files, `63` decls + `4` exact interval boxes). General spatial 4-body Saari remains open. |
| **`D2 Paper B` (CatWISE2020 × Quaia Dipole)** | [`t2-D2-cosmic-dipole/`](t2-D2-cosmic-dipole/) | **SEALED + `PC-1798` PATCHED** | **Wave-7: `88 / 100`** + Wave-8 standalone & `PC-1798` blind Red-Team `PASS` | **`T4` (`6.7 / 10`)** (*MNRAS / JCAP* target) | Quantifies Quaia `v0.1.0 → v1.0.0` selection-release dipole shift (`0.004907`, `92.6%` of kinematic prediction), `6` simultaneous systematic-template Poisson MLE refits (`2.36–2.62σ`), and `49,000`-map anisotropic cleaning transfer (`35.2%–43.2%` loss). Explicitly credits prior `Chen (2026, PC-1798)` shared-source covariance claim and defers full cross-pixel $\Lambda$CDM clustering covariance. |
| **2026 Open Problems Catalog (v3)** | [`millennium-astro-problems-v3/`](millennium-astro-problems-v3/) | **FINALIZED & VERIFIED** | `build --check` PASS · `10/10` unit tests PASS | Reference Catalog | 43 millennium-scale astrophysics open problems (`241` pinned arXiv `vN` + `20` non-arXiv refs, incl. `2609.24739v1` Lean-4 Grad counterexample, `NONARXIV-ZENODO-SCC-2026`, `NONARXIV-BUCKMASTER-NS-DEC31`, and `openai/math` Families `388`/`390`) + 49-item first-kill audit. |
| **Paper A-I (Legacy Track A)** | [`track-A-hollow-gaia/`](track-A-hollow-gaia/) | **SEALED** | **`96 / 100`** (*MNRAS / PRD*, Minor Revision; 0 Blockers) | Specialist Theory | Exact 4-regime analytic + photometric/astrometric microlensing identifiability for hollow/macroscopic dark-matter lenses screened on Gaia DR4 (`8` figures). |
| **Track B-Main & B-Wild (Legacy)** | [`track-B-tidal-bosenova/`](track-B-tidal-bosenova/) | **SEALED** | **`94 / 100`** (*PRD*) / **`89 / 100`** (*PoP / PRE*) | Specialist Numerical | 3D full-FP64 Gross–Pitaevskii tidal bosenova (`160³`) & 1D strong-field relativistic plasma hysteresis. |
| **Topics N1 / N3 / N2** | `nobel-N1/` · `N3/` · `N2/` | **PAUSED AT CLEAN CHECKPOINTS** | `N1: 82/100` (R4) · `N3: 72/100` (R3) · `N2: Wave-2.5 GPU` | Checkpointed | Cosmic birefringence multi-frequency identifiability (`N1`), AQN electrosphere + SPARC foregrounds (`N3`), black-hole superradiance Auger ionization (`N2`). |

---

## 3. Repository Layout（仓库目录结构）

```text
astro-new-physics/
├── README.md                         # This overview (updated 2027-01-01)
├── DATA_PROVENANCE.md                # Public datasets manifest & excluded raw binaries
├── MASTER_CHARTER.md                 # Project methodological charter
├── requirements.txt                  # Core Python 3.12 scientific dependencies
├── nobel-hunt-20270101/              # 3-round pure T1/T2 hunt (43 candidates + 5 live probes)
├── t1-M1-nonlinear-vp-roi/           # Sealed M1-NL (Codex W5 95/100, T3 7.9/10) + zero-float certifier
├── t1-M2-spatial-4body-saari/        # Sealed M2 (Codex W8 96.4/100 ACCEPT, T4+ 7.1/10) + Lean 4.37.1
├── t2-D2-cosmic-dipole/              # Sealed D2 Paper B (PC-1798 patched + standalone Python/JSON)
├── millennium-astro-problems-v3/     # Self-contained v3 open-problems catalog (17 verified files)
├── track-A-hollow-gaia/              # Sealed Paper A-I (96/100) + 8 PNG figures
├── track-B-tidal-bosenova/           # Sealed Track B-Main (94/100) & Track B-Wild (89/100)
├── nobel-N1-cosmic-birefringence/    # Topic N1 (Codex R4: 82/100)
├── nobel-N2-gravitational-auger/     # Topic N2 (Wave-2.5 GPU checkpoint)
├── nobel-N3-aqn-skymaps/             # Topic N3 Paper A (Codex R3: 72/100)
├── synthesis/                        # Legacy & N1/N3 Codex audit reports, first-kill audit, summaries
├── docs/                             # Audit handoff & workspace sync helper
└── data/                             # Public catalog download scripts & Gaia DR4 manifest
```

---

## 4. Quick Offline Verification（克隆后可直接跑的独立复核）

```bash
python -m pip install -r requirements.txt

# 1. Verify M1-NL zero-float interval certifier primitives & manuscript integrity
python t1-M1-nonlinear-vp-roi/seat-5/verify_certifier_primitives_final.py
python t1-M1-nonlinear-vp-roi/seat-2/verify_final_submittable.py

# 2. Verify M2 exact interval boxes, exact rank receipts & Lean 4.37.1 scope map
python t1-M2-spatial-4body-saari/seat-5/run_all_m2_w5_verification.py

# 3. Verify D2 Paper B PC-1798 patched edition (15/15 checks; standalone script in seat-4/)
python t2-D2-cosmic-dipole/seat-2/verify_paperB_pc1798_patch.py

# 4. Verify 2026 Millennium Astrophysics Open Problems Catalog v3
cd millennium-astro-problems-v3
python build_millennium_catalog_v3.py --check
python -m unittest test_catalog -v
```

For full sky-map / survey pipelines (`D2 Paper B` raw catalogs, `N1`, `N3`, Gaia DR4 screen in `Track A`, and `Probe #1` XRISM FITS), restore the official public Zenodo / NASA HEASARC archives listed in [`DATA_PROVENANCE.md`](DATA_PROVENANCE.md) and each module's manifest.

---

## 5. Research & Verification Standards

- **Strict Blind Isolation (`6-Seat` & `12-Seat` Dual-Topology Method):** Separate target/data hunting, sole-author proving/modeling, blind wild-brain invention, adversarial red-team vetoing, cleanroom independent replay, and blind deletion/value judging.
- **Anti-Inflation & Zero-Hype Policy:** Negative results, real-data kills (`G1` XRISM ALP killed by closed gate-valve + `4.11%` Au M-edge + `84.8%` Perseus ICM dilution), retired hypotheses (`N1 Track 1`), prior-work priority overlaps (`Chen 2026 PC-1798`), and realistic `T0–T7` ceilings are reported transparently rather than hidden.
