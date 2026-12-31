# Legacy All-3 Final Surgical Closeout — Codex Re-Audit Dossier (R8 / R8 / R7)

> **Generated (UTC):** `2026-12-31T04:43:19Z` | **Codex Prior Baseline:** `synthesis/codex_audit_legacy_all3_final_gpt63_astra_max_20261231.md` (`SHA-256: 60b4a0eb2a7928ef...`)
> **Programmatic Closure Status (computed strictly from parsed JSON, ZERO hardcoded verdicts):** `overall_ok = True` (`Paper A-I = CLOSED`, `Track B-Main = CLOSED`, `Track B-Wild = CLOSED`)
> **No Synthetic Internal Scoring:** Per Codex R5 §5.3, this dossier carries ZERO predetermined internal score increments; external publication decisions and scores belong solely to the independent referee.

---

## 1. Executive Mandate Closure Table (100% Data-Driven)

| Manuscript | Codex R5 Score | Surviving Defect Closed | Quantitative Evidence (Rendered Strictly from JSON) | Gate Status |
|---|---:|---|---|---|
| **Paper A-I (R8)** | 90 / 100 | **Blocker `A8` (Prop. 2A)** | Codex cex `xi=2/3, d=1/2`: `kappa(0)=1.102041`, `u'(0+)=-0.102041`, `cavity_roots=0`, `wall_roots=1`, `x_r=0.734365990066`, `delta_0=1.224744871392`; `1,200`-shell audit violations: `class=0`, `nondeg=0` | `CLOSED` |
| **Paper A-I (R8)** | 90 / 100 | **Minor `A10` (Hybrid Quadrature)** | Hybrid GL256 (`4955` pts) + composite limb GL64 (`5045` pts); dual-branch upgrade `GL256->512` & `limb GL64->128`: `max_dA=6.39e-14`, `max_dg=3.41e-15` | `CLOSED` |
| **Paper A-I (R8)** | 90 / 100 | **Minors `A18 / A20 / A11 / A4`** | `A18` fixed-shape limit `0.13734501` vs Codex varying-shape `0.15255195`; `A20` closed-ball minima `(0.11872, 0.16720)` & global Hessian op norm `1.2928e-01`; `A11` numerical infima (`all_checks_ok=True`) | `CLOSED` |
| **Track B-Main (R8 CPU)** | 92 / 100 | **Minor `B13` (`96^3` & `160^3` Labels/Precision)** | Fresh CPU `96^3 HE(I_cube)`: `r_even=3.27e-13`, `r_full=1.05e-11`, `virial=-2.693296e-03`; fresh CPU `160^3` stretch diff `max|dpsi|=5.773e-13`; archived decimal bounds `<= 0.00064%` / `<= 0.00057%` | `CLOSED` |
| **Track B-Main (R8 CPU)** | 92 / 100 | **Minors `B16` & `B8`** | `B8` array `[0.2938, 0.2984]`, `matches_array=True`, `stale_0p2937=False`; `B16` bracket resolution & `15x/5x` finite-window scope; `NegCtrl=5/5` | `CLOSED` |
| **Track B-Wild (R7)** | 80 / 100 | **Major `W8-D` (Coupled Momentum)** | Added `+kappa*pi*B_y` (Form 1) & Noether `+(d_xi kappa)*a*E_z` (Form 2); smooth convergence orders `Form1=1.991`, `Form2=2.001`; `r6_hyst_null` disclosed | `CLOSED` |
| **Track B-Wild (R7)** | 80 / 100 | **Major `W8-A/B` (Stability & 13-cyc Transient)** | Invalid convex-sum withdrawn (`weight_sum=1.125`); 13-cyc transient reproduced: `+0.740128%` (`CFL 0.25->0.125->0.0625`: `+0.7401% -> +0.3742% -> +0.1880%`) | `CLOSED` |
| **Track B-Wild (R7)** | 80 / 100 | **Major `W8-C` (4-Channel Energy Deficit)** | `sc_kg_mobile wc=0 (48, 0.25)`: `tot=-71.671%` = `adv(-48.344%)` + `Ex_B(-23.374%)` + `trEM(+0.072%)` + `KG(-0.025%)` (`telescope_diff=2.89e-15`) | `CLOSED` |
| **Track B-Wild (R7)** | 80 / 100 | **Major `W10` (`192 ppw` Ladder & Floor Withdrawal)** | Extended ladder `96 -> 192 ppw`: `384.898x -> 215.898x` (`-43.91%`; `sE(1000)=-1.443%`, `sE(0)=-63.40%`); fixed enhancement floor withdrawn | `CLOSED` |
| **Track B-Wild (R7)** | 80 / 100 | **Minors `W9` & `W11`** | `W11` `vacuum_buffered_slab` max plasma overlap `0.0000%` vs `tapered_alpha125` `68.0397%–68.0625%`; `W9` final-window scope & qualitative Euler match; `gates=6/6`, `NegCtrl=True` | `CLOSED` |

---

## 2. Dynamic Scientific Conclusion (Mutates Directly With JSON Inputs)

- **Paper A-I (R8):** Status = **`CLOSED`** (`runtime = 47.87 s`, `all_checks_ok = True`, `1,200`-shell classification violations = `0`, Codex R5 counterexample root counts = `0` cavity / `1` wall).
- **Track B-Main (R8 CPU Polish):** Status = **`CLOSED`** (`runtime = 14.55 s`, `ZERO GPU`, `160^3` stretch uniqueness `max|dpsi| = 5.773e-13`, `B8` stale `0.2937` present = `False`, `round7_preservation = 3/3`).
- **Track B-Wild (R7 Final):** Status = **`CLOSED`** (`runtime = 777.99 s`, `smoke_mode = False`, `gates = 6/6`, `192-ppw` ratio = `215.898x` with fixed numerical floor withdrawn, `sc_kg_0` energy deficit split into `-48.344%` advection + `-23.374%` `Ex` diffusion).

---

## 3. Complete 1-to-1 Cryptographic Receipt Ledger (Full 64-Hex SHA-256)

### 3.1 New Final Closeout Artifacts (`9` files)

| Tag | Relative Path | Bytes | Full 64-Hex SHA-256 |
|---|---|---:|---|
| `L1_PY` | `track-A-hollow-gaia/round8_closeout/round8_ai_verify.py` | 143456 | `f6d4450571fcb20ba2ca662f95f89d73967091e5a6532c62d8845fcae159e6b1` |
| `L1_JSON` | `track-A-hollow-gaia/round8_closeout/round8_ai_results.json` | 30428 | `aec5be95072c1a2a4f339e36c782063ef2a39fd09949340ef190aabc245f7507` |
| `L1_MD` | `track-A-hollow-gaia/round8_closeout/round8_ai_manuscript_closeout.md` | 43659 | `cb38a82e9b57bcb8ef34aa9af22c8926f1cc485f5607165e03494d3f081b9387` |
| `L2_PY` | `track-B-tidal-bosenova/round8_closeout/round8_bmain_cpu_polish.py` | 53588 | `6e526a0c93d6f9e07f485b411a8b1f70f917e13cd262da2c414b8f32b4b579ba` |
| `L2_JSON` | `track-B-tidal-bosenova/round8_closeout/round8_bmain_results.json` | 10994 | `d6b39a5897f2565f770df0caf6ebd9711a17348635db14e89e78335ab6673afb` |
| `L2_MD` | `track-B-tidal-bosenova/round8_closeout/round8_bmain_closeout_report.md` | 12248 | `17f71af30f0dcdaaf8511ba61764bcfcfa55a426462f0bdbc5710e1b70b14995` |
| `L3_PY` | `track-B-tidal-bosenova/round7_bwild_closeout/round7_bwild_final.py` | 94512 | `bad203560c50f444570217da54780e1bcf9d1649d4b611a8a98bc0821a3d250f` |
| `L3_JSON` | `track-B-tidal-bosenova/round7_bwild_closeout/round7_bwild_results.json` | 68391 | `fbd1f1f962c51fcd5c3151557a4b5e81eb109e38f7dda89894d0c89a22e2c2da` |
| `L3_MD` | `track-B-tidal-bosenova/round7_bwild_closeout/round7_bwild_report.md` | 21915 | `e8d001efa8f707051060329a80ba994b6e71010e17c031faae263ca5eb6e1571` |

### 3.2 Preserved Prior-Round Baseline Artifacts (`9/9` Byte-Identical Verified)

| Tag | Relative Path | Bytes | Full 64-Hex SHA-256 |
|---|---|---:|---|
| `L1_R7_PY` | `track-A-hollow-gaia/round7_closeout/round7_ai_verify.py` | 147595 | `03da439d59ee8479256e006fa0ac101e57d751b1f84d476760bbd08d36e6ad39` |
| `L1_R7_JSON` | `track-A-hollow-gaia/round7_closeout/round7_ai_results.json` | 24692 | `19140b97b2178c0d4b6a05d0ca4919d12e4be2399eff84ec466c6ee24d0a4449` |
| `L1_R7_MD` | `track-A-hollow-gaia/round7_closeout/round7_ai_manuscript_closeout.md` | 50238 | `b78dfda49bb64e9efaf811f237167982722fe406b17fb2079dbec94f6ed2169e` |
| `L2_R7_PY` | `track-B-tidal-bosenova/round7_closeout/round7_bmain_gpu_closeout.py` | 128482 | `218ef85366b0d5cd96add1aac165eb171d4b47fa618b47755c3846a15473a3c6` |
| `L2_R7_JSON` | `track-B-tidal-bosenova/round7_closeout/round7_bmain_results.json` | 67731 | `7c127fe8595ba1d261089fc6ee8127d580d659a39e2bcc91cdad268c69ed6682` |
| `L2_R7_MD` | `track-B-tidal-bosenova/round7_closeout/round7_bmain_closeout_report.md` | 23136 | `6d88ace21a7e9a5154d212d961f346e61202b12d26fcc2551db149ab45a5081d` |
| `L3_R6_PY` | `track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_upgrade.py` | 136294 | `1d8d8e3cccf855ce9c6dc5b1db706e7eba443561d25706ad1a7c2817f4f5184a` |
| `L3_R6_JSON` | `track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_results.json` | 466290 | `4c6c4964c92d0b53fdedc3610f96223b85c83bf30a865114d75031430899c1a6` |
| `L3_R6_MD` | `track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_report.md` | 34742 | `dcecb54e0bfdff64796a7fd2254349fd90274b82b1b63ce394ccb2345fe8df4c` |

### 3.3 Codex R5 Referee Baseline (`synthesis/codex_audit_legacy_all3_final_gpt63_astra_max_20261231.md`)
- Full 64-Hex SHA-256: `60b4a0eb2a7928ef9f74d9e3e9a05c0fd5bd49e14b61c2de4ee1c9d702c9ebb9`
