# Seat N3-1 Wave-2D Surgical Fix: Sentinel-Clean `Murthy+ 2010` Galactic-Pole Audit

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Seat:** `N3-1` (Data & Real-Catalog Lead)
- **Generated (UTC):** `2026-12-31T00:29:24Z`
- **Immutability & Hardware Compliance:** Strictly additive under `seat-1/`; ALL `wave1_*`, `wave2_*`, and `data/*` files preserved 100% untouched. CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), RAM `< 2 GB`, ZERO GPU.
- **Zero-Drift Guarantee:** Every table and number in this Markdown report is programmatically formatted directly from `seat-1/wave2d_murthy_pole_clean.json`.

---

## 0. Exact 64-Hex SHA-256 Receipts

| Artifact | Tag | RFC-8259 | Exact 64-Hex SHA-256 |
|---|:---:|:---:|---|
| `seat-1/wave2d_murthy_pole_clean.py` | `[CODE]` | N/A | `212fa56e93fe8e53f7ac1771feab43fcdc5bc9a67a37c3ea18294abec448cf79` |
| `seat-1/wave2d_murthy_pole_clean.json` | `[REAL]+[MODEL]` | Verified | `f23ad244f5c4b1849c32be5e626985e21d47ba91041862576b4a16009c50964f` |
| `data/galex/murthy2010_galex_diffuse_sky.tsv` (untouched input) | `[REAL]` | N/A | `a266be5fb55128b756394e4be8a3a483474b40f86abeed3b0c589ccecd1f7222` |
| `data/galex/murthy2025_ngp_dust_params.csv` (untouched input) | `[REAL]` | N/A | `7cee2dcfd4636ec2e1cb36c3b80297be008b2ca832e67cd7ae0a8b9c9005681d` |
| `seat-1/wave2_sparc_galex_matched.json` (untouched input audited) | `[REAL]+[MODEL]` | Verified | `e9f2e81fb54a7db3925bcbc32e9ed13a6c8e5bdf6397d51cb68c585bd0700c27` |

---

## 1. Forensic Sentinel Audit of `Murthy+ 2010` (`31,902` Raw Bins) `[REAL]`

In `data/galex/murthy2010_galex_diffuse_sky.tsv` (`J/ApJ/724/1389/table1`), unobserved/missing GALEX sky bins are encoded with the literal sentinel value **`-1.00`** rather than blank/NaN. Wave-2 `wave2_murthy_pole_audit.py` already excluded them from `NUV/FUV` ratios (`> 50 CU` cut) but did not filter `FUV_CU > 0` / `NUV_CU > 0` before computing pole quantiles, Welch tests, and cosecant regressions.

| Column | Total Rows | Literal `-1.00` Sentinels | Other `<= 0` Rows | Clean `> 0` Rows | NGP `b>=+80°` Removed | SGP `b<=-80°` Removed | NGP `b>=+75°` Removed | SGP `b<=-75°` Removed |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `FUV_CU` | 31902 | 544 | 1 | 31357 | 23 | 0 | 28 | 1 |
| `NUV_CU` | 31902 | 24 | 0 | 31878 | 0 | 0 | 0 | 0 |
| `TFUV_CU` | 31902 | 519 | 0 | 31383 | 14 | 0 | 19 | 1 |
| `TNUV_CU` | 31902 | 1 | 0 | 31901 | 0 | 0 | 0 | 0 |

- **Exact `FUV_CU` Sentinel Breakdown:** `544` literal `-1.00` missing-data sentinels all-sky + `1` physical zero-fluctuation bin (`-0.14 CU` at `GLAT = -55.98°`, `GLON = 0.30°`) = `545` total `<= 0` rows removed by `FUV_CU > 0` (leaving `31357` clean all-sky FUV bins).
- **Inside `|b| >= 80°`:** Exactly **`23`** NGP rows (`FUV = -1.00`) and **`0`** SGP rows are removed (`NUV_CU` has `0` / `0` sentinels inside `|b| >= 80°`). Thus `FUV > 0` and `FUV != -1.00` are **100% identical** at `|b| >= 80°`.

---

## 2. Sentinel-Clean Galactic-Pole Hemispheric Asymmetry (`|b| >= 80°` & `|b| >= 75°`) `[REAL]`

### 2.1 Primary Clean (`FUV > 0`, `NUV > 0`) vs Unfiltered Wave-2 Transparency Comparison

| Cut & Sample | Band | `N_NGP` | `N_SGP` | NGP Med (Mean, p10) [CU] | SGP Med (Mean, p10) [CU] | $\Delta_{\rm NGP-SGP}$ Med [CU] | Welch $t$ | $p$-value |
|---|---|---:|---:|---|---|---:|---:|---:|
| **`|b|>=80°` CLEAN (`FUV>0`, Primary)** | FUV | **343** | **374** | **329.98** (324.02, 157.77) | **360.72** (371.69, 277.32) | **-30.74** | **-6.4165** | **2.748e-10** |
| `|b|>=80°` Unfiltered (Wave-2, 23 `-1.00` incl.) | FUV | 366 | 374 | 322.15 (303.60, 56.04) | 360.72 (371.69, 277.32) | -38.57 | -8.2719 | 8.364e-16 |
| **`|b|>=80°` CLEAN (`NUV>0`, Primary)** | NUV | **366** | **374** | 344.54 (345.27, 245.15) | 352.10 (365.68, 284.30) | -7.56 | -3.4857 | 5.204e-04 |
| **`|b|>=80°` CLEAN (`FUV>0 & NUV>0`)** | `NUV/FUV` | **343** | **374** | 1.0703 (mean 1.4100) | 0.9848 (mean 0.9993) | +0.0855 | +4.7642 | 2.790e-06 |
| **`|b|>=75°` CLEAN (`FUV>0`, Primary)** | FUV | **785** | **791** | **341.43** (338.81, 253.01) | **355.43** (361.52, 280.43) | **-14.00** | **-5.2896** | **1.417e-07** |
| `|b|>=75°` Unfiltered (Wave-2, 28+1 incl.) | FUV | 813 | 792 | 337.44 (327.11, 192.12) | 355.43 (361.07, 280.32) | -17.99 | -7.1533 | 1.375e-12 |

- **Physical Verdict (`|b| >= 80°`):** Removing all `23` NGP `-1.00` sentinels raises NGP `p10` from `56.04 CU` to **`157.77 CU`**, NGP median from `322.15 CU` to **`329.98 CU`**, and adjusts Welch $t$ from `-8.2719` to **`-6.4165` ($p = 2.748e-10$, a `6.42σ` hemispheric FUV asymmetry)** with $\Delta_{\rm NGP-SGP} = -30.74\,\mathrm{CU}$. The scientific conclusion—significant NGP–SGP Galactic-pole asymmetry incompatible with a symmetric smooth DM halo—is fully preserved and now 100% sentinel-clean.

### 2.2 Clean All-Sky Latitude Profile (`FUV > 0` & `NUV > 0`) `[REAL]`

| `|b|` Band | `N_FUV>0` | FUV p10 / p50 / p90 [CU] | `N_NUV>0` | NUV p10 / p50 / p90 [CU] | `NUV/FUV` Med (`>50 CU`) | NGP / SGP FUV Med [CU] |
|---|---:|---|---:|---|---:|---|
| `15_30` | 7009 | 755.4 / 1338.3 / 2805.9 | 7127 | 691.9 / 1147.9 / 2189.9 | 0.855 | 1099.1 / 1618.9 |
| `30_45` | 8689 | 468.0 / 784.1 / 1520.7 | 8817 | 447.3 / 657.9 / 1133.1 | 0.847 | 675.5 / 875.7 |
| `45_60` | 7252 | 325.5 / 527.8 / 856.9 | 7408 | 345.5 / 465.5 / 674.8 | 0.894 | 511.2 / 546.8 |
| `60_70` | 3454 | 300.8 / 404.2 / 530.8 | 3522 | 312.8 / 380.9 / 484.2 | 0.961 | 401.4 / 406.5 |
| `70_80` | 2136 | 277.4 / 360.9 / 454.9 | 2158 | 287.6 / 355.0 / 455.5 | 1.010 | 366.0 / 354.7 |
| `80_90_poles` | 717 | 260.4 / 348.9 / 466.2 | 740 | 264.8 / 348.3 / 460.9 | 1.012 | 330.0 / 360.7 |

### 2.3 Clean Cosecant-Law Latitude Fits (`FUV > 0`, `NUV > 0`) `[REAL]`

- **`|b| >= 30°` (`FUV > 0`, `N = 22237`):** trimmed 2–98% slope **`+692.37 ± 6.37 CU`** per unit $\csc|b|$ ($r = +0.5971$), pole value at $\csc|b|=1$: **`372.06 CU`**.
- **`|b| >= 30°` (`NUV > 0`, `N = 22634`):** trimmed 2–98% slope **`+516.48 ± 4.18 CU`** per unit $\csc|b|$ ($r = +0.6420$), pole value at $\csc|b|=1$: **`355.51 CU`**.
- **`|b| >= 60°` (`FUV > 0`, `N = 6304`):** trimmed 2–98% slope **`+543.40 ± 21.71 CU`** ($r = +0.3064$), pole value at $\csc|b|=1$: **`347.95 CU`**.
- **`|b| >= 60°` (`NUV > 0`, `N = 6417`):** trimmed 2–98% slope **`+298.95 ± 17.67 CU`** ($r = +0.2108$), pole value at $\csc|b|=1$: **`355.45 CU`**.

---

## 3. Unchanged Downstream Tensions (`Murthy 2025` Dust Grid, AQN Spectrum, `Flambaum+ 2405.17775v2`) `[REAL]+[MODEL]`

- **`Murthy 2025` NGP Dust-Scatter Box (`a in [0.54, 0.71], g in [0.74, 0.83]`, `165` pts) `[REAL]`:** $p_0(a,g)$ spans `424.8–1217.6` CU/$\tau$; $S_{\rm dust}$ spans **`73.51 CU`** at $\tau=0.10$ and **`106.35 CU`** at $\tau=0.15$ (`4.1×–5.9×` larger than `±18 CU`).
- **AQN Electrosphere `NUV/FUV = 2.0970 ± 0.3079` `[MODEL]`:** Requires $T_{\rm AQN} = \mathbf{2.363\,\mathrm{eV}}$ (`gould_exact`; 1σ stat `2.113–2.739 eV`) or **`1.950 eV`** (`gould_plasma`), whereas MW WIM `Closure I` (`0.87 eV`) predicts `NUV/FUV = 15.81` (`15.06` plasma).
- **`Flambaum+ (2405.17775v2)` Collision `[REAL]+[MODEL]`:** Allowed window `3.35–133.81 g` ($\kappa < 0.25$) excludes **`81.90%`** (log) / **`91.55%`** (linear) of `Murthy+ (Nov 2026)`'s `100–500 g` claim.

---

## 4. `Bouquin+ 2018` `mu36corr` Float-Parsing Verification Note `[REAL]`

- **Immutable Wave-1 Loader (`aqn_data_loader.py`):** `load_bouquin_sparc_radial_profiles()` retains `mu36corr` as `str` (`2610/2704` non-empty strings, `0` parse errors under `pd.to_numeric`). Downstream callers using `aqn_data_loader.py` directly should cast `pd.to_numeric(df['mu36corr'], errors='coerce')`.
- **Wave-2 Export (`seat-1/wave2_sparc_galex_matched.json`):** Already cleanly parsed into **`2610`** finite floats (`16.584–35.814 mag/arcsec^2`) + **`94`** strict RFC-8259 `null` entries corresponding 1-to-1 with genuinely blank outer-annulus cells (`0` parse errors).
