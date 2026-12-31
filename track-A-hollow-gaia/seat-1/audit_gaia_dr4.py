import os

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"

from pathlib import Path
import numpy as np
import pandas as pd

DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-1")

ML_PATH = DATA_DIR / "gaiadr4_VariMicrolensing.csv"
BH_PATH = DATA_DIR / "gaiadr4_BhTwoBodyOrbit.csv"
OUT_MD = OUT_DIR / "gaia_dr4_audit.md"


def dist_stats(series: pd.Series) -> dict:
    s = pd.to_numeric(series, errors="coerce").replace([np.inf, -np.inf], np.nan).dropna()
    if len(s) == 0:
        return {"n": 0}
    return {
        "n": int(len(s)),
        "min": float(s.min()),
        "p10": float(s.quantile(0.10)),
        "p25": float(s.quantile(0.25)),
        "median": float(s.median()),
        "mean": float(s.mean()),
        "p75": float(s.quantile(0.75)),
        "p90": float(s.quantile(0.90)),
        "p95": float(s.quantile(0.95)),
        "p99": float(s.quantile(0.99)),
        "max": float(s.max()),
    }


def fmt(val, dec=4):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return "NaN"
    if isinstance(val, (int, np.integer)):
        return str(int(val))
    if abs(val) >= 1e4 or (0 < abs(val) < 1e-3):
        return f"{val:.3e}"
    return f"{val:.{dec}f}"


def audit_microlensing(ml: pd.DataFrame) -> tuple[list[str], dict]:
    lines = []
    lines.append("## 1. Audit of `gaiadr4_VariMicrolensing.csv`")
    lines.append("")
    lines.append(f"- **Total rows x columns:** {ml.shape[0]} x {ml.shape[1]}")
    lines.append(f"- **Unique `source_id`:** {ml['source_id'].nunique()}")
    lines.append("")

    # 1.1 Reduced chi2 distributions
    lines.append("### 1.1 Reduced $\\chi^2$ (`chi2/dof`) Distributions for `paczynski0/1/2/3`")
    lines.append("")
    lines.append("| Model | N | Min | P10 | P25 | Median | Mean | P75 | P90 | P95 | P99 | Max | N(>1.0) | N(>2.0) | N(>5.0) | N(==0) |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for m in ["paczynski0", "paczynski1", "paczynski2", "paczynski3"]:
        col = f"{m}_chi2_dof"
        st = dist_stats(ml[col])
        s = ml[col]
        lines.append(
            f"| `{m}` | {st['n']} | {fmt(st['min'])} | {fmt(st['p10'])} | {fmt(st['p25'])} | "
            f"{fmt(st['median'])} | {fmt(st['mean'])} | {fmt(st['p75'])} | {fmt(st['p90'])} | "
            f"{fmt(st['p95'])} | {fmt(st['p99'])} | {fmt(st['max'])} | "
            f"{int((s > 1.0).sum())} | {int((s > 2.0).sum())} | {int((s > 5.0).sum())} | {int((s == 0.0).sum())} |"
        )
    lines.append("")
    lines.append(
        "> **Calibration Note:** Median `chi2/dof` for `paczynski0/1/2` is ~0.106–0.114, indicating Gaia DR4 photometric epoch uncertainties are conservative by a factor of ~3 in amplitude (~9 in variance). Consequently, `chi2/dof > 1.0` already represents a >9x inflation over the catalog median."
    )
    lines.append("")

    # 1.2 Astrometric Einstein radius & flag_negative
    p3_r = ml["paczynski3_einstein_radius"]
    p3_err = ml["paczynski3_einstein_radius_error"]
    p3_snr = p3_r / p3_err.replace(0, np.nan)
    p3_chi2 = ml["paczynski3_chi2_dof"]
    flag_neg = ml["paczynski3_flag_negative"].astype(bool)

    n_unfitted = int(((p3_chi2 == 0) & (p3_r == 0)).sum())
    n_fitted = int((p3_chi2 > 0).sum())
    n_flag_neg_true = int(flag_neg.sum())
    n_flag_neg_false = int((~flag_neg).sum())
    n_pos_r = int((p3_r > 0).sum())
    n_neg_r = int((p3_r < 0).sum())
    n_zero_r = int((p3_r == 0).sum())

    n_valid_unflagged_pos = int(((~flag_neg) & (p3_r > 0) & (p3_chi2 > 0)).sum())
    n_valid_snr2 = int(((~flag_neg) & (p3_r > 0) & (p3_snr >= 2.0)).sum())
    n_valid_snr3 = int(((~flag_neg) & (p3_r > 0) & (p3_snr >= 3.0)).sum())
    n_all_pos_snr3 = int(((p3_r > 0) & (p3_snr >= 3.0)).sum())

    lines.append("### 1.2 Astrometric Fit (`paczynski3`) Einstein Radius & `paczynski3_flag_negative`")
    lines.append("")
    lines.append(f"- **Total rows with non-null `paczynski3_einstein_radius`:** {int(p3_r.notna().sum())} / {len(ml)}")
    lines.append(f"- **Unfitted / sentinel `paczynski3` rows (`paczynski3_chi2_dof == 0` and `einstein_radius == 0`):** {n_unfitted}")
    lines.append(f"- **Fitted `paczynski3` rows (`paczynski3_chi2_dof > 0`):** {n_fitted}")
    lines.append(f"- **`paczynski3_flag_negative == True`:** {n_flag_neg_true} (of which {int((flag_neg & (p3_r > 0)).sum())} have `einstein_radius > 0` and {int((flag_neg & (p3_r < 0)).sum())} have `einstein_radius < 0`)")
    lines.append(f"- **`paczynski3_flag_negative == False`:** {n_flag_neg_false} (of which {n_valid_unflagged_pos} have `einstein_radius > 0`, {int((~flag_neg & (p3_r < 0)).sum())} have `einstein_radius < 0`, and {n_unfitted} have `einstein_radius == 0`)")
    lines.append(f"- **Overall `paczynski3_einstein_radius` sign counts:** positive={n_pos_r}, negative={n_neg_r}, zero={n_zero_r}")
    lines.append(f"- **Valid positive & unflagged (`flag_negative == False` & `theta_E > 0` & `chi2_dof > 0`):** {n_valid_unflagged_pos}")
    lines.append(f"  - With `SNR >= 2` (`theta_E / err >= 2`): {n_valid_snr2}")
    lines.append(f"  - With `SNR >= 3` (`theta_E / err >= 3`): {n_valid_snr3} (all `theta_E > 0` with `SNR >= 3` regardless of `flag_negative`: {n_all_pos_snr3})")
    lines.append("")
    lines.append(
        "> **Schema Caveat:** `paczynski3_flag_negative` does **not** simply equal `paczynski3_einstein_radius < 0`; 240 rows with `flag_negative == False` still have `theta_E < 0`, and 492 rows with `flag_negative == True` have `theta_E > 0` (reflecting the negative-$u_0$ / mirror parallax branch flag in Gaia DR4 astrometric fits)."
    )
    lines.append("")

    # 1.3 Point-lens failures & physical regime breakdown
    ml = ml.copy()
    ml["min_p12_chi2_dof"] = ml[["paczynski1_chi2_dof", "paczynski2_chi2_dof"]].min(axis=1)
    ml["min_p012_chi2_dof"] = ml[["paczynski0_chi2_dof", "paczynski1_chi2_dof", "paczynski2_chi2_dof"]].min(axis=1)
    ml["p3_snr"] = p3_snr

    fs_vals = ml[["paczynski1_fs_g", "paczynski1_fs_bp", "paczynski1_fs_rp"]]
    ml["fs_valid_count"] = fs_vals.notna().sum(axis=1)
    ml["fs_spread"] = fs_vals.max(axis=1) - fs_vals.min(axis=1)
    ml["chromatic_blend"] = (ml["fs_valid_count"] >= 2) & (ml["fs_spread"] > 0.1)
    ml["small_u0"] = ml["paczynski1_u0"].abs() < 0.3
    ml["high_te"] = ml["paczynski1_te"] > 100.0

    lines.append("### 1.3 Events Failing ALL Point-Lens Photometric Models (`paczynski1` and `paczynski2`)")
    lines.append("")
    for thresh in [1.0, 2.0, 5.0]:
        sub = ml[ml["min_p12_chi2_dof"] > thresh]
        sub_all_ast = sub[sub["paczynski3_chi2_dof"] > thresh]
        lines.append(f"- **`min(p1_chi2_dof, p2_chi2_dof) > {thresh:.1f}`:** {len(sub)} events "
                     f"(also `p3_chi2_dof > {thresh:.1f}`: {len(sub_all_ast)})")
        lines.append(f"  - Small impact parameter (`|p1_u0| < 0.3`): {int(sub['small_u0'].sum())}")
        lines.append(f"  - Long timescale (`p1_te > 100 d`): {int(sub['high_te'].sum())}")
        lines.append(f"  - Chromatic blending (`max(fs) - min(fs) > 0.1` across G/BP/RP): {int(sub['chromatic_blend'].sum())}")
    lines.append("")

    # 1.4 Top 15 cleanest high-residual anomalous microlensing candidates
    # Cleanliness criteria for ranking:
    # - min(p1_chi2_dof, p2_chi2_dof) > 2.0 (fails all point-lens photometric models)
    # - paczynski1_te >= 5.0 d (excludes ultra-short sub-5d single-transit glitches)
    # - valid G-band magnitude (g0 < 20.5)
    # - separate note if p3 is unfitted (chi2_dof == 0) vs fitted (chi2_dof > 0)
    clean_pool = ml[
        (ml["min_p12_chi2_dof"] > 2.0)
        & (ml["paczynski1_te"] >= 5.0)
        & (ml["paczynski0_g0"] < 20.5)
        & (ml["paczynski1_u0"].notna())
    ].copy()
    # Prefer events that also have fitted p3 astrometry or very high photometric residuals; show top 15 by min_p12_chi2_dof, and also list clean fitted-p3 subset
    top15 = clean_pool.sort_values("min_p12_chi2_dof", ascending=False).head(15)
    top15_p3fitted = clean_pool[clean_pool["paczynski3_chi2_dof"] > 0].sort_values("min_p12_chi2_dof", ascending=False).head(15)

    lines.append("### 1.4 Top 15 High-Residual Anomalous Microlensing Candidates (Clean Pool: `min(p1,p2) chi2/dof > 2`, `te >= 5 d`, `g0 < 20.5`)")
    lines.append("")
    lines.append(f"Total events in clean anomalous pool (`min(p1,p2) > 2`, `te >= 5 d`, `g0 < 20.5`): **{len(clean_pool)}** (of which **{int((clean_pool['paczynski3_chi2_dof'] > 0).sum())}** have fitted `paczynski3` astrometry).")
    lines.append("")
    lines.append("#### A. Top 15 Overall by `min(p1_chi2_dof, p2_chi2_dof)`")
    lines.append("")
    lines.append("| Rank | `source_id` | `g0` | `p1_u0` | `p1_te` (d) | `fs_G` | `fs_BP` | `fs_RP` | `p0_chi2/dof` | `p1_chi2/dof` | `p2_chi2/dof` | `p3_chi2/dof` | `theta_E` (mas) | `flag_neg` |")
    lines.append("|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for idx, (_, r) in enumerate(top15.iterrows(), 1):
        lines.append(
            f"| {idx} | `{int(r['source_id'])}` | {fmt(r['paczynski0_g0'],2)} | {fmt(r['paczynski1_u0'],4)} | "
            f"{fmt(r['paczynski1_te'],1)} | {fmt(r['paczynski1_fs_g'],3)} | {fmt(r['paczynski1_fs_bp'],3)} | "
            f"{fmt(r['paczynski1_fs_rp'],3)} | {fmt(r['paczynski0_chi2_dof'],2)} | {fmt(r['paczynski1_chi2_dof'],2)} | "
            f"{fmt(r['paczynski2_chi2_dof'],2)} | {fmt(r['paczynski3_chi2_dof'],2)} | {fmt(r['paczynski3_einstein_radius'],3)} | {r['paczynski3_flag_negative']} |"
        )
    lines.append("")

    lines.append("#### B. Top 15 With Fitted `paczynski3` Astrometry (`p3_chi2_dof > 0`)")
    lines.append("")
    lines.append("| Rank | `source_id` | `g0` | `p1_u0` | `p1_te` (d) | `fs_G` | `fs_BP` | `fs_RP` | `p1_chi2/dof` | `p2_chi2/dof` | `p3_chi2/dof` | `theta_E` +/- `err` (mas) | `flag_neg` |")
    lines.append("|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for idx, (_, r) in enumerate(top15_p3fitted.iterrows(), 1):
        lines.append(
            f"| {idx} | `{int(r['source_id'])}` | {fmt(r['paczynski0_g0'],2)} | {fmt(r['paczynski1_u0'],4)} | "
            f"{fmt(r['paczynski1_te'],1)} | {fmt(r['paczynski1_fs_g'],3)} | {fmt(r['paczynski1_fs_bp'],3)} | "
            f"{fmt(r['paczynski1_fs_rp'],3)} | {fmt(r['paczynski1_chi2_dof'],2)} | "
            f"{fmt(r['paczynski2_chi2_dof'],2)} | {fmt(r['paczynski3_chi2_dof'],2)} | "
            f"{fmt(r['paczynski3_einstein_radius'],3)} +/- {fmt(r['paczynski3_einstein_radius_error'],3)} | {r['paczynski3_flag_negative']} |"
        )
    lines.append("")

    summary = {
        "ml_rows": int(len(ml)),
        "ml_unfitted_p3": n_unfitted,
        "ml_valid_unflagged_pos_thetaE": n_valid_unflagged_pos,
        "ml_valid_snr3": n_valid_snr3,
        "ml_flag_neg_true": n_flag_neg_true,
        "ml_fail_all_phot_gt2": int((ml["min_p12_chi2_dof"] > 2.0).sum()),
        "ml_fail_all_phot_gt5": int((ml["min_p12_chi2_dof"] > 5.0).sum()),
    }
    return lines, summary


def audit_bh(bh: pd.DataFrame) -> tuple[list[str], dict]:
    lines = []
    lines.append("## 2. Audit of `gaiadr4_BhTwoBodyOrbit.csv`")
    lines.append("")
    lines.append(f"- **Total rows x columns:** {bh.shape[0]} x {bh.shape[1]}")
    lines.append(f"- **Unique `source_id`:** {bh['source_id'].nunique()}")
    lines.append("")

    # 2.1 Confidence level x refute_reason
    lines.append("### 2.1 Breakdown by `confidence_level` and `refute_reason`")
    lines.append("")
    ct = pd.crosstab(bh["confidence_level"], bh["refute_reason"].fillna("NONE"), margins=True)
    cols = list(ct.columns)
    lines.append("| `confidence_level` | " + " | ".join(str(c) for c in cols) + " |")
    lines.append("|---|" + "|".join("---:" for _ in cols) + "|")
    for idx_val, row in ct.iterrows():
        lines.append(f"| {idx_val} | " + " | ".join(str(int(row[c])) for c in cols) + " |")
    lines.append("")

    # 2.2 Distributions of orbital & diagnostic quantities
    lines.append("### 2.2 Distributions of Key Parameters (Overall and by `confidence_level`)")
    lines.append("")
    params = ["period", "eccentricity", "m1", "m2", "astrometric_jitter", "tuwe", "gof", "fluxratio"]
    lines.append("| Parameter | Subset | N | Min | P10 | Median | Mean | P90 | Max |")
    lines.append("|---|---|---:|---:|---:|---:|---:|---:|---:|")
    for p in params:
        for label, df_sub in [("All", bh), ("conf=1", bh[bh["confidence_level"] == 1]), ("conf=2", bh[bh["confidence_level"] == 2]), ("conf=3", bh[bh["confidence_level"] == 3])]:
            st = dist_stats(df_sub[p])
            if st["n"] == 0:
                lines.append(f"| `{p}` | {label} | 0 | - | - | - | - | - | - |")
            else:
                lines.append(
                    f"| `{p}` | {label} | {st['n']} | {fmt(st['min'],3)} | {fmt(st['p10'],3)} | "
                    f"{fmt(st['median'],3)} | {fmt(st['mean'],3)} | {fmt(st['p90'],3)} | {fmt(st['max'],3)} |"
                )
    lines.append("")

    # 2.3 Flagged unusual systems
    bh = bh.copy()
    flags = []
    for _, r in bh.iterrows():
        reasons = []
        if pd.notna(r["astrometric_jitter"]) and r["astrometric_jitter"] >= 0.08:
            reasons.append(f"high_jitter({r['astrometric_jitter']:.3f})")
        if pd.notna(r["m2"]) and r["m2"] < 5.0:
            reasons.append(f"mass_gap_m2({r['m2']:.2f})")
        if pd.notna(r["m2"]) and r["m2"] >= 20.0:
            reasons.append(f"massive_m2({r['m2']:.2f})")
        if pd.notna(r["tuwe"]) and r["tuwe"] >= 1.05:
            reasons.append(f"high_tuwe({r['tuwe']:.3f})")
        if pd.notna(r["gof"]) and r["gof"] >= 5.0:
            reasons.append(f"high_gof({r['gof']:.2f})")
        if pd.notna(r["fluxratio"]) and abs(r["fluxratio"]) >= 0.05:
            reasons.append(f"nonzero_fluxratio({r['fluxratio']:.3f})")
        if pd.notna(r["period"]) and r["period"] < 15.0:
            reasons.append(f"short_period({r['period']:.2f}d)")
        if bool(r["special_solution_flag"]):
            reasons.append("special_sol_flag")
        if reasons:
            flags.append((r, "; ".join(reasons)))

    lines.append("### 2.3 Flagged Unusual / High-Jitter / Mass-Gap / Non-BH-Like Systems")
    lines.append("")
    lines.append("Criteria applied: `astrometric_jitter >= 0.08 mas`, `m2 < 5.0 M_sun` (mass gap), `m2 >= 20.0 M_sun`, `tuwe >= 1.05`, `gof >= 5.0`, `|fluxratio| >= 0.05`, `period < 15 d`, or `special_solution_flag == True`.")
    lines.append(f"Total flagged systems: **{len(flags)} / {len(bh)}**.")
    lines.append("")
    lines.append("| `gaia_black_hole_name` | `source_id` | Conf | `refute_reason` | `P` (d) | `e` | `m1` | `m2` | `jitter` | `tuwe` | `gof` | `fluxratio` | Flags | `notes` |")
    lines.append("|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|")
    # Sort by confidence_level asc, then number of flags desc
    flags_sorted = sorted(flags, key=lambda x: (int(x[0]["confidence_level"]), -len(x[1].split(";")), -float(x[0]["astrometric_jitter"] if pd.notna(x[0]["astrometric_jitter"]) else -1)))
    for r, flag_str in flags_sorted:
        name = r["gaia_black_hole_name"] if pd.notna(r["gaia_black_hole_name"]) else r["gaia_black_hole_candidate_id"]
        ref = r["refute_reason"] if pd.notna(r["refute_reason"]) else "-"
        note = str(r["notes"]).replace("|", "/") if pd.notna(r["notes"]) else "-"
        lines.append(
            f"| {name} | `{int(r['source_id'])}` | {int(r['confidence_level'])} | {ref} | "
            f"{fmt(r['period'],2)} | {fmt(r['eccentricity'],3)} | {fmt(r['m1'],2)} | {fmt(r['m2'],2)} | "
            f"{fmt(r['astrometric_jitter'],3)} | {fmt(r['tuwe'],3)} | {fmt(r['gof'],2)} | {fmt(r['fluxratio'],3)} | "
            f"{flag_str} | {note} |"
        )
    lines.append("")

    summary = {
        "bh_rows": int(len(bh)),
        "bh_conf1": int((bh["confidence_level"] == 1).sum()),
        "bh_conf2": int((bh["confidence_level"] == 2).sum()),
        "bh_conf3": int((bh["confidence_level"] == 3).sum()),
        "bh_flagged": int(len(flags)),
        "bh_conf1_flagged": int(sum(1 for r, _ in flags if r["confidence_level"] == 1)),
    }
    return lines, summary


def main():
    ml = pd.read_csv(ML_PATH)
    bh = pd.read_csv(BH_PATH)

    ml_lines, ml_sum = audit_microlensing(ml)
    bh_lines, bh_sum = audit_bh(bh)

    header = [
        "# Gaia DR4 Frozen Dataset Audit (`VariMicrolensing` & `BhTwoBodyOrbit`)",
        "",
        "Generated deterministically by `audit_gaia_dr4.py` (CPU-only, max 4 threads).",
        "",
        "## Executive Summary",
        f"- **`gaiadr4_VariMicrolensing.csv`:** {ml_sum['ml_rows']} events; {ml_sum['ml_unfitted_p3']} unfitted `paczynski3` (`chi2_dof == 0`, `theta_E == 0`); {ml_sum['ml_flag_neg_true']} with `paczynski3_flag_negative == True`; {ml_sum['ml_valid_unflagged_pos_thetaE']} positive unflagged `theta_E` ({ml_sum['ml_valid_snr3']} at `SNR >= 3`); {ml_sum['ml_fail_all_phot_gt2']} events fail all point-lens photometric models at `chi2/dof > 2.0` ({ml_sum['ml_fail_all_phot_gt5']} at `> 5.0`).",
        f"- **`gaiadr4_BhTwoBodyOrbit.csv`:** {bh_sum['bh_rows']} systems ({bh_sum['bh_conf1']} conf=1, {bh_sum['bh_conf2']} conf=2, {bh_sum['bh_conf3']} conf=3); {bh_sum['bh_flagged']} total flagged anomalous/notable systems ({bh_sum['bh_conf1_flagged']} in conf=1).",
        "",
    ]

    OUT_MD.write_text("\n".join(header + ml_lines + bh_lines), encoding="utf-8")
    print("Wrote:", OUT_MD)
    print("ML summary:", ml_sum)
    print("BH summary:", bh_sum)


if __name__ == "__main__":
    main()
