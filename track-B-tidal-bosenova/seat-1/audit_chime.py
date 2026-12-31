import os

# Hardware safety caps (Codex running in parallel)
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import hashlib
import numpy as np
import pandas as pd


DATA_PATH = r"d:\AIForMath\projects\astro-new-physics\data\chimefrbcat2.csv"
OUT_MD = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-1\chime_audit.md"


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fmt_float(val, fmt=".4f"):
    if val is None or (isinstance(val, float) and np.isnan(val)):
        return "NaN"
    return format(val, fmt)


def main():
    file_hash = sha256_file(DATA_PATH)
    df = pd.read_csv(DATA_PATH)

    total_rows = len(df)
    sub0 = df[df["sub_num"] == 0].copy()
    total_bursts_sub0 = len(sub0)

    # Repeaters vs apparent one-offs (within sub_num == 0)
    is_rep = sub0["repeater_name"].notna() & (sub0["repeater_name"].astype(str).str.strip() != "")
    rep_bursts = sub0[is_rep].copy()
    oneoff_bursts = sub0[~is_rep].copy()

    n_rep_sources = rep_bursts["repeater_name"].nunique()
    n_rep_bursts = len(rep_bursts)
    n_oneoff_bursts = len(oneoff_bursts)

    # Also compute excluded_flag breakdown
    n_sub0_excl0 = int((sub0["excluded_flag"] == 0).sum())
    n_sub0_excl1 = int((sub0["excluded_flag"] == 1).sum())
    n_rep_excl0 = int((rep_bursts["excluded_flag"] == 0).sum())
    n_rep_excl1 = int((rep_bursts["excluded_flag"] == 1).sum())
    n_oneoff_excl0 = int((oneoff_bursts["excluded_flag"] == 0).sum())
    n_oneoff_excl1 = int((oneoff_bursts["excluded_flag"] == 1).sum())

    # Check if any repeater has sub0 rows with missing mjd_400
    missing_mjd400 = int(sub0["mjd_400"].isna().sum())
    missing_mjdinf = int(sub0["mjd_inf"].isna().sum())

    # Compute per-repeater temporal clustering stats (using mjd_400, sub_num == 0)
    records = []
    for rname, grp in rep_bursts.groupby("repeater_name"):
        grp_sorted = grp.sort_values("mjd_400").reset_index(drop=True)
        mjds = grp_sorted["mjd_400"].dropna().to_numpy(dtype=float)
        n_bursts = len(grp_sorted)
        if len(mjds) >= 2:
            mjd_min = float(mjds.min())
            mjd_max = float(mjds.max())
            span_days = mjd_max - mjd_min
            span_sec = span_days * 86400.0
            waits_days = np.diff(mjds)
            waits_sec = waits_days * 86400.0
            min_wait_sec = float(np.min(waits_sec))
            med_wait_sec = float(np.median(waits_sec))
            max_wait_sec = float(np.max(waits_sec))
            mean_rate_per_day = (n_bursts - 1) / span_days if span_days > 0 else np.inf
        else:
            mjd_min = float(mjds[0]) if len(mjds) == 1 else np.nan
            mjd_max = mjd_min
            span_days = 0.0
            span_sec = 0.0
            min_wait_sec = np.nan
            med_wait_sec = np.nan
            max_wait_sec = np.nan
            mean_rate_per_day = np.nan

        # Also check exposure (exp_up, exp_low in hours) and burst properties
        # Note: in CHIME Cat 2, exp_up/exp_low can vary slightly per burst or represent source exposure
        exp_up_vals = grp_sorted["exp_up"].dropna()
        exp_low_vals = grp_sorted["exp_low"].dropna()
        fluence_vals = grp_sorted["fluence"].dropna()
        width_vals = grp_sorted["width_fitb"].dropna()

        # Total sub-bursts across all sub_num for this repeater
        n_sub_rows = int((df["repeater_name"] == rname).sum())

        # Count bursts within 1 hour / 1 day of another burst (same transit / cluster)
        n_within_1h = int(np.sum(waits_sec <= 3600.0)) if len(mjds) >= 2 else 0
        n_within_1d = int(np.sum(waits_sec <= 86400.0)) if len(mjds) >= 2 else 0

        # Burst rate per exposure hour (upper/lower band average or exp_up)
        exp_up_med = float(exp_up_vals.median()) if len(exp_up_vals) > 0 else np.nan
        exp_low_med = float(exp_low_vals.median()) if len(exp_low_vals) > 0 else np.nan
        exp_up_max = float(exp_up_vals.max()) if len(exp_up_vals) > 0 else np.nan

        records.append({
            "repeater_name": rname,
            "n_bursts": n_bursts,
            "n_clean": int((grp_sorted["excluded_flag"] == 0).sum()),
            "n_sub_rows": n_sub_rows,
            "n_excl1": int((grp_sorted["excluded_flag"] == 1).sum()),
            "dec_med": float(grp_sorted["dec"].median()),
            "mjd_min": mjd_min,
            "mjd_max": mjd_max,
            "span_days": span_days,
            "span_sec": span_sec,
            "min_wait_sec": min_wait_sec,
            "med_wait_sec": med_wait_sec,
            "max_wait_sec": max_wait_sec,
            "mean_rate_per_day": mean_rate_per_day,
            "n_waits_le_1h": n_within_1h,
            "n_waits_le_1d": n_within_1d,
            "fluence_min": float(fluence_vals.min()) if len(fluence_vals) else np.nan,
            "fluence_med": float(fluence_vals.median()) if len(fluence_vals) else np.nan,
            "fluence_max": float(fluence_vals.max()) if len(fluence_vals) else np.nan,
            "fluence_n": int(len(fluence_vals)),
            "width_min_ms": float(width_vals.min() * 1000.0) if len(width_vals) else np.nan,
            "width_med_ms": float(width_vals.median() * 1000.0) if len(width_vals) else np.nan,
            "width_max_ms": float(width_vals.max() * 1000.0) if len(width_vals) else np.nan,
            "exp_up_med": exp_up_med,
            "exp_up_max": exp_up_max,
            "exp_low_med": exp_low_med,
            "dm_med": float(grp_sorted["dm_fitb"].median()),
        })

    rep_df = pd.DataFrame(records)

    # Define temporal clustering rankings:
    # 1) Shortest median wait time (among repeaters with >= 2 bursts)
    # 2) Highest mean burst rate = (N - 1) / span_days (with N >= 3 for non-trivial rate, and also show N >= 2)
    # 3) Shortest min wait time
    # Let's check N>=3 by median wait time and by mean rate, and N>=2 by median wait time!
    rep_ge2 = rep_df[rep_df["n_bursts"] >= 2].copy()
    rep_ge3 = rep_df[rep_df["n_bursts"] >= 3].copy()
    rep_1 = rep_df[rep_df["n_bursts"] < 2].copy()

    top10_med_wait_ge2 = rep_ge2.sort_values(["med_wait_sec", "n_bursts"], ascending=[True, False]).head(10)
    top10_med_wait_ge3 = rep_ge3.sort_values(["med_wait_sec", "n_bursts"], ascending=[True, False]).head(10)
    top10_rate_ge3 = rep_ge3.sort_values(["mean_rate_per_day", "n_bursts"], ascending=[False, False]).head(10)
    top10_min_wait_ge2 = rep_ge2.sort_values(["min_wait_sec", "n_bursts"], ascending=[True, False]).head(10)
    top10_burst_count = rep_df.sort_values(["n_bursts", "med_wait_sec"], ascending=[False, True]).head(10)

    # Detailed inspection of FRB20210601A
    frb21 = rep_bursts[rep_bursts["repeater_name"] == "FRB20210601A"].sort_values("mjd_400").reset_index(drop=True)
    frb21_all = df[df["repeater_name"] == "FRB20210601A"].sort_values(["mjd_400", "sub_num"]).reset_index(drop=True)
    frb21_waits_sec = np.diff(frb21["mjd_400"].to_numpy(dtype=float)) * 86400.0

    # Wait-time distribution across ALL repeaters
    all_waits_sec = []
    same_transit_clusters = []  # waits <= 1800 s (30 min, ~single CHIME transit window)
    for rname, grp in rep_ge2.iterrows():
        pass
    for rname, grp in rep_bursts.groupby("repeater_name"):
        g = grp.sort_values("mjd_400")
        m = g["mjd_400"].dropna().to_numpy(dtype=float)
        if len(m) >= 2:
            w = np.diff(m) * 86400.0
            all_waits_sec.extend(w.tolist())
            n_le_30m = int(np.sum(w <= 1800.0))
            if n_le_30m > 0:
                same_transit_clusters.append((rname, len(m), n_le_30m, float(np.min(w)), float(np.median(w)), float((m[-1]-m[0]))))
    all_waits_sec = np.array(all_waits_sec, dtype=float)
    same_transit_clusters.sort(key=lambda x: (-x[2], x[3]))

    # Write Markdown report
    lines = []
    lines.append("# CHIME/FRB Catalog 2 (`chimefrbcat2.csv`) Temporal Clustering & Repeater Audit")
    lines.append("")
    lines.append(f"- **Source file:** `{DATA_PATH}`")
    lines.append(f"- **SHA-256:** `{file_hash}`")
    lines.append(f"- **Generated by:** `audit_chime.py` (CPU-only, max 4 threads)")
    lines.append("")
    lines.append("## 1. Global Catalog Counts")
    lines.append("")
    lines.append(f"- **Total CSV rows (including sub-bursts):** {total_rows}")
    lines.append(f"- **Total distinct bursts (`sub_num == 0`):** {total_bursts_sub0} (missing `mjd_400`: {missing_mjd400}, missing `mjd_inf`: {missing_mjdinf})")
    lines.append(f"  - `excluded_flag == 0` (population-clean): {n_sub0_excl0}")
    lines.append(f"  - `excluded_flag == 1` (commissioning/excluded): {n_sub0_excl1}")
    lines.append(f"- **Apparent one-off bursts (`sub_num == 0`, `repeater_name` empty):** {n_oneoff_bursts} ({100.0*n_oneoff_bursts/total_bursts_sub0:.2f}% of bursts; `excluded_flag==0`: {n_oneoff_excl0}, `excluded_flag==1`: {n_oneoff_excl1})")
    lines.append(f"- **Repeater bursts (`sub_num == 0`, `repeater_name` non-empty):** {n_rep_bursts} ({100.0*n_rep_bursts/total_bursts_sub0:.2f}% of bursts; `excluded_flag==0`: {n_rep_excl0}, `excluded_flag==1`: {n_rep_excl1})")
    lines.append(f"- **Unique repeating sources (`repeater_name`):** {n_rep_sources}")
    lines.append(f"  - Repeaters with `n_bursts >= 2` in Cat 2: {len(rep_ge2)} (of which `>= 3` bursts: {len(rep_ge3)})")
    lines.append(f"  - Repeaters with only 1 burst recorded in Cat 2 (`n_bursts == 1`, e.g. prior/external association): {len(rep_1)} -> {', '.join(rep_1['repeater_name'].tolist()) if len(rep_1) else 'None'}")
    lines.append(f"- **Consecutive wait-time summary across all {len(all_waits_sec)} inter-burst intervals in Cat 2 repeaters:**")
    if len(all_waits_sec) > 0:
        lines.append(f"  - Min wait: {np.min(all_waits_sec):.3f} s; 5th pct: {np.percentile(all_waits_sec, 5):.2f} s; Median: {np.median(all_waits_sec):.2f} s ({np.median(all_waits_sec)/86400.0:.3f} d); Max: {np.max(all_waits_sec)/86400.0:.2f} d")
        lines.append(f"  - Intervals <= 1800 s (30 min, same-transit scale): {int(np.sum(all_waits_sec <= 1800.0))} / {len(all_waits_sec)} ({100.0*np.sum(all_waits_sec <= 1800.0)/len(all_waits_sec):.2f}%) across {len(same_transit_clusters)} repeaters")
        lines.append(f"  - Intervals <= 60 s: {int(np.sum(all_waits_sec <= 60.0))} / {len(all_waits_sec)}")
    lines.append("")

    lines.append("## 2. Spotlight: FRB 20210601A")
    lines.append("")
    if len(frb21) > 0:
        row21 = rep_df[rep_df["repeater_name"] == "FRB20210601A"].iloc[0]
        lines.append(f"- **Bursts (`sub_num == 0`):** {int(row21['n_bursts'])} (total rows with sub-bursts: {int(row21['n_sub_rows'])}); `excluded_flag==1`: {int(row21['n_excl1'])}")
        lines.append(f"- **MJD (`mjd_400`) range:** {row21['mjd_min']:.6f} to {row21['mjd_max']:.6f}")
        lines.append(f"- **Total MJD span:** {row21['span_days']:.6f} days = **{row21['span_sec']:.2f} seconds**")
        lines.append(f"- **Consecutive wait times (seconds, `mjd_400`):** {', '.join(f'{w:.3f}' for w in frb21_waits_sec)}")
        lines.append(f"  - Min wait: **{row21['min_wait_sec']:.3f} s**; Median wait: **{row21['med_wait_sec']:.3f} s**; Max wait: **{row21['max_wait_sec']:.3f} s**")
        lines.append(f"- **Fluence (Jy ms, {int(row21['fluence_n'])}/{int(row21['n_bursts'])} non-NaN; `FRB20210601A` burst itself has NaN fluence):** min={fmt_float(row21['fluence_min'], '.3f')}, median={fmt_float(row21['fluence_med'], '.3f')}, max={fmt_float(row21['fluence_max'], '.3f')}")
        lines.append(f"- **`width_fitb` (ms):** min={fmt_float(row21['width_min_ms'], '.3f')}, median={fmt_float(row21['width_med_ms'], '.3f')}, max={fmt_float(row21['width_max_ms'], '.3f')}")
        lines.append(f"- **Exposure (`exp_up` / `exp_low`, hr):** `exp_up` median={fmt_float(row21['exp_up_med'], '.2f')} (range {frb21['exp_up'].min():.2f}--{frb21['exp_up'].max():.2f}); `exp_low` median={fmt_float(row21['exp_low_med'], '.2f')} (all {frb21['exp_low'].min():.2f}--{frb21['exp_low'].max():.2f})")
        lines.append(f"- **DM (`dm_fitb`, pc cm^-3):** median={row21['dm_med']:.3f}")
        lines.append("")
        lines.append("### FRB 20210601A Burst-by-Burst Table (`sub_num == 0`)")
        lines.append("")
        lines.append("| tns_name | sub_bursts | mjd_400 | dt_prev (s) | snr_fitb | dm_fitb | flux (Jy) | fluence (Jy ms) | width_fitb (ms) | exp_up (hr) | exp_low (hr) |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        prev_mjd = None
        for _, r in frb21.iterrows():
            nsub = int((frb21_all["tns_name"] == r["tns_name"]).sum())
            dt = (r["mjd_400"] - prev_mjd) * 86400.0 if prev_mjd is not None else np.nan
            prev_mjd = r["mjd_400"]
            dt_str = f"{dt:.3f}" if not np.isnan(dt) else "-"
            lines.append(
                f"| {r['tns_name']} | {nsub} | {r['mjd_400']:.7f} | {dt_str} | "
                f"{fmt_float(r['snr_fitb'], '.2f')} | {fmt_float(r['dm_fitb'], '.3f')} | "
                f"{fmt_float(r['flux'], '.3f')} | {fmt_float(r['fluence'], '.3f')} | "
                f"{fmt_float(r['width_fitb']*1000.0, '.3f')} | {fmt_float(r['exp_up'], '.2f')} | {fmt_float(r['exp_low'], '.2f')} |"
            )
    lines.append("")

    def append_table(title, subdf):
        lines.append(f"## {title}")
        lines.append("")
        lines.append("| Rank | repeater_name | N (clean) | dec (deg) | MJD span (d) | Min wait (s) | Med wait (s) | Mean rate (/d) | Waits<=1h | Fluence med [min-max] (Jy ms) | Width med [min-max] (ms) | exp_up med (hr) | exp_low med (hr) |")
        lines.append("|---:|---|---:|---:|---:|---:|---:|---:|---:|---|---|---:|---:|")
        for idx, (_, r) in enumerate(subdf.iterrows(), 1):
            fl_str = f"{fmt_float(r['fluence_med'], '.2f')} [{fmt_float(r['fluence_min'], '.2f')}-{fmt_float(r['fluence_max'], '.2f')}]"
            wd_str = f"{fmt_float(r['width_med_ms'], '.2f')} [{fmt_float(r['width_min_ms'], '.2f')}-{fmt_float(r['width_max_ms'], '.2f')}]"
            span_str = f"{r['span_days']:.5f}" if r["span_days"] < 0.1 else f"{r['span_days']:.2f}"
            minw_str = f"{r['min_wait_sec']:.2f}" if r["min_wait_sec"] < 1000 else f"{r['min_wait_sec']:.1f}"
            medw_str = f"{r['med_wait_sec']:.2f}" if r["med_wait_sec"] < 1000 else f"{r['med_wait_sec']:.1f}"
            rate_str = f"{r['mean_rate_per_day']:.2f}" if r["mean_rate_per_day"] >= 0.1 else f"{r['mean_rate_per_day']:.4f}"
            lines.append(
                f"| {idx} | {r['repeater_name']} | {int(r['n_bursts'])} ({int(r['n_clean'])}) | {r['dec_med']:.2f} | {span_str} | "
                f"{minw_str} | {medw_str} | {rate_str} | {int(r['n_waits_le_1h'])} | "
                f"{fl_str} | {wd_str} | {fmt_float(r['exp_up_med'], '.2f')} | {fmt_float(r['exp_low_med'], '.2f')} |"
            )
        lines.append("")

    append_table("3. Top 10 Most Temporally Clustered Repeaters (N >= 2, sorted by Shortest Median Wait Time)", top10_med_wait_ge2)
    append_table("4. Top 10 Most Temporally Clustered Repeaters (N >= 3, sorted by Shortest Median Wait Time)", top10_med_wait_ge3)
    append_table("5. Top 10 Highest Mean Burst-Rate Repeaters (N >= 3, sorted by (N-1)/MJD_span)", top10_rate_ge3)
    append_table("6. Top 10 Repeaters by Shortest Minimum Wait Time (N >= 2)", top10_min_wait_ge2)
    append_table("7. Top 10 Most Prolific Repeaters in Cat 2 (by Burst Count N)", top10_burst_count)

    # Also list all repeaters that have >= 2 waits <= 1800 s (same-transit burst trains)
    lines.append("## 8. All Repeaters with Same-Transit Wait Times <= 1800 s (30 min)")
    lines.append("")
    lines.append("| repeater_name | N bursts | Waits <= 1800 s | Min wait (s) | Median wait (s) | Total MJD span (d) |")
    lines.append("|---|---:|---:|---:|---:|---:|")
    for rname, nb, n30, minw, medw, sp in same_transit_clusters:
        lines.append(f"| {rname} | {nb} | {n30} | {minw:.3f} | {medw:.2f} | {sp:.4f} |")
    lines.append("")

    with open(OUT_MD, "w", encoding="utf-8") as f:
        f.write("\n".join(lines))

    print(f"Wrote {OUT_MD}")
    print(f"SHA256={file_hash}")
    print(f"total_rows={total_rows}, sub0={total_bursts_sub0}, rep_bursts={n_rep_bursts}, rep_sources={n_rep_sources}, oneoffs={n_oneoff_bursts}")
    print("\nTop 10 by median wait (N>=2):")
    print(top10_med_wait_ge2[["repeater_name", "n_bursts", "span_days", "min_wait_sec", "med_wait_sec", "mean_rate_per_day", "exp_up_med", "exp_low_med"]].to_string(index=False))


if __name__ == "__main__":
    main()
