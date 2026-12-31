"""
Independent Verification of CHIME/FRB Catalog 2 (chimefrbcat2.csv)
Seat B5 (Independent Re-Computation & Verification), Track B.

Verifies:
1. Exact SHA-256 checksum, byte size, row count, column count.
2. Exact sub_num == 0 count, sub_burst counts, excluded_flag / sidelobe_flag counts.
3. Exact repeater count (unique repeater_name) and repeater burst counts.
4. Inter-burst wait-time clustering statistics (Weibull k, Goh-Barabasi burstiness B,
   sliding-window max bursts in 60s / 120s / 300s / 900s / 86400s, plus within-transit
   dt < 1800s clustering) for top episodic repeaters including FRB 20210601A.
"""

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import hashlib
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy import stats


DATA_PATH = Path(r"d:\AIForMath\projects\astro-new-physics\data\chimefrbcat2.csv")
OUT_DIR = Path(__file__).resolve().parent


def compute_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while chunk := f.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def weibull_mle_no_loc(dt: np.ndarray):
    """
    Exact 2-parameter Weibull MLE (loc=0) for positive wait times dt > 0:
      1/k + mean(ln dt) - sum(dt^k * ln dt) / sum(dt^k) = 0
    Returns (k_hat, lambda_hat, se_k_asymptotic).
    """
    dt = np.asarray(dt, dtype=np.float64)
    dt = dt[dt > 0]
    n = len(dt)
    if n < 2:
        return None, None, None
    # Normalize by geometric mean to prevent overflow in dt^k
    log_dt = np.log(dt)
    gmean = np.exp(np.mean(log_dt))
    u = dt / gmean
    log_u = log_dt - np.mean(log_dt)  # sum(log_u) == 0

    def score(k):
        uk = np.power(u, k)
        return 1.0 / k - float(np.sum(uk * log_u) / np.sum(uk))

    # Bracket k
    k_lo, k_hi = 0.02, 20.0
    while score(k_lo) < 0 and k_lo > 1e-4:
        k_lo *= 0.5
    while score(k_hi) > 0 and k_hi < 200.0:
        k_hi *= 2.0
    k_hat = float(brentq(score, k_lo, k_hi, xtol=1e-12))
    lam_hat = float(gmean * (np.mean(np.power(u, k_hat)) ** (1.0 / k_hat)))
    se_k = float(k_hat * math.sqrt(6.0 / (math.pi**2 * n)))
    return k_hat, lam_hat, se_k


def max_bursts_in_window(times_sec: np.ndarray, window_sec: float) -> tuple[int, float]:
    """Two-pointer exact maximum count of events inside [t_i, t_i + window_sec]."""
    t = np.sort(times_sec)
    n = len(t)
    if n == 0:
        return 0, 0.0
    best_cnt = 1
    best_t0 = float(t[0])
    j = 0
    for i in range(n):
        while j < n and (t[j] - t[i]) <= window_sec + 1e-9:
            j += 1
        cnt = j - i
        if cnt > best_cnt:
            best_cnt = cnt
            best_t0 = float(t[i])
    return int(best_cnt), best_t0


def burst_clustering_metrics(times_mjd: np.ndarray):
    """Compute wait-time clustering metrics from sorted MJD arrival times."""
    t_mjd = np.sort(np.asarray(times_mjd, dtype=np.float64))
    n_bursts = len(t_mjd)
    t_sec = (t_mjd - t_mjd[0]) * 86400.0
    span_days = float(t_mjd[-1] - t_mjd[0])
    dt_all = np.diff(t_sec)
    n_zero_dt = int(np.sum(dt_all <= 0))
    dt_pos = dt_all[dt_all > 0]

    # Within-transit gaps (dt < 1800 s, i.e., within a single ~30 min CHIME transit)
    dt_transit = dt_pos[dt_pos < 1800.0]

    def summarize_dt(arr):
        if len(arr) < 2:
            return None
        mu = float(np.mean(arr))
        sd = float(np.std(arr, ddof=1))
        burstiness = float((sd - mu) / (sd + mu)) if (sd + mu) > 0 else 0.0
        k_mle, lam_mle, se_k = weibull_mle_no_loc(arr)
        # Cross-check with scipy weibull_min.fit
        k_sp, _, lam_sp = stats.weibull_min.fit(arr, floc=0)
        return {
            "n_intervals": int(len(arr)),
            "min_sec": float(np.min(arr)),
            "median_sec": float(np.median(arr)),
            "mean_sec": mu,
            "std_sec": sd,
            "max_sec": float(np.max(arr)),
            "cv": float(sd / mu),
            "burstiness_B": burstiness,
            "weibull_k": k_mle,
            "weibull_k_se": se_k,
            "weibull_lambda_sec": lam_mle,
            "weibull_k_scipy_diff": abs(k_mle - float(k_sp)),
        }

    # Count distinct active days / transits (clustering gaps > 1800s)
    n_episodes = int(1 + np.sum(dt_all >= 1800.0))

    max_60, _ = max_bursts_in_window(t_sec, 60.0)
    max_120, t0_120 = max_bursts_in_window(t_sec, 120.0)
    max_300, _ = max_bursts_in_window(t_sec, 300.0)
    max_900, _ = max_bursts_in_window(t_sec, 900.0)
    max_1d, _ = max_bursts_in_window(t_sec, 86400.0)

    return {
        "n_bursts": int(n_bursts),
        "span_days": span_days,
        "n_episodes_gap1800s": n_episodes,
        "n_zero_or_neg_dt": n_zero_dt,
        "max_in_60s": max_60,
        "max_in_120s": max_120,
        "max_in_120s_mjd_start": float(t_mjd[0] + t0_120 / 86400.0),
        "max_in_300s": max_300,
        "max_in_900s": max_900,
        "max_in_86400s": max_1d,
        "all_dt": summarize_dt(dt_pos),
        "within_transit_dt_lt1800s": summarize_dt(dt_transit),
    }


def main():
    print("=== Seat B5: CHIME/FRB Catalog 2 Independent Verification ===")
    sha256 = compute_sha256(DATA_PATH)
    fsize = DATA_PATH.stat().st_size
    df = pd.read_csv(DATA_PATH)

    n_rows, n_cols = df.shape
    sub0_mask = df["sub_num"] == 0
    n_sub0 = int(sub0_mask.sum())
    n_sub_gt0 = int((df["sub_num"] > 0).sum())
    n_excl0 = int((df["excluded_flag"] == 0).sum())
    n_excl0_sub0 = int((sub0_mask & (df["excluded_flag"] == 0)).sum())
    n_sidelobe = int((df["sidelobe_flag"] == 1).sum())

    # Repeater counts
    rep_mask_all = df["repeater_name"].notna() & (df["repeater_name"].astype(str).str.strip() != "")
    n_rep_sources_all = int(df.loc[rep_mask_all, "repeater_name"].nunique())
    n_rep_sources_sub0 = int(df.loc[rep_mask_all & sub0_mask, "repeater_name"].nunique())
    n_rep_sources_excl0_sub0 = int(df.loc[rep_mask_all & sub0_mask & (df["excluded_flag"] == 0), "repeater_name"].nunique())
    n_rep_bursts_sub0 = int((rep_mask_all & sub0_mask).sum())
    n_oneoff_sub0 = int((~rep_mask_all & sub0_mask).sum())

    print(f"File: {DATA_PATH}")
    print(f"SHA-256: {sha256}")
    print(f"Size: {fsize} bytes | Shape: {n_rows} rows x {n_cols} cols")
    print(f"sub_num == 0 count: {n_sub0} (sub_num > 0 sub-bursts: {n_sub_gt0})")
    print(f"excluded_flag == 0: {n_excl0} total rows, {n_excl0_sub0} with sub_num == 0; sidelobe_flag == 1: {n_sidelobe}")
    print(f"Repeaters: {n_rep_sources_all} unique repeater_name sources "
          f"(sub0={n_rep_sources_sub0}, excl0&sub0={n_rep_sources_excl0_sub0})")
    print(f"sub_num == 0 breakdown: {n_rep_bursts_sub0} repeater bursts + {n_oneoff_sub0} non-repeater bursts = {n_rep_bursts_sub0 + n_oneoff_sub0}")

    # Group by repeater_name on sub_num == 0
    df_rep = df.loc[rep_mask_all & sub0_mask].copy()
    rep_counts = df_rep.groupby("repeater_name").size().sort_values(ascending=False)

    # Check MJD column integrity (mjd_inf vs mjd_400)
    nan_mjd_inf = int(df_rep["mjd_inf"].isna().sum())
    nan_mjd_400 = int(df_rep["mjd_400"].isna().sum())
    print(f"Repeater sub_num==0 NaN MJD counts: mjd_inf={nan_mjd_inf}, mjd_400={nan_mjd_400}")

    # Compute clustering metrics for all repeaters with >= 10 bursts, plus ensure FRB20210601A is included
    top_names = list(rep_counts[rep_counts >= 10].index)
    if "FRB20210601A" not in top_names and "FRB20210601A" in rep_counts.index:
        top_names.append("FRB20210601A")

    repeater_stats = []
    for rname in top_names:
        sub = df_rep[df_rep["repeater_name"] == rname]
        # Compute on mjd_inf (also cross-check mjd_400 difference)
        metrics_inf = burst_clustering_metrics(sub["mjd_inf"].dropna().values)
        metrics_400 = burst_clustering_metrics(sub["mjd_400"].dropna().values)
        n_excl = int((sub["excluded_flag"] == 1).sum())
        n_sl = int((sub["sidelobe_flag"] == 1).sum())
        entry = {
            "repeater_name": rname,
            "n_sub0_total": int(len(sub)),
            "n_excluded_flag": n_excl,
            "n_sidelobe_flag": n_sl,
            "metrics_mjd_inf": metrics_inf,
            "max_120s_mjd_400": metrics_400["max_in_120s"],
            "weibull_k_mjd_400": metrics_400["all_dt"]["weibull_k"] if metrics_400["all_dt"] else None,
        }
        repeater_stats.append(entry)

    # Sort by max_in_120s descending, then n_sub0_total descending for clarity in display
    print("\nTop Repeaters (>=10 bursts, sub_num==0, using mjd_inf):")
    print(f"{'Repeater':<15} {'N':>4} {'Span(d)':>8} {'Ep':>3} {'Max120s':>7} {'Max900s':>7} {'k_all':>7} {'B_all':>7} {'k_tr':>7} {'B_tr':>7}")
    for e in sorted(repeater_stats, key=lambda x: (-x["metrics_mjd_inf"]["max_in_120s"], -x["n_sub0_total"])):
        m = e["metrics_mjd_inf"]
        ka = f"{m['all_dt']['weibull_k']:.3f}" if m["all_dt"] else "N/A"
        ba = f"{m['all_dt']['burstiness_B']:.3f}" if m["all_dt"] else "N/A"
        kt = f"{m['within_transit_dt_lt1800s']['weibull_k']:.3f}" if m["within_transit_dt_lt1800s"] else "N/A"
        bt = f"{m['within_transit_dt_lt1800s']['burstiness_B']:.3f}" if m["within_transit_dt_lt1800s"] else "N/A"
        print(f"{e['repeater_name']:<15} {e['n_sub0_total']:>4} {m['span_days']:>8.2f} {m['n_episodes_gap1800s']:>3} "
              f"{m['max_in_120s']:>7} {m['max_in_900s']:>7} {ka:>7} {ba:>7} {kt:>7} {bt:>7}")

    # Detailed burst-by-burst inspection of FRB20210601A
    sub_210601 = df_rep[df_rep["repeater_name"] == "FRB20210601A"].sort_values("mjd_inf")
    t0_mjd = float(sub_210601["mjd_inf"].iloc[0])
    dt_210601 = np.diff(sub_210601["mjd_inf"].values) * 86400.0
    print("\nFRB20210601A exact burst arrival deltas (sub_num==0, mjd_inf):")
    print("  Count:", len(sub_210601), "| Total span (s):", (sub_210601["mjd_inf"].iloc[-1] - t0_mjd) * 86400.0)
    print("  Wait times dt (sec):", [round(float(x), 3) for x in dt_210601])

    out = {
        "file_path": str(DATA_PATH),
        "sha256": sha256,
        "file_size_bytes": fsize,
        "counts": {
            "total_rows": n_rows,
            "total_columns": n_cols,
            "sub_num_eq_0": n_sub0,
            "sub_num_gt_0": n_sub_gt0,
            "excluded_flag_eq_0_all_rows": n_excl0,
            "excluded_flag_eq_0_sub0": n_excl0_sub0,
            "sidelobe_flag_eq_1_all_rows": n_sidelobe,
            "unique_repeaters_all": n_rep_sources_all,
            "unique_repeaters_sub0": n_rep_sources_sub0,
            "unique_repeaters_excl0_sub0": n_rep_sources_excl0_sub0,
            "repeater_bursts_sub0": n_rep_bursts_sub0,
            "non_repeater_bursts_sub0": n_oneoff_sub0,
        },
        "top_repeaters_ge10_bursts": repeater_stats,
        "frb20210601a_detail": {
            "bursts_tns": list(sub_210601["tns_name"]),
            "mjd_inf": [float(x) for x in sub_210601["mjd_inf"]],
            "t_rel_sec": [float((x - t0_mjd) * 86400.0) for x in sub_210601["mjd_inf"]],
            "dt_sec": [float(x) for x in dt_210601],
            "flux_jy": [float(x) for x in sub_210601["flux"]],
            "fluence_jy_ms": [float(x) for x in sub_210601["fluence"]],
        },
    }

    out_path = OUT_DIR / "chime_verification.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved CHIME verification JSON to {out_path}.")


if __name__ == "__main__":
    main()
