"""Independent Gaia DR4 Frozen CSV Verification Script (Seat A5, Wave 1).

Computes exact SHA-256 hashes, byte sizes, row/column counts (cross-checked
between Python's stdlib csv.reader and pandas.read_csv), missing-value rates
across all columns and key columns, and exact summary statistics.
"""

import os

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import csv
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd


DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
OUT_DIR = Path(__file__).resolve().parent


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def count_csv_rows_stdlib(path: Path) -> tuple:
    with open(path, "r", encoding="utf-8", newline="") as f:
        reader = csv.reader(f)
        header = next(reader)
        n_rows = 0
        bad_width_rows = 0
        for row in reader:
            n_rows += 1
            if len(row) != len(header):
                bad_width_rows += 1
    return len(header), n_rows, bad_width_rows, header


def numeric_summary(series: pd.Series) -> dict:
    n_total = int(len(series))
    s_num = pd.to_numeric(series, errors="coerce")
    n_na = int(s_num.isna().sum())
    valid = s_num.dropna().to_numpy(dtype=np.float64)
    n_inf = int(np.isinf(valid).sum())
    finite = valid[np.isfinite(valid)]
    out = {
        "n_total": n_total,
        "n_non_null": int(len(valid)),
        "n_missing": n_na,
        "missing_rate": float(n_na / n_total) if n_total > 0 else 0.0,
        "n_inf": n_inf,
        "n_zero": int(np.sum(finite == 0.0)),
        "n_negative": int(np.sum(finite < 0.0)),
    }
    if len(finite) > 0:
        qs = np.percentile(finite, [1, 5, 25, 50, 75, 95, 99])
        out.update(
            {
                "min": float(np.min(finite)),
                "p1": float(qs[0]),
                "p5": float(qs[1]),
                "p25": float(qs[2]),
                "median": float(qs[3]),
                "mean": float(np.mean(finite)),
                "std_ddof1": float(np.std(finite, ddof=1)) if len(finite) > 1 else 0.0,
                "p75": float(qs[4]),
                "p95": float(qs[5]),
                "p99": float(qs[6]),
                "max": float(np.max(finite)),
            }
        )
    return out


def verify_dataset(filename: str, key_numeric_cols: list, key_cat_cols: list) -> dict:
    path = DATA_DIR / filename
    file_bytes = path.stat().st_size
    digest = sha256_file(path)

    n_cols_csv, n_rows_csv, bad_width, header_csv = count_csv_rows_stdlib(path)
    df = pd.read_csv(path)
    n_rows_pd, n_cols_pd = df.shape

    if (n_rows_csv, n_cols_csv) != (n_rows_pd, n_cols_pd) or bad_width != 0:
        raise ValueError(
            f"CSV parse mismatch in {filename}: stdlib=({n_rows_csv}, {n_cols_csv}, bad={bad_width}) "
            f"vs pandas=({n_rows_pd}, {n_cols_pd})"
        )

    all_col_missing = {}
    for col in df.columns:
        n_miss = int(df[col].isna().sum())
        all_col_missing[col] = {
            "dtype": str(df[col].dtype),
            "n_missing": n_miss,
            "missing_rate": float(n_miss / n_rows_pd),
        }

    key_numeric_stats = {col: numeric_summary(df[col]) for col in key_numeric_cols}
    key_categorical_stats = {}
    for col in key_cat_cols:
        vc = df[col].value_counts(dropna=False)
        key_categorical_stats[col] = {
            "n_missing": int(df[col].isna().sum()),
            "missing_rate": float(df[col].isna().sum() / n_rows_pd),
            "value_counts": {("NULL" if pd.isna(k) else str(k)): int(v) for k, v in vc.items()},
        }

    return {
        "filename": filename,
        "path": str(path),
        "size_bytes": int(file_bytes),
        "sha256": digest,
        "n_rows": int(n_rows_pd),
        "n_cols": int(n_cols_pd),
        "stdlib_csv_cross_check_passed": True,
        "unique_source_ids": int(df["source_id"].nunique()),
        "columns": list(df.columns),
        "all_columns_missingness": all_col_missing,
        "key_numeric_stats": key_numeric_stats,
        "key_categorical_stats": key_categorical_stats,
        "dataframe": df,
    }


def main() -> None:
    bh_key_num = [
        "m2",
        "m2_lower",
        "m2_upper",
        "m1",
        "period",
        "eccentricity",
        "astrometric_jitter",
        "inclination",
        "semi_major_axis",
        "gof",
        "significance",
        "tuwe",
        "fluxratio",
        "mass_function_astro",
        "mass_function_spectro",
        "parallax",
        "phot_g_mean_mag",
    ]
    bh_key_cat = [
        "confidence_level",
        "refute_reason",
        "solution_type",
        "subtype",
        "combination_method",
        "rv_used",
        "rv_used_in_astrometry",
    ]
    bh_res = verify_dataset("gaiadr4_BhTwoBodyOrbit.csv", bh_key_num, bh_key_cat)
    bh_df = bh_res.pop("dataframe")

    # Domain-specific checks on BhTwoBodyOrbit
    bh_res["domain_checks"] = {
        "n_confidence_level_1": int((bh_df["confidence_level"] == 1).sum()),
        "n_confidence_level_gt1": int((bh_df["confidence_level"] > 1).sum()),
        "n_m2_gt_3_msun_among_non_null": int((bh_df["m2"] > 3.0).sum()),
        "n_m2_gt_5_msun_among_non_null": int((bh_df["m2"] > 5.0).sum()),
        "n_eccentricity_ge_0p5": int((bh_df["eccentricity"] >= 0.5).sum()),
        "n_astrometric_jitter_gt_0": int((bh_df["astrometric_jitter"] > 0.0).sum()),
        "n_astrometric_jitter_eq_0": int((bh_df["astrometric_jitter"] == 0.0).sum()),
        "n_m2_present_and_jitter_present": int((bh_df["m2"].notna() & bh_df["astrometric_jitter"].notna()).sum()),
    }

    ml_key_num = [
        "paczynski0_chi2",
        "paczynski0_chi2_dof",
        "paczynski1_chi2",
        "paczynski1_chi2_dof",
        "paczynski2_chi2",
        "paczynski2_chi2_dof",
        "paczynski3_chi2",
        "paczynski3_chi2_dof",
        "paczynski3_einstein_radius",
        "paczynski3_einstein_radius_error",
        "paczynski0_u0",
        "paczynski1_u0",
        "paczynski2_u0",
        "paczynski0_te",
        "paczynski1_te",
        "paczynski2_te",
        "paczynski1_fs_g",
        "paczynski2_parallax_north",
        "paczynski2_parallax_east",
    ]
    ml_key_cat = ["paczynski3_flag_negative"]
    ml_res = verify_dataset("gaiadr4_VariMicrolensing.csv", ml_key_num, ml_key_cat)
    ml_df = ml_res.pop("dataframe")

    # Domain-specific checks on VariMicrolensing
    ml_res["domain_checks"] = {
        "n_unique_solution_id": int(ml_df["solution_id"].nunique()),
        "n_chi2_p3_lt_p0": int((ml_df["paczynski3_chi2"] < ml_df["paczynski0_chi2"]).sum()),
        "n_chi2_p3_lt_p1": int((ml_df["paczynski3_chi2"] < ml_df["paczynski1_chi2"]).sum()),
        "n_chi2_p3_lt_p2": int((ml_df["paczynski3_chi2"] < ml_df["paczynski2_chi2"]).sum()),
        "n_chi2_dof_p3_lt_p2": int((ml_df["paczynski3_chi2_dof"] < ml_df["paczynski2_chi2_dof"]).sum()),
        "n_p3_flag_negative_true": int((ml_df["paczynski3_flag_negative"] == True).sum()),
        "n_p3_flag_negative_false": int((ml_df["paczynski3_flag_negative"] == False).sum()),
        "n_p3_einstein_radius_gt_0": int((ml_df["paczynski3_einstein_radius"] > 0.0).sum()),
        "n_p3_einstein_radius_le_0": int((ml_df["paczynski3_einstein_radius"] <= 0.0).sum()),
        "n_p3_einstein_radius_snr_ge_3_and_pos": int(
            (
                (~ml_df["paczynski3_flag_negative"])
                & (ml_df["paczynski3_einstein_radius"] > 0.0)
                & (ml_df["paczynski3_einstein_radius_error"] > 0.0)
                & (
                    ml_df["paczynski3_einstein_radius"] / ml_df["paczynski3_einstein_radius_error"]
                    >= 3.0
                )
            ).sum()
        ),
        "n_p1_fs_g_gt_1_or_lt_0": int(((ml_df["paczynski1_fs_g"] > 1.0) | (ml_df["paczynski1_fs_g"] < 0.0)).sum()),
        "n_p0_u0_lt_0p3": int((ml_df["paczynski0_u0"] < 0.3).sum()),
        "n_p2_u0_lt_0p3": int((ml_df["paczynski2_u0"] < 0.3).sum()),
        "note_chi2_p3_scope": "paczynski3_chi2 is combined astrometric+photometric chi2 whereas p0/1/2_chi2 are photometric; compare chi2_dof or residuals carefully.",
    }

    payload = {
        "metadata": {
            "seat": "A5 (Independent Re-Computation & Verification)",
            "threads": 4,
        },
        "datasets": {
            "gaiadr4_BhTwoBodyOrbit": bh_res,
            "gaiadr4_VariMicrolensing": ml_res,
        },
    }

    out_path = OUT_DIR / "gaia_benchmark.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    print("Wrote:", out_path)
    for name, res in payload["datasets"].items():
        print(f"\n=== {name} ===")
        print(f"  bytes={res['size_bytes']}, sha256={res['sha256']}")
        print(f"  shape=({res['n_rows']}, {res['n_cols']}), unique_source_ids={res['unique_source_ids']}")
        print("  domain_checks:", res["domain_checks"])


if __name__ == "__main__":
    main()
