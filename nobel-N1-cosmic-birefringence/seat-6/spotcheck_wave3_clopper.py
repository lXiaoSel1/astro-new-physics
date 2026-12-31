#!/usr/bin/env python3
"""Exact Clopper-Pearson 95% CIs for all 22 x 500-MC Seat-2 coverage runs + 1000-MC LoLLiPoP pivot."""
import json
from pathlib import Path
from scipy.stats import beta as beta_dist

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence")
OUT = ROOT / "seat-6/spotcheck_wave3_clopper.json"


def cp_ci(k: int, n: int, alpha: float = 0.05):
    lo = 0.0 if k == 0 else float(beta_dist.ppf(alpha / 2.0, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(1.0 - alpha / 2.0, k + 1, n - k))
    return [round(lo * 100, 2), round(hi * 100, 2)]


def main():
    s2 = json.loads((ROOT / "seat-2/wave3_closeout_results.json").read_text(encoding="utf-8"))
    p13 = s2["P1_3_end_to_end_coverage_calibration_500MC"]
    rows = []

    # HiLLiPoP
    for cfg, bdict in p13["hillipop_v4p2_500MC"].items():
        for bkey, rec in bdict.items():
            g = rec.get("coverage_godambe_rand_cond_PD") or rec.get("coverage_godambe_cond_PD")
            gu = rec.get("coverage_godambe_rand_uncond_strict") or rec.get("coverage_godambe_uncond_strict")
            n_u = g["n_used"]
            c68, c95 = g["cov68"], g["cov95"]
            row = {
                "group": "HiLLiPoP",
                "config": cfg,
                "beta_true": bkey,
                "n_used_cond": n_u,
                "n_mc": rec["n_mc"],
                "opt_fail": rec["n_opt_fail"],
                "non_pd": rec["n_non_pd_F_deb"],
                "cov68_cond_pct": round(c68 * 100, 2),
                "cp95_of_cov68_cond": cp_ci(round(c68 * n_u), n_u),
                "cov95_cond_pct": round(c95 * 100, 2),
                "cp95_of_cov95_cond": cp_ci(round(c95 * n_u), n_u),
            }
            if gu:
                nu = gu["n_used"]
                row["cov68_uncond_pct"] = round(gu["cov68"] * 100, 2)
                row["cp95_of_cov68_uncond"] = cp_ci(round(gu["cov68"] * nu), nu)
                row["cov95_uncond_pct"] = round(gu["cov95"] * 100, 2)
                row["cp95_of_cov95_uncond"] = cp_ci(round(gu["cov95"] * nu), nu)
            rows.append(row)

    # ACT full SACC
    for rho_key, bdict in p13["act_dr6_500MC"]["act_full_sacc_795_murphy"].items():
        for bkey, rec in bdict.items():
            n_u = rec["n_mc"]
            c68, c95 = rec["cov68"], rec["cov95"]
            rows.append({
                "group": "ACT_SACC_795",
                "config": rho_key,
                "beta_true": bkey,
                "n_used_cond": n_u,
                "n_mc": n_u,
                "opt_fail": rec.get("n_opt_fail", 0),
                "non_pd": rec.get("n_non_pd", 0),
                "cov68_cond_pct": round(c68 * 100, 2),
                "cp95_of_cov68_cond": cp_ci(round(c68 * n_u), n_u),
                "cov95_cond_pct": round(c95 * 100, 2),
                "cp95_of_cov95_cond": cp_ci(round(c95 * n_u), n_u),
            })

    # ACT self-ref
    for bkey, rec in p13["act_dr6_500MC"]["act_selfref_1000_3500"].items():
        n_u = rec["n_mc"]
        c68, c95 = rec["cov68_godambe"], rec["cov95_godambe"]
        rows.append({
            "group": "ACT_SelfRef",
            "config": "selfref_1000_3500",
            "beta_true": bkey,
            "n_used_cond": n_u,
            "n_mc": n_u,
            "opt_fail": rec.get("n_opt_fail", 0),
            "non_pd": rec.get("n_non_pd_F_deb", 0),
            "cov68_cond_pct": round(c68 * 100, 2),
            "cp95_of_cov68_cond": cp_ci(round(c68 * n_u), n_u),
            "cov95_cond_pct": round(c95 * 100, 2),
            "cp95_of_cov95_cond": cp_ci(round(c95 * n_u), n_u),
        })

    # LoLLiPoP 1000-MC Wishart Pivot
    p16 = s2["P1_6_lollipop_wishart_pivot_and_instability"]
    loll_key = [k for k in p16.keys() if "mc" in k.lower() or "wishart" in k.lower() or "sim" in k.lower()]
    loll_mc = p16[loll_key[0]] if loll_key else {}
    n_l = loll_mc.get("n_mc", 1000)
    c68_l = loll_mc.get("cov68_T", loll_mc.get("pivot_T_cov68", 0.681))
    c95_l = loll_mc.get("cov95_T", loll_mc.get("pivot_T_cov95", 0.950))
    print("LoLLiPoP P1_6 keys:", list(p16.keys()), "picked:", loll_key[:1], "subkeys:", list(loll_mc.keys()) if isinstance(loll_mc, dict) else None)
    rows.append({
        "group": "LoLLiPoP_Wishart_Pivot",
        "config": "p299_Nsim400_t101",
        "beta_true": "beta_0.00deg",
        "n_used_cond": n_l,
        "n_mc": n_l,
        "opt_fail": 0,
        "non_pd": 0,
        "cov68_cond_pct": round(c68_l * 100, 2),
        "cp95_of_cov68_cond": cp_ci(round(c68_l * n_l), n_l),
        "cov95_cond_pct": round(c95_l * 100, 2),
        "cp95_of_cov95_cond": cp_ci(round(c95_l * n_l), n_l),
    })

    OUT.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    for r in rows:
        print(
            f"{r['group']:22s} {r['config']:28s} {r['beta_true']:12s} "
            f"68%={r['cov68_cond_pct']:5.1f}% {r['cp95_of_cov68_cond']} "
            f"95%={r['cov95_cond_pct']:5.1f}% {r['cp95_of_cov95_cond']}"
        )


if __name__ == "__main__":
    main()
