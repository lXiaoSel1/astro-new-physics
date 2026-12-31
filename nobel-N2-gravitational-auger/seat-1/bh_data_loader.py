"""
Pure-Windows, CPU-only Verified Black-Hole Dataset Loader & Unit Convention
Module for Topic N2: Black Hole Superradiance "Gravitational Atoms" & the
Gravitational Auger Effect (arXiv:2611.18833; arXiv:2611.26541).

Hardware rules enforced at import time:
  OMP_NUM_THREADS=2, MKL_NUM_THREADS=2, OPENBLAS_NUM_THREADS=2, NUMEXPR_NUM_THREADS=2
  ZERO GPU imports or allocations.

All datasets live under:
  d:/AIForMath/projects/astro-new-physics/nobel-N2-gravitational-auger/data/
and are integrity-checked against data/manifest.json (SHA-256).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any

# Hardware thread cap before numerical imports
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import h5py
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"
MANIFEST_PATH = DATA_DIR / "manifest.json"


# =============================================================================
# 1. SHARED EXACT UNIT CONVENTIONS (CODATA 2018/2022 + IAU 2015 Nominal Solar)
#    Matches Foster & Rodd (2026, arXiv:2611.18833): hbar = c = 1, G explicit,
#    reduced Planck mass M_pl = (8*pi*G)^(-1/2), alpha = G*M*mu/(hbar*c).
# =============================================================================
@dataclass(frozen=True)
class SRUnits:
    """Exact physical constants and gravitational-atom unit conversions."""
    # Exact IAU 2015 nominal solar mass parameter GM_sun = 1.3271244e20 m^3 s^-2
    GM_SUN_M3_S2: float = 1.3271244e20
    C_M_S: float = 299792458.0
    HBAR_EV_S: float = 6.582119569e-16          # CODATA 2018 exact-derived
    G_SI: float = 6.67430e-11                   # m^3 kg^-1 s^-2 (CODATA 2018)
    EV_TO_JOULE: float = 1.602176634e-19        # SI exact
    JULIAN_YEAR_S: float = 31557600.0           # 365.25 * 86400 s
    M_PL_REDUCED_GEV: float = 2.43532346e18     # (hbar*c / (8*pi*G))^(1/2) in GeV
    M_PL_UNREDUCED_GEV: float = 1.220890e19     # (hbar*c / G)^(1/2) in GeV

    @property
    def rg_sun_m(self) -> float:
        """Gravitational radius r_g = G M_sun / c^2 in meters (~1476.625 m)."""
        return self.GM_SUN_M3_S2 / (self.C_M_S ** 2)

    @property
    def tg_sun_s(self) -> float:
        """Gravitational time t_g = G M_sun / c^3 in seconds (~4.92549e-6 s)."""
        return self.GM_SUN_M3_S2 / (self.C_M_S ** 3)

    @property
    def alpha_per_msun_ev(self) -> float:
        """Exact coefficient alpha / ((M/M_sun) * (mu/eV)) = t_g(M_sun) / hbar_eV."""
        return self.tg_sun_s / self.HBAR_EV_S

    def alpha(self, mass_msun: float | np.ndarray, mu_ev: float | np.ndarray) -> float | np.ndarray:
        """Gravitational fine-structure constant alpha = G M mu / (hbar c)."""
        return self.alpha_per_msun_ev * mass_msun * mu_ev

    def mu_ev_from_alpha(self, mass_msun: float | np.ndarray, alpha: float | np.ndarray) -> float | np.ndarray:
        """Boson mass mu [eV] corresponding to given BH mass [M_sun] and alpha."""
        return alpha / (self.alpha_per_msun_ev * mass_msun)

    def bohr_radius_m(self, mass_msun: float, alpha: float) -> float:
        """Gravitational Bohr radius a_0 = r_g / alpha^2 = hbar / (mu c alpha) [m]."""
        return (self.rg_sun_m * mass_msun) / (alpha ** 2)

    def hartree_energy_ev(self, mu_ev: float, alpha: float) -> float:
        """Gravitational Hartree energy unit E_H = mu * alpha^2 [eV]."""
        return mu_ev * (alpha ** 2)

    def horizon_r_plus_tilde(self, spin: float | np.ndarray) -> float | np.ndarray:
        """Dimensionless outer Kerr horizon radius r_+ / r_g = 1 + sqrt(1 - a_*^2)."""
        s = np.clip(spin, -0.999999, 0.999999)
        return 1.0 + np.sqrt(1.0 - s * s)

    def omega_h_tilde(self, spin: float | np.ndarray) -> float | np.ndarray:
        """Dimensionless horizon angular velocity r_g * Omega_H = a_* / (2 r_+_tilde)."""
        return spin / (2.0 * self.horizon_r_plus_tilde(spin))

    def alpha_sr_threshold(self, spin: float | np.ndarray, m: int = 1) -> float | np.ndarray:
        """Leading-order superradiant condition alpha < m * r_g * Omega_H."""
        return m * self.omega_h_tilde(spin)

    def f_cross_gev(self, alpha: float | np.ndarray) -> float | np.ndarray:
        """Foster & Rodd (2026, Eq. 7) SG-vs-attractive-quartic cancellation scale f_x ~ 0.25 alpha M_pl [GeV]."""
        return 0.25 * alpha * self.M_PL_REDUCED_GEV


UNITS = SRUnits()


# =============================================================================
# 2. MANIFEST & SHA-256 INTEGRITY VERIFICATION
# =============================================================================
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_manifest(data_dir: Path = DATA_DIR) -> dict[str, Any]:
    """Verify every file listed in data/manifest.json against on-disk SHA-256 and size."""
    mpath = data_dir / "manifest.json"
    if not mpath.exists():
        raise FileNotFoundError(f"Missing manifest: {mpath}")
    manifest = json.loads(mpath.read_text(encoding="utf-8"))
    manifest_sha = sha256_file(mpath)

    errors: list[str] = []
    listed_rels: set[str] = set()
    total_bytes = 0
    for entry in manifest["files"]:
        rel = entry["relpath"]
        listed_rels.add(rel)
        fp = data_dir / rel
        if not fp.exists():
            errors.append(f"MISSING FILE: {rel}")
            continue
        actual_bytes = fp.stat().st_size
        actual_sha = sha256_file(fp)
        total_bytes += actual_bytes
        if actual_bytes != entry["bytes"]:
            errors.append(f"SIZE MISMATCH {rel}: expected {entry['bytes']}, got {actual_bytes}")
        if actual_sha != entry["sha256"]:
            errors.append(f"SHA256 MISMATCH {rel}: expected {entry['sha256']}, got {actual_sha}")

    # Check for unlisted files in data/
    actual_rels = {
        p.relative_to(data_dir).as_posix()
        for p in data_dir.rglob("*")
        if p.is_file() and p.name != "manifest.json"
    }
    unlisted = sorted(actual_rels - listed_rels)
    if unlisted:
        errors.append(f"UNLISTED FILES IN data/: {unlisted}")

    total_mb = total_bytes / (1024 * 1024)
    if total_mb >= manifest.get("disk_cap_gb", 1.5) * 1024.0:
        errors.append(f"DISK CAP EXCEEDED: {total_mb:.2f} MB >= {manifest['disk_cap_gb']} GB")

    if errors:
        raise ValueError("Manifest integrity failure:\n  " + "\n  ".join(errors))

    return {
        "ok": True,
        "manifest_sha256": manifest_sha,
        "total_files": len(listed_rels),
        "total_bytes": total_bytes,
        "total_mb": round(total_mb, 6),
        "disk_cap_gb": manifest["disk_cap_gb"],
    }


# =============================================================================
# 3. SCHEMA-VALIDATED REAL CATALOG LOADERS
# =============================================================================
def _assert_no_nans(df: pd.DataFrame, cols: list[str], name: str) -> None:
    nan_counts = {c: int(df[c].isna().sum()) for c in cols if df[c].isna().any()}
    if nan_counts:
        raise ValueError(f"[{name}] Unexpected NaNs in required columns: {nan_counts}")


def load_lvk_bbh(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load deduplicated unified LVK BBH catalog (GWTC-1/2.1/3/4.1/5.0/6.0; 340 unique BBHs)."""
    df = pd.read_csv(data_dir / "lvk" / "lvk_gwtc_unified_bbh.csv")
    req = [
        "event_name", "catalog", "observing_run", "waveform_key",
        "mass_1_source", "mass_1_source_lower", "mass_1_source_upper",
        "mass_2_source", "mass_2_source_lower", "mass_2_source_upper",
        "final_mass_source", "chi_eff", "chi_eff_lower", "chi_eff_upper",
        "has_final_spin", "final_spin", "redshift", "snr",
    ]
    _assert_no_nans(df, req, "lvk_gwtc_unified_bbh")
    if df["event_name"].duplicated().any():
        raise ValueError("Duplicate event_name in lvk_gwtc_unified_bbh")
    if not (df["mass_1_source"] >= 3.0).all() or not (df["mass_2_source"] >= 3.0).all():
        raise ValueError("Non-BBH event (m < 3 Msun) found in lvk_gwtc_unified_bbh")
    if not ((df["chi_eff"] >= -1.0) & (df["chi_eff"] <= 1.0)).all():
        raise ValueError("Out-of-bounds chi_eff in lvk_gwtc_unified_bbh")
    fs_rows = df[df["has_final_spin"]]
    if not ((fs_rows["final_spin"] >= 0.0) & (fs_rows["final_spin"] < 1.0)).all():
        raise ValueError("Out-of-bounds final_spin in lvk_gwtc_unified_bbh")
    return df


def load_lvk_o4_waveforms(catalog: str = "GWTC-4.1", data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load raw multi-waveform Zenodo PESummaryTable HDF5 for GWTC-4.0, 4.1, 5.0, or 6.0."""
    mapping = {
        "GWTC-4.0": "IGWN-GWTC4p0-38214bd95_724-PESummaryTable.hdf5",
        "GWTC-4.1": "IGWN-GWTC4p1-18965dda8_5-PESummaryTable.hdf5",
        "GWTC-5.0": "IGWN-GWTC5p0-29ebe06b7_25-PESummaryTable.hdf5",
        "GWTC-6.0": "IGWN-GWTC6p0-31a88669f_20-PESummaryTable.hdf5",
    }
    if catalog not in mapping:
        raise KeyError(f"Unknown O4 catalog '{catalog}'; expected one of {list(mapping)}")
    fp = data_dir / "lvk" / mapping[catalog]
    with h5py.File(fp, "r") as f:
        d = f["summary_info"][:]
    df = pd.DataFrame({
        c: [x.decode() if isinstance(x, bytes) else x for x in d[c]]
        for c in d.dtype.names
    })
    _assert_no_nans(df, ["gw_name", "result_samples_key", "mass_1_source_median", "mass_2_source_median", "chi_eff_median"], catalog)
    return df


def load_xrb_anchor_spins(fiducial_only: bool = True, data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load primary-source-verified dynamically confirmed BH XRB mass+spin compilation."""
    df = pd.read_csv(data_dir / "xray_bh" / "xrb_anchor_spins.csv")
    req = [
        "name", "variant", "is_fiducial", "mass_msun", "mass_err_plus", "mass_err_minus",
        "spin", "spin_err_plus", "spin_err_minus", "spin_is_lower_limit", "spin_cl",
        "method", "age_yr_min", "age_yr_max", "mass_ref", "spin_ref",
    ]
    _assert_no_nans(df, req, "xrb_anchor_spins")
    if not (df["mass_msun"] > 0).all() or not ((df["spin"] > -1.0) & (df["spin"] <= 1.0)).all():
        raise ValueError("Out-of-bounds mass or spin in xrb_anchor_spins")
    return df[df["is_fiducial"]].reset_index(drop=True) if fiducial_only else df


def load_draghis2025_nustar(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load Draghis+ (2025, Zenodo 15801174) 245-observation NuSTAR BH XRB reflection catalog."""
    df = pd.read_csv(data_dir / "xray_bh" / "draghis2025_BH_XBs_NuSTAR_reflection.csv")
    req = ["Source", "ObsID", "MJD", "Exposure", "refl_flavor", "a", "a_p", "a_m", "Incl", "reflection_strength"]
    _assert_no_nans(df, req, "draghis2025_nustar")
    if not ((df["a"] >= -1.0) & (df["a"] <= 1.0)).all():
        raise ValueError("Out-of-bounds spin in draghis2025_nustar")
    return df


def summarize_draghis2025_per_source(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Aggregate Draghis+ 2025 multi-epoch observations per source via reflection_strength weights."""
    df = load_draghis2025_nustar(data_dir)
    rows = []
    for src, g in df.groupby("Source", sort=True):
        w = g["reflection_strength"].to_numpy(dtype=float)
        a = g["a"].to_numpy(dtype=float)
        wsum = float(np.sum(w))
        a_w = float(np.sum(a * w) / wsum) if wsum > 0 else float(np.mean(a))
        rows.append({
            "source": src,
            "n_obs": len(g),
            "a_refl_weighted": round(a_w, 4),
            "a_median": round(float(np.median(a)), 4),
            "a_min": round(float(np.min(a)), 4),
            "a_max": round(float(np.max(a)), 4),
            "a_spread": round(float(np.max(a) - np.min(a)), 4),
        })
    return pd.DataFrame(rows)


def load_reynolds2021_smbh(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load all 32 AGN/SMBH X-ray reflection spin measurements with masses from Reynolds (2021, Table 1)."""
    df = pd.read_csv(data_dir / "xray_bh" / "reynolds2021_smbh_spins.csv")
    req = ["name", "mass_msun", "mass_1e6_msun", "mass_is_approx", "spin", "spin_is_lower_limit", "reynolds2021_ref_code"]
    _assert_no_nans(df, req, "reynolds2021_smbh")
    if not (df["mass_msun"] >= 1e5).all() or not ((df["spin"] > -1.0) & (df["spin"] < 1.0)).all():
        raise ValueError("Out-of-bounds SMBH mass or spin in reynolds2021_smbh")
    return df


def load_eht_bounds(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load EHT + GRAVITY + VLBI + S-star mass/spin constraints for M87* and Sgr A*."""
    df = pd.read_csv(data_dir / "eht" / "eht_m87_sgra_bounds.csv")
    req = ["name", "constraint_id", "mass_msun", "spin_bound_type", "spin_value", "spin_range_low", "spin_range_high", "mass_ref", "spin_ref"]
    _assert_no_nans(df, req, "eht_m87_sgra_bounds")
    return df


def load_bh_binaries(binary_class: str | None = None, data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load all 26 Gaia DR4 dormant BH binaries + 5 classic spinning X-ray BH binaries."""
    df = pd.read_csv(data_dir / "binaries" / "gaia_dr4_and_xrb_binaries.csv")
    req = [
        "name", "binary_class", "mass_bh_msun", "mass_comp_msun", "comp_type",
        "period_days", "eccentricity", "distance_kpc", "spin_measured", "primary_source",
    ]
    _assert_no_nans(df, req, "gaia_dr4_and_xrb_binaries")
    if not (df["mass_bh_msun"] > 3.0).all() or not (df["period_days"] > 0.0).all():
        raise ValueError("Invalid BH mass or period in gaia_dr4_and_xrb_binaries")
    if not ((df["eccentricity"] >= 0.0) & (df["eccentricity"] < 1.0)).all():
        raise ValueError("Invalid eccentricity in gaia_dr4_and_xrb_binaries")
    if binary_class is not None:
        df = df[df["binary_class"] == binary_class].reset_index(drop=True)
    return df


def load_regge_plane_sample(
    include_smbh: bool = True,
    include_lvk_remnants: bool = True,
    include_eht_m87: bool = True,
    cygx1_variant: str = "fiducial_cf",
    data_dir: Path = DATA_DIR,
) -> pd.DataFrame:
    """
    Build a unified Regge-plane (M_BH, a_*) table across stellar-mass XRBs,
    LVK O4 BBH remnants, AGN/SMBH reflection spins, and EHT M87* (excluding
    Sgr A* by default due to Fragione & Loeb 2020 a* <= 0.1 tension).
    """
    rows: list[dict[str, Any]] = []

    # 1. XRB anchors (with selectable Cyg X-1 systematic variant)
    xrb_all = load_xrb_anchor_spins(fiducial_only=False, data_dir=data_dir)
    for _, r in xrb_all.iterrows():
        if r["name"] == "Cyg X-1":
            if r["variant"] != cygx1_variant:
                continue
        elif not bool(r["is_fiducial"]):
            continue
        rows.append({
            "name": str(r["name"]),
            "population": "XRB_anchor",
            "mass_msun": float(r["mass_msun"]),
            "spin": float(r["spin"]),
            "spin_is_lower_limit": bool(r["spin_is_lower_limit"]),
            "method": str(r["method"]),
        })

    # 2. LVK O4a/b/c BBH remnants (with unmasked final_spin)
    if include_lvk_remnants:
        lvk = load_lvk_bbh(data_dir)
        for _, r in lvk[lvk["has_final_spin"]].iterrows():
            rows.append({
                "name": f"{r['event_name']}_remnant",
                "population": f"LVK_{r['catalog']}_remnant",
                "mass_msun": float(r["final_mass_source"]),
                "spin": float(r["final_spin"]),
                "spin_is_lower_limit": False,
                "method": f"gw_pe_{r['waveform_key']}",
            })

    # 3. Reynolds 2021 AGN/SMBH reflection spins
    if include_smbh:
        smbh = load_reynolds2021_smbh(data_dir)
        for _, r in smbh.iterrows():
            rows.append({
                "name": str(r["name"]),
                "population": "AGN_SMBH_Reynolds2021",
                "mass_msun": float(r["mass_msun"]),
                "spin": float(r["spin"]),
                "spin_is_lower_limit": bool(r["spin_is_lower_limit"]),
                "method": "xray_reflection_agn",
            })

    # 4. EHT M87* conservative lower bound (|a*| >= 0.5)
    if include_eht_m87:
        eht = load_eht_bounds(data_dir)
        m87 = eht[eht["constraint_id"] == "eht2019_shadow_mass_davoudiasl_spin"].iloc[0]
        rows.append({
            "name": "M87*",
            "population": "EHT_SMBH",
            "mass_msun": float(m87["mass_msun"]),
            "spin": float(m87["spin_value"]),
            "spin_is_lower_limit": True,
            "method": "eht_shadow_jet_grmhd",
        })

    out = pd.DataFrame(rows)
    # Add characteristic superradiance threshold boson mass mu_max [eV] for m=1 (211) and m=2 (322)
    out["alpha_max_211"] = UNITS.alpha_sr_threshold(out["spin"].clip(0.0, 0.9999), m=1)
    out["alpha_max_322"] = UNITS.alpha_sr_threshold(out["spin"].clip(0.0, 0.9999), m=2)
    out["mu_max_211_ev"] = UNITS.mu_ev_from_alpha(out["mass_msun"], out["alpha_max_211"])
    out["mu_max_322_ev"] = UNITS.mu_ev_from_alpha(out["mass_msun"], out["alpha_max_322"])
    _assert_no_nans(out, list(out.columns), "regge_plane_sample")
    return out


# =============================================================================
# 4. SELF-TEST & SUMMARY REPORT
# =============================================================================
def run_self_test() -> dict[str, Any]:
    """Validate manifest, every catalog schema, zero NaNs, and print Regge-plane highlights."""
    m = verify_manifest()
    lvk = load_lvk_bbh()
    xrb_fid = load_xrb_anchor_spins(fiducial_only=True)
    xrb_all = load_xrb_anchor_spins(fiducial_only=False)
    draghis = load_draghis2025_nustar()
    draghis_sum = summarize_draghis2025_per_source()
    smbh = load_reynolds2021_smbh()
    eht = load_eht_bounds()
    bins = load_bh_binaries()
    regge = load_regge_plane_sample()

    # Validate raw O4 HDF5 loading too
    o4_counts = {}
    for cat in ["GWTC-4.0", "GWTC-4.1", "GWTC-5.0", "GWTC-6.0"]:
        hdf = load_lvk_o4_waveforms(cat)
        o4_counts[cat] = {"rows": len(hdf), "unique_events": int(hdf["gw_name"].nunique())}

    # Unit convention cross-checks (against Foster & Rodd 2026 Eq. 7)
    f_cross_0p1 = UNITS.f_cross_gev(0.1)
    assert math.isclose(f_cross_0p1, 6.0883e16, rel_tol=1e-3), f"Unexpected f_cross(0.1)={f_cross_0p1}"
    assert math.isclose(UNITS.alpha(10.0, 1.336e-12), 0.1, rel_tol=1e-2), "alpha scaling sanity check failed"

    print("=" * 78)
    print("TOPIC N2 — REAL PUBLIC BLACK-HOLE DATA LOADER SELF-TEST: ALL PASSED (0 ERRORS)")
    print("=" * 78)
    print(f"Manifest verified:  {m['total_files']} files | {m['total_mb']:.4f} MB (< {m['disk_cap_gb']} GB cap)")
    print(f"Manifest SHA-256:   {m['manifest_sha256']}")
    print("-" * 78)
    print("CATALOG COUNTS (0 NaNs / 0 schema errors across all validated tables):")
    print(f"  1. LVK Unified BBH (O1-O4c):        {len(lvk):4d} unique BBHs  (with O4 final_spin: {int(lvk['has_final_spin'].sum())})")
    for cat, cnt in lvk["catalog"].value_counts().sort_index().items():
        print(f"       - {cat:22s}: {cnt:3d} BBHs")
    print(f"     Raw O4 HDF5 tables loaded:       {o4_counts}")
    print(f"  2. XRB Anchor Spins (CF+FeKa):      {len(xrb_fid):4d} fiducial BHs ({len(xrb_all)} rows incl. systematic variants)")
    print(f"  3. Draghis+ 2025 NuSTAR Reflection: {len(draghis):4d} obs across {len(draghis_sum)} unique BH XRBs")
    print(f"  4. Reynolds 2021 AGN/SMBH Spins:    {len(smbh):4d} SMBHs (mass range {smbh['mass_msun'].min():.2e} - {smbh['mass_msun'].max():.2e} Msun)")
    print(f"  5. EHT M87* & Sgr A* Bounds:        {len(eht):4d} constraint records (2 SMBHs with systematic tensions)")
    print(f"  6. BH Binaries (Gaia DR4 + XRB):    {len(bins):4d} total ({int((bins['binary_class']=='gaia_dr4_dormant_bh').sum())} Gaia DR4 dormant + 5 classic XRBs)")
    print(f"  7. Unified Regge-Plane Sample:      {len(regge):4d} BHs spanning {regge['mass_msun'].min():.2f} - {regge['mass_msun'].max():.2e} Msun")
    print("-" * 78)
    print("SHARED UNIT CONVENTIONS (CODATA/IAU, hbar=c=1, G explicit, M_pl=(8*pi*G)^(-1/2)):")
    print(f"  r_g(1 Msun)  = {UNITS.rg_sun_m:.6f} m   | t_g(1 Msun) = {UNITS.tg_sun_s:.9e} s")
    print(f"  alpha        = {UNITS.alpha_per_msun_ev:.9e} * (M/Msun) * (mu/eV)")
    print(f"               = 0.1000 at M = 10 Msun, mu = {UNITS.mu_ev_from_alpha(10.0, 0.1):.4e} eV")
    print(f"  f_cross(0.1) = {f_cross_0p1:.4e} GeV  (Foster & Rodd 2026 Eq. 7: 6.1e16 GeV)")
    print("-" * 78)
    print("TOP REGGE-PLANE ANCHORS:")
    print("  [Stellar XRB Highest-Spin Anchors]")
    for _, r in xrb_fid.sort_values("spin", ascending=False).head(5).iterrows():
        mu211 = UNITS.mu_ev_from_alpha(r["mass_msun"], UNITS.alpha_sr_threshold(r["spin"], m=1))
        lim = ">=" if r["spin_is_lower_limit"] else " ="
        print(f"    {r['name']:14s}: M={r['mass_msun']:5.2f} Msun, a*{lim} {r['spin']:.4f} ({r['method']}), mu_max(211)={mu211:.2e} eV")
    print("  [LVK O1-O4c Top Effective-Spin BBHs (chi_eff)]")
    for _, r in lvk.nlargest(5, "chi_eff").iterrows():
        fs_str = f"a_f={r['final_spin']:.3f}" if r["has_final_spin"] else "a_f=N/A(O1-O3)"
        print(f"    {r['event_name']:16s} ({r['catalog']:8s}): m1={r['mass_1_source']:6.2f}, m2={r['mass_2_source']:5.2f}, chi_eff={r['chi_eff']:+.3f}, {fs_str}")
    print("  [LVK Highest-Mass High-Spin Pair-Instability-Gap Anchor]")
    gw23 = lvk[lvk["event_name"] == "GW231123_135430"].iloc[0]
    print(f"    {gw23['event_name']:16s} ({gw23['catalog']:8s}): m1={gw23['mass_1_source']:.2f}, m2={gw23['mass_2_source']:.2f}, M_f={gw23['final_mass_source']:.2f}, chi_eff={gw23['chi_eff']:+.3f}, a_f={gw23['final_spin']:.3f} (a1=0.90+0.10/-0.19, a2=0.80+0.20/-0.52 per 2507.08219)")
    print("  [SMBH & EHT Anchors]")
    for nm in ["NGC4051", "MCG-6-30-15", "Mrk335", "PG0804+761", "H1821+643"]:
        r = smbh[smbh["name"] == nm].iloc[0]
        mu211 = UNITS.mu_ev_from_alpha(r["mass_msun"], UNITS.alpha_sr_threshold(r["spin"], m=1))
        lim = ">=" if r["spin_is_lower_limit"] else " ="
        print(f"    {r['name']:14s}: M={r['mass_msun']:.2e} Msun, a*{lim} {r['spin']:.3f}, mu_max(211)={mu211:.2e} eV")
    m87 = eht[eht["constraint_id"] == "eht2019_shadow_mass_davoudiasl_spin"].iloc[0]
    print(f"    {'M87*':14s}: M={m87['mass_msun']:.2e} Msun, |a*|>= {m87['spin_value']:.2f}, mu_max(211)={UNITS.mu_ev_from_alpha(m87['mass_msun'], UNITS.alpha_sr_threshold(m87['spin_value'], 1)):.2e} eV")
    print("  [Gaia DR4 Dormant BH Orbital Extremes (spin unmeasured)]")
    gaia = bins[bins["binary_class"] == "gaia_dr4_dormant_bh"]
    for label, row in [
        ("Heaviest", gaia.loc[gaia["mass_bh_msun"].idxmax()]),
        ("Shortest P", gaia.loc[gaia["period_days"].idxmin()]),
        ("Highest e", gaia.loc[gaia["eccentricity"].idxmax()]),
        ("Nearest/WD", gaia.loc[gaia["distance_kpc"].idxmin()]),
    ]:
        print(f"    {label:11s} {row['name']:9s}: M_BH={row['mass_bh_msun']:5.2f} Msun, M*={row['mass_comp_msun']:.2f} Msun ({row['comp_type']}), P={row['period_days']:7.2f} d, e={row['eccentricity']:.3f}, d={row['distance_kpc']:.3f} kpc")
    print("=" * 78)
    return {
        "manifest": m,
        "n_lvk_bbh": len(lvk),
        "n_lvk_o4_final_spin": int(lvk["has_final_spin"].sum()),
        "n_xrb_fid": len(xrb_fid),
        "n_draghis_obs": len(draghis),
        "n_draghis_sources": len(draghis_sum),
        "n_smbh": len(smbh),
        "n_eht": len(eht),
        "n_gaia_dr4": int((bins["binary_class"] == "gaia_dr4_dormant_bh").sum()),
        "n_regge": len(regge),
    }


if __name__ == "__main__":
    run_self_test()
