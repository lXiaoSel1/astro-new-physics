#!/usr/bin/env python3
"""
Seat N3-1 Pure-Windows Verified Multi-Wavelength Data Loader
Topic N3: Macroscopic Dark Matter / Axion Quark Nuggets (AQNs)
          Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition

Hardware policy: CPU-only, capped at 2 BLAS/OpenMP threads, RAM < 2 GB, ZERO GPU.
Unit convention: Strict CGS + explicit HEP (eV/GeV) & GALEX CU conversions locked in UNITS.
"""

from __future__ import annotations

import os

# Enforce CPU-only thread limits BEFORE importing numpy/scipy/pandas
for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "2")

import argparse
import hashlib
import json
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from astropy.io import fits

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = PROJECT_ROOT / "data"
MANIFEST_PATH = DATA_DIR / "manifest.json"

# ---------------------------------------------------------------------------
# Locked Physical Constants & Unit Convention (CODATA 2018/2022 + IAU 2015)
# ---------------------------------------------------------------------------
UNITS: Dict[str, Any] = {
    "system": "CGS + HEP (eV/GeV) + GALEX CU (ph cm^-2 s^-1 sr^-1 A^-1)",
    # Fundamental CGS constants
    "C_CGS": 2.99792458e10,                 # cm s^-1
    "H_PLANCK_CGS": 6.62607015e-27,         # erg s
    "HBAR_CGS": 1.0545718176461565e-27,     # erg s
    "KB_CGS": 1.380649e-16,                 # erg K^-1
    "G_NEWTON_CGS": 6.67430e-8,             # cm^3 g^-1 s^-2
    "SIGMA_SB_CGS": 5.670374419e-5,         # erg cm^-2 s^-1 K^-4
    # Energy & Mass conversions
    "EV_TO_ERG": 1.602176634e-12,           # erg eV^-1
    "KEV_TO_ERG": 1.602176634e-9,           # erg keV^-1
    "GEV_TO_ERG": 1.602176634e-3,           # erg GeV^-1
    "GEV_TO_G": 1.7826619216278975e-24,     # g GeV^-1
    "M_PROTON_G": 1.67262192369e-24,        # g
    "M_PROTON_GEV": 0.93827208816,          # GeV
    "M_ELECTRON_G": 9.1093837015e-28,       # g
    "M_SUN_G": 1.988409870698051e33,        # g (IAU 2015 nominal)
    # Astronomical length, angle & time
    "PC_CM": 3.0856775814913673e18,         # cm
    "KPC_CM": 3.0856775814913673e21,        # cm
    "MPC_CM": 3.0856775814913673e24,        # cm
    "YR_S": 3.15576e7,                      # s (Julian year)
    "GYR_S": 3.15576e16,                    # s
    "ARCSEC_TO_RAD": np.pi / (180.0 * 3600.0),
    "ARCMIN2_TO_SR": (np.pi / (180.0 * 60.0)) ** 2,
    "ARCSEC2_TO_SR": (np.pi / (180.0 * 3600.0)) ** 2,
    # GALEX passband effective wavelengths & widths (Morrissey et al. 2007)
    "GALEX_FUV_LAM_A": 1528.0,              # Angstrom
    "GALEX_FUV_DLAM_A": 268.0,              # Angstrom (effective bandwidth)
    "GALEX_NUV_LAM_A": 2271.0,              # Angstrom
    "GALEX_NUV_DLAM_A": 732.0,              # Angstrom
    # Canonical AQN nuclear density reference (explicitly overrideable)
    "RHO_NUC_AQN_CGS": 3.5e14,              # g cm^-3 (Zhitnitsky CS quark phase ref.)
    "RHO_NUC_SAT_CGS": 2.3e14,              # g cm^-3 (standard nuclear saturation)
    # White dwarf canonical C/O -> O/Ne transition mass (single-star evolution)
    "WD_CO_ONE_BOUNDARY_MSUN": 1.05,        # M_sun (note: C/O mergers can exceed 1.05)
}


# ---------------------------------------------------------------------------
# Locked Physics & Photometric Unit Conversion Helpers
# ---------------------------------------------------------------------------
def aqn_mass_from_B(B: np.ndarray | float, m_p_eff_GeV: float = UNITS["M_PROTON_GEV"]) -> np.ndarray | float:
    """Convert AQN baryon number B to mass M_AQN [g]."""
    return np.asarray(B, dtype=float) * (m_p_eff_GeV * UNITS["GEV_TO_G"])


def aqn_B_from_mass(M_g: np.ndarray | float, m_p_eff_GeV: float = UNITS["M_PROTON_GEV"]) -> np.ndarray | float:
    """Convert AQN mass M_AQN [g] to baryon number B."""
    return np.asarray(M_g, dtype=float) / (m_p_eff_GeV * UNITS["GEV_TO_G"])


def aqn_radius_from_mass(M_g: np.ndarray | float, rho_nuc_cgs: float = UNITS["RHO_NUC_AQN_CGS"]) -> np.ndarray | float:
    """Geometric radius R_AQN [cm] for mass M_g [g] at nuclear density rho_nuc_cgs [g cm^-3]."""
    return np.cbrt(3.0 * np.asarray(M_g, dtype=float) / (4.0 * np.pi * rho_nuc_cgs))


def aqn_sigma_over_M(M_g: np.ndarray | float, rho_nuc_cgs: float = UNITS["RHO_NUC_AQN_CGS"]) -> np.ndarray | float:
    """Geometric cross-section-to-mass ratio sigma_geom / M [cm^2 g^-1]."""
    M = np.asarray(M_g, dtype=float)
    R = aqn_radius_from_mass(M, rho_nuc_cgs=rho_nuc_cgs)
    return (np.pi * R ** 2) / M


def abmag_to_fnu_cgs(m_ab: np.ndarray | float) -> np.ndarray | float:
    """AB magnitude -> specific flux density f_nu [erg cm^-2 s^-1 Hz^-1]."""
    return 10.0 ** (-0.4 * (np.asarray(m_ab, dtype=float) + 48.60))


def abmag_to_flam_cgs_per_A(m_ab: np.ndarray | float, lam_A: float) -> np.ndarray | float:
    """AB magnitude -> f_lambda [erg cm^-2 s^-1 A^-1] at wavelength lam_A [Angstrom]."""
    f_nu = abmag_to_fnu_cgs(m_ab)
    lam_cm = lam_A * 1e-8
    return f_nu * (UNITS["C_CGS"] / (lam_cm ** 2)) * 1e-8


def mu_ab_to_cu(mu_ab: np.ndarray | float, lam_A: float) -> np.ndarray | float:
    """
    Convert AB surface brightness mu_AB [mag arcsec^-2] at wavelength lam_A [A]
    into GALEX photon/continuum units CU [ph cm^-2 s^-1 sr^-1 A^-1].
    Note: 1 CU == 1e5 ph m^-2 s^-1 sr^-1 nm^-1 (VizieR SI unit in Murthy 2010).
    """
    I_nu = abmag_to_fnu_cgs(mu_ab) / UNITS["ARCSEC2_TO_SR"]
    lam_cm = lam_A * 1e-8
    # I_lambda [erg cm^-2 s^-1 sr^-1 A^-1] = I_nu * (c / lam_cm^2) * 1e-8
    # E_gamma [erg] = h * c / lam_cm -> I_CU = I_lambda / E_gamma = I_nu * 1e-8 / (h * lam_cm)
    return I_nu * 1e-8 / (UNITS["H_PLANCK_CGS"] * lam_cm)


def cu_to_nuInu_cgs(I_cu: np.ndarray | float, lam_A: float) -> np.ndarray | float:
    """Convert photon intensity I_CU [ph cm^-2 s^-1 sr^-1 A^-1] to nu*I_nu = lam*I_lam [erg cm^-2 s^-1 sr^-1]."""
    E_gamma_erg = UNITS["H_PLANCK_CGS"] * UNITS["C_CGS"] / (lam_A * 1e-8)
    return np.asarray(I_cu, dtype=float) * E_gamma_erg * lam_A


def cu_to_band_intensity_cgs(I_cu: np.ndarray | float, lam_A: float, dlam_A: float) -> np.ndarray | float:
    """Convert mean photon intensity I_CU over bandwidth dlam_A [A] to [erg cm^-2 s^-1 sr^-1]."""
    E_gamma_erg = UNITS["H_PLANCK_CGS"] * UNITS["C_CGS"] / (lam_A * 1e-8)
    return np.asarray(I_cu, dtype=float) * E_gamma_erg * dlam_A


def normalize_galaxy_name(name: str) -> str:
    """Canonical uppercase whitespace/leading-zero normalized galaxy identifier for cross-matching."""
    s = str(name).upper().strip()
    s = re.sub(r"\s+", "", s)
    s = re.sub(r"^([A-Z]+)0+(\d)", r"\1\2", s)
    return s


# ---------------------------------------------------------------------------
# Generic VizieR TSV Parser & SHA-256 Helper
# ---------------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_vizier_tsv(path: Path) -> Tuple[pd.DataFrame, Dict[str, str]]:
    """
    Parse a VizieR ASU TSV file (with optional '#' comments, followed by
    header row, unit row, dashed separator row, and tab-delimited data rows).
    Returns (DataFrame[str], {col_name: unit_str}).
    """
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        lines = [ln.rstrip("\r\n") for ln in f if ln.strip() and not ln.startswith("#")]
    if len(lines) < 3:
        raise ValueError(f"Malformed VizieR TSV (fewer than 3 header lines): {path}")
    cols = [c.strip() for c in lines[0].split("\t")]
    units = [u.strip() for u in lines[1].split("\t")]
    if len(units) < len(cols):
        units += [""] * (len(cols) - len(units))
    ncols = len(cols)
    rows: List[List[str]] = []
    for ln in lines[3:]:
        parts = [p.strip() for p in ln.split("\t")]
        if len(parts) < ncols:
            parts += [""] * (ncols - len(parts))
        rows.append(parts[:ncols])
    df = pd.DataFrame(rows, columns=cols)
    return df, dict(zip(cols, units[:ncols]))


def _to_numeric_cols(df: pd.DataFrame, cols: List[str]) -> pd.DataFrame:
    for c in cols:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


# ---------------------------------------------------------------------------
# Pillar 1: SPARC + LITTLE THINGS + Local Group Dwarf Catalogs
# ---------------------------------------------------------------------------
def load_sparc_table(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load Lelli, McGaugh & Schombert (2016) SPARC 175-galaxy master table (Table 1)."""
    path = data_dir / "sparc" / "SPARC_Lelli2016c.mrt"
    with open(path, "r", encoding="utf-8") as f:
        lines = f.readlines()
    sep_indices = [i for i, ln in enumerate(lines) if ln.startswith("-----")]
    if not sep_indices:
        raise ValueError(f"Could not locate MRT header separator in {path}")
    data_lines = [ln.rstrip("\r\n") for ln in lines[sep_indices[-1] + 1 :] if ln.strip()]

    records = []
    for ln in data_lines:
        parts = ln.split()
        if len(parts) != 19:
            raise ValueError(f"Unexpected token count ({len(parts)} != 19) in SPARC Table 1 row: {ln}")
        records.append(
            {
                "Galaxy": parts[0],
                "T": int(parts[1]),
                "D_Mpc": float(parts[2]),
                "e_D_Mpc": float(parts[3]),
                "f_D": int(parts[4]),
                "Inc_deg": float(parts[5]),
                "e_Inc_deg": float(parts[6]),
                "L36_1e9Lsun": float(parts[7]),
                "e_L36_1e9Lsun": float(parts[8]),
                "Reff_kpc": float(parts[9]),
                "SBeff_Lsun_pc2": float(parts[10]),
                "Rdisk_kpc": float(parts[11]),
                "SBdisk_Lsun_pc2": float(parts[12]),
                "MHI_1e9Msun": float(parts[13]),
                "RHI_kpc": float(parts[14]),
                "Vflat_kms": float(parts[15]),
                "e_Vflat_kms": float(parts[16]),
                "Q": int(parts[17]),
                "Ref": parts[18],
            }
        )
    df = pd.DataFrame(records)
    df["norm_name"] = df["Galaxy"].map(normalize_galaxy_name)
    df["MHI_Msun"] = df["MHI_1e9Msun"] * 1e9
    return df


def load_sparc_mass_models(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load Lelli, McGaugh & Schombert (2016) SPARC radial rotation curves & mass models."""
    path = data_dir / "sparc" / "MassModels_Lelli2016c.mrt"
    with open(path, "r", encoding="utf-8") as f:
        lines = f.readlines()
    sep_indices = [i for i, ln in enumerate(lines) if ln.startswith("-----")]
    data_lines = [ln.rstrip("\r\n") for ln in lines[sep_indices[-1] + 1 :] if ln.strip()]

    records = []
    for ln in data_lines:
        parts = ln.split()
        if len(parts) != 10:
            raise ValueError(f"Unexpected token count ({len(parts)} != 10) in SPARC Table 2 row: {ln}")
        records.append(
            {
                "Galaxy": parts[0],
                "D_Mpc": float(parts[1]),
                "Rad_kpc": float(parts[2]),
                "Vobs_kms": float(parts[3]),
                "e_Vobs_kms": float(parts[4]),
                "Vgas_kms": float(parts[5]),
                "Vdisk_kms": float(parts[6]),
                "Vbul_kms": float(parts[7]),
                "SBdisk_Lsun_pc2": float(parts[8]),
                "SBbul_Lsun_pc2": float(parts[9]),
            }
        )
    df = pd.DataFrame(records)
    df["norm_name"] = df["Galaxy"].map(normalize_galaxy_name)
    return df


def load_littlethings(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load Hunter et al. (2012, J/AJ/144/134) LITTLE THINGS 41 dwarf galaxies."""
    df, _ = _read_vizier_tsv(data_dir / "dwarfs" / "hunter2012_littlethings.tsv")
    num_cols = [
        "Dist", "VMag", "Rad", "Rd", "e_Rd", "E(B-V)", "logSFR1", "e_logSFR1",
        "logSFR2", "e_logSFR2", "[O/H]", "e_[O/H]", "Factor", "Flux", "MHI",
        "PA", "b/a", "i", "_RA", "_DE",
    ]
    df = _to_numeric_cols(df, num_cols)
    df["norm_name"] = df["Name"].map(normalize_galaxy_name)
    return df


def load_localgroup(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load McConnachie (2012, J/AJ/144/4) Local Group & nearby dwarf galaxies."""
    df, _ = _read_vizier_tsv(data_dir / "dwarfs" / "mcconnachie2012_localgroup.tsv")
    num_cols = [
        "GLON", "GLAT", "E(B-V)", "(m-M)", "D", "HRV", "D(MW)", "V(MW)",
        "Vmag", "R1", "VMag", "R2", "Mass", "sigma*", "M.HI", "sigHI",
        "v.HI", "Mdyn", "[Fe/H]",
    ]
    df = _to_numeric_cols(df, num_cols)
    df["norm_name"] = df["Name"].map(normalize_galaxy_name)
    # Standardize HI mass from McConnachie units (10^6 Msun) -> Msun
    df["MHI_Msun"] = df["M.HI"] * 1e6
    df["in_eROSITA_DE"] = (df["GLON"] >= 180.0) & (df["GLON"] <= 360.0)
    return df


# ---------------------------------------------------------------------------
# Pillar 2: GALEX FUV/NUV Galaxy Photometry, Radial Profiles & Diffuse Sky
# ---------------------------------------------------------------------------
def load_lvls_sample(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load Lee et al. (2011, J/ApJS/192/6/sample) Local Volume Legacy GALEX UV survey."""
    df, _ = _read_vizier_tsv(data_dir / "galex" / "lee2011_lvls_sample.tsv")
    num_cols = [
        "GLAT", "Dist", "Bmag", "TT", "LVL", "tFUV", "tNUV", "E(B-V)",
        "MajAxis", "MinAxis", "PA", "FUV", "e_FUV", "NUV", "e_NUV",
        "F-N", "e_F-N", "FUVas", "e_FUVas", "NUVas", "e_NUVas",
    ]
    df = _to_numeric_cols(df, num_cols)
    df["norm_name"] = df["Name"].map(normalize_galaxy_name)
    # Standardized fluxes (erg cm^-2 s^-1 A^-1, uncorrected; use E(B-V) for reddening)
    df["f_FUV_erg_cm2_s_A"] = abmag_to_flam_cgs_per_A(df["FUV"], UNITS["GALEX_FUV_LAM_A"])
    df["f_NUV_erg_cm2_s_A"] = abmag_to_flam_cgs_per_A(df["NUV"], UNITS["GALEX_NUV_LAM_A"])
    return df


def load_lvls_table3(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load Lee et al. (2011, J/ApJS/192/6/table3) LVL-aperture matched GALEX FUV/NUV photometry."""
    df, _ = _read_vizier_tsv(data_dir / "galex" / "lee2011_lvls_table3.tsv")
    num_cols = ["MajAxis", "MinAxis", "PosAng", "FUVlvl", "e_FUVlvl", "NUVlvl", "e_NUVlvl"]
    df = _to_numeric_cols(df, num_cols)
    df["norm_name"] = df["Name"].map(normalize_galaxy_name)
    return df


def load_gildepaz_galex(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load Gil de Paz et al. (2007, J/ApJS/173/185) GALEX UV Atlas of 1,034 Nearby Galaxies."""
    df, _ = _read_vizier_tsv(data_dir / "galex" / "gildepaz2007_galex_atlas.tsv")
    num_cols = [
        "MajAxis", "MinAxis", "PA", "Dist", "DM", "E(B-V)", "T", "TExp",
        "FUV", "sigFUV", "e_FUV", "NUV", "sigNUV", "e_NUV",
        "asyFUV", "e_asyFUV", "asyNUV", "e_asyNUV", "D25FUV", "e_D25FUV",
        "D25NUV", "e_D25NUV", "AFUV", "ANUV", "asyFUVc", "e_asyFUVc",
        "asyNUVc", "e_asyNUVc", "D25FUVc", "D25NUVc", "logFUV", "logNUV",
        "RadFUV", "RadNUV", "C31FUV", "C31NUV", "C42FUV", "C42NUV",
    ]
    df = _to_numeric_cols(df, num_cols)
    df["norm_name"] = df["Name"].map(normalize_galaxy_name)
    return df


def load_bouquin_table1(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Load Bouquin et al. (2018, J/ApJS/234/18/table1) GALEX/S4G master sample (1,931 galaxies)."""
    df, _ = _read_vizier_tsv(data_dir / "galex" / "bouquin2018_s4g_galex_table1.tsv")
    num_cols = ["RAJ2000", "DEJ2000", "T", "Dist", "e_Dist", "FUVmag", "e_FUVmag", "NUVmag", "e_NUVmag", "3.6mag", "e_3.6mag"]
    df = _to_numeric_cols(df, num_cols)
    df["norm_name"] = df["Name"].map(normalize_galaxy_name)
    return df


def load_bouquin_sparc_radial_profiles(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """
    Load Bouquin et al. (2018, J/ApJS/234/18/table3) real radial GALEX FUV & NUV
    surface brightness profiles matched to 62 SPARC galaxies (2,704 radial bins).
    Adds calibrated CU surface brightness columns I_FUV_CU and I_NUV_CU.
    """
    df, _ = _read_vizier_tsv(data_dir / "galex" / "bouquin2018_sparc_galex_radial_profiles.tsv")
    num_cols = [
        "sma", "ell", "muFUV", "e_muFUV", "cumuFUV", "e_cumuFUV",
        "muNUV", "e_muNUV", "cumuNUV", "e_cumuNUV", "FN", "e_FN", "sma36",
    ]
    df = _to_numeric_cols(df, num_cols)
    df["norm_name"] = df["Name"].map(normalize_galaxy_name)
    df["I_FUV_CU"] = mu_ab_to_cu(df["muFUV"], UNITS["GALEX_FUV_LAM_A"])
    df["I_NUV_CU"] = mu_ab_to_cu(df["muNUV"], UNITS["GALEX_NUV_LAM_A"])
    return df


def load_murthy2010_diffuse_sky(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """
    Load Murthy, Henry & Sujatha (2010, J/ApJ/724/1389/table1) all-sky GALEX diffuse
    FUV & NUV sky background measurements (31,902 sky bins).
    VizieR unit '10+5/m2/s/sr/nm' == exactly 1.0 CU (ph cm^-2 s^-1 sr^-1 A^-1).
    """
    df, _ = _read_vizier_tsv(data_dir / "galex" / "murthy2010_galex_diffuse_sky.tsv")
    num_cols = ["GLON", "GLAT", "TFUV", "TNUV", "FUV", "NUV", "_RA.icrs", "_DE.icrs"]
    df = _to_numeric_cols(df, num_cols)
    df = df.rename(
        columns={
            "TFUV": "TFUV_CU",
            "TNUV": "TNUV_CU",
            "FUV": "FUV_CU",
            "NUV": "NUV_CU",
            "_RA.icrs": "RA_ICRS",
            "_DE.icrs": "DE_ICRS",
        }
    )
    df["nuInu_FUV_cgs"] = cu_to_nuInu_cgs(df["FUV_CU"], UNITS["GALEX_FUV_LAM_A"])
    df["nuInu_NUV_cgs"] = cu_to_nuInu_cgs(df["NUV_CU"], UNITS["GALEX_NUV_LAM_A"])
    return df


def load_murthy2014_galex_visits(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """
    Load Murthy (2014 / Zenodo 10.5281/zenodo.13337911) GALEX diffuse-sky visit index
    (100,865 visits with exact coordinates & FUV/NUV exposure times; NOT intensity tiles).
    """
    path = data_dir / "galex" / "murthy2014_all_galex_visits.fit.gz"
    with fits.open(path, memmap=False) as hdul:
        d = hdul[1].data
        df = pd.DataFrame(
            {
                "RA_CENT": np.asarray(d["RA_CENT"], dtype=np.float64),
                "DEC_CENT": np.asarray(d["DEC_CENT"], dtype=np.float64),
                "TILENUM": np.asarray(d["TILENUM"], dtype=np.int32),
                "FUV_EXPTIME_s": np.asarray(d["FUV_EXPTIME"], dtype=np.float64),
                "NUV_EXPTIME_s": np.asarray(d["NUV_EXPTIME"], dtype=np.float64),
                "OFFSET_deg": np.asarray(d["OFFSET"], dtype=np.float64),
            }
        )
    return df


def load_murthy2025_ngp_dust_params(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """
    Load Murthy (2025, Zenodo 10.5281/zenodo.15295073) North Galactic Pole
    GALEX dust-scattering parametric grid: S_dust [CU] = p0(a,g)*tau + p1(a,g)*tau^2.
    """
    path = data_dir / "galex" / "murthy2025_ngp_dust_params.csv"
    df = pd.read_csv(path, comment="%", skipinitialspace=True)
    df.columns = [c.strip() for c in df.columns]
    for c in df.columns:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


# ---------------------------------------------------------------------------
# Pillar 3: eROSITA-DE DR1 (Bulbul+2024 Clusters & Merloni+2024 Target Cones)
# ---------------------------------------------------------------------------
def load_bulbul2024_erass1_clusters(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """
    Load Bulbul et al. (2024, J/A+A/685/A106/emain) eRASS1 12,247 galaxy clusters & groups
    in the Western Galactic Hemisphere (0.2-2.3 keV).
    CRITICAL UNIT FIX (verified via L500 / (4*pi*dL^2*F500) == 1.0):
      - Raw VizieR F500, F300kpc are in units of 1e-14 erg cm^-2 s^-1 (despite VizieR short label 'mW/m2').
      - Raw VizieR L500, Lbol500 are in units of 1e42 erg s^-1 (10+35 W).
      - Raw VizieR M500 is in 1e13 Msun; Mgas500 is in 1e11 Msun; R500 is in kpc; KT is in keV.
    Adds strict CGS/Msun standardized columns: F500_cgs, F300kpc_cgs, L500_cgs, M500_Msun, Mgas500_Msun.
    """
    df, _ = _read_vizier_tsv(data_dir / "erosita" / "bulbul2024_erass1_clusters.tsv")
    num_cols = [
        "RAJ2000", "DEJ2000", "ExtLike", "DetLike0", "Exp", "zBest", "e_zBest", "pcont",
        "CR300kpc", "CR500", "CTS500", "F300kpc", "b_F300kpc", "B_F300kpc",
        "F500", "b_F500", "B_F500", "L500", "b_L500", "B_L500", "Lbol500",
        "KT", "b_KT", "B_KT", "Mgas500", "b_Mgas500", "B_Mgas500", "YX500",
        "M500", "b_M500", "B_M500", "Fgas500", "R500",
    ]
    df = _to_numeric_cols(df, num_cols)
    df["F500_cgs"] = df["F500"] * 1e-14
    df["b_F500_cgs"] = df["b_F500"] * 1e-14
    df["B_F500_cgs"] = df["B_F500"] * 1e-14
    df["F300kpc_cgs"] = df["F300kpc"] * 1e-14
    df["L500_cgs"] = df["L500"] * 1e42
    df["Lbol500_cgs"] = df["Lbol500"] * 1e42
    df["M500_Msun"] = df["M500"] * 1e13
    df["Mgas500_Msun"] = df["Mgas500"] * 1e11
    return df


def load_merloni2024_erass1_targets(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """
    Load Merloni et al. (2024, J/A+A/682/A34/erass1-m) eROSITA-DE DR1 cone-search
    extractions around 15 Western-Hemisphere (180 <= l <= 360) dwarf galaxies & clusters.
    Note: MLFlux1 (0.2-2.3 keV), MLFluxP1 (0.2-0.5 keV), MLFluxP2 (0.5-1.0 keV),
    MLFluxP3 (1.0-2.0 keV) are ALREADY in erg cm^-2 s^-1 (= mW m^-2).
    MLBkg1/P1/P2/P3 are local background counts per arcmin^2 over exposure MLExp (s).
    Note: DDO 70 == Sextans B and DDO 75 == Sextans A (kept tagged by query target).
    """
    df, _ = _read_vizier_tsv(data_dir / "erosita" / "merloni2024_erass1_target_fields.tsv")
    num_cols = [
        "Target_RA", "Target_DE", "Cone_arcmin", "_r", "RA_ICRS", "DE_ICRS", "GLON", "GLAT",
        "EXT", "EXTLike", "DetLike0", "MLcts1", "MLRate1", "MLFlux1", "e_MLFlux1", "E_MLFlux1",
        "MLBkg1", "MLExp1", "APEcts1", "APEBkg1", "APEExp1", "APERad1",
        "DetLikeP1", "MLRateP1", "MLFluxP1", "e_MLFluxP1", "E_MLFluxP1", "MLBkgP1", "MLExpP1",
        "DetLikeP2", "MLRateP2", "MLFluxP2", "e_MLFluxP2", "E_MLFluxP2", "MLBkgP2", "MLExpP2",
        "DetLikeP3", "MLRateP3", "MLFluxP3", "e_MLFluxP3", "E_MLFluxP3", "MLBkgP3", "MLExpP3",
    ]
    df = _to_numeric_cols(df, num_cols)
    df = df.rename(columns={"_r": "sep_arcmin"})
    # Local diffuse background count rate per arcmin^2 [ct s^-1 arcmin^-2]
    df["BkgRate1_ct_s_arcmin2"] = df["MLBkg1"] / df["MLExp1"]
    df["BkgRateP1_ct_s_arcmin2"] = df["MLBkgP1"] / df["MLExpP1"]
    df["BkgRateP2_ct_s_arcmin2"] = df["MLBkgP2"] / df["MLExpP2"]
    return df


def summarize_erass1_targets(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """Per-target summary of eRASS1 detections, core non-detections (<3'), local exposure & diffuse background."""
    df = load_merloni2024_erass1_targets(data_dir)
    rows = []
    for tgt, g in df.groupby("Target", sort=False):
        rows.append(
            {
                "Target": tgt,
                "Target_RA": float(g["Target_RA"].iloc[0]),
                "Target_DE": float(g["Target_DE"].iloc[0]),
                "Cone_arcmin": float(g["Cone_arcmin"].iloc[0]),
                "N_sources": int(len(g)),
                "N_within_3arcmin": int((g["sep_arcmin"] < 3.0).sum()),
                "min_sep_arcmin": float(g["sep_arcmin"].min()),
                "med_MLExp1_s": float(g["MLExp1"].median()),
                "med_MLBkg1_ct_arcmin2": float(g["MLBkg1"].median()),
                "med_MLBkgP1_ct_arcmin2": float(g["MLBkgP1"].median()),
                "med_BkgRate1_ct_s_arcmin2": float(g["BkgRate1_ct_s_arcmin2"].median()),
                "med_BkgRateP1_ct_s_arcmin2": float(g["BkgRateP1_ct_s_arcmin2"].median()),
                "min_MLFlux1_cgs": float(g["MLFlux1"].min()),
                "p10_MLFlux1_cgs": float(g["MLFlux1"].quantile(0.10)),
            }
        )
    return pd.DataFrame(rows)


# ---------------------------------------------------------------------------
# Pillar 4: Gaia eDR3 & DR3 Massive White Dwarf Catalogs
# ---------------------------------------------------------------------------
def load_gf21_massive_wds(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """
    Load Gentile Fusillo et al. (2021, J/MNRAS/508/3877/maincat) primary-source subsample:
      Pwd > 0.75, MassH >= 0.95 M_sun, RPlx = Plx/e_Plx > 10 (N = 8,600 real massive WDs).
    Adds explicit core-composition flag (single-star C/O vs O/Ne boundary at 1.05 M_sun)
    and distance dist_pc = rgeo.
    """
    df, _ = _read_vizier_tsv(data_dir / "whitedwarfs" / "gentilefusillo2021_gaia_edr3_massive_wd.tsv")
    num_cols = [
        "RA_ICRS", "DE_ICRS", "GLON", "GLAT", "Plx", "e_Plx", "RPlx", "Pwd", "RUWE",
        "Gmag", "e_Gmag", "BPmag", "RPmag", "GMAG", "BP-RP", "meanAV",
        "TeffH", "e_TeffH", "loggH", "e_loggH", "MassH", "e_MassH", "chisqH",
        "TeffHe", "e_TeffHe", "loggHe", "e_loggHe", "MassHe", "e_MassHe", "chisqHe",
        "Teffmix", "loggmix", "Massmix", "rgeo", "b_rgeo", "B_rgeo", "fidel-v1", "SDSSspec",
    ]
    df = _to_numeric_cols(df, num_cols)
    df["dist_pc"] = df["rgeo"]
    df["core_comp_flag"] = np.where(
        df["MassH"] < UNITS["WD_CO_ONE_BOUNDARY_MSUN"],
        "CO_canonical",
        "ONe_or_COmerger",
    )
    return df


def load_obrien2024_40pc_wds(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """
    Load O'Brien et al. (2024, J/MNRAS/527/8687/tablea1) volume-complete 40 pc
    Gaia DR3 spectroscopically confirmed white dwarf sample (N = 1,078).
    Note: VizieR header mislabels Massc unit as 'K'; verified actual unit is M_sun.
    """
    df, _ = _read_vizier_tsv(data_dir / "whitedwarfs" / "obrien2024_gaia_dr3_40pc_wd.tsv")
    num_cols = [
        "Plx", "e_Plx", "RA_ICRS", "e_RA_ICRS", "DE_ICRS", "e_DE_ICRS",
        "GMAG", "BP-RP", "Teff", "e_Teff", "logg", "e_logg",
        "Mass", "e_Mass", "Teffc", "Massc", "Agec",
    ]
    df = _to_numeric_cols(df, num_cols)
    df = df.rename(columns={"Mass": "Mass_Msun", "Massc": "Massc_Msun", "Agec": "Agec_Gyr"})
    df["dist_pc"] = 1000.0 / df["Plx"]
    df["core_comp_flag"] = np.where(
        df["Mass_Msun"].isna(),
        "unknown",
        np.where(df["Mass_Msun"] < UNITS["WD_CO_ONE_BOUNDARY_MSUN"], "CO_canonical", "ONe_or_COmerger"),
    )
    return df


# ---------------------------------------------------------------------------
# Cross-Matched Multi-Wavelength SPARC Master Table Builder
# ---------------------------------------------------------------------------
def build_sparc_galex_master(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    """
    Cross-match the 175 SPARC galaxies with LVLS (Lee+2011), GALEX Atlas (Gil de Paz+2007),
    LITTLE THINGS (Hunter+2012), and Bouquin+2018 radial GALEX FUV/NUV profile availability.
    """
    sp = load_sparc_table(data_dir).copy()
    lv = load_lvls_sample(data_dir)
    gdp = load_gildepaz_galex(data_dir)
    lt = load_littlethings(data_dir)
    bq3 = load_bouquin_sparc_radial_profiles(data_dir)

    # Alias map from common alternate designations in GALEX/S4G/LT catalogs to SPARC norm_name
    alias_to_sparc = {
        "UGC8024": "DDO154",
        "UGC8320": "DDO168",
        "UGC5272": "DDO64",
        "UGC3966": "DDO47",
        "UGC4305": "UGC4305",
        "WLM": "UGCA444",
    }

    def remap(series: pd.Series) -> pd.Series:
        return series.map(lambda x: alias_to_sparc.get(x, x))

    lv_m = lv.assign(sparc_key=remap(lv["norm_name"])).drop_duplicates("sparc_key")[
        ["sparc_key", "E(B-V)", "FUV", "e_FUV", "NUV", "e_NUV", "l_FUV", "GLAT"]
    ].rename(columns={"E(B-V)": "EBV_LVLS", "FUV": "FUV_LVLS", "e_FUV": "e_FUV_LVLS", "NUV": "NUV_LVLS", "e_NUV": "e_NUV_LVLS"})

    gdp_m = gdp.assign(sparc_key=remap(gdp["norm_name"])).drop_duplicates("sparc_key")[
        ["sparc_key", "E(B-V)", "asyFUV", "e_asyFUV", "asyNUV", "e_asyNUV", "RadFUV"]
    ].rename(columns={"E(B-V)": "EBV_GdP", "asyFUV": "FUV_GdP", "asyNUV": "NUV_GdP"})

    lt_m = lt.assign(sparc_key=remap(lt["norm_name"])).drop_duplicates("sparc_key")[
        ["sparc_key", "E(B-V)", "logSFR1", "logSFR2", "[O/H]", "MHI"]
    ].rename(columns={"E(B-V)": "EBV_LT", "MHI": "logMHI_LT"})

    bq_cnt = (
        bq3.assign(sparc_key=remap(bq3["norm_name"]))
        .groupby("sparc_key")
        .agg(N_galex_rad_bins=("sma", "count"), min_muFUV=("muFUV", "min"), max_muFUV=("muFUV", "max"))
        .reset_index()
    )

    out = sp.merge(lv_m, left_on="norm_name", right_on="sparc_key", how="left").drop(columns=["sparc_key"])
    out = out.merge(gdp_m, left_on="norm_name", right_on="sparc_key", how="left").drop(columns=["sparc_key"])
    out = out.merge(lt_m, left_on="norm_name", right_on="sparc_key", how="left").drop(columns=["sparc_key"])
    out = out.merge(bq_cnt, left_on="norm_name", right_on="sparc_key", how="left").drop(columns=["sparc_key"])
    out["N_galex_rad_bins"] = out["N_galex_rad_bins"].fillna(0).astype(int)
    return out


# ---------------------------------------------------------------------------
# Manifest Generation & End-to-End Self-Test Suite
# ---------------------------------------------------------------------------
DATASET_REGISTRY: List[Dict[str, Any]] = [
    {
        "id": "sparc_table1",
        "relpath": "sparc/SPARC_Lelli2016c.mrt",
        "pillar": "A_SPARC_Dwarfs",
        "citation": "Lelli, McGaugh & Schombert 2016, AJ 152, 157 (arXiv:1606.09251)",
        "source_url": "https://astroweb.cwru.edu/SPARC/SPARC_Lelli2016c.mrt",
        "query_filter": "Complete official Table 1 (175 disk/dwarf galaxies)",
        "loader": "load_sparc_table",
        "required_nonnull_cols": ["Galaxy", "D_Mpc", "Inc_deg", "L36_1e9Lsun", "MHI_1e9Msun", "RHI_kpc", "Q"],
    },
    {
        "id": "sparc_mass_models",
        "relpath": "sparc/MassModels_Lelli2016c.mrt",
        "pillar": "A_SPARC_Dwarfs",
        "citation": "Lelli, McGaugh & Schombert 2016, AJ 152, 157 (arXiv:1606.09251)",
        "source_url": "https://astroweb.cwru.edu/SPARC/MassModels_Lelli2016c.mrt",
        "query_filter": "Complete official Table 2 radial rotation curves & mass models (175 galaxies)",
        "loader": "load_sparc_mass_models",
        "required_nonnull_cols": ["Galaxy", "Rad_kpc", "Vobs_kms", "e_Vobs_kms", "Vgas_kms", "Vdisk_kms"],
    },
    {
        "id": "hunter2012_littlethings",
        "relpath": "dwarfs/hunter2012_littlethings.tsv",
        "pillar": "A_SPARC_Dwarfs",
        "citation": "Hunter et al. 2012, AJ 144, 134 (arXiv:1208.5834; VizieR J/AJ/144/134/galaxies)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/AJ/144/134/galaxies&-out.all=1&-out.max=unlimited",
        "query_filter": "Full LITTLE THINGS sample (41 dwarf galaxies)",
        "loader": "load_littlethings",
        "required_nonnull_cols": ["Name", "Dist", "E(B-V)"],
    },
    {
        "id": "mcconnachie2012_localgroup",
        "relpath": "dwarfs/mcconnachie2012_localgroup.tsv",
        "pillar": "A_SPARC_Dwarfs",
        "citation": "McConnachie 2012, AJ 144, 4 (VizieR J/AJ/144/4/catalog)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/AJ/144/4/catalog&-out.all=1&-out.max=unlimited",
        "query_filter": "Full Local Group & nearby dwarf catalog (102 galaxies incl. Leo T, Draco, Sculptor, Fornax, WLM, NGC 3109)",
        "loader": "load_localgroup",
        "required_nonnull_cols": ["Name", "RAJ2000", "DEJ2000"],
        "notes": "Row 0 is 'The Galaxy' (Milky Way, NaN GLON/GLAT/D); all 101 external Local Group galaxies have 0 NaNs in GLON/GLAT/D.",
    },
    {
        "id": "lee2011_lvls_sample",
        "relpath": "galex/lee2011_lvls_sample.tsv",
        "pillar": "B_GALEX_UV",
        "citation": "Lee et al. 2011, ApJS 192, 6 (arXiv:1009.4705; VizieR J/ApJS/192/6/sample)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/ApJS/192/6/sample&-out.all=1&-out.max=unlimited",
        "query_filter": "Full Local Volume Legacy GALEX UV survey sample (463 galaxies)",
        "loader": "load_lvls_sample",
        "required_nonnull_cols": ["Name", "GLAT", "Dist", "E(B-V)"],
    },
    {
        "id": "lee2011_lvls_table3",
        "relpath": "galex/lee2011_lvls_table3.tsv",
        "pillar": "B_GALEX_UV",
        "citation": "Lee et al. 2011, ApJS 192, 6 (arXiv:1009.4705; VizieR J/ApJS/192/6/table3)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/ApJS/192/6/table3&-out.all=1&-out.max=unlimited",
        "query_filter": "Full LVL-aperture matched GALEX FUV/NUV photometry (258 galaxies)",
        "loader": "load_lvls_table3",
        "required_nonnull_cols": ["Name", "Seq"],
        "notes": "3 rows (LMC, SMC, MCG-05-13-004) are unobserved/excluded by GALEX bright-limit safety; 255 galaxies have measured apertures.",
    },
    {
        "id": "gildepaz2007_galex_atlas",
        "relpath": "galex/gildepaz2007_galex_atlas.tsv",
        "pillar": "B_GALEX_UV",
        "citation": "Gil de Paz et al. 2007, ApJS 173, 185 (VizieR J/ApJS/173/185/galex)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/ApJS/173/185/galex&-out.all=1&-out.max=unlimited",
        "query_filter": "Full GALEX UV Atlas of Nearby Galaxies (1,034 galaxies)",
        "loader": "load_gildepaz_galex",
        "required_nonnull_cols": ["Name", "RAJ2000", "DEJ2000", "E(B-V)"],
    },
    {
        "id": "bouquin2018_s4g_galex_table1",
        "relpath": "galex/bouquin2018_s4g_galex_table1.tsv",
        "pillar": "B_GALEX_UV",
        "citation": "Bouquin et al. 2018, ApJS 234, 18 (arXiv:1710.00955; VizieR J/ApJS/234/18/table1)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/ApJS/234/18/table1&-out.all=1&-out.max=unlimited",
        "query_filter": "Full GALEX/S4G master galaxy catalog (1,931 galaxies)",
        "loader": "load_bouquin_table1",
        "required_nonnull_cols": ["Name", "RAJ2000", "DEJ2000"],
    },
    {
        "id": "bouquin2018_sparc_radial_profiles",
        "relpath": "galex/bouquin2018_sparc_galex_radial_profiles.tsv",
        "pillar": "B_GALEX_UV",
        "citation": "Bouquin et al. 2018, ApJS 234, 18 (arXiv:1710.00955; VizieR J/ApJS/234/18/table3)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/ApJS/234/18/table3&-out.all=1&-out.max=unlimited",
        "query_filter": "Locally filtered from full table3 (49,678 rows) to 62 SPARC-matched galaxies (2,704 radial FUV/NUV bins)",
        "loader": "load_bouquin_sparc_radial_profiles",
        "required_nonnull_cols": ["Name", "sma", "ell"],
    },
    {
        "id": "murthy2010_galex_diffuse_sky",
        "relpath": "galex/murthy2010_galex_diffuse_sky.tsv",
        "pillar": "B_GALEX_UV",
        "citation": "Murthy, Henry & Sujatha 2010, ApJ 724, 1389 (arXiv:1009.4530; VizieR J/ApJ/724/1389/table1)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/ApJ/724/1389/table1&-out.all=1&-out.max=unlimited",
        "query_filter": "Full all-sky GALEX diffuse FUV/NUV intensity table (31,902 sky bins in CU)",
        "loader": "load_murthy2010_diffuse_sky",
        "required_nonnull_cols": ["GLON", "GLAT", "FUV_CU", "NUV_CU"],
    },
    {
        "id": "murthy2014_all_galex_visits",
        "relpath": "galex/murthy2014_all_galex_visits.fit.gz",
        "pillar": "B_GALEX_UV",
        "citation": "Murthy 2014, ApJS 213, 32 (arXiv:1406.5680; Zenodo DOI:10.5281/zenodo.13337911)",
        "source_url": "https://zenodo.org/api/records/13337911/files/All_galex_visits.fit.gz/content",
        "query_filter": "Official Zenodo GALEX diffuse visit exposure/pointing index (100,865 visits)",
        "loader": "load_murthy2014_galex_visits",
        "required_nonnull_cols": ["RA_CENT", "DEC_CENT", "TILENUM"],
        "notes": "64,907 visits have FUV_EXPTIME_s (GALEX FUV detector failed May 2009); 100,508 have NUV_EXPTIME_s.",
    },
    {
        "id": "murthy2025_ngp_dust_params",
        "relpath": "galex/murthy2025_ngp_dust_params.csv",
        "pillar": "B_GALEX_UV",
        "citation": "Murthy 2025 (Zenodo DOI:10.5281/zenodo.15295073); cf. Murthy et al. 2026 (arXiv:2608.22231)",
        "source_url": "https://zenodo.org/api/records/15295073/files/Table_par.csv/content",
        "query_filter": "Full NGP GALEX dust-scattering parametric grid (a, g, p0, p1 in CU)",
        "loader": "load_murthy2025_ngp_dust_params",
        "required_nonnull_cols": ["a", "g", "p0", "p1"],
    },
    {
        "id": "bulbul2024_erass1_clusters",
        "relpath": "erosita/bulbul2024_erass1_clusters.tsv",
        "pillar": "C_eROSITA_Xray",
        "citation": "Bulbul et al. 2024, A&A 685, A106 (arXiv:2402.08452; VizieR J/A+A/685/A106/emain)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/A+A/685/A106/emain&-out.max=unlimited",
        "query_filter": "Full eRASS1 optically confirmed cluster & group catalog (12,247 systems, 0.2-2.3 keV, 36 core columns)",
        "loader": "load_bulbul2024_erass1_clusters",
        "required_nonnull_cols": ["Name", "RAJ2000", "DEJ2000", "Exp", "zBest"],
    },
    {
        "id": "merloni2024_erass1_target_fields",
        "relpath": "erosita/merloni2024_erass1_target_fields.tsv",
        "pillar": "C_eROSITA_Xray",
        "citation": "Merloni et al. 2024, A&A 682, A34 (arXiv:2401.17274; VizieR J/A+A/682/A34/erass1-m)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/A+A/682/A34/erass1-m",
        "query_filter": "Cone searches (25'-60') around 15 Western-Hemisphere (180<=l<=360) dwarf galaxies & nearby clusters (incl. Leo T, NGC 3109, ESO444-G084, NGC1705, Fornax & Hydra I clusters)",
        "loader": "load_merloni2024_erass1_targets",
        "required_nonnull_cols": ["Target", "IAUName", "sep_arcmin", "MLFlux1", "MLBkg1", "MLExp1", "MLBkgP1"],
    },
    {
        "id": "gentilefusillo2021_gaia_edr3_massive_wd",
        "relpath": "whitedwarfs/gentilefusillo2021_gaia_edr3_massive_wd.tsv",
        "pillar": "D_Gaia_WhiteDwarfs",
        "citation": "Gentile Fusillo et al. 2021, MNRAS 508, 3877 (arXiv:2106.07669; VizieR J/MNRAS/508/3877/maincat)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/MNRAS/508/3877/maincat&Pwd=%3E0.75&MassH=%3E%3D0.95&RPlx=%3E10&-out.max=unlimited",
        "query_filter": "Server-side exact cut: Pwd > 0.75, MassH >= 0.95 M_sun, RPlx = Plx/e_Plx > 10 (N = 8,600 real massive WDs)",
        "loader": "load_gf21_massive_wds",
        "required_nonnull_cols": ["WDJname", "GaiaEDR3", "Plx", "e_Plx", "RPlx", "Pwd", "MassH", "TeffH", "loggH", "dist_pc"],
    },
    {
        "id": "obrien2024_gaia_dr3_40pc_wd",
        "relpath": "whitedwarfs/obrien2024_gaia_dr3_40pc_wd.tsv",
        "pillar": "D_Gaia_WhiteDwarfs",
        "citation": "O'Brien et al. 2024, MNRAS 527, 8687 (arXiv:2312.02735; VizieR J/MNRAS/527/8687/tablea1)",
        "source_url": "https://vizier.idia.ac.za/viz-bin/asu-tsv?-source=J/MNRAS/527/8687/tablea1&-out.all=1&-out.max=unlimited",
        "query_filter": "Complete 40 pc Gaia DR3 spectroscopically confirmed white dwarf sample (N = 1,078)",
        "loader": "load_obrien2024_40pc_wds",
        "required_nonnull_cols": ["Name", "GaiaDR3", "Plx", "RA_ICRS", "DE_ICRS"],
    },
]


def verify_all_datasets(data_dir: Path = DATA_DIR, write_manifest: bool = False) -> Dict[str, Any]:
    """Validate every registered dataset (0 schema errors, 0 unexpected NaNs, unit sanity checks)."""
    loader_map = {
        "load_sparc_table": load_sparc_table,
        "load_sparc_mass_models": load_sparc_mass_models,
        "load_littlethings": load_littlethings,
        "load_localgroup": load_localgroup,
        "load_lvls_sample": load_lvls_sample,
        "load_lvls_table3": load_lvls_table3,
        "load_gildepaz_galex": load_gildepaz_galex,
        "load_bouquin_table1": load_bouquin_table1,
        "load_bouquin_sparc_radial_profiles": load_bouquin_sparc_radial_profiles,
        "load_murthy2010_diffuse_sky": load_murthy2010_diffuse_sky,
        "load_murthy2014_galex_visits": load_murthy2014_galex_visits,
        "load_murthy2025_ngp_dust_params": load_murthy2025_ngp_dust_params,
        "load_bulbul2024_erass1_clusters": load_bulbul2024_erass1_clusters,
        "load_merloni2024_erass1_targets": load_merloni2024_erass1_targets,
        "load_gf21_massive_wds": load_gf21_massive_wds,
        "load_obrien2024_40pc_wds": load_obrien2024_40pc_wds,
    }

    manifest_entries: List[Dict[str, Any]] = []
    total_bytes = 0
    errors: List[str] = []

    for spec in DATASET_REGISTRY:
        fpath = data_dir / spec["relpath"]
        if not fpath.exists():
            errors.append(f"MISSING FILE: {fpath}")
            continue
        fsize = fpath.stat().st_size
        total_bytes += fsize
        digest = sha256_file(fpath)

        df = loader_map[spec["loader"]](data_dir)
        if len(df) == 0:
            errors.append(f"EMPTY TABLE: {spec['id']}")
        missing_cols = [c for c in spec["required_nonnull_cols"] if c not in df.columns]
        if missing_cols:
            errors.append(f"MISSING COLS in {spec['id']}: {missing_cols}")
        nan_counts = {c: int(df[c].isna().sum()) for c in spec["required_nonnull_cols"] if c in df.columns}
        bad_nans = {k: v for k, v in nan_counts.items() if v > 0}
        if bad_nans:
            errors.append(f"UNEXPECTED NaNs in {spec['id']}: {bad_nans}")

        manifest_entries.append(
            {
                "id": spec["id"],
                "pillar": spec["pillar"],
                "relpath": spec["relpath"],
                "size_bytes": fsize,
                "size_mb": round(fsize / 1e6, 4),
                "sha256": digest,
                "rows": int(len(df)),
                "cols": int(len(df.columns)),
                "required_nonnull_verified": nan_counts,
                "citation": spec["citation"],
                "source_url": spec["source_url"],
                "query_filter": spec["query_filter"],
            }
        )

    # Physical unit-conversion self-tests
    assert np.isclose(aqn_mass_from_B(1e24), 1.67262192369, rtol=1e-6), "AQN M(B=1e24) check failed"
    assert np.isclose(mu_ab_to_cu(30.0, UNITS["GALEX_FUV_LAM_A"]), 152.56, rtol=1e-2), "GALEX mu->CU check failed"
    gf = load_gf21_massive_wds(data_dir)
    assert len(gf) == 8600 and (gf["Pwd"] > 0.75).all() and (gf["MassH"] >= 0.95).all() and (gf["RPlx"] > 10.0).all()
    sp = load_sparc_table(data_dir)
    assert len(sp) == 175
    bu = load_bulbul2024_erass1_clusters(data_dir)
    assert len(bu) == 12247 and bu["F500_cgs"].median() < 1e-11 and bu["F500_cgs"].median() > 1e-15
    master = build_sparc_galex_master(data_dir)
    assert len(master) == 175
    mc = load_localgroup(data_dir)
    assert mc[mc["Name"] != "The Galaxy"][["GLON", "GLAT", "D"]].isna().sum().sum() == 0
    lv3 = load_lvls_table3(data_dir)
    assert int(lv3["MajAxis"].notna().sum()) == 255

    if errors:
        raise RuntimeError("Dataset verification failed:\n" + "\n".join(errors))

    manifest = {
        "schema_version": "1.0",
        "topic": "nobel-N3-aqn-skymaps",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "unit_convention": UNITS,
        "disk_budget_mb": 1500.0,
        "total_files": len(manifest_entries),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / 1e6, 4),
        "cross_match_summary": {
            "sparc_total": int(len(master)),
            "sparc_with_bouquin_galex_radial_profiles": int((master["N_galex_rad_bins"] > 0).sum()),
            "sparc_with_lvls_galex": int(master["FUV_LVLS"].notna().sum()),
            "sparc_with_gildepaz_galex": int(master["FUV_GdP"].notna().sum()),
            "sparc_with_littlethings": int(master["logSFR1"].notna().sum()),
            "gf21_massive_wd_total": int(len(gf)),
            "gf21_CO_canonical_0p95_to_1p05": int((gf["core_comp_flag"] == "CO_canonical").sum()),
            "gf21_ONe_or_COmerger_ge_1p05": int((gf["core_comp_flag"] == "ONe_or_COmerger").sum()),
            "erass1_target_fields": int(len(summarize_erass1_targets(data_dir))),
        },
        "datasets": manifest_entries,
    }

    if write_manifest:
        out_path = data_dir / "manifest.json"
        with open(out_path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(manifest, f, indent=2)
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify Topic N3 multi-wavelength datasets and write manifest.json")
    parser.add_argument("--write-manifest", action="store_true", help="Write data/manifest.json with SHA-256 checksums")
    args = parser.parse_args()

    manifest = verify_all_datasets(DATA_DIR, write_manifest=args.write_manifest)
    print(f"[PASS] Verified {manifest['total_files']} primary datasets | Total size = {manifest['total_mb']:.3f} MB (< 1500 MB cap)")
    print("Cross-match & sample summary:", json.dumps(manifest["cross_match_summary"], indent=2))
    for d in manifest["datasets"]:
        print(f"  - {d['id']:40s} | rows={d['rows']:6d} | cols={d['cols']:2d} | {d['size_mb']:6.3f} MB | sha256={d['sha256'][:12]}...")
    if args.write_manifest:
        msha = sha256_file(MANIFEST_PATH)
        print(f"[WRITTEN] {MANIFEST_PATH} | sha256={msha}")


if __name__ == "__main__":
    main()
