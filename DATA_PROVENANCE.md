# Data Provenance & Excluded Large Datasets (`DATA_PROVENANCE.md`)

To keep this Git repository lightweight, fast to clone, and free of third-party redistributed binaries, **raw public astronomical survey datasets (~1.42 GB)**, **cached arXiv paper dumps**, and **local Python virtual environments (`.venv-astro/`, ~4.85 GB)** are excluded from Git tracking.

Every dataset used by our pipelines is a **publicly released scientific archive**, pinned by exact SHA-256 checksums inside the tracked `manifest.json` files and download scripts below.

---

## Excluded Raw Datasets Summary

| Directory | Excluded Size | Public Data Sources | Tracked Manifest / Fetch Scripts |
|---|---:|---|---|
| `nobel-N1-cosmic-birefringence/data/` | ~1,363 MB | **ACT DR6** (`dr6_data.fits`, SACC v1.0, `AdvACT_Passbands.h5`, best-fit `.dat`), **Planck PR4** (HiLLiPoP v4.2 `invfll_PR4_v4.2_TTTEEE_bin.fits`, LoLLiPoP `clcov_lolEB_NPIPE.fits`, `mask_PR4_Lollipop_ns512.fits`), **Planck PR3** spectra, **WMAP 9yr** DR5 spectra & `.cbp` bandpasses, **PySM2 / Commander** dust template maps | [`nobel-N1-cosmic-birefringence/data/manifest.json`](nobel-N1-cosmic-birefringence/data/manifest.json) |
| `nobel-N3-aqn-skymaps/data/` & `seat-1/` | ~30.3 MB | **GALEX** diffuse sky tables (`murthy2010_galex_diffuse_sky.tsv`, `murthy2014_all_galex_visits.fit.gz`), **eROSITA eRASS1** cluster catalog (`bulbul2024_erass1_clusters.tsv`), **Gaia eDR3/DR3** white dwarf catalogs (`gentilefusillo2021_gaia_edr3_massive_wd*.tsv`, O'Brien+ 2024), **SPARC** rotation curves, plus derived >3 MB caches (`wave2_gaia_wd_enriched.json`, `wave2_sparc_galex_matched.json`) | [`nobel-N3-aqn-skymaps/data/manifest.json`](nobel-N3-aqn-skymaps/data/manifest.json) |
| `data/` | ~6.56 MB | **CHIME/FRB Catalog 2** (`chimefrbcat2.csv`), **Gaia DR4** microlensing table (`gaiadr4_VariMicrolensing.csv`) | [`data/gaia_dr4_manifest.json`](data/gaia_dr4_manifest.json), [`data/fetch_gaia_dr4.py`](data/fetch_gaia_dr4.py), [`data/download_gaia_cdn.py`](data/download_gaia_cdn.py) |
| `nobel-N2-gravitational-auger/data/` | ~0.81 MB | GWTC/LIGO binary `.h5`/`.parquet` posteriors | [`nobel-N2-gravitational-auger/data/manifest.json`](nobel-N2-gravitational-auger/data/manifest.json) + tracked small anchor JSONs (`reynolds2021_smbh_spins.json`, `xrb_anchor_spins.json`, `gaia_dr4_and_xrb_binaries.json`, `eht_m87_sgra_bounds.json`) |
| `track-A-hollow-gaia/seat-6/evidence/` & `*/lit_cache/` | ~25 MB | Cached third-party arXiv `.pdf`, `.eps`, `.html`, `.bin` source files | Excluded to respect third-party paper copyright; all citations & arXiv IDs are recorded in the corresponding JSON/Markdown audit reports |

---

## Notes on Reproducibility

1. **Zero-data verification (works immediately after `git clone`)**:
   - The **`millennium-astro-problems-v3/`** catalog is 100% self-contained (`0.99 MB`, 17 files) and passes full manifest + unit-test checks offline (`python build_millennium_catalog_v3.py --check` and `python -m unittest test_catalog`).
   - All analytical scripts, ODE/PDE solvers (Track A analytic theory, Track B-Main 3D Gross-Pitaevskii, Track B-Wild 1D Vlasov-Maxwell/fluid plasma, Topic N2 BH superradiance), and audit verification reports run without external FITS downloads.
2. **Full sky-map / survey reproduction**:
   - Restore the corresponding public FITS/SACC/TSV files into each project's `data/` directory and verify every file's SHA-256 against the tracked `data/manifest.json` before executing survey-level pipelines (`N1`, `N3`, Gaia DR4 `Track A` screen).
