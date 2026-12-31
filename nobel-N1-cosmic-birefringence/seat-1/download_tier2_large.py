import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import hashlib
import json
import tarfile
from pathlib import Path
import requests

DATA_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")
HEADERS = {"User-Agent": "astro-n1-research-hunter/1.0"}

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def download(url: str, out: Path):
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and out.stat().st_size > 0:
        print(f"EXISTS  [{out.stat().st_size/1e6:7.2f} MB] {out.relative_to(DATA_ROOT)}")
        return out
    print(f"START   {url} -> {out.relative_to(DATA_ROOT)}", flush=True)
    r = requests.get(url, headers=HEADERS, stream=True, timeout=180)
    r.raise_for_status()
    tmp = out.with_suffix(out.suffix + ".part")
    got = 0
    with open(tmp, "wb") as f:
        for chunk in r.iter_content(chunk_size=1 << 20):
            if chunk:
                f.write(chunk)
                got += len(chunk)
    tmp.replace(out)
    print(f"FETCHED [{got/1e6:7.2f} MB] {out.relative_to(DATA_ROOT)}", flush=True)
    return out

tarball_audit = {}

# 1. Extract compact tarballs we already fetched
compact_extracts = [
    ("act_dr6/act_dr6.02_spectra_and_cov_binning_50.tar.gz", "act_dr6/spectra_and_cov"),
    ("act_dr6/act_dr6.02_spectra_and_cov_binning_20.tar.gz", "act_dr6/spectra_and_cov"),
    ("act_dr6/act_dr6.02_spectra_and_cov_xtra.tar.gz", "act_dr6/spectra_and_cov"),
    ("act_dr6/act_dr6.02_best_fits_dr6_lcdm.tar.gz", "act_dr6/best_fits"),
    ("act_dr6/act_dr6.02_best_fits_pact_lcdm.tar.gz", "act_dr6/best_fits"),
    ("planck_pr4/planck_2020_lollipop.tar.gz", "planck_pr4"),
    ("wmap_dr5/wmap_bandpass_v5.tar.gz", "wmap_dr5/bandpasses"),
]
for rel_tb, rel_dst in compact_extracts:
    tb = DATA_ROOT / rel_tb
    dst = DATA_ROOT / rel_dst
    dst.mkdir(parents=True, exist_ok=True)
    if tb.exists():
        with tarfile.open(tb, "r:gz") as tf:
            tf.extractall(dst)
        print(f"EXTRACTED {rel_tb} -> {rel_dst}")

# 2. Download Planck Commander Nside=256 dust template & NPIPE ns512 mask
download(
    "https://portal.nersc.gov/project/cmb/pysm-data/pysm_2/COM_CompMap_dust-commander_0256_R2.00.fits",
    DATA_ROOT / "dust_templates/COM_CompMap_dust-commander_0256_R2.00.fits",
)
download(
    "https://portal.nersc.gov/cfs/cmb/planck2020/misc/mask_PR4_Lollipop_ns512.fits",
    DATA_ROOT / "planck_pr4/mask_PR4_Lollipop_ns512.fits",
)

# 3. Download ACT DR6 full SACC tarball (394 MB), extract v1.0/dr6_data.fits, record both hashes, delete tarball
sacc_url = "https://lambda.gsfc.nasa.gov/data/act/pspipe/sacc_files/dr6_data.tar.gz"
sacc_tb = DATA_ROOT / "act_dr6/sacc/dr6_data.tar.gz"
sacc_fits = DATA_ROOT / "act_dr6/sacc/v1.0/dr6_data.fits"
if not sacc_fits.exists():
    download(sacc_url, sacc_tb)
    tb_sha = sha256_file(sacc_tb)
    tb_sz = sacc_tb.stat().st_size
    with tarfile.open(sacc_tb, "r:gz") as tf:
        members = tf.getmembers()
        print("dr6_data.tar.gz members:", [(m.name, round(m.size/1e6, 2)) for m in members])
        for m in members:
            if m.name.endswith("dr6_data.fits") or m.size < 20_000_000:
                tf.extract(m, DATA_ROOT / "act_dr6/sacc")
    fits_sha = sha256_file(sacc_fits)
    fits_sz = sacc_fits.stat().st_size
    tarball_audit["dr6_data.tar.gz"] = {
        "source_url": sacc_url,
        "archive_bytes": tb_sz,
        "archive_sha256": tb_sha,
        "extracted_file": "act_dr6/sacc/v1.0/dr6_data.fits",
        "extracted_bytes": fits_sz,
        "extracted_sha256": fits_sha,
        "archive_deleted_to_save_disk": True,
    }
    sacc_tb.unlink()
    print(f"EXTRACTED v1.0/dr6_data.fits ({fits_sz/1e6:.2f} MB), sha256={fits_sha[:16]}..., deleted tarball.")

# 4. Download Planck PR4 HiLLiPoP v4.2 binned TTTEEE tarball (185.5 MB), extract, record hashes, delete tarball
hilli_url = "https://portal.nersc.gov/cfs/cmb/planck2020/likelihoods/planck_2020_hillipop_TTTEEE_bin_v4.2.tar.gz"
hilli_tb = DATA_ROOT / "planck_pr4/planck_2020_hillipop_TTTEEE_bin_v4.2.tar.gz"
hilli_dir = DATA_ROOT / "planck_pr4/hillipop_v4.2_bin"
if not hilli_dir.exists():
    download(hilli_url, hilli_tb)
    tb_sha = sha256_file(hilli_tb)
    tb_sz = hilli_tb.stat().st_size
    hilli_dir.mkdir(parents=True, exist_ok=True)
    with tarfile.open(hilli_tb, "r:gz") as tf:
        members = tf.getmembers()
        tot_mb = sum(m.size for m in members) / 1e6
        print(f"hillipop_TTTEEE_bin_v4.2.tar.gz: {len(members)} members, unpacked={tot_mb:.2f} MB")
        for m in members[:20]:
            print(f"   {m.name} ({m.size/1e6:.2f} MB)")
        tf.extractall(hilli_dir)
    tarball_audit["planck_2020_hillipop_TTTEEE_bin_v4.2.tar.gz"] = {
        "source_url": hilli_url,
        "archive_bytes": tb_sz,
        "archive_sha256": tb_sha,
        "extracted_dir": "planck_pr4/hillipop_v4.2_bin",
        "extracted_total_bytes": sum(m.size for m in members),
        "archive_deleted_to_save_disk": True,
    }
    hilli_tb.unlink()
    print(f"EXTRACTED hillipop_v4.2_bin ({tot_mb:.2f} MB), deleted tarball.")

# Save tarball audit sidecar in seat-1
audit_path = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-1\tarball_audit.json")
with open(audit_path, "w", encoding="utf-8") as f:
    json.dump(tarball_audit, f, indent=2)

# Check total disk usage of data/
tot_bytes = sum(p.stat().st_size for p in DATA_ROOT.rglob("*") if p.is_file())
print(f"\n=== TOTAL DISK USAGE IN data/: {tot_bytes / (1024**2):.2f} MB ({tot_bytes / (1024**3):.3f} GB) ===")
