import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import datetime
import hashlib
import json
from pathlib import Path

DATA = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")
SEAT1 = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-1")

manifest_path = DATA / "manifest.json"
w2_meta_path = SEAT1 / "wave2_real_metadata.json"

manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
w2_meta = json.loads(w2_meta_path.read_text(encoding="utf-8"))

existing_paths = {f["path"] for f in manifest["files"]}

# Add the 4 verified Wave 2 supplements cleanly
for rec in w2_meta["wave2_supplements_fetched"]:
    rel = rec["path"]
    if rel in existing_paths:
        continue
    grp = rel.split("/")[0]
    manifest["files"].append({
        "path": rel,
        "bytes": rec["bytes"],
        "sha256": rec["sha256"],
        "group": grp,
        "source_url": rec["source_url"],
        "load_verified": rec["load_verified"],
        "summary": rec["summary"],
        "added_in_wave": "Wave 2",
    })
    gs = manifest["group_summary"][grp]
    gs["file_count"] += 1
    gs["total_bytes"] += rec["bytes"]
    gs["total_mb"] = round(gs["total_bytes"] / (1024**2), 3)
    if rec["source_url"] not in gs["source_urls"]:
        gs["source_urls"].append(rec["source_url"])
        gs["source_urls"].sort()

# Sort files deterministically by path
manifest["files"].sort(key=lambda x: x["path"])

# Recompute exact totals & cross-check 100% against disk
disk_files = sorted(
    p.relative_to(DATA).as_posix()
    for p in DATA.rglob("*")
    if p.is_file() and p.name != "manifest.json"
)
manifest_paths = [f["path"] for f in manifest["files"]]
assert disk_files == manifest_paths, f"MISMATCH! on_disk={len(disk_files)} vs manifest={len(manifest_paths)}"

tot_bytes = sum(f["bytes"] for f in manifest["files"])
disk_bytes = sum((DATA / rel).stat().st_size for rel in disk_files)
assert tot_bytes == disk_bytes, f"BYTE MISMATCH! {tot_bytes} vs {disk_bytes}"

manifest["schema_version"] = "1.1"
manifest["updated_utc"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
manifest["total_files"] = len(manifest["files"])
manifest["total_bytes"] = tot_bytes
manifest["total_mb"] = round(tot_bytes / (1024**2), 3)
manifest["total_gb"] = round(tot_bytes / (1024**3), 4)
manifest["within_disk_cap"] = tot_bytes < 1.5 * (1024**3)

# PATCH-3 LoLLiPoP C_ell correction + 897x897 layout note in manifest.json
manifest["dataset_metadata"]["planck_pr4_lollipop"]["units"] = (
    "C_ell (NOT D_ell!) in uK_CMB^2 (columns: ell, EE, BB, EB; verified against "
    "fiducial_lolEB_planck2018_tensor_lensedCls.dat: fid_EE/th_Cl_EE = 1.0011 at ell=100; "
    "clcov_lolEB_NPIPE.fits is 897x897 mode-major [0:299]=EE, [299:598]=BB, [598:897]=EB)"
)
# Also note the 2 added PySM2 NSIDE=512 beta/temp maps in dust_templates metadata
manifest["dataset_metadata"]["dust_templates_planck_pysm2"]["maps"].append(
    "PySM2 d1 beta_d and T_d maps (NSIDE=512, RING — exact pixel match to 353 GHz Q/U)"
)

manifest_path.write_text(json.dumps(manifest, indent=2), encoding="utf-8")

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()

print(f"PATCH-3 OK: manifest.json synced 100% with disk: {manifest['total_files']} files, {manifest['total_mb']:.3f} MB ({manifest['total_gb']:.4f} GB)")
print(f"manifest.json sha256 = {sha256_file(manifest_path)}")
for rec in w2_meta["wave2_supplements_fetched"]:
    print(f"  {rec['path']}: sha256={rec['sha256']} ({rec['bytes']} B)")
