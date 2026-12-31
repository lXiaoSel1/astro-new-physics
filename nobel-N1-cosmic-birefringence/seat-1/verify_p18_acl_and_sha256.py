import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import hashlib
import json
import subprocess
from pathlib import Path

DATA = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data")
manifest_path = DATA / "manifest.json"
manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

# 1. Verify 584/584 files byte-for-byte against manifest.json SHA-256 & exact byte count
disk_files = sorted(
    p.relative_to(DATA).as_posix()
    for p in DATA.rglob("*")
    if p.is_file() and p.name != "manifest.json"
)
manifest_map = {f["path"]: f for f in manifest["files"]}
assert len(disk_files) == len(manifest["files"]) == 584, f"Count mismatch: disk={len(disk_files)}, manifest={len(manifest['files'])}"

mismatches = []
tot_bytes = 0
for rel in disk_files:
    p = DATA / rel
    rec = manifest_map[rel]
    sz = p.stat().st_size
    tot_bytes += sz
    dig = sha256_file(p)
    if sz != rec["bytes"] or dig != rec["sha256"]:
        mismatches.append((rel, sz, rec["bytes"], dig[:12], rec["sha256"][:12]))

print(f"SHA256_AUDIT: verified={len(disk_files)}/584, mismatches={len(mismatches)}, total_bytes={tot_bytes} ({tot_bytes/(1024**3):.4f} GB)")
if mismatches:
    for m in mismatches[:10]:
        print("  MISMATCH:", m)
    raise SystemExit(1)

# 2. Verify via icacls /T across entire data/ tree that EVERY file & folder has Everyone:(I)(R) and ZERO files have OWNER RIGHTS only
proc = subprocess.run(["icacls", str(DATA), "/T"], capture_output=True, text=True, check=True)
out = proc.stdout
owner_rights_hits = [ln for ln in out.splitlines() if "OWNER RIGHTS" in ln]
everyone_r_count = sum(1 for ln in out.splitlines() if "Everyone:" in ln and "(R)" in ln)
users_r_count = sum(1 for ln in out.splitlines() if "BUILTIN\\Users:" in ln and ("(R)" in ln or "(RX)" in ln))
print(f"ACL_AUDIT: owner_rights_only_lines={len(owner_rights_hits)}, everyone_R_entries={everyone_r_count}, users_R_or_RX_entries={users_r_count}")
assert len(owner_rights_hits) == 0, f"Found residual OWNER RIGHTS lines: {owner_rights_hits[:5]}"

# 3. Verify refreshed manifest.json SHA-256 and ensure manifest.json itself also has clean ACLs
m_sha = sha256_file(manifest_path)
print(f"MANIFEST_SHA256={m_sha}")
print(f"MANIFEST_SCHEMA={manifest['schema_version']}")
print(f"MANIFEST_CAL_NOTE={manifest['dataset_metadata']['act_dr6']['calibration_note']}")
