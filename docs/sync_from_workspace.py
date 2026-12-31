"""
Sync curated deliverables from the live research workspace
(`d:\AIForMath\projects\astro-new-physics`) into this clean Git repository
(`d:\AIForMath\projects\astro-new-physics-github`), excluding virtualenvs,
large raw survey binaries, and cached third-party literature dumps.
"""
from __future__ import annotations

import argparse
import os
import pathlib
import shutil

INCLUDE_DIRS = [
    "millennium-astro-problems-v3",
    "track-A-hollow-gaia",
    "track-B-tidal-bosenova",
    "nobel-N1-cosmic-birefringence",
    "nobel-N2-gravitational-auger",
    "nobel-N3-aqn-skymaps",
    "synthesis",
    "data",
]

SKIP_DIR_NAMES = {
    "__pycache__",
    ".pytest_cache",
    ".mypy_cache",
    ".git",
    ".venv",
    ".venv-astro",
    "lit_cache",
    "tmp",
    "temp",
}

SKIP_REL_SUBSTRINGS = [
    "/evidence/src/",
    "/evidence/papers/",
    "/data/act_dr6/",
    "/data/planck_pr4/",
    "/data/planck_pr3/",
    "/data/dust_templates/",
    "/data/wmap_dr5/",
    "/data/erosita/",
    "/data/galex/",
    "/data/whitedwarfs/",
    "/data/sparc/",
    "/data/gwosc/",
    "/data/ligo/",
    "/data/gaia/",
]

EXCLUDED_EXTS = {
    ".fits", ".fit", ".gz", ".dat", ".npy", ".npz", ".h5", ".hdf5", ".parquet",
    ".bin", ".pdf", ".eps", ".html", ".xml", ".zip", ".tar", ".bz2", ".xz",
    ".pyc", ".pyo", ".log", ".tmp", ".bak", ".tsv", ".cbp",
}

MAX_FILE_BYTES = 2_500_000


def sync(src: pathlib.Path, dst: pathlib.Path) -> tuple[int, int]:
    for top in INCLUDE_DIRS:
        target = dst / top
        if target.exists():
            shutil.rmtree(target)

    copied = 0
    excluded = 0

    for fname, rel_dst in [
        ("MASTER_CHARTER.md", "MASTER_CHARTER.md"),
        (
            "2026天体物理世界级未解难题目录_独立终审报告_Gemini修订交接_20261231.md",
            "docs/2026天体物理世界级未解难题目录_独立终审报告_Gemini修订交接_20261231.md",
        ),
    ]:
        s = src / fname
        if s.exists():
            d = dst / rel_dst
            d.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(s, d)
            copied += 1

    for top in INCLUDE_DIRS:
        src_top = src / top
        if not src_top.exists():
            continue
        for dirpath, dirnames, filenames in os.walk(src_top):
            dirnames[:] = sorted(d for d in dirnames if d not in SKIP_DIR_NAMES)
            rel_dir = pathlib.Path(dirpath).relative_to(src)
            rel_dir_posix = "/" + rel_dir.as_posix() + "/"

            if top != "millennium-astro-problems-v3" and any(
                sub in rel_dir_posix for sub in SKIP_REL_SUBSTRINGS
            ):
                for fn in sorted(filenames):
                    p = pathlib.Path(dirpath) / fn
                    rel_p = p.relative_to(src)
                    if "manifest" in fn.lower() or fn.lower().startswith("readme"):
                        out_p = dst / rel_p
                        out_p.parent.mkdir(parents=True, exist_ok=True)
                        shutil.copy2(p, out_p)
                        copied += 1
                    else:
                        excluded += 1
                continue

            for fn in sorted(filenames):
                p = pathlib.Path(dirpath) / fn
                rel_p = p.relative_to(src)
                try:
                    sz = p.stat().st_size
                except OSError:
                    continue

                if top == "millennium-astro-problems-v3":
                    out_p = dst / rel_p
                    out_p.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copy2(p, out_p)
                    copied += 1
                    continue

                ext = p.suffix.lower()
                if (
                    (top == "data" and ext == ".csv")
                    or ext in EXCLUDED_EXTS
                    or sz > MAX_FILE_BYTES
                    or fn.endswith("_source.txt")
                    or fn in {"raw_overlap_snippets.txt", "arxiv_corpus39_abstracts.txt"}
                ):
                    excluded += 1
                    continue

                out_p = dst / rel_p
                out_p.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(p, out_p)
                copied += 1

    return copied, excluded


def main() -> None:
    parser = argparse.ArgumentParser(description="Sync astro-new-physics workspace into clean Git repo.")
    parser.add_argument("--src", type=pathlib.Path, default=pathlib.Path(r"d:\AIForMath\projects\astro-new-physics"))
    parser.add_argument("--dst", type=pathlib.Path, default=pathlib.Path(__file__).resolve().parents[1])
    args = parser.parse_args()
    copied, excluded = sync(args.src, args.dst)
    print(f"Synced {copied} files into {args.dst} (excluded {excluded} raw/binary/cache files).")


if __name__ == "__main__":
    main()
