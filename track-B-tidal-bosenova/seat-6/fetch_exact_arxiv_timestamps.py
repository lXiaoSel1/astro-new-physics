import json
import os
import re
import time
import urllib.request
from datetime import datetime, timezone

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-6\evidence"
os.makedirs(OUT_DIR, exist_ok=True)

ARXIV_IDS = [
    # Pillar 1: Tidal effects on axion/boson stars & solitons
    "2612.33216",  # Nigam & Rakshit (Dec 2026) - collective modes & tidal response of SI-ULDM core around BH
    "2610.33549",  # Kusmartsev et al. (Oct 2026) - catastrophe structure & stability of axion stars
    "2604.06312",  # Marks, Staelens, Sperhake (Apr 2026) - BH-boson star binaries: GW & tidal disruption
    "2605.12589",  # Lehmann et al. (May 2026) - tunneling & tidal stripping in multifield ULDM
    "2311.11830",  # Chen, Huang, Zhao (Nov 2023) - Tidal Love numbers of axion stars
    "2307.02548",  # Zhong, Cardoso, Ikeda (Jul 2023) - Piercing of solitonic boson star by BH
    "2205.10336",  # Glennon et al. (May 2022) - Tidal disruption of solitons in SI-ULDM
    "2206.04619",  # Dandoy, Schwetz, Todarello (Jun 2022) - Wave description of axion miniclusters & survival
    "1801.04864",  # Du, Schwabe, Niemeyer (Jan 2018) - Tidal disruption of FDM subhalo cores
    "2408.08349",  # Takahashi, Omiya, Tanaka (Aug 2024) - Self-interacting axion clouds around rotating BHs in binaries
    # Pillar 2: Bosenova & Repeated/Recurrent bosenova
    "2610.20507",  # Gomez & Eby (Oct 2026) - Can bosenovae deplete galactic DM?
    "2609.00128",  # Li, Zhong, Chen (Aug 2026) - Dynamics and frequency conversion of accreting axion clouds
    "2508.14535",  # Wang & Gao (Aug 2025) - Axion star bosenova in axion miniclusters
    "2508.08371",  # Fox, Weiner, Xiao (Aug 2025) - Radio Killed the Axion Star
    "2410.13082",  # Maseizik, Eby, Seong (Oct 2024) - Detectability of accretion-induced bosenovae in MW
    "2302.00685",  # Fox, Weiner, Xiao (Feb 2023) - Recurrent axion stars collapse with dark radiation
    "2011.11646",  # Baryakhtar, Galanis, Lasenby (Nov 2020) - BH superradiance of self-interacting scalar fields
    "1609.03611",  # Levkov, Panin, Tkachev (Sep 2016) - Relativistic axions from collapsing Bose stars
    "1609.04724",  # Helfer et al. (Sep 2016) - Black hole formation from axion stars
    "1608.06911",  # Eby et al. (Aug 2016) - Collapse of Axion Stars
    "1604.05904",  # Chavanis (Apr 2016) - Collapse of self-gravitating BEC with attractive SI
    "1203.5070",   # Yoshino & Kodama (Mar 2012) - Bosenova collapse around rotating BH
    # Pillar 3: Parametric resonance / breathing modes / subcritical collapse
    "2302.10100",  # Chung-Jukko, Lim, Marsh (Feb 2023) - EM instability of compact axion stars
    "2302.10206",  # Escudero, Pooni, Fairbairn (Feb 2023) - Axion star explosions
    "2004.05179",  # Levkov, Panin, Tkachev (Apr 2020) - Radio-emission of axion stars
    "2109.01920",  # Zagorac et al. (Sep 2021) - Schrodinger-Poisson solitons: Perturbation theory
    "2003.03648",  # Chavanis (Mar 2020) - Quantum tunneling rate of dilute axion stars close to M_max
    "0709.0324",   # Lai & Choptuik (Sep 2007) - Final fate of subcritical evolutions of boson stars
    "1805.00430",  # Hertzberg & Schiappacasse (May 2018) - Dark Matter Axion Clump Resonance of Photons
    "2005.02405",  # Hertzberg, Li, Schiappacasse (May 2020) - Merger of DM Axion Clumps & Resonant Photon Emission
    "1710.08910",  # Visinelli et al. (Oct 2017) - Dilute and dense axion stars
    "2601.09403",  # Yang, Bi, Wang (Jan 2026) - Collapse vs Disruption in ULDM Halos
    "2403.03774",  # Chung-Jukko, Lim, Marsh (Mar 2024) - Multimessenger signals from compact axion star mergers
    "2209.11700",  # Kyriazis (Sep 2022) - Radiation from axion star-NS binaries
    "2104.11389",  # Iwazaki (Apr 2021) - Spectral-temporal features of repeating FRBs and Axion Star
    "2106.01740",  # Kain (Jun 2021) - Boson stars and their radial oscillations
    "2609.30021",  # Marks (Sep 2026) - Stability and Formation of Solitonic Boson Stars
    "2512.11044",  # Lazarte et al. (Dec 2025) - Gravitational synchronization in bosonic DM admixed NS
    # Pillar 4: FRB 20210601A, CHIME Cat 2, Axion-star FRBs
    "2610.31365",  # Mckinven et al. (Oct 2026) - FRB 20210601A extreme temporal clustering
    "2611.25797",  # Pearlman et al. (Nov 2026) - New candidate activity periods in CHIME Cat 2
    "2605.08410",  # Cook et al. (May 2026) - 30 new repeaters & 80 repeaters uniform stats
    "2601.09399",  # CHIME/FRB Cat 2 (Jan 2026)
    "2311.06860",  # Di (Nov 2023) - Stimulated decay of collapsing axion stars and FRBs
    "2409.05120",  # Di, Shao, Yi (Sep 2024) - Novel standard candle: collapsing axion stars
    "2202.11096",  # Kouvaris, Liu, Lyu (Feb 2022) - Radio signals from axion star-NS binaries (verify ID)
    "2004.06486",  # Buckley, Dev, Ferrer, Huang (Apr 2020) - FRBs from axion stars in pulsar magnetospheres
    "1410.4323",   # Iwazaki (Oct 2014) - Axion stars and FRBs
    "1411.3900",   # Tkachev (Nov 2014) - FRBs and axion miniclusters
]

def fetch_arxiv_abs(aid):
    url = f"https://arxiv.org/abs/{aid}"
    req = urllib.request.Request(url, headers={"User-Agent": "SeatB6-FirstKillAudit/1.0"})
    with urllib.request.urlopen(req, timeout=15) as resp:
        html = resp.read().decode("utf-8", errors="replace")
    title_m = re.search(r'<h1 class="title mathjax"><span class="descriptor">Title:</span>(.*?)</h1>', html, re.S)
    title = re.sub(r'\s+', ' ', title_m.group(1)).strip() if title_m else ""
    abs_m = re.search(r'<blockquote class="abstract mathjax">\s*<span class="descriptor">Abstract:</span>(.*?)</blockquote>', html, re.S)
    abstract = re.sub(r'<[^>]+>', '', abs_m.group(1)) if abs_m else ""
    abstract = re.sub(r'\s+', ' ', abstract).strip()
    versions = re.findall(r'\[v(\d+)\].*?([A-Z][a-z]{2},\s+\d+\s+[A-Z][a-z]{2}\s+\d{4}\s+\d{2}:\d{2}:\d{2}\s+(?:UTC|GMT))', html, re.S)
    jref_m = re.search(r'<td class="tablecell jref">(.*?)</td>', html, re.S)
    jref = re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', jref_m.group(1))).strip() if jref_m else ""
    authors = re.findall(r'<div class="authors">.*?</div>', html, re.S)
    auth_names = re.findall(r'<a [^>]*>(.*?)</a>', authors[0]) if authors else []
    return {
        "id": aid,
        "url": url,
        "title": title,
        "authors": auth_names[:6],
        "n_authors": len(auth_names),
        "versions_utc": {f"v{v}": ts for v, ts in versions},
        "v1_utc": versions[0][1] if versions else None,
        "journal_ref": jref,
        "abstract": abstract,
    }

records = {
    "fetched_at_utc": datetime.now(timezone.utc).isoformat(),
    "papers": {},
}

for aid in ARXIV_IDS:
    try:
        rec = fetch_arxiv_abs(aid)
        records["papers"][aid] = rec
        print(f"[OK] {aid} | v1={rec['v1_utc']} | {rec['title'][:75]}", flush=True)
    except Exception as e:
        records["papers"][aid] = {"id": aid, "error": str(e)}
        print(f"[ERR] {aid}: {e}", flush=True)
    time.sleep(0.5)

out_path = os.path.join(OUT_DIR, "arxiv_server_timestamps.json")
with open(out_path, "w", encoding="utf-8") as f:
    json.dump(records, f, indent=2, ensure_ascii=False)
print(f"Saved {out_path}", flush=True)

abs_path = os.path.join(OUT_DIR, "key_abstracts.txt")
with open(abs_path, "w", encoding="utf-8") as f:
    for aid, rec in records["papers"].items():
        if "error" in rec:
            f.write(f"*** arXiv:{aid} | ERROR: {rec['error']}\n\n")
            continue
        auths = ", ".join(rec["authors"][:4])
        f.write(f"*** arXiv:{aid} | v1={rec['v1_utc']} | {rec['journal_ref']}\n")
        f.write(f"    Title: {rec['title']}\n")
        f.write(f"    Authors: {auths} (n={rec['n_authors']})\n")
        f.write(f"    Versions: {rec['versions_utc']}\n")
        f.write(f"    Abstract: {rec['abstract']}\n\n")
print(f"Saved {abs_path}", flush=True)

