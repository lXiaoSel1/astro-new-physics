import io
import json
import os
import xml.etree.ElementTree as ET
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import requests

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\data\dr4_epochs"
os.makedirs(OUT_DIR, exist_ok=True)
S3_BASE = "https://gaia-dr4.eu-1.cdn77-storage.com/"
CDN_BASE = "https://cdn.gea.esac.esa.int/"
NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}

TARGETS = [
    ("6059400613544951552", "ULENS_ACHROM_FS54_G13.6"),
    ("2032454944878107008", "ULENS_JOINT_P2_83_P3_65"),
    ("4050302358026285312", "ULENS_NEG_THE_24SIG"),
    ("4053164279372999680", "ULENS_DEEP_U0_P3_35"),
    ("4042928139682133120", "ULENS_DEEP_U0_NEG_THE"),
    ("4055680099471023616", "ULENS_MASSGAP_CLEAN_2.75M"),
    ("6028496189222706432", "ULENS_EXTREME_P3_543"),
    ("4511290951726598656", "ULENS_CONTROL_BH_6.07M"),
    ("6907829587034411520", "BH_BHOI123_CONTROL"),
]


class HttpRangeFile(io.RawIOBase):
    def __init__(self, url, session):
        self.url = url
        self.session = session
        h = session.head(url, timeout=20)
        h.raise_for_status()
        self.size = int(h.headers["Content-Length"])
        self.pos = 0
        self.bytes_downloaded = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=io.SEEK_SET):
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        elif whence == io.SEEK_END:
            self.pos = self.size + offset
        self.pos = max(0, min(self.pos, self.size))
        return self.pos

    def readinto(self, b):
        data = self.read(len(b))
        n = len(data)
        b[:n] = data
        return n

    def read(self, n=-1):
        if self.pos >= self.size:
            return b""
        if n is None or n < 0:
            end = self.size - 1
        else:
            end = min(self.size - 1, self.pos + n - 1)
        if end < self.pos:
            return b""
        headers = {"Range": f"bytes={self.pos}-{end}"}
        r = self.session.get(self.url, headers=headers, timeout=30)
        r.raise_for_status()
        data = r.content
        self.pos += len(data)
        self.bytes_downloaded += len(data)
        return data


def source_id_to_hp_code(sid: int) -> str:
    """Gaia DR4 region code: base-12 face (0..9,a,b or 0..11?) + base-4 level-12 subpixel."""
    hp12 = sid >> 35
    face = hp12 >> 24  # 0..11
    sub = hp12 & ((1 << 24) - 1)  # 24 bits = 12 base-4 digits
    digits = []
    for _ in range(12):
        digits.append(str(sub & 3))
        sub >>= 2
    digits.reverse()
    # Note: let's check both decimal face (0..11) and hex/base4!
    return f"{face:x}" + "".join(digits), f"{face}" + "".join(digits)


def list_all_regions(dataset_prefix, sess):
    regions = []
    marker = ""
    while True:
        url = f"{S3_BASE}?prefix={dataset_prefix}&delimiter=/&max-keys=1000"
        if marker:
            url += f"&marker={marker}"
        r = sess.get(url, timeout=20)
        r.raise_for_status()
        root = ET.fromstring(r.text)
        prefs = [e.text for e in root.findall(".//s3:CommonPrefixes/s3:Prefix", NS)]
        regions.extend(prefs)
        trunc = root.find("s3:IsTruncated", NS)
        if trunc is not None and trunc.text == "true":
            nxt = root.find("s3:NextMarker", NS)
            marker = nxt.text if nxt is not None else prefs[-1]
        else:
            break
    return regions


def find_region_prefix(sid: int, region_map):
    # region_map: dict of region_str -> full prefix
    # Try matching longest prefix from base-10/hex face + base-4 subpixel, AND also pure base-4 of hp12!
    hp12 = sid >> 35
    # Pure base-4 of hp12 (14 digits)
    tmp = hp12
    b4 = []
    while tmp > 0:
        b4.append(str(tmp % 4))
        tmp //= 4
    b4_str = "".join(reversed(b4)).zfill(14)
    # Also try face (0..11) + 12 base-4 digits
    hex_code, dec_code = source_id_to_hp_code(sid)
    # Actually let's check pure base-4 of (hp12) without leading zero vs with face!
    # Earlier: hp12=12915946 -> face=0, sub=12915946 -> b4(12 digits)='301101103222' -> '0' + '301...' = '0301'!
    # Check what faces exist in region_map!
    candidates = [dec_code, hex_code, b4_str, b4_str.lstrip("0")]
    best = None
    for code in candidates:
        for L in range(len(code), 0, -1):
            sub = code[:L]
            if sub in region_map:
                if best is None or len(sub) > len(best[0]):
                    best = (sub, region_map[sub])
                break
    return best


def extract_from_dataset(dataset_name, dataset_prefix, targets, sess):
    print(f"\n=== Extracting {dataset_name} ===")
    reg_prefixes = list_all_regions(dataset_prefix, sess)
    region_map = {}
    for p in reg_prefixes:
        # e.g. .../region=0301/
        if "region=" in p:
            reg = p.split("region=")[1].rstrip("/")
            region_map[reg] = p
    sample_regs = sorted(region_map.keys())
    print(f"Total regions in {dataset_name}: {len(region_map)} | sample: {sample_regs[:5]} ... {sample_regs[-5:]}")

    # Group targets by matched region
    by_region = {}
    for sid_str, label in targets:
        sid = int(sid_str)
        m = find_region_prefix(sid, region_map)
        print(f"  target {sid} ({label}) -> matched region={m[0] if m else None}")
        if m:
            by_region.setdefault(m[1], []).append((sid, label))

    extracted_tables = []
    total_dl = 0
    for reg_pref, tlist in by_region.items():
        # List parquet files in this region
        r = sess.get(f"{S3_BASE}?prefix={reg_pref}&max-keys=1000", timeout=20)
        r.raise_for_status()
        root = ET.fromstring(r.text)
        pq_keys = [
            e.find("s3:Key", NS).text
            for e in root.findall(".//s3:Contents", NS)
            if e.find("s3:Key", NS).text.endswith(".parquet")
        ]
        target_sids = {sid for sid, _ in tlist}
        remaining = set(target_sids)
        print(f"  Region {reg_pref}: {len(pq_keys)} parquet files, searching {len(remaining)} targets")

        # Binary-search or scan footers (usually 1-15 files per region!)
        for key in pq_keys:
            if not remaining:
                break
            url = CDN_BASE + key
            rf = HttpRangeFile(url, sess)
            pf = pq.ParquetFile(rf)
            # Check source_id min/max per row group
            schema = pf.schema_arrow
            sid_col_idx = schema.get_field_index("source_id")
            matching_rgs = []
            for rg_i in range(pf.num_row_groups):
                rg = pf.metadata.row_group(rg_i)
                st = rg.column(sid_col_idx).statistics
                if st is None or not st.has_min_max:
                    matching_rgs.append(rg_i)
                else:
                    mn, mx = st.min, st.max
                    if any(mn <= s <= mx for s in remaining):
                        matching_rgs.append(rg_i)
            for rg_i in matching_rgs:
                tbl = pf.read_row_group(rg_i)
                # Filter rows
                df = tbl.to_pandas()
                sub = df[df["source_id"].isin(remaining)]
                if len(sub) > 0:
                    found_sids = set(sub["source_id"].unique())
                    print(f"    FOUND {found_sids} ({len(sub)} rows) in {os.path.basename(key)} rg={rg_i} (dl={rf.bytes_downloaded/1e6:.2f} MB)")
                    extracted_tables.append(sub)
                    remaining -= found_sids
            total_dl += rf.bytes_downloaded

        if remaining:
            print(f"    WARNING: did not find {remaining} in {reg_pref}")

    if extracted_tables:
        full_df = pd.concat(extracted_tables, ignore_index=True)
        out_pq = os.path.join(OUT_DIR, f"gaiadr4_top9_{dataset_name}.parquet")
        full_df.to_parquet(out_pq, index=False)
        print(f"SAVED {out_pq}: shape={full_df.shape}, unique_sources={full_df['source_id'].nunique()}, total_http_dl={total_dl/1e6:.2f} MB")
        print(f"COLS: {list(full_df.columns)}")
        return out_pq
    return None


if __name__ == "__main__":
    sess = requests.Session()
    extract_from_dataset("EpochPhotometry", "Gaia/gdr4/Photometry/EpochPhotometry/data/", TARGETS, sess)
    extract_from_dataset("AllSourceAstrometry", "Gaia/gdr4/All-source/AllSourceAstrometry/data/", TARGETS, sess)
