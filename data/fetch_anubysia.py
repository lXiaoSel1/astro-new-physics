import io
import os
import xml.etree.ElementTree as ET
import pandas as pd
import pyarrow.parquet as pq
import requests

S3_BASE = "https://gaia-dr4.eu-1.cdn77-storage.com/"
CDN_BASE = "https://cdn.gea.esac.esa.int/"
NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
OUT = r"d:\AIForMath\projects\astro-new-physics\data\dr4_epochs"
SID = 5254312773454650880  # GaiaDR4-ULENS-0521 (Anubysia, Kaczmarek et al. 2612.06217v1)


class HttpRangeFile(io.RawIOBase):
    def __init__(self, url, sess):
        self.url, self.sess = url, sess
        self.size = int(sess.head(url, timeout=20).headers["Content-Length"])
        self.pos = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, o, w=0):
        self.pos = o if w == 0 else (self.pos + o if w == 1 else self.size + o)
        self.pos = max(0, min(self.pos, self.size))
        return self.pos

    def readinto(self, b):
        d = self.read(len(b))
        b[: len(d)] = d
        return len(d)

    def read(self, n=-1):
        if self.pos >= self.size:
            return b""
        end = self.size - 1 if (n is None or n < 0) else min(self.size - 1, self.pos + n - 1)
        d = self.sess.get(self.url, headers={"Range": f"bytes={self.pos}-{end}"}, timeout=30).content
        self.pos += len(d)
        return d


def sid_to_hex_b4(sid):
    hp12 = sid >> 35
    face = hp12 >> 24
    sub = hp12 & ((1 << 24) - 1)
    d = []
    for _ in range(12):
        d.append(str(sub & 3))
        sub >>= 2
    return f"{face:X}" + "".join(reversed(d))


def main():
    sess = requests.Session()
    code = sid_to_hex_b4(SID)
    face_hex = code[0]
    print(f"Target SID={SID} (Anubysia), hex_b4={code}")
    for ds, pref in [
        ("EpochPhotometry", "Gaia/gdr4/Photometry/EpochPhotometry/data/"),
        ("AllSourceAstrometry", "Gaia/gdr4/All-source/AllSourceAstrometry/data/"),
    ]:
        reg_map = {}
        rr = sess.get(f"{S3_BASE}?prefix={pref}region={face_hex}&delimiter=/&max-keys=1000", timeout=20)
        for e in ET.fromstring(rr.text).findall(".//s3:CommonPrefixes/s3:Prefix", NS):
            reg = e.text.split("region=")[1].rstrip("/")
            reg_map[reg] = e.text
        m = next((reg_map[code[:L]] for L in range(len(code), 0, -1) if code[:L] in reg_map), None)
        print(ds, "region ->", m)
        if not m:
            continue
        rk = sess.get(f"{S3_BASE}?prefix={m}&max-keys=500", timeout=20)
        pqs = [
            e.find("s3:Key", NS).text
            for e in ET.fromstring(rk.text).findall(".//s3:Contents", NS)
            if e.find("s3:Key", NS).text.endswith(".parquet")
        ]
        found = None
        for k in pqs:
            pf = pq.ParquetFile(HttpRangeFile(CDN_BASE + k, sess))
            idx = pf.schema_arrow.get_field_index("source_id")
            for rgi in range(pf.num_row_groups):
                st = pf.metadata.row_group(rgi).column(idx).statistics
                if st and st.has_min_max and st.min <= SID <= st.max:
                    df = pf.read_row_group(rgi).to_pandas()
                    sub = df[df["source_id"] == SID]
                    if len(sub) > 0:
                        print(f"  FOUND {SID} ({len(sub)} rows) in {os.path.basename(k)}")
                        found = sub
                        break
            if found is not None:
                break
        if found is not None:
            path = os.path.join(OUT, f"gaiadr4_anubysia_{ds}.parquet")
            found.to_parquet(path, index=False)
            found.to_csv(path.replace(".parquet", ".csv"), index=False)
            print(f"SAVED {path}: shape={found.shape}")


if __name__ == "__main__":
    main()
