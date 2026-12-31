"""Fetch a fresh immutable snapshot or compare it with the offline edition."""
import argparse
from datetime import datetime, timezone
import time
import urllib.request
import xml.etree.ElementTree as ET
from catalog_io import ROOT, ARXIV, encode, pinned_ids, read, require

ENDPOINT = "https://export.arxiv.org/api/query"


def retrieve(batch):
    url = ENDPOINT + "?id_list=" + ",".join(batch) + "&max_results=" + str(len(batch))
    for retry in range(3):
        try:
            request = urllib.request.Request(url, headers={'User-Agent': 'AstroBibliographyAudit/3.0'})
            with urllib.request.urlopen(request, timeout=28) as response:
                xml = ET.fromstring(response.read())
            break
        except (OSError, ET.ParseError):
            if retry == 2:
                raise
            time.sleep(5 * (retry+1))
    for node in xml.findall('{*}entry'):
        def field(key):
            return ' '.join(node.findtext('{*}'+key, default='').split())
        aid = field('id').rsplit('/', 1)[-1]
        require(aid in batch, f'unrequested version {aid}')
        authors = [a.findtext('{*}name') for a in node.findall('{*}author')]
        yield dict(arxiv_id=aid, base_id=aid.split('v')[0], title=field('title'),
                   first_author=authors[0], author_count=len(authors), authors_first_five=authors[:5],
                   published_utc=field('published'), updated_utc=field('updated'),
                   primary_category=node.find('{*}primary_category').get('term'),
                   abstract=field('summary'), abs_url='https://arxiv.org/abs/'+aid)


def fetch(ids):
    records = {}
    for pos in range(0, len(ids), 30):
        if pos:
            time.sleep(3.2)
        batch = ids[pos:pos+30]
        for item in retrieve(batch):
            aid = item['arxiv_id']
            require(aid not in records, f'duplicate record {aid}')
            records[aid] = item
        missing = set(batch)-records.keys()
        require(not missing, f'missing exact versions {sorted(missing)}')
        print(len(records), 'received', flush=True)
    return dict(source=ENDPOINT, checked_utc=datetime.now(timezone.utc).isoformat(),
                records_by_versioned_id={k: records[k] for k in ids})


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument('--check-ids', action='store_true')
    mode.add_argument('--verify-online', action='store_true')
    mode.add_argument('--new-snapshot', metavar='NEW_FILE')
    args = ap.parse_args()
    pins = pinned_ids()
    print(len(pins), 'distinct pinned arXiv IDs')
    if args.check_ids:
        raise SystemExit(0)
    if args.new_snapshot:
        path = ROOT / args.new_snapshot
        require(path.parent.resolve() == ROOT and not path.exists(), 'expected unused local filename')
    result = fetch(pins)
    if args.verify_online:
        field = 'records_by_versioned_id'
        before, after = read(ARXIV)[field], result[field]
        changes = sorted(k for k in set(before)|set(after) if before.get(k) != after.get(k))
        require(not changes, f'metadata changed {changes}')
    else:
        with path.open('xb') as dest:
            dest.write(encode(result))
