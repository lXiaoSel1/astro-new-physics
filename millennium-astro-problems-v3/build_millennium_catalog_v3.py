#!/usr/bin/env python3
"""Build or check the offline, version-pinned 2026 astrophysics catalogue.

Historical edition hashes are recorded in the bundled provenance snapshot.
All derived files are byte-compared before an existing file is accepted.
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import hashlib
import io
from pathlib import Path
import re

from catalog_io import ROOT, ARXIV, ID, encode, pinned_ids, read, require, tier, status, feasibility
from render_v3 import overview, replies


CSV_FILE = 'millennium_astrophysics_open_problems_2026_v3.csv'
OVERVIEW_FILE = '天体物理世界级未解难题简明总览_v3_20261231.md'
REPLIES_FILE = '逐条修订回复表_v2_to_v3.md'
MANIFEST_FILE = 'millennium_catalog_manifest_v3.json'
SOURCE_FILES = (
    'arxiv_ids.json', ARXIV, 'evidence_non_arxiv_v3.json', 'provenance.json',
    'problems_v3_master.json', 'id_mapping_v1_to_v3.json', 'revision_notes.json',
    'catalog_io.py', 'fetch_v3_evidence.py', 'build_millennium_catalog_v3.py',
    'render_v3.py', 'test_catalog.py', 'README.md',
)
DIMENSIONS = ('math_depth', 'public_data', 'single_gpu',
              'falsifiability', 'novelty_headroom')
HEADERS = (
    '题号_v3', 'v1原题号映射', '板块领域', '千禧年分级_v3',
    '中文标题', '英文标题', '2026年底开放状态_v3',
    '精确数学物理表述_中文', '精确数学物理表述_英文', '为何属世界级难题',
    '2024_2026最新进展与关键数字_v3', '尚未攻克的核心瓶颈',
    '诚实边界与防过度解读', '交叉依赖题号',
    '可攻关度_现有理论与公开数据_v3', '重点方向交付目标与失败判据',
    '五维透明研究评分_满分25', '是否与团队现有N1_N4重叠',
    '与本团队轨道关联', '核心实测文献_arXiv与非arXiv一手源',
)
ARXIV_MENTION = re.compile(r'(?<!\d)(\d{4}\.\d{4,5})(v\d+)?(?!\d)')
NONARXIV_MENTION = re.compile(r'NONARXIV-[A-Z0-9]+(?:-[A-Z0-9]+)*')


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def scan(text: str, label: str, pins: set[str], nonids: set[str]) -> set[str]:
    seen = set()
    for match in ARXIV_MENTION.finditer(text):
        base, version = match.groups()
        require(version, f'unversioned arXiv reference in {label}: {base}')
        aid = base + version
        require(aid in pins, f'version or unknown arXiv reference in {label}: {aid}')
        seen.add(aid)
    for match in NONARXIV_MENTION.finditer(text):
        require(match.group() in nonids,
                f'unknown non-arXiv reference in {label}: {match.group()}')
    return seen


def validate_inputs():
    provenance = read('provenance.json')
    require(len(provenance['v1']) == 8 and len(provenance['v2']) == 12 and
            len(provenance['v1_ids']) == len(set(provenance['v1_ids'])) == 39,
            'incomplete historical provenance snapshot')
    pins = pinned_ids()
    pinset = set(pins)
    evidence = read(ARXIV)['records_by_versioned_id']
    require(set(evidence) == pinset, 'arXiv pin list and evidence differ')
    for aid, item in evidence.items():
        require(ID.fullmatch(aid) and item['arxiv_id'] == aid and
                item['base_id'] == aid.split('v')[0] and
                item['published_utc'][:4].isdigit() and
                item['abs_url'].endswith('/' + aid),
                f'arXiv evidence metadata/version invalid: {aid}')
        require(item['first_author'] and item['title'] and item['abstract'],
                f'arXiv evidence metadata incomplete: {aid}')
    non_document = read('evidence_non_arxiv_v3.json')
    sources = non_document['sources']
    require(isinstance(sources, dict), 'non-arXiv sources must be keyed by ID')
    require(all(k.startswith('NONARXIV-') and s.get('title') and s.get('url')
                for k, s in sources.items()), 'non-arXiv source record incomplete')
    master = read('problems_v3_master.json')
    mapping = read('id_mapping_v1_to_v3.json')
    notes = read('revision_notes.json')
    problems = master['problems']
    require(master['schema_version'] == '3.0' and master['as_of'] == '2026-12-31',
            'v3 master edition/date inconsistent')
    require(len(problems) == 43, 'expected 43 v3 problems')
    by_id = {p['problem_id']: p for p in problems}
    require(len(by_id) == len(problems), 'duplicate problem ID')

    old_ids = set(provenance['v1_ids'])
    new_ids = [item['v3_id'] for item in mapping['mappings']]
    require(len(new_ids) == len(set(new_ids)) == len(problems) and
            set(new_ids) == set(by_id), 'v1-to-v3 mapping not bijective')
    require({item['v1_id'] for item in mapping['mappings']} - {'NEW_IN_V2'} == old_ids,
            'v1-to-v3 mapping omits an original problem')
    for item in mapping['mappings']:
        require(by_id[item['v3_id']]['v1_source_id'] == item['v1_id'],
                f"mapping disagrees with master for {item['v3_id']}")

    core = set()
    highlighted = set()
    rankable = []
    for p in problems:
        pid = p['problem_id']
        require(set(p['cross_dependencies']) <= set(by_id) - {pid},
                f'invalid cross-dependency in {pid}')
        require(bool(p['track']) == bool(p['overlaps_active_N1_N4']),
                f'track/overlap flag disagrees in {pid}')
        require(p['track'] in ('', 'N1', 'N2', 'N3', 'N4', 'N3/legacy'),
                f'unknown team track in {pid}')
        require(isinstance(p['score_reason'], str) and p['score_reason'].strip(),
                f'missing score reason in {pid}')
        high = feasibility(p) == 'HIGH'
        spec = p.get('high_exec_spec')
        if high or p['priority_stage']:
            require(isinstance(spec, dict) and all(isinstance(spec.get(k), str)
                    and spec[k].strip() for k in
                    ('deliverable', 'public_data', 'competitors', 'failure_criterion')),
                    f'candidate missing deliverable/data/competitor/failure criterion: {pid}')
        if spec and not p['overlaps_active_N1_N4']:
            rankable.append(p)
        rubric = p['investment_rubric']
        require(all(type(rubric.get(k)) is int and 1 <= rubric[k] <= 5
                    for k in DIMENSIONS), f'invalid score dimension in {pid}')
        require(rubric['raw_score_25'] == sum(rubric[k] for k in DIMENSIONS),
                f'score total inconsistent in {pid}')
        order = p.get('highlight_order')
        if order is not None:
            require(type(order) is int and order > 0 and order not in highlighted,
                    f'duplicate or invalid highlight order in {pid}')
            highlighted.add(order)
        for ref in p['key_arxiv_refs']:
            aid = ref['arxiv_id']
            require(aid in evidence, f'version missing from evidence in {pid}: {aid}')
            source = evidence[aid]
            fields = ('arxiv_id', 'base_id', 'first_author',
                      'published_utc', 'updated_utc', 'title')
            require(all(ref.get(k) == source[k] for k in fields) and
                    ref.get('year') == int(source['published_utc'][:4]),
                    f'arXiv metadata mismatch in {pid}: {aid}')
            core.add(aid)
        require(set(p['non_arxiv_refs']) <= set(sources),
                f'unknown non-arXiv key reference in {pid}')
        # Check prose and explicit reference keys. Archive versions must be exact.
        for key in ('precise_statement_zh', 'precise_statement_en',
                    'why_millennium_grade_zh', 'latest_2024_2026_progress_zh',
                    'exact_unsolved_core_zh', 'zero_hype_caveat_zh',
                    'score_reason', 'priority_stage', 'our_track_overlap'):
            scan(p[key], f'{pid}.{key}', pinset, set(sources))
        if spec:
            for key, value in spec.items():
                scan(str(value), f'{pid}.high_exec_spec.{key}', pinset, set(sources))
    require(highlighted == set(range(1, len(highlighted) + 1)),
            'highlight sequence has a gap')
    require(len(notes['responses']) == 51 and len(notes['checks']) == 9,
            'revision response or acceptance-check count changed')
    require(len({r['item'] for r in notes['responses']}) == 51,
            'duplicate revision item')
    for response in notes['responses']:
        require(set(response['ids']) <= set(by_id),
                f"revision references unknown problem: {response['item']}")
    scan(encode(notes).decode(), 'revision notes', pinset, set(sources))
    rankable.sort(key=lambda p: (-p['investment_rubric']['raw_score_25'],
                                 -p['investment_rubric']['math_depth'],
                                 -p['investment_rubric']['public_data'],
                                 p['problem_id']))
    return master, mapping, notes, sources, pinset, evidence, core, rankable, provenance


def csv_cells(p, sources):
    r = p['investment_rubric']
    score = (f"{r['raw_score_25']}/25 (数学{r['math_depth']}+数据{r['public_data']}"
             f"+单卡{r['single_gpu']}+可证伪{r['falsifiability']}"
             f"+空间{r['novelty_headroom']})")
    spec = p.get('high_exec_spec')
    if spec:
        execution = ' | '.join((f"交付: {spec['deliverable']}",
                                f"公开数据: {spec['public_data']}",
                                f"直接竞争: {spec['competitors']}",
                                f"失败判据: {spec['failure_criterion']}"))
    else:
        execution = '非首轮独立交付清单'
    refs = [f"arXiv:{r['arxiv_id']} ({r['first_author']}, {r['year']})"
            for r in p['key_arxiv_refs']]
    refs.extend(f"{key} ({sources[key]['url']})" for key in p['non_arxiv_refs'])
    return (
        p['problem_id'], p['v1_source_id'], p['domain_zh'], p['millennium_tier'],
        p['title_zh'], p['title_en'], p['still_open_audit_status'],
        p['precise_statement_zh'], p['precise_statement_en'],
        p['why_millennium_grade_zh'], p['latest_2024_2026_progress_zh'],
        p['exact_unsolved_core_zh'], p['zero_hype_caveat_zh'],
        ', '.join(p['cross_dependencies']) or '无',
        p['attack_feasibility_theory_public_data'], execution, score,
        '是（在研或排队）' if p['overlaps_active_N1_N4']
        else '未标记直接重叠', p['our_track_overlap'], '; '.join(refs),
    )


def make_csv(problems, sources):
    cells = [csv_cells(p, sources) for p in problems]
    require(all(len(row) == len(HEADERS) for row in cells), 'CSV column mismatch')
    output = io.StringIO(newline='')
    writer = csv.writer(output, lineterminator='\r\n')
    writer.writerows((HEADERS, *cells))
    result = output.getvalue().encode('utf-8-sig')
    parsed = list(csv.reader(io.StringIO(result.decode('utf-8-sig'), newline=''),
                             strict=True))
    replay = io.StringIO(newline='')
    csv.writer(replay, lineterminator='\r\n').writerows(parsed)
    require(replay.getvalue().encode('utf-8-sig') == result,
            'CSV roundtrip changed bytes')
    require(parsed == [list(HEADERS), *[list(row) for row in cells]],
            'CSV roundtrip changed cells')
    return result


def final_outputs():
    (master, mapping, notes, sources, pinset, evidence, core,
     ranked, provenance) = validate_inputs()
    problems = master['problems']
    csv_bytes = make_csv(problems, sources)
    csv_ids = scan(csv_bytes.decode('utf-8-sig'), CSV_FILE, pinset, set(sources))
    counts = dict(library=len(pinset), core=len(core), csv=len(csv_ids))
    overview_text = overview(master, sources, ranked, counts)
    replies_text = replies(master, notes, mapping, ranked)
    require(isinstance(overview_text, str) and isinstance(replies_text, str),
            'render_v3 must return Markdown text')
    md_ids = scan(overview_text, OVERVIEW_FILE, pinset, set(sources))
    reply_ids = scan(replies_text, REPLIES_FILE, pinset, set(sources))
    files = {CSV_FILE: csv_bytes,
             OVERVIEW_FILE: overview_text.encode('utf-8'),
             REPLIES_FILE: replies_text.encode('utf-8')}
    source_hashes = {name: {'bytes': len(data := (ROOT / name).read_bytes()),
                            'sha256': digest(data)} for name in SOURCE_FILES}
    output_hashes = {name: {'bytes': len(data), 'sha256': digest(data)}
                     for name, data in files.items()}
    manifest = {
        'schema_version': 'millennium_astro_catalog_manifest_v3',
        'as_of': master['as_of'],
        'v1_sha256': provenance['v1'],
        'v2_sha256': provenance['v2'],
        'first_review_sha256': provenance['first_review_sha256'],
        'counts': {
            'problems': len(problems), 'tiers': dict(Counter(tier(p)
                                                      for p in problems)),
            'statuses': dict(Counter(status(p)
                                 for p in problems)),
            'feasibility': dict(Counter(feasibility(p)
                                     for p in problems)),
            'arxiv_evidence': len(pinset), 'core_arxiv': len(core),
            'csv_arxiv': len(csv_ids), 'overview_arxiv': len(md_ids),
            'response_arxiv': len(reply_ids),
            'non_arxiv_sources': len(sources),
            'response_rows': len(notes['responses']),
            'acceptance_checks': len(notes['checks']),
            'ranked_ids': [p['problem_id'] for p in ranked],
        },
        'source_files': source_hashes, 'derived_files': output_hashes,
    }
    files[MANIFEST_FILE] = encode(manifest)
    return files


def main():
    arg = argparse.ArgumentParser()
    modes = arg.add_mutually_exclusive_group()
    modes.add_argument('--check', action='store_true', help='validate and byte-compare only')
    modes.add_argument('--out', type=Path, help='build a standalone copy in a new subdirectory')
    args = arg.parse_args()
    files = final_outputs()
    target = ROOT
    if args.out is not None:
        target = (ROOT / args.out).resolve()
        require(target.parent == ROOT and not target.exists(), 'expected a new local subdirectory')
        target.mkdir()
        files.update({name: (ROOT/name).read_bytes() for name in SOURCE_FILES})
    for name, expected in files.items():
        path = target / name
        if path.exists():
            require(path.read_bytes() == expected, f'derived bytes differ: {name}')
        else:
            require(not args.check, f'missing derived file: {name}')
    for name, expected in files.items():
        path = target / name
        if not args.check and not path.exists():
            with path.open('xb') as dest:
                dest.write(expected)
        print(f'{name}: {digest(expected)}')


if __name__ == '__main__':
    main()
