"""Exercise the command-line contract in private temporary directories."""
from pathlib import Path
import json
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parent


class CatalogTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        for name in ('fetch_v3_evidence.py', 'catalog_io.py', 'build_millennium_catalog_v3.py',
                     'README.md', 'test_catalog.py', 'provenance.json', 'render_v3.py', 'arxiv_ids.json', 'evidence_unified_arxiv_v3.json', 'evidence_non_arxiv_v3.json',
                     'problems_v3_master.json', 'revision_notes.json', 'id_mapping_v1_to_v3.json'):
            if (ROOT/name).exists():
                shutil.copyfile(ROOT/name, self.root/name)

    def put(self, file, data):
        (self.root/file).write_text(json.dumps(data, ensure_ascii=False), encoding='utf8')

    def get(self, file):
        return json.loads((self.root/file).read_text(encoding='utf-8-sig'))

    def command(self, *args):
        return subprocess.run([sys.executable, '-B', '-X', 'utf8', *args],
                              cwd=self.root, text=True, encoding='utf8', capture_output=True)

    def test_duplicate_version_never_overwrites_incoming_evidence(self):
        self.put('arxiv_ids.json', ['2612.33520v1','2612.33520v1'])
        result = self.command('fetch_v3_evidence.py', '--check-ids')
        self.assertIn('duplicate', result.stderr)
        self.assertNotEqual(0, result.returncode)

    def build(self, *args):
        return self.command('build_millennium_catalog_v3.py', *args)

    def change_record(self, pid, edit):
        master = self.get('problems_v3_master.json')
        edit(next(p for p in master['problems'] if p['problem_id'] == pid))
        self.put('problems_v3_master.json', master)

    def fails(self, fragment):
        result = self.build()
        self.assertNotEqual(0, result.returncode)
        self.assertIn(fragment, result.stderr)
        self.assertFalse(list(self.root.glob('*.csv')))

    def test_no_fallback_to_latest(self):
        self.change_record('M3-01b', lambda p: p['key_arxiv_refs'][0].update(arxiv_id='2612.33520v999'))
        self.fails('version')

    def test_same_version_author_conflict(self):
        self.change_record('M3-01b', lambda p: p['key_arxiv_refs'][0].update(first_author='SYNTHETIC'))
        self.fails('metadata')

    def test_duplicate_evidence_with_conflicting_author(self):
        file = self.root/'evidence_unified_arxiv_v3.json'
        text = file.read_text(encoding='utf8')
        token = '"2612.33520v1": {'
        file.write_text(text.replace(token, '"2612.33520v1": {"first_author":"other"},'+token,1),encoding='utf8')
        self.fails('duplicate')

    def test_unversioned_citation_in_english_column(self):
        self.change_record('M1-03', lambda p: p.update(precise_statement_en='See 2601.14559.'))
        self.fails('unversioned')

    def test_render_uses_live_ranking_and_prose(self):
        def edit(p):
            p['investment_rubric'].update(math_depth=1, raw_score_25=18)
            p['latest_2024_2026_progress_zh'] = '动态摘要验证'
        self.change_record('M1-09', edit)
        result = self.build()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.get('millennium_catalog_manifest_v3.json')['counts']['ranked_ids'][0], 'M2-04')
        for doc in self.root.glob('*v3*.md'):
            self.assertRegex(doc.read_text(encoding='utf8'), r'\| 1 \| .?M2-04')
        self.assertIn('动态摘要验证', next(self.root.glob('天*.md')).read_text(encoding='utf8'))

    def test_fresh_build_and_read_only_validation(self):
        result = self.build()
        self.assertEqual(0, result.returncode, result.stderr)
        self.assertEqual(0, self.build('--check').returncode)
        csv_path = next(self.root.glob('*.csv'))
        csv_path.write_bytes(b'edited')
        self.assertNotEqual(0, self.build('--check').returncode)
        self.assertEqual(b'edited',csv_path.read_bytes())

    def test_regenerate_separately_without_clobbering_a_local_edit(self):
        self.assertEqual(0, self.build().returncode)
        original = next(self.root.glob('*.csv'))
        expected = original.read_bytes()
        original.write_bytes(b'edited')
        result = self.build('--out', 'fresh')
        self.assertEqual(0, result.returncode,result.stderr)
        self.assertEqual(expected,(self.root/'fresh'/original.name).read_bytes())
        self.assertEqual(b'edited',original.read_bytes())

    def test_invalid_feasibility_label_cannot_change_summary_counts(self):
        self.change_record('M1-09', lambda p: p.update(attack_feasibility_theory_public_data='HIGHER'))
        self.fails('feasibility')

    def test_each_response_has_legacy_location_evidence_and_revised_location(self):
        result = self.build()
        self.assertEqual(0,result.returncode,result.stderr)
        reply = next(self.root.glob('逐*.md')).read_text(encoding='utf8')
        rows = reply.split("## 一、逐条修订")[1].split("## 二、")[0].strip().splitlines()[2:]
        self.assertEqual(51,len(rows))
        for row in rows:
            cells = row.strip('|').split('|')
            self.assertEqual(len(cells),6)
            self.assertTrue(all(c.strip() for c in cells))
        self.assertIn('2501.17253v2',rows[3])
        self.assertIn('第 19 行',rows[3])
