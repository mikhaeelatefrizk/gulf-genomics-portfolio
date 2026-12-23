"""Use temporary copies of public summaries. Never change the archived originals."""
from contextlib import redirect_stdout
from io import StringIO
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from review_snapshot import ROOT, audit, benchmark, read_table
from verify_release import sha256, verify


class ReviewTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.paths = {'README.md', 'tools/review_snapshot.py', 'tools/verify_release.py'}
        for row in audit(ROOT)['records']:
            self.paths.update(row['files'])
        for name in self.paths:
            dst = self.root / name
            dst.parent.mkdir(exist_ok=True, parents=True)
            shutil.copyfile(ROOT / name, dst)
        # Keep the link checker meaningful without copying large scientific files.
        for line in (ROOT / 'SHA256SUMS').read_text('utf-8').splitlines():
            path = line[66:]
            if path in self.paths or path not in (self.root / 'README.md').read_text('utf-8'):
                continue
            (self.root / path).parent.mkdir(exist_ok=True, parents=True)
            (self.root / path).write_bytes(b'')
            self.paths.add(path)
        self.refresh()

    def refresh(self):
        data = ''.join(f'{sha256(self.root / p)}  {p}\n' for p in sorted(self.paths))
        (self.root / 'SHA256SUMS').write_bytes(data.encode())

    def command(self):
        return subprocess.run([sys.executable, '-B', str(self.root / 'tools/review_snapshot.py'), '--json'],
                              capture_output=True, encoding='utf-8')

    def change(self, match, old, new):
        candidates = [self.root / p for p in self.paths if p.endswith(match)]
        self.assertEqual(len(candidates), 1)
        path = candidates[0]
        data = path.read_text('utf-8')
        self.assertIn(old, data)
        path.write_bytes(data.replace(old, new, 1).encode())

    def test_archive_report(self):
        run = self.command()
        self.assertEqual(run.returncode, 0, run.stderr)
        report = json.loads(run.stdout)
        self.assertEqual(report, audit(self.root))
        records = {r['id']: r for r in report['records']}
        self.assertEqual(len(records), 8)
        self.assertIsNone(records['emirati_readings']['reported']['figure_n'])
        self.assertTrue(records['emirati_readings']['reported']['conflict'])
        self.assertTrue(records['follow_up']['reported']['interval_includes_zero'])
        self.assertEqual(records['review_queue']['reported']['assigned'], 0)
        for entry in records.values():
            self.assertTrue(entry['files'])
            for name, digest in entry['files'].items():
                self.assertEqual(hashlib.sha256((self.root / name).read_bytes()).hexdigest(), digest)

    def test_error_never_produces_a_report_even_after_checksum_refresh(self):
        self.change('/run_summary.tsv', '\t694\t', '\t695\t')
        run = self.command()
        self.assertIn('checksum mismatch', run.stderr)
        self.assertEqual((run.returncode, run.stdout), (1, ''))
        self.refresh()
        with redirect_stdout(StringIO()):
            self.assertEqual(verify(self.root), 0)
        run = self.command()
        self.assertIn('summary subtotals disagree', run.stderr)
        self.assertEqual((run.returncode, run.stdout), (1, ''))

    def test_changed_donor_count(self):
        self.change('/primary.json',
                    '"n_donors": 100,', '"n_donors": 110,')
        with self.assertRaisesRegex(ValueError, 'README line'):
            audit(self.root)

    def test_headline_drift(self):
        path = self.root / 'README.md'
        old = path.read_bytes()
        for token in (b'39.93%', b'37.3%', b'216.7', b'694 genes', b'97.02%', b'8.09%',
                      b'2,504', b'two independent', b'+0.000353'):
            with self.subTest(token=token):
                self.assertIn(token, old)
                path.write_bytes(old.replace(token, b'999', 1))
                with self.assertRaisesRegex(ValueError, 'README line'):
                    audit(self.root)

    def test_denominator_and_source_discrepancy(self):
        self.change('/qatar_2022_table1_focused.csv', '113,1.87,3509,58.05,1483,59.23,6045',
                    '113,1.87,3509,58.05,1483,59.23,6046')
        with self.assertRaisesRegex(ValueError, 'denominator'):
            audit(self.root)
        self.change('/emirati_2024_conflicting_readings.csv', '37.3,percent,no', '37.3,percent,yes')
        with self.assertRaisesRegex(ValueError, 'conflicting readings'):
            audit(self.root)

    def test_duplicate_rows_and_ragged_tables(self):
        source = self.root / '05-onek1k/validation/pooled_metrics.csv'
        source.write_bytes(source.read_bytes() + source.read_bytes().splitlines()[-1] + b'\n')
        with self.assertRaisesRegex(ValueError, 'expected one row'):
            audit(self.root)
        for text in ('a,a\n1,2', 'a,b\n1', 'a,b\n1,2,3'):
            with self.assertRaises(ValueError):
                read_table(text, ',')

    def test_unthresholded_benchmark_only(self):
        source = self.root / '02-germline/results/chr21/rtg_summary.txt'
        original = source.read_text('utf-8')
        self.assertEqual(benchmark(original)['precision'], 0.9702)
        with self.assertRaisesRegex(ValueError, 'Precision'):
            benchmark(original.replace('56322', '5632'))
        with self.assertRaisesRegex(ValueError, 'expected one row'):
            benchmark(original.replace('None', '0.50'))

    def test_invalid_demo_or_follow_up(self):
        self.change('/primary.json', '-0.00046726653153156305', '0.000001')
        with self.assertRaisesRegex(ValueError, 'follow-up'):
            audit(self.root)
        self.change('/demo_review_queue.tsv', 'not assigned', 'assigned')
        with self.assertRaisesRegex(ValueError, 'demo scope'):
            audit(self.root)


if __name__ == '__main__':
    unittest.main()
