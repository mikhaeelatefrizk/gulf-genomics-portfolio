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
from unittest.mock import patch

from review_snapshot import ROOT, SOURCE_LABELS, audit, benchmark, citation, read_table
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

    def command(self, *args):
        return subprocess.run([sys.executable, '-B', str(self.root / 'tools/review_snapshot.py'),
                               *(args or ['--json'])],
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
        self.assertEqual(set(SOURCE_LABELS), {p for row in records.values() for p in row['files']})
        for entry in records.values():
            self.assertTrue(entry['files'])
            for name, digest in entry['files'].items():
                self.assertEqual(hashlib.sha256((self.root / name).read_bytes()).hexdigest(), digest)

    def test_retargeted_sources_fail_even_when_links_and_digests_pass(self):
        index = self.root / 'README.md'
        original = index.read_text('utf-8')
        a, b = '01-rnaseq/results/mapping_validation.tsv', '01-rnaseq/results/run_summary.tsv'
        swapped = original.replace(a, 'SWAP').replace(b, a).replace('SWAP', b)
        link = '[pooled metrics](05-onek1k/validation/pooled_metrics.csv)'
        self.assertIn(link, original)
        self.assertNotEqual(swapped, original)
        cases = [swapped, original.replace(link, 'pooled metrics'),
                 original.replace(link, '[pooled metrics](README.md) ' + link),
                 original.replace(link, '`' + link + '`'),
                 original.replace(link, '<!--' + link + '-->')]
        for number, text in enumerate(cases):
            with self.subTest(case=number):
                index.write_bytes(text.encode())
                self.refresh()
                with redirect_stdout(StringIO()):
                    self.assertEqual(verify(self.root), 0)
                run = self.command('--cite', 'follow_up')
                self.assertEqual((run.returncode, run.stdout), (1, ''))
                self.assertIn('source link', run.stderr)

    def test_archive_citation_includes_just_the_selected_sources_and_limits(self):
        result = self.command('--cite', 'follow_up')
        self.assertEqual(result.returncode, 0, result.stderr)
        row = next(r for r in audit(self.root)['records'] if r['id'] == 'follow_up')
        for path in ['README.md', 'SHA256SUMS', *row['files']]:
            self.assertIn(path, result.stdout)
            self.assertIn(sha256(self.root / path), result.stdout)
        self.assertIn('Git revision unknown', result.stdout)
        self.assertIn('AI-assisted portfolio under review', result.stdout)
        self.assertIn('human scientific review remain unconfirmed', result.stdout)
        self.assertIn(f"README line {row['readme_line']}", result.stdout)
        self.assertIn(row['scope'], result.stdout)
        values = result.stdout.split('```json\n')[1].split('\n```')[0]
        self.assertEqual(json.loads(values), row['reported'])
        self.assertNotIn('https://', result.stdout)
        self.assertNotIn('mapping_validation.tsv', result.stdout)
        for args in [('--cite', 'unknown'), ('--cite', 'follow_up', '--pin'), ('--pin',)]:
            with self.subTest(args=args):
                run = self.command(*args)
                self.assertNotEqual(run.returncode, 0)
                self.assertEqual(run.stdout, '')

    def test_pinned_citations_verify_committed_bytes_including_each_source(self):
        # Simulate responses, including stale files, without creating a commit.
        (self.root / '.git').mkdir()
        revision = '7' * 40
        result = audit(self.root)
        row = next(r for r in result['records'] if r['id'] == 'follow_up')
        files = {p: (self.root / p).read_bytes() for p in ['SHA256SUMS', 'README.md', *row['files']]}

        def git(args, **options):
            self.assertEqual(options['cwd'], self.root)
            self.assertIn('protocol.allow=never', args)
            if args[-2:] == ['--verify', 'HEAD^{commit}']:
                return (revision + '\n').encode()
            self.assertEqual(args[-3:-1], ['cat-file', 'blob'])
            commit, path = args[-1].split(':', 1)
            self.assertEqual(commit, revision)
            return files[path]

        with patch('review_snapshot.subprocess.check_output', side_effect=git):
            receipt = citation(self.root, result, 'follow_up', True)
            self.assertIn(f"README.md?plain=1#L{row['readme_line']}", receipt)
            for path in files:
                with self.subTest(path=path):
                    self.assertIn(f'/blob/{revision}/{path}', receipt)
                    files[path] += b' '
                    with self.assertRaisesRegex(ValueError, 'differs from HEAD'):
                        citation(self.root, result, 'follow_up', True)
                    files[path] = files[path][:-1]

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
