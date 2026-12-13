"""Regression tests for the offline verifier. Fixtures contain synthetic text only."""
import hashlib
import io
import os
import stat
import subprocess
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest import mock

from verify_release import ROOT, verify


class VerifyReleaseTests(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.manifest = self.root / 'SHA256SUMS'

    def snapshot(self, files):
        rows = []
        for name, data in files.items():
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
            rows.append(f'{hashlib.sha256(data).hexdigest()}  {name}\n')
        self.manifest.write_bytes(''.join(rows).encode())

    def check(self, error=None, *, tracked=False):
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            result = verify(self.root, tracked=tracked)
        self.assertEqual(result, int(error is not None), err.getvalue())
        if error:
            self.assertIn(error, err.getvalue())
            self.assertEqual(out.getvalue(), '')

    def test_archive_with_binary_file_and_relative_links(self):
        self.snapshot({
            'one/README.md': b'![image](../a%20b.png#fig)\n[1]: ../a%20b.png "test"\n'
                             b'[site](https://example.invalid)\n[anchor](#title)',
            'a b.png': b'\x00\xff\r\n',
        })
        self.check()

    def test_missing_or_invalid_manifest(self):
        self.check('cannot read SHA256SUMS')
        for data, error in [(b'', 'empty manifest'), (b'\xff', 'cannot read SHA256SUMS'),
                            (b'invalid\n', 'malformed line 1')]:
            with self.subTest(data=data):
                self.manifest.write_bytes(data)
                self.check(error)

    def test_modified_and_deleted_file(self):
        self.snapshot({'data': b'one\r\n'})
        path = self.root / 'data'
        path.write_bytes(b'one\n')
        self.check('checksum mismatch: data')
        path.unlink()
        self.check('missing or invalid file: data')

    def test_duplicate_aliases_and_unsafe_paths(self):
        for name in ('data', 'DATA', './data', 'a//b', '../x', '/x', r'a\b', 'C:/x',
                     'x:y', '.git/config', 'SHA256SUMS', 'data.', 'data ', 'x\x00y'):
            with self.subTest(name=name):
                self.snapshot({'data': b'test'})
                with self.manifest.open('ab') as stream:
                    stream.write(b'0' * 64 + b'  ' + name.encode() + b'\n')
                self.check('invalid or repeated path at line 2')

    def test_symlinked_directory_and_file(self):
        self.snapshot({'real/data': b'test'})
        for name, target in [('alias/data', 'real'), ('alias-file', 'real/data')]:
            try:
                (self.root / name.split('/')[0]).symlink_to(
                    self.root / target, target_is_directory=target == 'real'
                )
            except OSError as exc:
                self.skipTest(f'cannot create symlinks: {exc}')
            digest = hashlib.sha256(b'test').hexdigest()
            self.manifest.write_bytes(f'{digest}  {name}\n'.encode())
            self.check('symbolic link')

    def test_reparse_point_in_parent_directory(self):
        self.snapshot({'parent/file': b'example'})
        original = Path.lstat

        def lstat(path):
            if path.name == 'parent':
                return SimpleNamespace(st_mode=stat.S_IFDIR, st_reparse_tag=0xA0000003)
            return original(path)

        with mock.patch.object(Path, 'lstat', lstat):
            self.check('symbolic link or reparse point')

    def test_unlisted_link_even_if_target_exists_locally(self):
        (self.root / 'local').write_bytes(b'draft')
        for link in (b'[a](local)', b'![a](missing.png)', b'[1]: ../outside'):
            with self.subTest(link=link):
                self.snapshot({'README.md': b'title\n' + link})
                self.check('README.md:2: unlisted local link')

    @mock.patch.dict(os.environ)
    def test_tracked_coverage_and_ignored_paths(self):
        for var in ('GIT_DIR', 'GIT_WORK_TREE', 'GIT_INDEX_FILE', 'GIT_COMMON_DIR'):
            os.environ.pop(var, None)

        def git(*args):
            subprocess.run(['git', '-c', 'core.autocrlf=false', *args], cwd=self.root, check=True)

        git('init', '-q')
        files = {'.gitignore': (ROOT / '.gitignore').read_bytes(), 'data': b'example'}
        self.snapshot(files)
        git('add', '--', '.gitignore', 'SHA256SUMS')
        self.check('untracked release file', tracked=True)
        git('add', '--', 'data')
        self.check(tracked=True)
        self.snapshot({'.gitignore': files['.gitignore']})
        self.check("unlisted tracked file: 'data'", tracked=True)

        for name in ('private/draft', '.env.local', 'extra.fq', '04-ctga/examples/extra.vcf',
                     '02-germline/results/native-pilot/calls/extra.vcf.gz'):
            with self.subTest(name=name):
                files[name] = b'synthetic'
                self.snapshot(files)
                git('add', '-f', '--', name)
                self.check(f'tracked despite .gitignore: {name!r}', tracked=True)


if __name__ == '__main__':
    unittest.main()
