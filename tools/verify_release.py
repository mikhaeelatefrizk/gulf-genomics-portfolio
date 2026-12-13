#!/usr/bin/env python3
"""Verify a portfolio snapshot offline, optionally checking Git index coverage."""
from __future__ import annotations

import argparse
import hashlib
import posixpath
import re
import stat
import subprocess
import sys
from pathlib import Path, PurePosixPath
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = 'SHA256SUMS'
# Match the single-line inline links, images and reference definitions used here.
LINK = re.compile(r'(?:\]\(|^ {0,3}\[[^\]\n]+\]:[ \t]*)<?([^\s)>]+)', re.MULTILINE)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def regular_file(root: Path, name: str) -> Path:
    """Reject symlinks in any component, including an aliased parent directory."""
    path = root
    for part in PurePosixPath(name).parts:
        path /= part
        info = path.lstat()
        if stat.S_ISLNK(info.st_mode) or getattr(info, 'st_reparse_tag', 0):
            raise ValueError('symbolic link or reparse point')
    if not path.resolve().is_relative_to(root) or not path.is_file():
        raise ValueError('missing or outside the repository')
    return path


def check_links(name: str, contents: str, files: set[str]) -> list[str]:
    errors = []
    for match in LINK.finditer(contents):
        target = match.group(1)
        if target.lower().startswith(('https://', 'http://', 'mailto:', '#')):
            continue
        path = unquote(re.split(r'[?#]', target, maxsplit=1)[0])
        resolved = posixpath.normpath(posixpath.join(posixpath.dirname(name), path))
        if resolved not in files:
            line = contents.count('\n', 0, match.start()) + 1
            errors.append(f'{name}:{line}: unlisted local link: {target!r}')
    return errors


def check_index(root: Path, files: set[str]) -> list[str]:
    def git_files(*args: str) -> set[str]:
        output = subprocess.check_output(
            ['git', 'ls-files', '-z', '--cached', *args], cwd=root
        )
        return set(output.decode('utf-8').split('\0')) - {''}

    tracked = git_files()
    ignored = git_files('--ignored', '--exclude-per-directory=.gitignore')
    errors = [f'unlisted tracked file: {p!r}' for p in sorted(tracked - files)]
    errors += [f'untracked release file: {p!r}' for p in sorted(files - tracked)]
    errors += [f'tracked despite .gitignore: {p!r}' for p in sorted(ignored)]
    return errors


def verify(root: Path, *, tracked: bool = False) -> int:
    root = root.resolve()
    files = {MANIFEST}
    seen = {MANIFEST.casefold()}
    errors: list[str] = []
    docs = {}
    try:
        manifest = regular_file(root, MANIFEST).read_text(encoding='utf-8')
    except (OSError, ValueError, RuntimeError) as exc:
        print(f'cannot read {MANIFEST}: {exc}', file=sys.stderr)
        return 1
    for row, line in enumerate(manifest.splitlines(), 1):
        match = re.fullmatch(r'([0-9a-f]{64})  (.+)', line)
        if not match:
            errors.append(f'malformed line {row}')
            continue
        expected, name = match.groups()
        rel = PurePosixPath(name)
        if (
            not rel.parts or rel.is_absolute() or rel.as_posix() != name
            or any(p.casefold() in ('..', '.git') or p.endswith((' ', '.')) for p in rel.parts)
            or re.search(r'[:\\\x00-\x1f]', name) or name.casefold() in seen
        ):
            errors.append(f'invalid or repeated path at line {row}')
            continue
        seen.add(name.casefold())
        files.add(name)
        try:
            path = regular_file(root, name)
            if sha256(path) != expected:
                errors.append(f'checksum mismatch: {name}')
            elif path.suffix.lower() == '.md':
                docs[name] = path.read_text(encoding='utf-8')
        except (OSError, ValueError, RuntimeError) as exc:
            errors.append(f'missing or invalid file: {name}: {exc}')
    if len(files) == 1:
        errors.append('empty manifest')
    for name, contents in docs.items():
        errors.extend(check_links(name, contents, files))
    if tracked:
        try:
            errors.extend(check_index(root, files))
        except (OSError, ValueError, subprocess.CalledProcessError) as exc:
            errors.append(f'cannot verify Git index: {exc}')
    if errors:
        print('\n'.join(errors), file=sys.stderr)
        return 1
    print(f'OK: verified {len(files) - 1} listed files and local links in {len(docs)} Markdown files.')
    if tracked:
        print('OK: all tracked files accounted for and none excluded by .gitignore.')
    return 0


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tracked', action='store_true',
                        help='also compare with the Git index and check for ignored files in it')
    sys.exit(verify(ROOT, tracked=parser.parse_args().tracked))
