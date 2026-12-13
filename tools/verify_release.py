#!/usr/bin/env python3
"""Verify the bytes of the files listed in SHA256SUMS; independent of Git or R."""
from __future__ import annotations

import hashlib
import re
import sys
from pathlib import Path, PurePosixPath

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / 'SHA256SUMS'


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def main() -> int:
    seen: set[str] = set()
    errors: list[str] = []
    for row, line in enumerate(MANIFEST.read_text(encoding='utf-8').splitlines(), 1):
        match = re.fullmatch(r'([0-9a-f]{64})  (.+)', line)
        if not match:
            errors.append(f'malformed line {row}')
            continue
        expected, name = match.groups()
        rel = PurePosixPath(name)
        if rel.is_absolute() or '..' in rel.parts or '\\' in name or ':' in name or name in seen:
            errors.append(f'invalid or repeated path at line {row}')
            continue
        seen.add(name)
        path = ROOT.joinpath(*rel.parts)
        if not path.resolve().is_relative_to(ROOT) or path.is_symlink() or not path.is_file():
            errors.append(f'missing or invalid file: {name}')
        elif sha256(path) != expected:
            errors.append(f'checksum mismatch: {name}')
    if not seen:
        errors.append('empty manifest')
    if errors:
        print('\n'.join(errors), file=sys.stderr)
        return 1
    print(f'OK: verified {len(seen)} listed files. This checks file integrity, not scientific validity.')
    return 0


if __name__ == '__main__':
    sys.exit(main())
