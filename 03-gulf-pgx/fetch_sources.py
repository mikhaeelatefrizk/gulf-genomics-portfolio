#!/usr/bin/env python3
"""Fetch the five primary inputs and reject changes to their verified bytes."""
import csv, hashlib, os
from pathlib import Path
import requests

ROOT = Path(__file__).resolve().parent
cache = Path(os.environ.get('PGX_SOURCE_DIR', ROOT / 'source_cache'))
cache.mkdir(parents=True, exist_ok=True)
for row in csv.DictReader((ROOT / 'source_manifest.csv').open()):
    name = row['filename']
    assert Path(name).name == name
    target = cache / name
    if target.exists():
        data = target.read_bytes()
    else:
        response = requests.get(row['url'], timeout=90)
        response.raise_for_status()
        data = response.content
    if hashlib.sha256(data).hexdigest() != row['sha256']:
        raise SystemExit(f'SHA-256 mismatch: {name}. Inspect the source version before continuing.')
    if not target.exists():
        target.write_bytes(data)
    print('verified', name)
