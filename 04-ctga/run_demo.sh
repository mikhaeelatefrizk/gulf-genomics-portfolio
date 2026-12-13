#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"
python3 - <<'PY'
import importlib.util
from pathlib import Path
p=Path("tests/test_annotation.py")
s=importlib.util.spec_from_file_location("ctga_tests", p)
m=importlib.util.module_from_spec(s); s.loader.exec_module(m)
for name in sorted(n for n in dir(m) if n.startswith("test_")):
    getattr(m, name)()
    print(name, "PASS")
PY
python3 "$ROOT/annotate_variants.py" "$ROOT/examples/clinvar_demo.grch38.vcf" "${1:-$ROOT/demo_annotations.tsv}" --public-query-authorized
printf 'Wrote %s\n' "${1:-$ROOT/demo_annotations.tsv}"
