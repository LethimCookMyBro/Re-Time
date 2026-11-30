#!/usr/bin/env bash
set -euo pipefail
here="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
if [[ "$#" != 1 || "$1" != restore-check-* || "$1" == *[!a-zA-Z0-9-]* ]]; then
  printf 'usage: ROLLBACK.sh restore-check-NAME\n' >&2
  exit 2
fi
if command -v cygpath >/dev/null; then here="$(cygpath -w "$here")"; fi
python - "$here" "$1" <<'PY'
import hashlib, json, shutil, sys
from pathlib import Path
here = Path(sys.argv[1]).resolve()
target = here / sys.argv[2]
if target.parent != here or target.exists():
    raise ValueError("rollback requires a fresh sibling scratch folder")
root = here.parents[1]
web = "chronos-x/"
loop = "chronos/chronos_next_drive/"
web_names = {"Knowledge.tsx": "src/Knowledge.tsx", "sync-data.py": "scripts/sync-data.py",
             "data.test.mjs": "tests/data.test.mjs", "platform.spec.ts": "tests/platform.spec.ts",
             "catalog.json": "public/workspace/catalog.json"}
for base, dest_prefix, names in ((here/"before", "research-mission/", None),
                                (here/"before/web", web, web_names)):
    for entry in json.loads((base/"hashes.json").read_text(encoding="utf-8-sig")):
        name = entry["File"]
        src = base/name
        if src.parent != base or hashlib.sha256(src.read_bytes()).hexdigest().upper() != entry["Hash"]:
            raise ValueError("baseline snapshot hash mismatch: "+name)
        dest = target/(dest_prefix+(names[name] if names else name))
        dest.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(src, dest)
        assert hashlib.sha256(dest.read_bytes()).hexdigest().upper() == entry["Hash"]
        print("RESTORED", dest.relative_to(target), entry["Hash"])

def copy(src):
    dest = target/src.relative_to(root)
    dest.parent.mkdir(exist_ok=True, parents=True)
    shutil.copyfile(src, dest)

new = {"fkz_finite_core.py", "test_fkz_finite_core.py", "FKZ_FINITE_CORE.md", "fkz_finite_core.json"}
for source in sorted((root/loop).glob("*.py")):
    if source.name not in new:
        copy(source)
copy(root/"chronos/mmp_static_gate.py")
copy(root/"chronos/maeda_replication/tokimori-public-0e52c49.tar.gz")
for folder, pattern in (("PAPER", "*.pdf"), ("PAPER", "CHRONOS_PDF_MANIFEST.md"), ("chronos", "*.md"),
                        ("chronos/results", "*"), (web+"public/workspace/docs", "*"),
                        (web+"public/workspace/results", "*"), (web+"public/workspace/papers", "*")):
    for source in (root/folder).glob(pattern):
        if source.is_file() and source.name not in new:
            copy(source)
assert all(not (target/p).exists() for p in (loop+"fkz_finite_core.py",
                                             web+"public/workspace/results/fkz_finite_core.json"))
print("Baseline materialized; working files were not reverted.")
PY
