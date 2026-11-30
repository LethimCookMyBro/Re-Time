"""Verify immutable pre-redesign sources against the local backup ZIP."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]
BACKUP = ROOT / "backups" / "chronos-pre-x-20261130-141641.zip"
ZIP_HASH = "367d852be6b763dd73c049a6ddb401f6a37da2014a4aad2f5195d2c5a4bdf556"

if sha256(BACKUP.read_bytes()).hexdigest() != ZIP_HASH:
    raise SystemExit("ERROR: snapshot ZIP hash does not match the original")
with ZipFile(BACKUP) as z:
    if bad := z.testzip():
        raise SystemExit(f"ERROR: invalid ZIP member {bad}")
    members = [p for p in z.namelist() if p.startswith("chronos/") and not p.endswith("/")]
    if not members:
        raise SystemExit("ERROR: backup contains no CHRONOS source")
    for name in members:
        path = (ROOT / name).resolve()
        if not path.is_relative_to(ROOT / "chronos"):
            raise SystemExit(f"ERROR: member path {name!r} leaves CHRONOS")
        if not path.is_file() or sha256(path.read_bytes()).digest() != sha256(z.read(name)).digest():
            raise SystemExit(f"ERROR: original file differs from the snapshot: {name}")
print(f"OK: {len(members)} classic sources/results match ZIP {BACKUP.name} byte-for-byte")

