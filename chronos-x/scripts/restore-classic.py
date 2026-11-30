"""Restore the pre-redesign classic ZIP into a new, empty workspace."""
import argparse
from hashlib import sha256
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "backups" / "chronos-pre-x-20261130-141641.zip"
HASH = "367d852be6b763dd73c049a6ddb401f6a37da2014a4aad2f5195d2c5a4bdf556"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("destination", type=Path, help="a new path; existing paths are never replaced")
args = parser.parse_args()
out = args.destination.resolve()

if out.exists() or out == ROOT or out.is_relative_to(ROOT / "chronos"):
    raise SystemExit("ERROR: choose a new destination outside the existing classic workspace.")
if sha256(SOURCE.read_bytes()).hexdigest() != HASH:
    raise SystemExit("ERROR: unexpected source ZIP digest")

with ZipFile(SOURCE) as archive:
    if damage := archive.testzip():
        raise SystemExit(f"ERROR: damaged ZIP member {damage}")
    members = [entry for entry in archive.namelist() if entry.startswith("chronos/") and not entry.endswith("/")]
    paths = [(item, out.joinpath(*PurePosixPath(item).parts).resolve()) for item in members]
    if len(paths) != 53 or any(not p.is_relative_to(out / "chronos") for _, p in paths):
        raise SystemExit("ERROR: unexpected member paths")
    out.mkdir(parents=True, exist_ok=False)
    for name, path in paths:
        path.parent.mkdir(parents=True, exist_ok=True)
        data = archive.read(name)
        with path.open("xb") as file:
            file.write(data)
        if path.read_bytes() != data:
            raise SystemExit(f"ERROR: restored byte mismatch {path}")
print(f"RESTORED {len(paths)} classic files with byte verification: {out / 'chronos'}")

