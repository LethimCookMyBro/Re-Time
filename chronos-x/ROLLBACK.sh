#!/usr/bin/env bash
set -eu
here="$(CDPATH='' cd -- "$(dirname -- "$0")" && pwd)"
for py in python python3; do
  if "$py" -c 'import sys; assert sys.version_info >= (3, 9)' >/dev/null 2>&1; then
    exec "$py" "$here/scripts/restore-classic.py" "$@"
  fi
done
echo 'Python 3.9+ is required.' >&2
exit 1
