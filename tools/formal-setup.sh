#!/usr/bin/env bash
# Install the pinned Lean (formal/toolchain.toml), verified by sha256.
# Idempotent. Prints the bin directory to put on PATH.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CACHE="${ARBORESCENT_FORMAL_CACHE:-$HOME/.cache/arb-formal}"
pin() { python3 -c "import sys, tomllib; print(tomllib.load(open(sys.argv[3], 'rb'))[sys.argv[1]][sys.argv[2]])" "$1" "$2" "$ROOT/formal/toolchain.toml"; }
mkdir -p "$CACHE"
LEAN_DIR="$CACHE/$(pin lean dir)"
if [ ! -x "$LEAN_DIR/bin/lean" ]; then
  curl -sSfL --retry 4 --retry-delay 2 -o "$CACHE/lean.zip.part" "$(pin lean url)"
  echo "$(pin lean sha256)  $CACHE/lean.zip.part" | sha256sum -c --status \
    || { echo "sha256 mismatch" >&2; rm -f "$CACHE/lean.zip.part"; exit 1; }
  python3 - "$CACHE/lean.zip.part" "$CACHE" <<'PY'
import os, sys, zipfile
with zipfile.ZipFile(sys.argv[1]) as z:
    for i in z.infolist():
        p = z.extract(i, sys.argv[2])
        if mode := (i.external_attr >> 16) & 0o777:
            os.chmod(p, mode)
PY
  rm -f "$CACHE/lean.zip.part"
fi
"$LEAN_DIR/bin/lean" --version | grep -q "version $(pin lean version)," || { echo "wrong Lean" >&2; exit 1; }
echo "$LEAN_DIR/bin"
