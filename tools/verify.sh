#!/usr/bin/env bash
# The formal gate:
#   1. the Lean theorems build (no sorry: the build fails on none, the audit on any);
#   2. every theorem uses only propext, Classical.choice, Quot.sound;
#   3. the committed conformance vectors are exactly what Lean emits;
#   4. Python agrees with them (tests/test_formal_vectors.py).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
export PATH="$("$ROOT/tools/formal-setup.sh"):$PATH"
step() { printf '\n== %s\n' "$*"; }
step "lean: theorems"
(cd formal/lean && lake build)
step "lean: axiom audit"
(cd formal/lean && lake env lean Audit.lean)
step "lean: conformance vectors are fresh"
(cd formal/lean && lake exe conformance --check ../vectors/conformance.json)
step "python: conformance"
python -m unittest tests.test_formal_vectors -v
step "all formal checks passed"
