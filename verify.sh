#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$ROOT"

FAST=0
if [ "${1:-}" = "--fast" ]; then
  FAST=1
fi

if [ "$FAST" -eq 0 ]; then
  make audit
  make parity
  make clean
else
  python3 -B code/replay_c99.py > results/c99_cert_O2.txt
fi

if ! grep -q "Sabotage suite: 6/6 single-target mutants rejected." results/c99_cert_O2.txt; then echo "sabotage mutant check failed"; exit 1; fi

python3 -B code/verify_sympy_mpmath.py --sympy-only > results/sympy_exact.txt
python3 -B code/verify_sympy_mpmath.py --boundary-scan > results/boundary_scan.txt
python3 -B code/verify_sympy_mpmath.py > results/mpmath_crosscheck.txt

cd results && sha256sum -c SHA256SUMS
echo "VERIFY ALL PASS"
