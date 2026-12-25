#!/bin/bash
# Runs crosscheck_mpmath.py for d = 11 and d = 12 at the same time and prints both reports.
# usage: crosscheck.sh BUILD_DIR      (archive: ../results/crosscheck_mpmath.txt)
set -eu
S=$(cd "$(dirname "$0")" && pwd); C="$S/../results/cases"; mkdir -p "$1"
python3 -I "$S/crosscheck_mpmath.py" 11 1 100 "$C/d11_1e-2.txt" > "$1/cc11.txt" & a=$!
python3 -I "$S/crosscheck_mpmath.py" 12 1 500 "$C/d12_2e-3.txt" > "$1/cc12.txt" & b=$!
wait $a; wait $b
cat "$1/cc11.txt" "$1/cc12.txt"
