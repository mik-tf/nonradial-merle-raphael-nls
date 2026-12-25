#!/usr/bin/env bash
# Damages the certificate one line at a time and checks that each damaged version is refused
# at its own named gate. The undamaged program is run as a control, at the same optimisation
# level, and must certify. A failed build, a timeout or a crash is an ERROR, never a catch.
#
# The first six faults change the source and have a control with the same d and delta. The last
# two change only the input, so their control is the nearest certified input: delta_too_big
# differs from it only in delta, dimension_13 only in d.
# usage: sabotage.sh BUILD_DIR     (JOBS=n sets the number of processes, default 2)
# exit status 0 only if every control passes and every fault is caught at its gate
set -eu
S=$(cd "$(dirname "$0")" && pwd); B=${1:?build dir}; mkdir -p "$B"
F="-std=c99 -w -msse2 -mfpmath=sse -mno-fma -ffp-contract=off -frounding-math -fno-fast-math -fno-builtin -fexcess-precision=standard"
MODE='^CERTIFICATE FAILED: rounding mode is not round-up$'
REFUSED='^CERTIFICATE FAILED|FAIL|^NOT CERTIFIED'
SABOTAGE_PATCH='
import sys
f, a, b = sys.argv[1:]
s = open(f).read()
assert a in s, "pattern not found: " + a
open(f, "w").write(s.replace(a, b, 1))
'
export S B F REFUSED SABOTAGE_PATCH
# build_run DIR ARGS: builds DIR/repair_cert.c at O0 and O2, runs both, writes DIR/{O0,O2}.{txt,rc}
build_run() {
  local o rc
  for o in O0 O2; do
    rm -f "$1/$o" "$1/$o.txt" "$1/$o.rc"
    if ! gcc $F -$o -o "$1/$o" "$1/repair_cert.c"; then echo build > "$1/$o.rc"; continue; fi
    rc=0; timeout 100 "$1/$o" $2 > "$1/$o.txt" 2>&1 || rc=$?
    echo $rc > "$1/$o.rc"
  done
}
control() {
  local o k="$B/control_${1// /_}"
  mkdir -p "$k"; cp "$S/repair_cert.c" "$S/ivtm.h" "$k/"; build_run "$k" "$1"
  for o in O0 O2; do
    [ "$(cat "$k/$o.rc")" -eq 0 ] || { echo "ERROR control [$1] $o exited non-zero"; exit 1; }
  done
}
# t NAME FILE OLD NEW ARGS CONTROL GATE N: GATE is the line that must refuse, N the number of refusing lines
t() {
  local o rc d="$B/$1" k="$B/control_${6// /_}"
  mkdir -p "$d"; cp "$S/repair_cert.c" "$S/ivtm.h" "$d/"
  python3 -I -c "$SABOTAGE_PATCH" "$d/$2" "$3" "$4" || { echo "ERROR $1: source not changed"; return; }
  build_run "$d" "$5"
  for o in O0 O2; do
    rc=$(cat "$d/$o.rc")
    [ "$(cat "$k/$o.rc")" -eq 0 ] || { echo "ERROR $1 $o: control [$6] does not certify"; exit 1; }
    [ "$rc" -ne 0 ] || { echo "MISSED $1 $o"; exit 1; }
    if ! grep -q '^CERTIFIED' "$k/$o.txt" || grep -qE "$REFUSED" "$k/$o.txt"; then
      echo "ERROR $1 $o: control [$6] does not certify"
    elif [ "$rc" = build ]; then echo "ERROR $1 $o: build failed"
    elif grep -q '^ *CERTIFIED' "$d/$o.txt"; then echo "MISSED $1 $o"
    elif [ "$rc" -ne 1 ]; then echo "ERROR $1 $o: exit status $rc"
    elif ! grep -qE -- "$7" "$d/$o.txt"; then echo "ERROR $1 $o: refused, but not at its gate"
    elif [ "$(grep -cE "$REFUSED" "$d/$o.txt")" != "$8" ]; then echo "ERROR $1 $o: refused by other lines too"
    else echo "caught $1 $o [$5], control [$6] certifies"; fi
  done
}
export -f t control build_run
D="11 1 100"
printf '%s\0' "$D" "12 1 1000000" | xargs -0 -n1 -P"${JOBS:-2}" bash -c 'control "$1"' _
{
printf '%s\0' round_nearest ivtm.h '| 0x4000u); round_check' '| 0x0000u); round_check' "$D" "$D" "$MODE" 1
printf '%s\0' round_down ivtm.h '| 0x4000u); round_check' '| 0x2000u); round_check' "$D" "$D" "$MODE" 1
printf '%s\0' flush_to_zero ivtm.h '| 0x4000u); round_check' '| 0xC000u); round_check' "$D" "$D" "$MODE" 1
printf '%s\0' mode_lost repair_cert.c 'round_check();' 'set_csr(0x1F80u); round_check();' "$D" "$D" "$MODE" 1
printf '%s\0' no_quadrupole repair_cert.c '(l == 1 || (l == 2 && typ == 1)) ? 1 : 0' '(l == 1) ? 1 : 0' "$D" "$D" '^  L1 l=2: .*FAIL \(no constraint\)$' 2
printf '%s\0' no_gradient repair_cert.c '(l == 1 || (l == 2 && typ == 1)) ? 1 : 0' '((l == 1 || l == 2) && typ == 1) ? 1 : 0' "$D" "$D" '^  L2 l=1: .*FAIL \(no constraint\)$' 2
printf '%s\0' delta_too_big repair_cert.c 'round_check();' 'round_check();' "11 1 2" "$D" '^  L1 l=3: .*FAIL \(no constraint\)$' 8
printf '%s\0' dimension_13 repair_cert.c 'round_check();' 'round_check();' "13 1 1000000" "12 1 1000000" '^  L1 l=0: .* det=\[-[^],]*,-[^]]*\].* FAIL$' 2
} | xargs -0 -n8 -P"${JOBS:-2}" bash -c 't "$@"' _ | sort > "$B/summary.txt"
cat "$B/summary.txt"
[ "$(grep -c '^caught ' "$B/summary.txt")" = 16 ] && [ "$(wc -l < "$B/summary.txt")" = 16 ]
