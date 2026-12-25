#!/usr/bin/env bash
# Builds repair_cert.c at -O0 and -O2, audits both binaries, runs every case, compares the outputs.
# usage: run_all.sh BUILD_DIR      (results go to ../results, the record also to run_all.txt; JOBS=n sets the number of processes, default 2)
set -eu
S=$(cd "$(dirname "$0")" && pwd); B=${1:?build dir}; R=$S/../results; CC=${CC:-gcc}
F="-std=c99 -Wall -Wextra -msse2 -mfpmath=sse -mno-fma -ffp-contract=off -frounding-math -fno-fast-math -fno-builtin -fexcess-precision=standard"
mkdir -p "$B/O0" "$B/O2" "$R/cases"
{
$CC --version | head -1; echo "flags: $F"
(cd "$S" && sha256sum ivtm.h repair_cert.c)
for o in O0 O2; do
  $CC $F -$o -o "$B/repair_$o" "$S/repair_cert.c"
  n=$(objdump -d --no-show-raw-insn "$B/repair_$o" | cut -s -f2- | grep -cE '^(rep[a-z]* )?(vfn?m(add|sub)|v?sqrt[sp][sd]|f(ld|st|add|sub|mul|div|sqrt|sin|cos|xch|ild|ist))' || true)
  l=$(ldd "$B/repair_$o" | grep -c libm || true)
  echo "$o: FMA, hardware square root and x87 instructions: $n; libm links: $l"
  [ "$n" = 0 ] && [ "$l" = 0 ] || exit 1
done
} > "$R/build_record.txt"
cases() { printf '%s\n' "d11_1e-2 11 1 100" "d11_1e-6 11 1 1000000" "d12_2e-3 12 1 500" "d12_1e-6 12 1 1000000" "control_d13_1e-6 13 1 1000000"; }
export B
for o in O0 O2; do cases | sed "s/^/$o /"; done | xargs -P"${JOBS:-2}" -L1 bash -c '"$B/repair_$0" "$2" "$3" "$4" > "$B/$0/$1.txt" || true'
diff -r "$B/O0" "$B/O2" && echo "O0 == O2: outputs byte-identical (SHA-256 of each output below)" >> "$R/build_record.txt"
cp "$B"/O2/*.txt "$R/cases/"
(cd "$R/cases" && sha256sum *.txt && grep -HE '^ *(NOT )?CERTIFIED' *.txt) >> "$R/build_record.txt"
tee "$S/run_all.txt" < "$R/build_record.txt"
