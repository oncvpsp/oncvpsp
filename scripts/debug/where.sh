#!/bin/sh
# Where did the run trap? Prints the source line of the trap and its callers.
#
#   sh scripts/debug/where.sh ERRFILE [EXECUTABLE]
#
# ERRFILE is the stderr of a run under snanheap (e.g. tests/run/<mode>/<name>/err
# from run_tests.sh). On macOS it holds the LOADADDR/PC/RET lines written by
# the library, which are turned into file:line with atos; EXECUTABLE is the
# real executable behind the snan_wrap.sh wrapper and defaults to
# $BINDIR/oncvpsp.bin (BINDIR: src/ or build/bin/). On Linux gfortran's
# -fbacktrace output already has file:line and is printed.

err=$1
TOP=$(cd "$(dirname "$0")/../.." && pwd)
if [ -z "$BINDIR" ]; then
  BINDIR=$TOP/src
  [ -e "$BINDIR/oncvpsp.x" ] || BINDIR=$TOP/build/bin
fi
exe=${2:-$BINDIR/oncvpsp.bin}
[ -f "$exe" ] || exe=$BINDIR/oncvpsp.x
[ -f "$err" ] || { echo "usage: sh $0 ERRFILE [EXECUTABLE]"; exit 2; }

if ! grep -q '^LOADADDR' "$err"; then
  # gfortran backtrace (Linux)
  grep -E '^#[0-9]+ .* at .*:[0-9]+' "$err" | grep -v -E 'libgfortran|libc\.' || echo "(no trap)"
  exit 0
fi
if ! grep -q '^PC ' "$err"; then echo "(no trap)"; exit 0; fi
load=$(awk '/^LOADADDR/{print $2; exit}' "$err")
# keep only addresses inside the executable (atos can hang on others)
addrs=$(python3 -I -c '
import sys
base = int(sys.argv[1], 16)
for line in open(sys.argv[2]):
    w = line.split()
    if len(w) == 2 and w[0] in ("PC", "RET") and base <= int(w[1], 16) < base + 0x10000000:
        print(w[1])' "$load" "$err")
[ -n "$addrs" ] || { echo "(trap outside the executable: $(awk '/^PC/{print $2}' "$err"))"; exit 0; }
# addresses in libraries loaded close to the executable stay unresolved: drop them
atos -o "$exe" -l "$load" $addrs < /dev/null | grep -v '^0x'
