#!/bin/sh
# Run reference inputs (tests/data) with a set of libxc functionals in the
# non-relativistic, scalar-relativistic and fully relativistic programs, and
# check for each run that
#   - the executable exits normally (with -ffpe-trap builds: no invalid,
#     overflow or division by zero) and prints no ERROR
#   - the all-electron SCF, the pseudopotential construction and all test
#     configurations complete
#   - the PSML file (ONCVPSPPSML) is well-formed XML and its libxc-info lists
#     the two functionals of iexc = -(id1*1000+id2) with their types
#     (exchange, correlation)
# and that libxc reproduces the internal functionals: libxc PZ LDA (-1009) vs
# internal iexc=3, and libxc PBE (-101130) vs internal iexc=4 give the same
# all-electron total energy (relative TOL) and pseudoatom total energy (TOL_EP).
# Measured (macOS, libxc 6.0.0): PZ agrees to all printed digits everywhere;
# PBE agrees to all printed digits in the non- and scalar-relativistic AE
# atoms, differs by 1e-6..3.8e-6 Ha in the fully relativistic AE atom of the
# light elements (Li: 5.1e-7 relative), and by up to 1.2e-5 Ha in the
# pseudoatom energy of Cu.
#
# Usage: sh scripts/run_libxc_matrix.sh [quick|full]    (default: quick)
#   quick: Si, Cu, W x PZ, PW92, PBE, PBEsol (+ internal 3 and 4), all three programs
#   full : every reference input x PZ, PW92, PBE, PBEsol, revPBE, PW91, BLYP,
#          BP, WC (+ internal 3 and 4), all three programs; inputs the
#          program cannot handle are left out (SKIP below)
# BINDIR: directory of the executables (default: src/, else build/bin/)
# NPROC:  number of parallel runs (default 4)
# Outputs are left in tests/run/libxc_matrix/<mode>/<atom>_<iexc>.

TOL=1.0e-6      # all-electron total energy, relative
TOL_EP=2.0e-5   # pseudoatom total energy, Ha

# mode:input[:iexc] combinations that fail for reasons of the input, not of
# the functional or the code under test:
#   nonrel:83_Bi, nonrel:80_Hg   pspot: "first pseudo wave function has node"
#                                (parameters made for relativistic atoms)
#   fullrel:60_Nd_GHOST          run_diag_r: lschvkbbe ERROR (any functional)
#   fullrel:56_Ba:-106131        BLYP: psatom_r does not converge for test
#                                configuration 4
SKIP="nonrel:83_Bi nonrel:80_Hg fullrel:60_Nd_GHOST fullrel:56_Ba:-106131"

TOP=$(cd "$(dirname "$0")/.." && pwd)
TESTDIR=$TOP/tests
ROOT=$TESTDIR/run/libxc_matrix
NPROC=${NPROC:-4}
if [ -z "$BINDIR" ]; then
  BINDIR=$TOP/src
  [ -x "$BINDIR/oncvpsp.x" ] || BINDIR=$TOP/build/bin
fi
export BINDIR

exe_of() {
  case $1 in
    nonrel) echo "$BINDIR/oncvpspnr.x" ;;
    scalarrel) echo "$BINDIR/oncvpsp.x" ;;
    fullrel) echo "$BINDIR/oncvpspr.x" ;;
  esac
}
etot() { awk '/all-electron total energy/{print $NF; exit}' "$1" | tr D E; }
epseudo() { awk '/Pseudoatom total energy/{s=$0; sub(/.*energy/,"",s); gsub(/ /,"",s); print s; exit}' "$1" | tr D E; }
close() {
  awk -v a="$1" -v b="$2" -v t="$3" -v m="$4" \
    'BEGIN{ num="^[-+]?[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?$"
            if (a !~ num || b !~ num) exit 1
            d=a-b; if(d<0)d=-d; s=1; if(m=="rel"){s=(b<0?-b:b)}
            exit !(d<=t*s) }'
}

# one run: called back through xargs as  sh run_libxc_matrix.sh __run MODE IEXC ATOM
if [ "$1" = __run ]; then
  mode=$2; iexc=$3; atom=$4
  dir=$ROOT/$mode/${atom}_$iexc
  rm -rf "$dir"; mkdir -p "$dir" || exit 1
  # set iexc on the first non-comment line (the atom line)
  awk -v f=$iexc '/^ *#/{print; next} {n++} n==1{$5=f} {print}' \
    "$TESTDIR/data/$atom.dat" > "$dir/in.dat"
  (cd "$dir" && "$(exe_of $mode)" < in.dat > out 2> err)
  status=$?

  msg=""
  [ $status -ne 0 ] && msg="$msg exit-status=$status"
  grep -q ERROR "$dir/out" && msg="$msg ERROR-in-output"
  grep -q "Pseudoatom total energy" "$dir/out" || msg="$msg incomplete-output"
  grep -q "WARNING no output for configuration" "$dir/out" && msg="$msg test-configuration-failed"
  psml=$dir/ONCVPSPPSML
  if [ ! -s "$psml" ]; then
    msg="$msg no-PSML"
  elif ! xmllint --noout "$psml" > "$dir/xmllint.err" 2>&1; then
    msg="$msg PSML-not-well-formed"
  elif [ $iexc -lt 0 ]; then
    # functionals in the PSML libxc-info, "id:type" sorted (elements may be
    # wrapped over several lines)
    f=$(python3 -I -c '
import re, sys
txt = open(sys.argv[1]).read()
f = sorted(re.search(r"id=\"(\d+)\"", e).group(1) + ":" + re.search(r"type=\"([^\"]*)\"", e).group(1)
           for e in re.findall(r"<functional\s[^>]*>", txt, re.S))
print(" ".join(f))' "$psml")
    id1=$(( -iexc / 1000 )); id2=$(( -iexc - 1000*id1 ))
    want=$(printf '%s\n' "$id1:exchange" "$id2:correlation" | sort | tr '\n' ' ' | sed 's/ $//')
    [ "$f" = "$want" ] || msg="$msg PSML-functionals('$f', expected '$want')"
  fi
  e_out=$(etot "$dir/out"); ep_out=$(epseudo "$dir/out")
  ref=""
  case $iexc in -1009) ref=3 ;; -101130) ref=4 ;; esac
  if [ -n "$ref" ]; then
    # the internal-functional run is part of the same matrix: wait for it
    rdir=$ROOT/$mode/${atom}_$ref
    i=0; while [ ! -f "$rdir/done" ] && [ $i -lt 600 ]; do sleep 1; i=$((i+1)); done
    e_ref=$(etot "$rdir/out"); ep_ref=$(epseudo "$rdir/out")
    close "$e_out" "$e_ref" $TOL rel || msg="$msg Etot($e_out vs internal iexc=$ref $e_ref)"
    close "$ep_out" "$ep_ref" $TOL_EP abs || msg="$msg Epseudo($ep_out vs internal iexc=$ref $ep_ref)"
  fi
  touch "$dir/done"
  if [ -z "$msg" ]; then
    printf "ok    %-9s %-11s %-8s Etot=%s Epseudo=%s\n" $mode $atom $iexc "$e_out" "$ep_out"
  else
    printf "FAIL  %-9s %-11s %-8s%s\n" $mode $atom $iexc "$msg"
  fi
  exit 0
fi

level=${1:-quick}
# libxc iexc = -(id1*1000+id2), see doc/pwscf_exc.md
PZ=-1009           # LDA_X + LDA_C_PZ (= internal iexc=3)
PW92=-1012         # LDA_X + LDA_C_PW
PBE=-101130        # GGA_X_PBE + GGA_C_PBE (= internal iexc=4)
PBESOL=-116133     # GGA_X_PBE_SOL + GGA_C_PBE_SOL
REVPBE=-102130     # GGA_X_PBE_R + GGA_C_PBE
PW91=-109134       # GGA_X_PW91 + GGA_C_PW91
BLYP=-106131       # GGA_X_B88 + GGA_C_LYP
BP=-106132         # GGA_X_B88 + GGA_C_P86
WC=-118130         # GGA_X_WC + GGA_C_PBE

case $level in
  quick)
    atoms="14_Si 29_Cu 74_W"
    funcs="3 4 $PZ $PW92 $PBE $PBESOL" ;;
  full)
    atoms=$(cd "$TESTDIR/refs" && ls *.out | sed -e 's/_r\.out$//' -e 's/\.out$//' | sort -u)
    funcs="3 4 $PZ $PW92 $PBE $PBESOL $REVPBE $PW91 $BLYP $BP $WC" ;;
  *) echo "usage: sh $0 [quick|full]"; exit 2 ;;
esac

for mode in nonrel scalarrel fullrel; do
  [ -x "$(exe_of $mode)" ] || { echo "no executable $(exe_of $mode) (set BINDIR)"; exit 2; }
done
command -v xmllint > /dev/null || { echo "xmllint not found"; exit 2; }
rm -rf "$ROOT/nonrel" "$ROOT/scalarrel" "$ROOT/fullrel"
mkdir -p "$ROOT" || exit 1
log=$ROOT/results.txt
# the internal functionals (3, 4) come first in $funcs, so that the libxc
# runs compared with them (which wait for them) cannot block every worker
for f in $funcs; do for mode in nonrel scalarrel fullrel; do for a in $atoms; do
  skip=0
  for s in $SKIP; do
    case $s in $mode:$a|$mode:$a:$f) skip=1 ;; esac
  done
  [ $skip = 1 ] && continue
  echo "$mode $f $a"
done; done; done | xargs -n 3 -P "$NPROC" sh "$0" __run > "$log"

sort -b -k2,2 -k3,3 -k4,4n "$log"
nrun=$(grep -c . "$log")
nfail=$(grep -c '^FAIL' "$log")
echo "==================="
if [ $nfail -eq 0 ]; then echo "ALL $nrun LIBXC MATRIX RUNS PASSED"; else echo "$nfail of $nrun LIBXC MATRIX RUN(S) FAILED"; fi
exit $nfail
