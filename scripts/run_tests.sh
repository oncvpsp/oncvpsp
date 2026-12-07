#!/bin/sh
# Run the reference test suite and check key quantities with tight tolerances
# (a stricter companion of the fldiff-based CTest cases).
#
#   scalarrel  oncvpsp.x   on every tests/refs/<name>.out    (input tests/data/<name>.dat)
#   fullrel    oncvpspr.x  on every tests/refs/<name>_r.out  (input tests/data/<name>.dat)
#   nonrel     oncvpspnr.x on the scalar-relativistic inputs except 83_Bi
#              (its pseudization parameters give a node in the
#              non-relativistic pseudo wave function); there are no
#              non-relativistic reference outputs, so these runs are only
#              checked for completion (exit status, ERROR, PSML, all test
#              configurations computed)
#
# Each run must
#   - exit normally and print no ERROR
#   - end with the same last line as the reference (complete output)
#   - write a well-formed PSML file (ONCVPSPPSML, checked with xmllint)
# and, in the modes with a reference, agree with it in
#   - the all-electron total energy (relative TOL)
#   - the pseudoatom total energy (TOL_EP, Ha; printed with 6 decimals)
#   - every valence eigenvalue, all-electron and pseudo, of every test
#     configuration (TOL_EV, Ha; printed with 8 decimals)
#   - the AE_tst and PS_tst total energies of every test configuration
#     (relative TOL) and its PSP excitation error (TOL_EX, Ha)
#   - every "E Basis Diag." energy of the bound-ghost tests (TOL_EB, Ha;
#     printed with 6 decimals) and the number of GHOST warnings
#   - for references with a PSML file tests/refs/<name>.oncvpsp.psml: the
#     pseudo-energy and all PSML radial data (relative TOL_PSML)
#
# Usage: sh scripts/run_tests.sh [MODE ...]   (from any directory)
#   MODE: nonrel scalarrel fullrel (default: all three)
# BINDIR: directory of the executables (default: src/ after a make build,
#         else build/bin/ after a CMake build)
# NPROC:  number of runs done in parallel (default 4)
# Outputs are left in tests/run/<mode>/<name>/.

TOL=1.0e-7        # total energies, relative (printed with 9 significant digits)
TOL_EP=2.0e-6     # pseudoatom total energy, Ha
TOL_EV=1.0e-6     # test-configuration eigenvalues, Ha
TOL_EX=2.0e-6     # PSP excitation errors, Ha (printed with 3 significant digits)
TOL_EB=2.0e-6     # ghost-test basis-diagonalization energies, Ha
TOL_PSML=1.0e-6   # PSML pseudo-energy and radial data, relative to each block's maximum

TOP=$(cd "$(dirname "$0")/.." && pwd)
TESTDIR=$TOP/tests
RUNTOP=$TESTDIR/run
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

# inputs of a mode, one name per line (name of the .dat file in tests/data)
names_of() {
  mode=$1
  case $1 in
    nonrel|scalarrel)
      for f in "$TESTDIR"/refs/*.out; do
        b=$(basename "$f" .out)
        case $mode:$b in *:*_r|nonrel:83_Bi) ;; *) echo "$b" ;; esac
      done ;;
    fullrel)
      for f in "$TESTDIR"/refs/*_r.out; do basename "$f" _r.out; done ;;
  esac
}

# reference output of a run (empty for nonrel)
ref_of() {
  case $1 in
    nonrel) echo "" ;;
    scalarrel) echo "$TESTDIR/refs/$2.out" ;;
    fullrel) echo "$TESTDIR/refs/$2_r.out" ;;
  esac
}

# close A B TOL rel|abs: succeeds if A and B are both present and agree
close() {
  awk -v a="$1" -v b="$2" -v t="$3" -v m="$4" \
    'BEGIN{ num="^[-+]?[0-9]*[.]?[0-9]+([eE][-+]?[0-9]+)?$"
            if (a !~ num || b !~ num) exit 1
            d=a-b; if(d<0)d=-d; s=1; if(m=="rel"){s=(b<0?-b:b)}
            exit !(d<=t*s) }'
}

etot() { awk '/all-electron total energy/{print $NF; exit}' "$1" | tr D E; }
# (large energies are printed without a space: "Pseudoatom total energy-1251.861333")
epseudo() { awk '/Pseudoatom total energy/{s=$0; sub(/.*energy/,"",s); gsub(/ /,"",s); print s; exit}' "$1" | tr D E; }

# valence eigenvalues of all test configurations, one "cnf eae eps" per
# line: rows of the "n l [kap] f eae eps diff" tables that have a pseudo
# eigenvalue (the last field, diff, is a D-format number)
evals() {
  awk '/^Test configuration/ { c=$3; t=1; next }
       /Total energies and differences/ { t=0 }
       t && $NF ~ /D[-+]/ && NF >= 6 { print c, $(NF-2), $(NF-1) }' "$1" | tr D E
}

# AE_tst, PS_tst and PSP excitation error of all test configurations
cnfe() {
  awk '/AE_tst=/ { print "AE", $4 } /PS_tst=/ { print "PS", $4 }
       /PSP excitation error=/ { print "EX", $NF }' "$1" | tr D E
}

# E Basis Diag. of all bound-ghost test rows
ebasis() {
  awk '/E NL Schr. Eq/ { g=1; next }
       /Testing for highly-localized/ { g=0 }
       g && NF==5 { print $4 }' "$1"
}

# compare two lists (files, one entry per line, numbers in the last field;
# other fields are labels that must agree): prints the first mismatch
cmplist() {
  awk -v t="$3" -v m="$4" -v what="$5" '
    NR==FNR { r[FNR]=$0; nr=FNR; next }
    { o[FNR]=$0; no=FNR }
    END {
      if (no != nr) { printf " %s-count(%d vs ref %d)", what, no, nr; exit }
      for (i=1; i<=nr; i++) {
        nf=split(r[i], a, " "); split(o[i], b, " ")
        for (k=1; k<nf; k++) if (a[k] != b[k]) { printf " %s-label[%d]", what, i; exit }
        d=b[nf]-a[nf]; if (d<0) d=-d
        s=1; if (m=="rel") s=(a[nf]<0?-a[nf]:a[nf])
        if (d > t*s) { printf " %s[%d](%s vs ref %s)", what, i, o[i], r[i]; exit }
      }
    }' "$1" "$2"
}

# eigenvalue lists carry two numbers per line: compare both columns
cmpevals() {
  awk -v t="$3" '
    NR==FNR { r[FNR]=$0; nr=FNR; next }
    { o[FNR]=$0; no=FNR }
    END {
      if (no != nr) { printf " eval-count(%d vs ref %d)", no, nr; exit }
      for (i=1; i<=nr; i++) {
        split(r[i], a, " "); split(o[i], b, " ")
        if (a[1] != b[1]) { printf " eval-label[%d]", i; exit }
        for (k=2; k<=3; k++) {
          d=b[k]-a[k]; if (d<0) d=-d
          if (d > t) { printf " eval[%d](%s vs ref %s)", i, o[i], r[i]; exit }
        }
      }
    }' "$1" "$2"
}

# one run, called back through xargs as  sh run_tests.sh __run MODE NAME;
# the result is written to <rundir>/result
if [ "$1" = __run ]; then
  mode=$2; name=$3
  exe=$(exe_of $mode)
  ref=$(ref_of $mode $name)
  rundir=$RUNTOP/$mode/$name
  rm -rf "$rundir"; mkdir -p "$rundir" || exit 1
  cp "$TESTDIR/data/$name.dat" "$rundir/"
  # each run in its own directory: the executables write fixed file names
  # (INPUT_FILE, INP_COPY, ONCVPSPPSML) in the working directory.
  # stderr kept apart: gfortran may print notes there at STOP (e.g. about
  # IEEE_DENORMAL on x86) that are not part of the output being checked
  (cd "$rundir" && "$exe" < $name.dat > out 2> err)
  status=$?
  out=$rundir/out

  msg=""
  [ $status -ne 0 ] && msg="$msg exit-status=$status"
  grep -q ERROR "$out" && msg="$msg ERROR-in-output"
  grep -q "Pseudoatom total energy" "$out" || msg="$msg incomplete-output"
  if [ -s "$rundir/ONCVPSPPSML" ]; then
    xmllint --noout "$rundir/ONCVPSPPSML" > "$rundir/xmllint.err" 2>&1 \
      || msg="$msg PSML-not-well-formed"
  else
    msg="$msg no-PSML"
  fi
  grep -q "WARNING no output for configuration" "$out" && msg="$msg test-configuration-failed"

  e_out=$(etot "$out"); ep_out=$(epseudo "$out")
  if [ -n "$ref" ]; then
    last_out=$(awk 'NF{l=$0} END{print l}' "$out")
    last_ref=$(awk 'NF{l=$0} END{print l}' "$ref")
    [ "$last_out" != "$last_ref" ] && msg="$msg incomplete-output(last line)"
    e_ref=$(etot "$ref"); ep_ref=$(epseudo "$ref")
    close "$e_out" "$e_ref" $TOL rel || msg="$msg Etot($e_out vs ref $e_ref)"
    close "$ep_out" "$ep_ref" $TOL_EP abs || msg="$msg Epseudo($ep_out vs ref $ep_ref)"
    evals "$ref" > "$rundir/ev.ref"; evals "$out" > "$rundir/ev.out"
    msg="$msg$(cmpevals "$rundir/ev.ref" "$rundir/ev.out" $TOL_EV)"
    cnfe "$ref" > "$rundir/cnf.ref"; cnfe "$out" > "$rundir/cnf.out"
    grep -v '^EX' "$rundir/cnf.ref" > "$rundir/cnfE.ref"; grep -v '^EX' "$rundir/cnf.out" > "$rundir/cnfE.out"
    grep '^EX' "$rundir/cnf.ref" > "$rundir/cnfX.ref"; grep '^EX' "$rundir/cnf.out" > "$rundir/cnfX.out"
    msg="$msg$(cmplist "$rundir/cnfE.ref" "$rundir/cnfE.out" $TOL rel cnfE)"
    msg="$msg$(cmplist "$rundir/cnfX.ref" "$rundir/cnfX.out" $TOL_EX abs excit)"
    ebasis "$ref" > "$rundir/eb.ref"; ebasis "$out" > "$rundir/eb.out"
    msg="$msg$(cmplist "$rundir/eb.ref" "$rundir/eb.out" $TOL_EB abs Ebasis)"
    g_ref=$(grep -c 'WARNING - GHOST' "$ref"); g_out=$(grep -c 'WARNING - GHOST' "$out")
    [ "$g_out" != "$g_ref" ] && msg="$msg GHOST-warnings($g_out vs ref $g_ref)"
    psml_ref=${ref%.out}.oncvpsp.psml
    if [ -f "$psml_ref" ] && [ -s "$rundir/ONCVPSPPSML" ]; then
      python3 -I - "$rundir/ONCVPSPPSML" "$psml_ref" $TOL_PSML > "$rundir/psml.cmp" <<'EOF' \
        || msg="$msg PSML-data($(tail -1 "$rundir/psml.cmp"))"
import sys, re
a_file, b_file, tol = sys.argv[1], sys.argv[2], float(sys.argv[3])
def parse(path):
    txt = open(path).read()
    m = re.search(r'pseudo-energy="([^"]+)"', txt)
    en = float(m.group(1)) if m else None
    blocks = [[float(x) for x in d.split()] for d in re.findall(r'<data[^>]*>(.*?)</data>', txt, re.S)]
    return en, blocks
(ea, A), (eb, B) = parse(a_file), parse(b_file)
if ea is None or eb is None or abs(ea - eb) > tol * max(1.0, abs(eb)):
    print(f"pseudo-energy {ea} vs ref {eb}"); sys.exit(1)
if len(A) != len(B) or any(len(a) != len(b) for a, b in zip(A, B)):
    print(f"data block count/lengths differ ({len(A)} vs ref {len(B)})"); sys.exit(1)
worst = max((max(abs(x - y) for x, y in zip(a, b)) / max(max(abs(v) for v in b), 1e-30)
             for a, b in zip(A, B) if b), default=0.0)
print(f"{len(A)} data blocks, max relative difference {worst:.1e}")
sys.exit(0 if worst <= tol else 1)
EOF
    fi
  fi

  ncnf=$(grep -c '^Test configuration' "$out")
  {
    if [ -z "$msg" ]; then
      printf "ok    %-9s %-12s Etot=%s Epseudo=%s, %d test configurations\n" \
        $mode $name "$e_out" "$ep_out" $ncnf
    else
      printf "FAIL  %-9s %-12s%s\n" $mode $name "$msg"
      grep ERROR "$out" | head -3
      head -20 "$rundir/err"
    fi
  } > "$rundir/result"
  exit 0
fi

MODES=${*:-nonrel scalarrel fullrel}
for mode in $MODES; do
  case $mode in nonrel|scalarrel|fullrel) ;; *) echo "unknown mode $mode"; exit 2 ;; esac
  exe=$(exe_of $mode)
  [ -x "$exe" ] || { echo "no executable $exe (set BINDIR)"; exit 2; }
done
command -v xmllint > /dev/null || { echo "xmllint not found"; exit 2; }

for mode in $MODES; do
  for name in $(names_of $mode); do echo "$mode $name"; done
done | xargs -n 2 -P "$NPROC" sh "$0" __run

nfail=0; nrun=0
for mode in $MODES; do
  for name in $(names_of $mode); do
    res=$RUNTOP/$mode/$name/result
    nrun=$((nrun+1))
    if [ -f "$res" ]; then cat "$res"; else echo "FAIL  $mode $name no-result"; fi
    grep -q '^ok' "$res" 2>/dev/null || nfail=$((nfail+1))
  done
done

echo "==================="
if [ $nfail -eq 0 ]; then echo "ALL $nrun REFERENCE TESTS PASSED"; else echo "$nfail OF $nrun TEST(S) FAILED"; fi
exit $nfail
