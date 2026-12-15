#!/bin/sh
# Run the executables under the signalling-NaN heap library (snanheap.c).
#
#   sh scripts/debug/snan_wrap.sh on    build the library if needed, move each
#                                       executable X.x (oncvpsp.x, oncvpspnr.x,
#                                       oncvpspr.x) to X.bin and put a wrapper
#                                       script in its place that preloads the
#                                       library
#   sh scripts/debug/snan_wrap.sh off   put the real executables back
#
# With the wrappers in place every test script (scripts/run_*.sh) runs the
# executables with a heap full of signalling NaNs, without changing the
# scripts. The library is preloaded only into oncvpsp, not into the shell,
# awk or python of the scripts. On macOS this is also the only way through:
# SIP removes DYLD_INSERT_LIBRARIES when /bin/sh starts, so the variable has
# to be set by the command that runs the executable itself.
#
# BINDIR: directory of the executables (default: src/ after a make build,
#         else build/bin/ after a CMake build), as in scripts/run_tests.sh.
# Use it on a debug build (see scripts/debug/README.md). Run "off" before
# rebuilding: the build would otherwise relink over the wrapper.

DIR=$(cd "$(dirname "$0")" && pwd)
TOP=$(cd "$DIR/../.." && pwd)
if [ -z "$BINDIR" ]; then
  BINDIR=$TOP/src
  [ -e "$BINDIR/oncvpsp.x" ] || BINDIR=$TOP/build/bin
fi
case $(uname -s) in
  Darwin) LIB=$DIR/snanheap.dylib; VAR=DYLD_INSERT_LIBRARIES
          BUILD="cc -O2 -dynamiclib -o $LIB $DIR/snanheap.c" ;;
  *)      LIB=$DIR/snanheap.so; VAR=LD_PRELOAD
          BUILD="cc -O2 -shared -fPIC -o $LIB $DIR/snanheap.c -ldl" ;;
esac

is_wrapper() { [ -f "$1" ] && head -c 2 "$1" | grep -q '#!'; }

case ${1:-on} in
on)
  if [ ! -f "$LIB" ] || [ "$DIR/snanheap.c" -nt "$LIB" ]; then
    echo "$BUILD"; $BUILD || exit 1
  fi
  for x in oncvpsp oncvpspnr oncvpspr; do
    exe=$BINDIR/$x.x
    [ -f "$exe" ] || continue
    if is_wrapper "$exe"; then echo "$exe: already wrapped"; continue; fi
    mv "$exe" "$BINDIR/$x.bin" || exit 1
    printf '#!/bin/sh\n# signalling-NaN heap wrapper written by scripts/debug/snan_wrap.sh\n%s=%s exec %s "$@"\n' \
      "$VAR" "$LIB" "$BINDIR/$x.bin" > "$exe"
    chmod +x "$exe"
    echo "$exe: wrapped ($VAR=$LIB)"
  done ;;
off)
  for x in oncvpsp oncvpspnr oncvpspr; do
    if [ -f "$BINDIR/$x.bin" ]; then
      mv "$BINDIR/$x.bin" "$BINDIR/$x.x" && echo "$BINDIR/$x.x: restored"
    fi
  done ;;
*)
  echo "usage: sh $0 [on|off]"; exit 2 ;;
esac
