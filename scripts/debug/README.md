# Finding uninitialized reals: the signalling-NaN heap

gfortran's `-finit-real=snan` starts *local* real variables as signalling
NaNs, so with `-ffpe-trap=invalid` their first arithmetic use before
assignment traps. Allocatable arrays are not covered: `allocate` returns
whatever the heap holds, often zeros or harmless leftovers, so a missing
initialization can go unnoticed for years. The tools here close that gap:

| file | what it does |
|---|---|
| `snanheap.c` | preload library: fills every `malloc` block with signalling NaNs (`0x7FF4000000000000`). On macOS it also prints the exact trap address (see below) |
| `snan_wrap.sh on\|off` | builds the library and replaces `oncvpsp.x`, `oncvpspnr.x` and `oncvpspr.x` with wrappers that preload it, so the test scripts run unchanged; `off` restores the executables |
| `where.sh ERRFILE [EXE]` | turns a trap report into `file:line` of the trap and its callers |

The weekly CI workflow (`.github/workflows/weekly.yml`, job `snan-debug`) runs
the test scripts this way on Linux.

## Usage

1. Build without optimization and with all checks, e.g. with these `FFLAGS`
   in `make.inc` (as in `.github/ci/make.inc.ubuntu.debug`):

       FFLAGS = -O0 -g -fbacktrace -ffree-line-length-0 -fallow-argument-mismatch \
                -fcheck=all -ffpe-trap=invalid,zero,overflow \
                -finit-real=snan -finit-integer=-999999999

   `-O0` matters: optimized code can drop, reorder or short-circuit the
   reads. Leave `underflow` out of `-ffpe-trap`: underflow is a legitimate
   result of exponentials (e.g. in the functionals and wave-function tails).
   A CMake build works as well (`-DCMAKE_BUILD_TYPE=Debug` and these flags
   in `CMAKE_Fortran_FLAGS`); set `BINDIR=build/bin` for the scripts.

2. Wrap the executables and run any test script:

       make -C src all
       sh scripts/debug/snan_wrap.sh on
       sh scripts/run_tests.sh            # or scripts/run_libxc_matrix.sh
       sh scripts/debug/snan_wrap.sh off  # before rebuilding

   A single input: `src/oncvpsp.x < in.dat > out 2> err` (the wrapper), or
   by hand `LD_PRELOAD=$PWD/scripts/debug/snanheap.so src/oncvpsp.bin < in.dat`
   on Linux.

3. If a run traps, find the line:

       sh scripts/debug/where.sh tests/run/scalarrel/14_Si/err

   `run_tests.sh` keeps stderr in `tests/run/<mode>/<name>/err`. For the
   other programs give the executable: `where.sh ERRFILE src/oncvpspr.bin`.

`SNAN_HEAP=0` keeps the library loaded but leaves the heap unfilled, to tell
"depends on uninitialized data" from "depends on the memory layout".

## Platform notes

- **Linux:** `LD_PRELOAD`; gfortran's `-fbacktrace` output is complete
  (`file:line` for every frame), and `where.sh` just prints it.
- **macOS:** `DYLD_INSERT_LIBRARIES`. System Integrity Protection removes
  `DYLD_*` variables when `/bin/sh` and other system binaries start, so setting
  the variable around a test script does not reach the executable; the
  wrapper sets it on the command that starts the executable. On Apple Silicon
  floating-point traps arrive as `SIGILL`, and gfortran's backtrace there has no
  line numbers and drops the frame that trapped (callers then look off by
  one). The library therefore installs its own `SIGILL`/`SIGFPE` handler,
  which writes `LOADADDR`, `PC` and `RET` lines to stderr, and `where.sh`
  resolves them with `atos`.

These tools come from metapsp (https://github.com/oncvpsp/metapsp), where
they found several uninitialized reads.
