/*
 * snanheap: preload library that fills every block returned by malloc with
 * signalling NaNs (bit pattern 0x7FF4000000000000), so that a Fortran program
 * built with -ffpe-trap=invalid traps at the first arithmetic use of an
 * allocatable (heap) real that was never set. gfortran's -finit-real=snan
 * only covers local variables, not allocatable arrays.
 *
 * Linux : LD_PRELOAD=/path/snanheap.so          ./oncvpsp.x < in.dat
 * macOS : DYLD_INSERT_LIBRARIES=/path/snanheap.dylib ./oncvpsp.x < in.dat
 *         (SIP strips DYLD_* variables when /bin/sh or other system binaries
 *          are started, so set it on the command that runs the executable;
 *          snan_wrap.sh does this for the test scripts)
 *
 * SNAN_HEAP=0 keeps the library loaded but switches the filling off.
 *
 * macOS only: on Apple Silicon floating-point traps arrive as SIGILL, and
 * gfortran's -fbacktrace output there drops the frame that trapped and gives
 * no line numbers. The library installs its own SIGILL/SIGFPE handler (and
 * ignores the program's attempts to replace it), which prints
 *   LOADADDR <address of the executable>
 *   PC <faulting address>   RET <return addresses of the callers> ...
 * on stderr; where.sh turns these into file:line with atos.
 * On Linux gfortran's own backtrace is complete and is left alone.
 *
 * Build: cc -O2 -shared -fPIC -o snanheap.so snanheap.c -ldl     (Linux)
 *        cc -O2 -dynamiclib -o snanheap.dylib snanheap.c         (macOS)
 * or simply: sh scripts/debug/snan_wrap.sh, which builds it as needed.
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static int fill_on = 1;

static void fill(void *p, size_t n)
{
  if (!p || !fill_on) return;
  const uint64_t snan = 0x7FF4000000000000ULL;
  uint64_t *q = p;
  size_t k = n / 8;
  for (size_t i = 0; i < k; i++) q[i] = snan;
  memset((char *)p + 8 * k, 0xFF, n - 8 * k);
}

static void read_env(void)
{
  const char *e = getenv("SNAN_HEAP");
  fill_on = !(e && e[0] == '0');
}

#ifdef __APPLE__
/* ---------------------------------------------------------------- macOS */
#include <signal.h>
#include <stdio.h>
#include <unistd.h>
#include <sys/ucontext.h>
#include <mach-o/dyld.h>
#include <mach-o/loader.h>

static void *snan_malloc(size_t n)
{
  void *p = malloc(n);   /* inside the interposing library: the real one */
  fill(p, n);
  return p;
}

static void handler(int sig, siginfo_t *si, void *ucv)
{
  (void)si;
  ucontext_t *uc = ucv;
#if defined(__arm64__)
  uint64_t pc = uc->uc_mcontext->__ss.__pc, fp = uc->uc_mcontext->__ss.__fp;
#else
  uint64_t pc = uc->uc_mcontext->__ss.__rip, fp = uc->uc_mcontext->__ss.__rbp;
#endif
  fprintf(stderr, "TRAP signal %d\nPC 0x%llx\n", sig, (unsigned long long)pc);
  /* frame-pointer chain: fp[0] = caller's fp, fp[1] = return address */
  for (int i = 0; i < 16 && fp; i++) {
    uint64_t *f = (uint64_t *)fp;
    fprintf(stderr, "RET 0x%llx\n", (unsigned long long)f[1]);
    fp = f[0];
  }
  _exit(128 + sig);
}

static int snan_sigaction(int sig, const struct sigaction *a, struct sigaction *o)
{
  if (sig == SIGILL || sig == SIGFPE) return 0;  /* keep our handler */
  return sigaction(sig, a, o);
}

static void (*snan_signal(int sig, void (*h)(int)))(int)
{
  if (sig == SIGILL || sig == SIGFPE) return SIG_DFL;
  return signal(sig, h);
}

typedef struct { const void *replacement, *original; } interpose_t;
__attribute__((used, section("__DATA,__interpose")))
static const interpose_t interposers[] = {
  { (const void *)snan_malloc,    (const void *)malloc },
  { (const void *)snan_sigaction, (const void *)sigaction },
  { (const void *)snan_signal,    (const void *)signal },
};

__attribute__((constructor)) static void init(void)
{
  read_env();
  struct sigaction sa;
  memset(&sa, 0, sizeof sa);
  sa.sa_sigaction = handler;
  sa.sa_flags = SA_SIGINFO;
  sigaction(SIGILL, &sa, NULL);
  sigaction(SIGFPE, &sa, NULL);
  /* image 0 is not reliably the executable once libraries are inserted:
     look for the one image of type MH_EXECUTE */
  for (uint32_t i = 0; i < _dyld_image_count(); i++) {
    const struct mach_header *h = _dyld_get_image_header(i);
    if (h && h->filetype == MH_EXECUTE)
      fprintf(stderr, "LOADADDR %p\n", (const void *)h);
  }
}

#else
/* ---------------------------------------------------------------- Linux */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <dlfcn.h>

static void *(*real_malloc)(size_t);
static void (*real_free)(void *);

/* dlsym itself may allocate: serve those few early requests from a static
   buffer (never freed: free() of such a pointer is ignored below) */
static char boot[65536];
static size_t boot_used;
static int resolving;

static void *boot_alloc(size_t n)
{
  n = (n + 15) & ~(size_t)15;
  if (boot_used + n > sizeof boot) return NULL;
  void *p = boot + boot_used;
  boot_used += n;
  return p;
}

static void resolve(void)
{
  resolving = 1;
  real_malloc = (void *(*)(size_t))dlsym(RTLD_NEXT, "malloc");
  real_free = (void (*)(void *))dlsym(RTLD_NEXT, "free");
  resolving = 0;
  read_env();
}

void *malloc(size_t n)
{
  if (!real_malloc) {
    if (resolving) return boot_alloc(n);
    resolve();
  }
  void *p = real_malloc(n);
  fill(p, n);
  return p;
}

void free(void *p)
{
  if (!p) return;
  if ((char *)p >= boot && (char *)p < boot + sizeof boot) return;
  if (!real_free) {
    if (resolving) return;
    resolve();
  }
  real_free(p);
}
#endif
