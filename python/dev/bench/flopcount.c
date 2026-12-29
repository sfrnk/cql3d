/* Count the floating-point operations one timed block really executes.

   usage: flopcount EXE TIMER_ID OCCURRENCE [MAXSTEPS]
   (run in a directory with cqlinput; EXE must be a serial build without
   threads; TIMER_ID is the number of a kt_... in timers_m.f90)

   Runs EXE to the OCCURRENCE-th call tmr_start(TIMER_ID), then single-steps
   to the matching tmr_stop and counts SSE2/AVX double-precision add, sub,
   mul, div, sqrt and FMA instructions. Compares with what the source
   reported through tmr_flops. Only for blocks without nested timers.
   For machines without hardware counters; about 1e5 instructions/s. */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <errno.h>
#include <sys/personality.h>
#include <sys/ptrace.h>
#include <sys/user.h>
#include <sys/wait.h>
#include <sys/uio.h>

static pid_t pid;
static void rd(unsigned long a, void *b, size_t n) {
  struct iovec l = {b, n}, r = {(void *)a, n};
  if (process_vm_readv(pid, &l, 1, &r, 1, 0) != (ssize_t)n) { perror("read"); exit(2); }
}
static unsigned long sym(const char *exe, const char *name) {
  char cmd[4096], line[512]; unsigned long v = 0;
  snprintf(cmd, sizeof cmd, "nm '%s' | grep -E ' [TBDC] %s$'", exe, name);
  FILE *p = popen(cmd, "r");
  if (fgets(line, sizeof line, p)) v = strtoul(line, 0, 16);
  pclose(p);
  if (!v) { fprintf(stderr, "no symbol %s\n", name); exit(2); }
  return v;
}
/* flops of the instruction at b; kind: 0 add/sub, 1 mul, 2 div, 3 sqrt, 4 fma */
static int decode(const unsigned char *b, int *kind) {
  int i = 0, p66 = 0, pf2 = 0, w = 0, L = 0, map = 0, pp;
  if (b[0] == 0xC5 || b[0] == 0xC4) {           /* VEX */
    if (b[0] == 0xC5) { L = b[1] >> 2 & 1; pp = b[1] & 3; map = 1; i = 2; }
    else { map = b[1] & 31; w = b[2] >> 7; L = b[2] >> 2 & 1; pp = b[2] & 3; i = 3; }
    p66 = pp == 1; pf2 = pp == 3;
  } else {
    while (b[i] == 0x66 || b[i] == 0xF2 || b[i] == 0xF3) { p66 |= b[i] == 0x66; pf2 |= b[i] == 0xF2; i++; }
    if ((b[i] & 0xF0) == 0x40) i++;
    if (b[i++] != 0x0F) return 0;
    map = 1;
  }
  int op = b[i], n = pf2 ? 1 : (L ? 4 : 2);
  if (map == 1 && (pf2 || p66)) {
    switch (op) {
      case 0x58: case 0x5C: *kind = 0; return n;
      case 0x59: *kind = 1; return n;
      case 0x5E: *kind = 2; return n;
      case 0x51: *kind = 3; return n;
    }
  } else if (map == 2 && p66 && w && (op & 15) >= 6 && op >= 0x96 && op <= 0xBF) {
    *kind = 4; int lo = op & 15;
    int scalar = lo == 9 || lo == 11 || lo == 13 || lo == 15;
    return 2 * (scalar ? 1 : (L ? 4 : 2));
  }
  return 0;
}
static void go(int req) { int st; ptrace(req, pid, 0, 0); waitpid(pid, &st, 0);
  if (!WIFSTOPPED(st)) { fprintf(stderr, "program ended before the block was reached\n"); exit(3); } }

int main(int c, char **v) {
  if (c < 4) { fprintf(stderr, "usage: flopcount EXE ID OCCURRENCE [MAXSTEPS]\n"); return 2; }
  int id = atoi(v[2]), occ = atoi(v[3]);
  double maxs = c > 4 ? atof(v[4]) : 3e7;
  unsigned long s0 = sym(v[1], "__timers_m_MOD_tmr_start"),
    s1 = sym(v[1], "__timers_m_MOD_tmr_stop"), sf = sym(v[1], "__timers_m_MOD_tmr_flop");
  if (!(pid = fork())) {
    personality(ADDR_NO_RANDOMIZE); ptrace(PTRACE_TRACEME, 0, 0, 0);
    if (!freopen("/dev/null", "w", stdout)) _exit(1);
    execl(v[1], v[1], (char *)0); _exit(127);
  }
  int st; waitpid(pid, &st, 0);
  char path[64], line[512]; unsigned long base = 0, lo, hi, tend = 0;
  snprintf(path, 64, "/proc/%d/maps", pid);
  FILE *m = fopen(path, "r"); char *real = realpath(v[1], 0);
  while (fgets(line, sizeof line, m)) if (strstr(line, real)) {
    sscanf(line, "%lx-%lx", &lo, &hi); if (!base) base = lo;
    if (strstr(line, "r-xp")) tend = hi; }
  fclose(m);
  if (s0 >= base) base = 0;                      /* not position independent */
  s0 += base; s1 += base; sf += base;
  long orig = ptrace(PTRACE_PEEKTEXT, pid, s0, 0);
  struct user_regs_struct r; int seen = 0;
  double f0, f1; unsigned long fa = sf + 8UL * (id - 1), ret;
  for (;;) {
    ptrace(PTRACE_POKETEXT, pid, s0, (orig & ~0xffL) | 0xcc);
    go(PTRACE_CONT); ptrace(PTRACE_GETREGS, pid, 0, &r);
    if (r.rip != s0 + 1) { ptrace(PTRACE_CONT, pid, 0, 0); continue; }
    r.rip = s0; ptrace(PTRACE_SETREGS, pid, 0, &r); ptrace(PTRACE_POKETEXT, pid, s0, orig);
    int k; rd(r.rdi, &k, 4);
    if (k == id && ++seen == occ) break;
    go(PTRACE_SINGLESTEP);
  }
  rd(fa, &f0, 8); rd(r.rsp, &ret, 8);
  do { go(PTRACE_SINGLESTEP); ptrace(PTRACE_GETREGS, pid, 0, &r); } while (r.rip != ret);
  double steps = 0, cnt[5] = {0}, lib = 0; unsigned char b[16]; int kind;
  while (r.rip != s1 && steps < maxs) {
    rd(r.rip, b, 12); int n = decode(b, &kind);
    if (n) { if (r.rip < tend) cnt[kind] += n; else lib += n; }
    steps++; go(PTRACE_SINGLESTEP); ptrace(PTRACE_GETREGS, pid, 0, &r);
  }
  double tot = cnt[0] + cnt[1] + cnt[2] + cnt[3] + cnt[4];
  printf("timer %d: %.0f instructions%s, flops %.0f (add %.0f mul %.0f div %.0f sqrt %.0f fma %.0f), libm %.0f\n",
         id, steps, steps >= maxs ? " (STOPPED AT LIMIT)" : "", tot, cnt[0], cnt[1], cnt[2], cnt[3], cnt[4], lib);
  /* let it run to the next tmr_start to read what the source reported */
  ptrace(PTRACE_POKETEXT, pid, s0, (orig & ~0xffL) | 0xcc);
  go(PTRACE_CONT); rd(fa, &f1, 8);
  if (f1 > f0) printf("  reported by the source: %.0f, ratio reported/executed %.4f\n", f1 - f0, (f1 - f0) / tot);
  kill(pid, 9); return 0;
}
