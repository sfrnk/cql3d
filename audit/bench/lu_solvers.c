/* Sparse direct solvers compared on matrices written by a CQL3D run. Each of N
 * workers (threads of one process, or processes) factors and solves its own
 * matrix again and again, as the flux surfaces do.
 *   gcc -O3 -march=native -fopenmp -DUMFPACK lu_solvers.c -I/usr/include/suitesparse -lumfpack -lm
 *   -DPARDISO: link MKL (libmkl_rt); -DMUMPS: -ldmumps_seq; -DSUPERLU: -lsuperlu
 *   -DPARU: -lparu -lumfpack
 *   ./a.out t|p NWORKERS SECONDS mat_l01_k1.bin mat_l02_k1.bin ...
 * t: threads, p: processes. The BLAS can be exchanged with LD_PRELOAD. The files
 * are described in sparse_lu.py; "error" is relative to the solution in sol_*,
 * "residual" is max|Ax-b| / max(|A||x|+|b|). Worker i runs on CPU i*PIN (default 2,
 * for processors with two CPUs per core; PIN=0: anywhere).
 * Settings in the environment: U_BLOCK, U_SCALE, U_ORDER, U_FRONT (UMFPACK, see
 * umfpack.h), P_* (PARDISO), M_ORDER (MUMPS). */
#define _GNU_SOURCE
#include <sched.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include <time.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/resource.h>
#include <sys/wait.h>
#include <omp.h>
#define NWMAX 64
typedef struct { pthread_barrier_t b; double gb[NWMAX], rate[NWMAX], sym[NWMAX], fac[NWMAX], sol[NWMAX], err[NWMAX], res[NWMAX]; } shared;
typedef struct { int n, nz, *Ap, *Ai; double *Ax; } csr;    /* by rows, from 0 */
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9*t.tv_nsec; }

#if defined(UMFPACK)
#include "umfpack.h"
#define NAME "UMFPACK"
typedef struct { void *sy, *nu; double c[UMFPACK_CONTROL], in[UMFPACK_INFO]; } solver;
static int analyse(solver *s, csr *a) {
  umfpack_di_defaults(s->c); s->c[UMFPACK_STRATEGY] = UMFPACK_STRATEGY_SYMMETRIC; s->c[UMFPACK_IRSTEP] = 0; s->nu = NULL;
  const char *e;
  if ((e = getenv("U_BLOCK"))) s->c[UMFPACK_BLOCK_SIZE] = atof(e);
  if ((e = getenv("U_SCALE"))) s->c[UMFPACK_SCALE] = atof(e);        /* 0 none, 1 sum, 2 max */
  if ((e = getenv("U_ORDER"))) s->c[UMFPACK_ORDERING] = atof(e);     /* 1 AMD, 3 METIS */
  if ((e = getenv("U_FRONT"))) s->c[UMFPACK_FRONT_ALLOC_INIT] = atof(e);
  return umfpack_di_symbolic(a->n, a->n, a->Ap, a->Ai, a->Ax, &s->sy, s->c, s->in); }
static int factor(solver *s, csr *a) {
  if (s->nu) umfpack_di_free_numeric(&s->nu);
  return umfpack_di_numeric(a->Ap, a->Ai, a->Ax, s->sy, &s->nu, s->c, s->in); }
static int solve(solver *s, csr *a, double *b, double *x) {
  return umfpack_di_solve(UMFPACK_At, a->Ap, a->Ai, a->Ax, x, b, s->nu, s->c, s->in); }
#elif defined(PARU)
#include "ParU_C.h"
#define NAME "ParU"
/* takes columns, and has no solution with the transposed factors: gets the transpose of the rows */
typedef struct { ParU_C_Symbolic *sy; ParU_C_Numeric *nu; ParU_C_Control c; cholmod_sparse A; } solver;
static int analyse(solver *s, csr *a) {
  int n = a->n, nz = a->nz; int64_t *p = calloc(n + 2, 8), *i = malloc(8L*nz); double *x = malloc(8L*nz);
  for (int k = 0; k < nz; k++) p[a->Ai[k] + 2]++;
  for (int k = 0; k < n; k++) p[k+2] += p[k+1];
  for (int r = 0; r < n; r++) for (int k = a->Ap[r]; k < a->Ap[r+1]; k++) { int64_t q = p[a->Ai[k] + 1]++; i[q] = r; x[q] = a->Ax[k]; }
  s->A = (cholmod_sparse){ .nrow = n, .ncol = n, .nzmax = nz, .p = p, .i = i, .x = x, .stype = 0,
    .itype = CHOLMOD_LONG, .xtype = CHOLMOD_REAL, .dtype = CHOLMOD_DOUBLE, .sorted = 1, .packed = 1 };
  ParU_C_Init_Control(&s->c); s->c.paru_max_threads = 1; s->c.umfpack_strategy = UMFPACK_STRATEGY_SYMMETRIC; s->nu = NULL;
  return ParU_C_Analyze(&s->A, &s->sy, &s->c); }
static int factor(solver *s, csr *a) {
  if (s->nu) ParU_C_Freenum(&s->nu, &s->c);
  return ParU_C_Factorize(&s->A, s->sy, &s->nu, &s->c); }
static int solve(solver *s, csr *a, double *b, double *x) { return ParU_C_Solve_Axb(s->sy, s->nu, b, x, &s->c); }
#elif defined(PARDISO)
extern void pardiso_(void*, int*, int*, int*, int*, int*, double*, int*, int*, int*, int*, int*, int*, double*, double*, int*);
extern void pardisoinit_(void*, int*, int*);
#define NAME "PARDISO"
typedef struct { void *pt[64]; int ip[64]; } solver;
static int call(solver *s, csr *a, int phase, double *b, double *x) {
  int one = 1, type = 11, zero = 0, e = 0; static __thread int perm;
  pardiso_(s->pt, &one, &one, &type, &phase, &a->n, a->Ax, a->Ap, a->Ai, &perm, &one, s->ip, &zero, b, x, &e); return e; }
static int analyse(solver *s, csr *a) {
  int type = 11; const char *o = getenv("P_ORDER"), *m = getenv("P_MATCH"), *r = getenv("P_REFINE");
  pardisoinit_(s->pt, &type, s->ip);
  s->ip[0] = 1; s->ip[1] = o ? atoi(o) : 2;            /* 0 minimum degree, 2 METIS */
  s->ip[7] = r ? atoi(r) : 0;                          /* refinement steps */
  s->ip[10] = s->ip[12] = m ? atoi(m) : 0;             /* scaling and matching */
  s->ip[34] = 1;                                       /* indices from 0 */
  return call(s, a, 11, NULL, NULL); }
static int factor(solver *s, csr *a) { return call(s, a, 22, NULL, NULL); }
/* P_RELEASE=1: give back the memory of the factors after each solution, and keep the analysis */
static int solve(solver *s, csr *a, double *b, double *x) {
  int e = call(s, a, 33, b, x); return e || !getenv("P_RELEASE") ? e : call(s, a, 0, b, x); }
#elif defined(MUMPS)
#include "dmumps_c.h"
#define NAME "MUMPS"
typedef struct { DMUMPS_STRUC_C d; int *ir, *jc; } solver;
static int analyse(solver *s, csr *a) {
  const char *o = getenv("M_ORDER"); DMUMPS_STRUC_C *d = &s->d;
  memset(d, 0, sizeof *d); d->par = 1; d->sym = 0; d->comm_fortran = -987654; d->job = -1; dmumps_c(d);
  s->ir = malloc(4L*a->nz); s->jc = malloc(4L*a->nz);
  for (int i = 0; i < a->n; i++) for (int k = a->Ap[i]; k < a->Ap[i+1]; k++) { s->ir[k] = i + 1; s->jc[k] = a->Ai[k] + 1; }
  d->n = a->n; d->nz = a->nz; d->irn = s->ir; d->jcn = s->jc; d->a = a->Ax;
  d->icntl[0] = d->icntl[1] = d->icntl[2] = -1; d->icntl[3] = 0;
  d->icntl[5] = 0; d->icntl[6] = o ? atoi(o) : 0; d->icntl[7] = 0;   /* 0 AMD, 5 METIS */
  d->job = 1; dmumps_c(d); return d->infog[0]; }
static int factor(solver *s, csr *a) { s->d.job = 2; dmumps_c(&s->d); return s->d.infog[0]; }
static int solve(solver *s, csr *a, double *b, double *x) {
  memcpy(x, b, 8L*a->n); s->d.rhs = x; s->d.job = 3; dmumps_c(&s->d); return s->d.infog[0]; }
#elif defined(SUPERLU)
#include "slu_ddefs.h"
#define NAME "SuperLU"
typedef struct { int *pc, *pr, *et, have; SuperMatrix A, L, U; superlu_options_t o; SuperLUStat_t st; GlobalLU_t g; } solver;
static int analyse(solver *s, csr *a) {
  set_default_options(&s->o); s->o.SymmetricMode = YES; s->o.DiagPivotThresh = 0.01; s->have = 0;
  s->pc = malloc(4L*a->n); s->pr = malloc(4L*a->n); s->et = malloc(4L*a->n); StatInit(&s->st);
  dCreate_CompCol_Matrix(&s->A, a->n, a->n, a->nz, a->Ax, a->Ai, a->Ap, SLU_NC, SLU_D, SLU_GE);
  get_perm_c(MMD_AT_PLUS_A, &s->A, s->pc); return 0; }
static int factor(solver *s, csr *a) {
  int info; SuperMatrix AC;
  if (s->have) { Destroy_SuperNode_Matrix(&s->L); Destroy_CompCol_Matrix(&s->U); }
  sp_preorder(&s->o, &s->A, s->pc, s->et, &AC);
  dgstrf(&s->o, &AC, sp_ienv(2), sp_ienv(1), s->et, NULL, 0, s->pc, s->pr, &s->L, &s->U, &s->g, &s->st, &info);
  Destroy_CompCol_Permuted(&AC); s->have = 1; return info; }
static int solve(solver *s, csr *a, double *b, double *x) {
  int info; SuperMatrix B; memcpy(x, b, 8L*a->n);
  dCreate_Dense_Matrix(&B, a->n, 1, x, a->n, SLU_DN, SLU_D, SLU_GE);
  dgstrs(TRANS, &s->L, &s->U, s->pc, s->pr, &B, &s->st, &info); Destroy_SuperMatrix_Store(&B); return info; }
#endif

static void work(int me, double secs, const char *name, shared *s) {
  int step = getenv("PIN") ? atoi(getenv("PIN")) : 2; cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(me*step, &cs);
  if (step) sched_setaffinity(0, sizeof cs, &cs);
  int h[6]; FILE *f = fopen(name, "rb"); csr a;
  if (!f || fread(h, 4, 6, f) != 6) { perror(name); exit(1); }
  int n = a.n = h[0], nz = a.nz = h[5];
  double *rhs = malloc(8L*n), *x = malloc(8L*n), *ref = malloc(8L*n); char *raw = malloc(16L*nz), sn[500];
  if (fread(rhs, 8, n, f) != (size_t)n || fread(raw, 16, nz, f) != (size_t)nz) exit(1);
  fclose(f); strcpy(sn, name); memcpy(strstr(sn, "/mat_l") + 1, "sol", 3);
  if (!(f = fopen(sn, "rb")) || fread(ref, 8, n, f) != (size_t)n) { perror(sn); exit(1); }
  fclose(f);
  a.Ap = calloc(n + 2, 4); a.Ai = malloc(4L*nz); a.Ax = malloc(8L*nz);
  #define R(k) (*(int*)(raw + 16L*(k)))
  #define C(k) (*(int*)(raw + 16L*(k) + 4))
  for (int k = 0; k < nz; k++) a.Ap[R(k)]++;
  for (int i = 0; i < n; i++) a.Ap[i+1] += a.Ap[i];
  int *end = malloc(4L*(n + 1)); memcpy(end, a.Ap, 4L*(n + 1));
  for (int k = 0; k < nz; k++) {                       /* insertion, columns increasing */
    int i = R(k) - 1, q = end[i]++; double v; memcpy(&v, raw + 16L*k + 8, 8);
    while (q > a.Ap[i] && a.Ai[q-1] > C(k) - 1) { a.Ai[q] = a.Ai[q-1]; a.Ax[q] = a.Ax[q-1]; q--; }
    a.Ai[q] = C(k) - 1; a.Ax[q] = v;
  }
  free(end); free(raw);
  solver *w = calloc(1, sizeof *w);
  double t = now(); int e;
  if ((e = analyse(w, &a))) { printf("analysis: error %d\n", e); exit(1); }
  s->sym[me] = now() - t; s->fac[me] = s->sol[me] = 0; int nr = 0;
  if ((e = factor(w, &a))) { printf("factorization: error %d\n", e); exit(1); }
  pthread_barrier_wait(&s->b); double t0 = now(), t1;
  do {
    t = now(); factor(w, &a); t1 = now(); solve(w, &a, rhs, x);
    s->fac[me] += t1 - t; t = now(); s->sol[me] += t - t1; nr++;
  } while (t - t0 < secs);
  s->rate[me] = nr/(t - t0); s->fac[me] /= nr; s->sol[me] /= nr;
  pthread_barrier_wait(&s->b);
  double d = 0, m = 0;
  for (int i = 0; i < n; i++) { d = fmax(d, fabs(x[i] - ref[i])); m = fmax(m, fabs(ref[i])); }
  s->err[me] = d/m; d = m = 0;
  for (int i = 0; i < n; i++) {
    double r = -rhs[i], c = fabs(rhs[i]);
    for (int k = a.Ap[i]; k < a.Ap[i+1]; k++) { r += a.Ax[k]*x[a.Ai[k]]; c += fabs(a.Ax[k]*x[a.Ai[k]]); }
    d = fmax(d, fabs(r)); m = fmax(m, c);
  }
  s->res[me] = d/m;
  struct rusage r; getrusage(RUSAGE_SELF, &r); s->gb[me] = r.ru_maxrss/1048576.0;
}

int main(int argc, char **argv) {
  if (argc < 5) { fprintf(stderr, "see the top of the source\n"); return 1; }
  omp_set_max_active_levels(1);
  int threads = argv[1][0] == 't', nw = atoi(argv[2]), nf = argc - 4; double secs = atof(argv[3]);
  shared *s = mmap(NULL, sizeof *s, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
  pthread_barrierattr_t a; pthread_barrierattr_init(&a);
  pthread_barrierattr_setpshared(&a, PTHREAD_PROCESS_SHARED); pthread_barrier_init(&s->b, &a, nw);
  if (threads) {
    #pragma omp parallel num_threads(nw)
    { int me = omp_get_thread_num(); work(me, secs, argv[4 + me % nf], s); }
  } else {
    for (int me = 0; me < nw; me++) if (fork() == 0) { work(me, secs, argv[4 + me % nf], s); fflush(stdout); _exit(0); }
    while (wait(NULL) > 0) ;
  }
  double r = 0, gb = 0, y = 0, fa = 0, so = 0, er = 0, rs = 0;
  for (int i = 0; i < nw; i++) {
    r += s->rate[i]; y += s->sym[i]/nw; fa += s->fac[i]/nw; so += s->sol[i]/nw; er = fmax(er, s->err[i]); rs = fmax(rs, s->res[i]);
    gb = threads ? s->gb[0] : gb + s->gb[i];
  }
  printf("%-8s %2d %s  analysis %5.2f s, factor %6.3f s, solve %6.3f s; all: %5.1f systems/s, peak %5.2f GB, error %.0e, residual %.0e\n",
         NAME, nw, threads ? "threads  " : "processes", y, fa, so, r, gb, er, rs);
  return 0;
}
