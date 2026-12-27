/* Sparse LU (UMFPACK) against the banded LU, on matrices written by a CQL3D run.
 *   gcc -O3 -march=native umf_lu.c -I/usr/include/suitesparse -lumfpack -lopenblas -lm -o umf_lu
 *   OPENBLAS_NUM_THREADS=1 ./umf_lu mat_lNN_kK.bin sol_lNN_kK.bin [...]
 * The files are described in sparse_lu.py. The symbolic analysis is needed once
 * per surface (the pattern does not change), factor and solve at each step.
 * "diff" is the largest difference from the CQL3D solution, relative to the
 * largest element. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "umfpack.h"
extern void dgbtrf_(int*, int*, int*, int*, double*, int*, int*, int*);
extern void dgbtrs_(char*, int*, int*, int*, int*, double*, int*, int*, double*, int*, int*);
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9*t.tv_nsec; }
static double diff(int n, double *x, double *s) {
  double d = 0, m = 0;
  for (int i = 0; i < n; i++) { d = fmax(d, fabs(x[i] - s[i])); m = fmax(m, fabs(s[i])); }
  return d/m;
}
int main(int argc, char **argv) {
  for (int a = 1; a + 1 < argc; a += 2) {
    int h[6]; FILE *f = fopen(argv[a], "rb");
    if (!f || fread(h, 4, 6, f) != 6) { perror(argv[a]); return 1; }
    int n = h[0], ml = h[1], mu = h[2], nz = h[5];
    double *rhs = malloc(8L*n), *sol = malloc(8L*n), *x = malloc(8L*n), *v = malloc(8L*nz), *Ax = malloc(8L*nz);
    int *ti = malloc(4L*nz), *tj = malloc(4L*nz), *Ap = malloc(4L*(n + 1)), *Ai = malloc(4L*nz);
    if (fread(rhs, 8, n, f) != (size_t)n) return 1;
    for (int k = 0; k < nz; k++) {
      if (fread(ti + k, 4, 1, f) + fread(tj + k, 4, 1, f) + fread(v + k, 8, 1, f) != 3) return 1;
      ti[k]--; tj[k]--;
    }
    fclose(f); f = fopen(argv[a + 1], "rb");
    if (!f || fread(sol, 8, n, f) != (size_t)n) return 1;
    fclose(f);
    umfpack_di_triplet_to_col(n, n, nz, ti, tj, v, Ap, Ai, Ax, NULL);
    printf("%s n=%d ml=%d mu=%d nnz=%d\n", argv[a], n, ml, mu, Ap[n]);
    int ld = 2*ml + mu + 1, one = 1, info, *ip = malloc(4L*n); char N = 'N';
    double *ab = calloc((size_t)ld*n, 8);
    for (int k = 0; k < nz; k++) ab[(size_t)tj[k]*ld + ml + mu + ti[k] - tj[k]] += v[k];
    double t0 = now(); dgbtrf_(&n, &n, &ml, &mu, ab, &ld, ip, &info);
    double t1 = now(); memcpy(x, rhs, 8L*n); dgbtrs_(&N, &n, &ml, &mu, &one, ab, &ld, ip, x, &n, &info);
    double t2 = now();
    printf("  band LU            factor %7.4f solve %7.4f diff %.1e\n", t1 - t0, t2 - t1, diff(n, x, sol));
    free(ab);
    static const struct { const char *s; int strat, ord; } o[] = {
      {"auto", UMFPACK_STRATEGY_AUTO, UMFPACK_ORDERING_CHOLMOD},
      {"sym AMD", UMFPACK_STRATEGY_SYMMETRIC, UMFPACK_ORDERING_AMD},
      {"sym METIS", UMFPACK_STRATEGY_SYMMETRIC, UMFPACK_ORDERING_METIS},
      {"unsym COLAMD", UMFPACK_STRATEGY_UNSYMMETRIC, UMFPACK_ORDERING_AMD}};
    for (int k = 0; k < 4; k++) for (int ir = 0; ir < 2; ir++) {
      double c[UMFPACK_CONTROL], in[UMFPACK_INFO]; void *sy, *nu;
      umfpack_di_defaults(c); c[UMFPACK_STRATEGY] = o[k].strat; c[UMFPACK_ORDERING] = o[k].ord;
      c[UMFPACK_IRSTEP] = ir ? 2 : 0;
      t0 = now(); int e = umfpack_di_symbolic(n, n, Ap, Ai, Ax, &sy, c, in);
      t1 = now(); if (e >= 0) e = umfpack_di_numeric(Ap, Ai, Ax, sy, &nu, c, in);
      t2 = now(); if (e < 0) { printf("  %s: error %d\n", o[k].s, e); continue; }
      e = umfpack_di_solve(UMFPACK_A, Ap, Ai, Ax, x, rhs, nu, c, in);
      double t3 = now(), b = 0;
      for (int rep = 0; rep < 2; rep++) {              /* repeat: warm caches */
        umfpack_di_free_numeric(&nu); double q = now(); umfpack_di_numeric(Ap, Ai, Ax, sy, &nu, c, in); b = now() - q;
      }
      printf("  %-13s ir=%d symb %6.3f factor %7.4f (repeat %7.4f) solve %7.4f diff %.1e  %5.2f Gflop %5.1f GF/s nnz(LU) %.1fM\n",
        o[k].s, c[UMFPACK_IRSTEP] > 0 ? 2 : 0, t1 - t0, t2 - t1, b, t3 - t2, diff(n, x, sol), in[UMFPACK_FLOPS]*1e-9,
        in[UMFPACK_FLOPS]*1e-9/b, (in[UMFPACK_LNZ] + in[UMFPACK_UNZ])*1e-6);
      umfpack_di_free_numeric(&nu); umfpack_di_free_symbolic(&sy);
    }
    free(rhs); free(sol); free(x); free(v); free(Ax); free(ti); free(tj); free(Ap); free(Ai); free(ip);
  }
  return 0;
}
