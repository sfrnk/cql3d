/* Per-core and all-core limits of this machine, for the floors in
   audit/performance.md.
   gcc -O3 -march=native -fopenmp peak.c -o peak -lopenblas -lm
   OPENBLAS_NUM_THREADS=1 ./peak [seconds per measurement, default 0.3]
   Each thread is pinned to one CPU and runs the serial kernel itself.
   ./peak small [seconds]: DGEMM (C-=A*B) and DTRSM (n x n, as in a sparse LU) of
   small matrices, called by 1, 8 and 16 threads at once: shows locks in the BLAS.
   Another BLAS: LD_PRELOAD=.../libblis.so. */
#define _GNU_SOURCE
#include <immintrin.h>
#include <omp.h>
#include <sched.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static double T = 0.3;
void dgemm_(char*, char*, int*, int*, int*, double*, double*, int*, double*, int*, double*, double*, int*);
static void pin(int c) { cpu_set_t s; CPU_ZERO(&s); CPU_SET(c, &s); sched_setaffinity(0, sizeof s, &s); }
static double fma_rate(void) {                 /* GF/s, registers only */
  __m256d x[10], a = _mm256_set1_pd(0.999999), b = _mm256_set1_pd(1e-6);
  for (int i = 0; i < 10; i++) x[i] = _mm256_set1_pd(1.0 + i);
  double t0 = omp_get_wtime(), t; long n = 0;
  do {
    for (int k = 0; k < 100000; k++) {
#pragma GCC unroll 10
      for (int i = 0; i < 10; i++) x[i] = _mm256_fmadd_pd(x[i], a, b);
    }
    n += 100000; t = omp_get_wtime() - t0;
  } while (t < T);
  double s[4], sum = 0;
  for (int i = 0; i < 10; i++) { _mm256_storeu_pd(s, x[i]); sum += s[0]; }
  if (sum == 1.2345) puts("");
  return n * 80.0 / t / 1e9;
}
static double gemm_rate(void) {
  int n = 384; double one = 1, *a = aligned_alloc(64, 3L * n * n * 8);
  for (long i = 0; i < 3L * n * n; i++) a[i] = 1e-3 * (i % 7);
  double t0 = omp_get_wtime(), t; int k = 0;
  do { dgemm_("N", "N", &n, &n, &n, &one, a, &n, a + n * n, &n, &one, a + 2 * n * n, &n); k++; t = omp_get_wtime() - t0; } while (t < T);
  free(a); return 2.0 * n * n * n * k / t / 1e9;
}
static double triad_rate(void) {               /* GB/s, 24 bytes counted per point */
  long n = 4000000; double *a = aligned_alloc(64, 3 * n * 8), *b = a + n, *c = b + n;
  for (long i = 0; i < 3 * n; i++) a[i] = i;
#pragma omp barrier
  double t0 = omp_get_wtime(), t; int k = 0;
  do { double s = 0.5 + k; for (long i = 0; i < n; i++) a[i] = b[i] + s * c[i]; k++; t = omp_get_wtime() - t0; } while (t < T);
  if (a[5] == 1.2345) puts("");
  free(a); return 24.0 * n * k / t / 1e9;
}
void dtrsm_(char*, char*, char*, char*, int*, int*, double*, double*, int*, double*, int*);
static double small_rate(int n, int trsm) {      /* GF/s of one thread */
  int ld = 256, nr; double one = 1, neg = -1, *a = aligned_alloc(64, 3L * ld * ld * 8), *b = a + ld * ld, *c = b + ld * ld;
  for (int i = 0; i < 3 * ld * ld; i++) a[i] = 1e-6 * (i % 7);
  for (int i = 0; i < ld; i++) a[i * (ld + 1)] = 1;
  nr = 1 + 200000 / (n * n * n);
#pragma omp barrier
  double t0 = omp_get_wtime(), t; long k = 0;
  do {
    for (int r = 0; r < nr; r++)
      if (trsm) dtrsm_("L", "L", "N", "U", &n, &n, &one, a, &ld, b, &ld);
      else dgemm_("N", "N", &n, &n, &n, &neg, a, &ld, b, &ld, &one, c, &ld);
    k += nr; t = omp_get_wtime() - t0;
  } while (t < T);
  free(a); return (trsm ? 1.0 : 2.0) * n * n * n * k / t / 1e9;
}
static int small(void) {
  int ns[] = {8, 16, 32, 64, 128, 200}, nt[] = {1, 8, 16};
  printf("GF/s of each thread          n = ");
  for (int q = 0; q < 6; q++) printf("%7d", ns[q]);
  for (int trsm = 0; trsm < 2; trsm++) for (int j = 0; j < 3; j++) {
    printf("\n%s, %2d threads at once      ", trsm ? "DTRSM" : "DGEMM", nt[j]);
    for (int q = 0; q < 6; q++) {
      double g = 0;
#pragma omp parallel num_threads(nt[j]) reduction(+:g)
      { pin(2 * omp_get_thread_num()); g = small_rate(ns[q], trsm); }
      printf("%7.2f", g / nt[j]); fflush(stdout);
    }
  }
  puts(""); return 0;
}
int main(int c, char **v) {
  if (c > 1 && !strcmp(v[1], "small")) { T = c > 2 ? atof(v[2]) : 0.2; return small(); }
  if (c > 1) T = atof(v[1]);
  int nc = sched_getaffinity(0, 0, 0), np = omp_get_num_procs(); (void)nc;
  printf("one CPU at a time\ncpu  FMA GF/s  DGEMM GF/s  triad GB/s\n");
  for (int i = 0; i < np; i++) { pin(i); printf("%3d %9.1f %11.1f %11.1f\n", i, fma_rate(), gemm_rate(), triad_rate()); }
  printf("n processes at once (even CPUs first): sum over processes\n  n  FMA GF/s  DGEMM GF/s  triad GB/s  slowest DGEMM\n");
  int ns[] = {1, 2, 4, 6, 8, 10, 14, 19, 20};
  for (int q = 0; q < 9 && ns[q] <= np; q++) {
    int n = ns[q]; double f = 0, g = 0, s = 0, lo = 1e9;
#pragma omp parallel num_threads(n) reduction(+:f,g,s) reduction(min:lo)
    { int i = omp_get_thread_num(), h = np / 2; pin(i < h ? 2 * i : 2 * (i - h) + 1);
#pragma omp barrier
      f = fma_rate();
#pragma omp barrier
      g = gemm_rate(); lo = g;
#pragma omp barrier
      s = triad_rate(); }
    printf("%3d %9.1f %11.1f %11.1f %14.1f\n", n, f, g, s, lo);
  }
  return 0;
}
