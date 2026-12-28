# Performance: present state

Measured on 2026-12-27 and 28 on an i9-13900H (6 fast and 8 slow cores, WSL2, 46 GB), gfortran 11.4 at `-O3`. Case: ITER, 300 x 600 x 60 surfaces, 2 general species, 1 step, `noplots`. History of the changes: c[378]-c[402] in `a_change.h`.

| Ranks x threads | Time | Memory, all ranks |
|---|---|---|
| **1 x 10** | **8.5-9.0 s** | **4.9 GB** |
| 2 x 5 | 9.3-9.6 s | 5.4 GB |
| 3 x 3 (9 cores) | 9.1-9.7 s | 5.7 GB |
| 10 x 1 | 10.9-11.5 s | 9.7 GB |
| for comparison: at the start of the audit, 3 ranks | 224 s | 20 GB |

All four give the same output. Use threads within a machine, and MPI ranks to go beyond it.

## Where the time goes (1 x 10, 8.3 s)

"Floor" is operations / 68 GF/s, the DGEMM rate of one fast core (`bench/peak.c`). With 10 threads some run on slow cores, so the floor is out of reach.

| Part | Mean per thread | All threads | Floor | Now / floor |
|---|---|---|---|---|
| LU factorization | 2.76 s | 27.6 core-s | 3.8 | 7 |
| Waiting for parts that use one thread | 1.50 | | | |
| Ordering of the LU, first step only | 0.84 | | not determined | |
| Power diagnostics, `diagimpd` and `diagcoef` | 0.97 | | not determined | |
| Fusion rates | 0.46 | | not determined | |
| Matrix assembly | 0.37 | | not determined | |
| Legendre moments of f | 0.26 | 2.6 | 1.0 | 2.5 |
| Triangular solves | 0.23 | | limited by memory | |
| Collision sums | 0.17 | 1.7 | 0.8 | 2.1 |
| Waiting for the slowest thread | 0.10 | | | |

- **One thread only:** reading and plots, setup of the meshes (`micxinit`, `micxinil`, 0.3 s), clearing of arrays (0.25 s), netCDF (0.15 s), field-line tracing, NBI Monte Carlo, `diaggnde`. Threads there gain little each.
- **One thread for the whole time step:** CQLP, `adimeth="enabled"`, `precond="ilut"`.
- **More threads than surfaces** in a rank are of no use.
- **Memory:** coefficients are stored for one surface per thread, unless an option needs them later (`ownalloc`). About 0.35 GB per rank are `f` and `f_`, which every rank needs complete.

## Sparse solvers

`bench/lu_solvers.c`, four matrices of test 3 at 300 x 600 (154,800 unknowns). All reach the same error against CQL3D's own solution. `lu_method` selects between PARDISO, UMFPACK and LAPACK.

| Solver | Analysis, 1 core | Factor, 1 core | Systems/s, 10 processes | Systems/s, 10 threads |
|---|---|---|---|---|
| **PARDISO, minimum degree (used)** | 0.07 s | **0.147 s** | 39.7 | **39.8** |
| PARDISO, METIS | 0.28 s | 0.177 s | | |
| UMFPACK, OpenBLAS 0.3.20 | 0.09 s | 0.235 s | 22.2 | 15.6 |
| UMFPACK, MKL | 0.08 s | 0.225 s | 22.6 | 22.7 |
| UMFPACK, BLIS | 0.09 s | 0.273 s | 19.3 | 18.7 |
| MUMPS, AMD | 0.04 s | 0.301 s | | |
| MUMPS, METIS | 2.50 s | 0.222 s | | |
| SuperLU | 0.02 s | 0.423 s | | |

- **OpenBLAS takes a global lock in every call.** With 10 threads an 8 x 8 `dgemm` runs at 0.25 GF/s, against 7.3 with 10 processes. From 64 x 64 on there is no difference.
- **PARDISO keeps about 110 MB of analysis per surface.** So there is one solver per thread, and only the ordering is stored for each surface.
- PETSc was not tested, since it calls these same solvers. For AMD processors see the next section.
- The 10-worker PARDISO rates are with MKL 2026.3, everything else with MKL 2023.

## AMD processor

Measured on 2026-12-28 on a Ryzen 9 5950X (16 cores, WSL2, 32 GB), gfortran 13.3, MKL 2026.3, OpenBLAS 0.3.26. One core ran at 5.24 GHz, above the standard boost, so overclocking (PBO) was probably on. Case: test 3 at 300 x 600 x 32 surfaces, 1 species, 2 steps. **Not comparable with the ITER times above.**

```bash
python3 audit/run_cases.py --exe ./xcql3d_mpi.wsl_gfortran --cases 3 --lrz 32 --set iy=300 --set jx=600 --np 1 --threads 8 --out DIR
```

| Solver | Ranks x threads | Time | LU factorization, mean per thread | Ordering, mean per thread | Memory, all ranks |
|---|---|---|---|---|---|
| PARDISO | 1 x 1 | 35.1 s | 15.2 s | 5.4 s | 1.6 GB |
| PARDISO | 1 x 2 | 21.3 s | 8.4 s | 2.7 s | 1.9 GB |
| PARDISO | 1 x 4 | 13.2-13.7 s | 4.1-4.3 s | 1.5-1.6 s | 2.5 GB |
| **PARDISO** | **1 x 8** | **9.9-10.1 s** | **2.2-2.3 s** | **1.2 s** | **3.7 GB** |
| PARDISO | 2 x 4 | 10.3-10.5 s | 2.3 s | 1.1 s | 4.2 GB |
| PARDISO | 8 x 1 | 11.0-11.2 s | 2.4 s | 1.0-1.1 s | 7.2 GB |
| UMFPACK | 1 x 8 | 10.7-10.8 s | 3.7-3.8 s | 0.5 s | 3.7 GB |

- **PARDISO gives correct results on AMD, and is still the faster solver, but by less than on Intel.** The regression tests pass (2 x 5). The output is the same for 1 x 1, 1 x 4, 1 x 8 and 2 x 4. With UMFPACK currents differ by up to 4e-5.
- **One factorization on one core:** PARDISO 0.24 s and UMFPACK 0.30 s, against 0.147 and 0.235 s on the i9. This is approximate: the AMD times are from the timers of the code, the others from `bench/lu_solvers.c`.
- **MKL uses `libmkl_def` here, not `libmkl_avx2`.** `MKL_ENABLE_INSTRUCTIONS`, `MKL_CBWR` and `MKL_DEBUG_CPU_TYPE` do not change that. A large `dgemm` still has full speed (70 GF/s, as with OpenBLAS), but one of 32 x 32 runs at 31 GF/s against 51. This is a likely reason for the slower LU, but not a proven one.
- **About 4.3 s of the 10 s** with 8 threads are in parts that use one thread, mostly the initialization. More than 8 cores were not measured.

### Sparse solvers and AOCL on the AMD processor

`bench/lu_solvers.c`, four matrices of test 3 at 300 x 600 (139,200 to 174,600 unknowns; 154,800 for one thread), Ryzen 9 5950X, 2 to 4 s for each number. AOCL-BLAS is 6.0.0, compiled by `build_aocl.sh`. All solutions have a residual at roundoff.

| Solver | Factor, 1 core | Systems/s, 8 threads | Systems/s, 16 threads |
|---|---|---|---|
| **PARDISO (MKL 2026.3), minimum degree** | **0.18 s** | **32-33** | **44** |
| UMFPACK, OpenBLAS | 0.28 s | 19-20 | 13 |
| UMFPACK, AOCL | 0.30 s | 20-21 | 27-28 |
| UMFPACK, AOCL, memory switches advised by AMD | 0.35-0.38 s | 18 | 26-27 |
| UMFPACK, MKL | 0.30 s | 20 | 29 |
| UMFPACK 7.14.1 compiled with `-O3 -march=native`, AOCL | 0.29 s | 21 | |
| UMFPACK, AOCL, large memory pages | 0.23-0.26 s | 24 | |
| ParU, AOCL | 0.41 s | 14 | |
| MUMPS 5.6.2, AOCL, large pages | 0.15 s (METIS) | **crashes**; with 8 processes 35 (AMD ordering) or 33 (METIS) | |

In CQL3D, same case as above but 10 steps, 1 rank, one run each. LU, ordering and solution are means per thread with 8 threads:

| Solver | 8 threads | 16 threads | 8 threads, large pages | LU | Ordering, analysis | Solution |
|---|---|---|---|---|---|---|
| PARDISO, OpenBLAS | 34.6 s | 29.3 s | 32.8 s | 11.5 s | 4.9 s | 0.7 s |
| PARDISO, AOCL | 34.5 s | 29.6 s | 33.2 s | 11.3 s | 4.8 s | 0.7 s |
| UMFPACK, OpenBLAS | 36.6 s | 41.8 s | 35.0 s | 18.1 s | 0.5 s | 1.4 s |
| **UMFPACK, AOCL (`BLAS=aocl`)** | **34.2 s** | **29.3 s** | **32.1 s** | 15.6 s | 0.5 s | 1.5 s |

- **UMFPACK with AOCL is as fast as PARDISO in a run**, though its LU is slower: PARDISO repeats part of the analysis for each surface in each step, because it is not kept. With 2 steps the times vary by up to 2 s from run to run, more than the solvers differ.
- **The BLAS is only a quarter of the time of UMFPACK** (0.067 of 0.29 s). The rest is its own work on small matrices, so no BLAS can make it much faster. Block size, scaling and front allocation change it by less than 3 %, and ordering with METIS is no better.
- **OpenBLAS is the worse choice with many threads.** Its lock costs little with 8 threads, but half of the speed with 16. An 8 x 8 `dgemm` runs at 11 GF/s with one thread, and at 0.11 GF/s in each of 16 (`bench/peak.c`, `./peak small`). AOCL and MKL: 7.6 and 5.3.
- **AMD advises other memory switches** for calls from many threads (pools off, own allocator on). With them each `dtrsm` takes about 2.5 us more, also with one thread.
- **MUMPS was not taken.** With 8 processes it is 6 % faster than PARDISO. Called by several threads at once it stops with an error or crashes (in `DMUMPS_LOAD_INIT`), and its sequential library cannot be in one program with a real MPI library.
- **Large memory pages:** `GLIBC_TUNABLES=glibc.malloc.hugetlb=1`. UMFPACK gives its memory back and asks for it again in each factorization, about 40,000 page faults; PARDISO has a tenth of that.

## Iterative solver
Test 3 with radial diffusion solved together with velocity space (`it3drv`), 200 x 300, 15 surfaces, 2 steps, measured with UMFPACK before there were threads:

| Preconditioner | Ranks | Time | Iterations per step |
|---|---|---|---|
| `ilut`, `gmres_tol=1e-5` | 1 (more do not help) | 58 s | |
| `ilut`, `gmres_tol=1e-7` | 1 | no convergence | |
| `lu` | 2 | 3.9 s | 9 |
| `lu` | 6 | 3.4 s | 9 |
| for comparison: `direct`, split transport | 6 | 3.5 s | |

The iterations do not depend on the number of ranks. `lu` keeps the factors of every surface, 110-135 MB each at 300 x 600.

## What is left

| # | Change | Gain in ITER | Remarks |
|---|---|---|---|
| 1 | Multifrontal LU written for this grid (two passing arms and a trapped one, times speed), with most work in DGEMM | I guess a factor of 2 on the LU, about 1.4 s | Postponed by the user. `bench/sparse_lu.py` counts operations for different orderings |
| 2 | Several threads for one surface | none on 10 cores | For machines with more cores than surfaces. PARDISO takes 0.147 s on 1 thread, 0.060 on 4, 0.052 on 10 |
| 3 | LU of an earlier step as preconditioner, also for `itsol` | none with 1 step | Saves most factorizations in runs with many steps, but needs memory for all factors |
| 4 | Power diagnostics | up to about 0.8 s | Loop order and vectorization, not studied |
| 5 | Parts that use one thread | up to about 1.3 s | Many small ones |
| 6 | Keep the analysis of PARDISO for each surface | little with 1 step. I guess 4 of 34.5 s in the AMD case with 10 steps | About 110 MB for each surface at 300 x 600 |

Single precision with refinement for the LU has not been tried.

## Limits of these measurements
One laptop, and for the AMD section one desktop with up to 8 of its 16 cores. No hardware counters. Two runs for each time in the first table and in the AMD table, there one for 1 and 2 threads. Operation counts come from formulas, which were checked by single-stepping (`bench/flopcount.c`).
