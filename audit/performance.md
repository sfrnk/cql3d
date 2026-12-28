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
- PETSc was not tested, since it calls these same solvers. PARDISO was not tested on AMD processors.
- The 10-worker PARDISO rates are with MKL 2026.3, everything else with MKL 2023.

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

Single precision with refinement for the LU has not been tried.

## Limits of these measurements
One laptop, no hardware counters. Two runs for each time in the first table. Operation counts come from formulas, which were checked by single-stepping (`bench/flopcount.c`).
