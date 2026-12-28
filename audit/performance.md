# Performance audit

All numbers were measured on 2026-12-27 and 28 on an i9-13900H (WSL2, 10 cores, 46 GB), gfortran 11.4 at `-O3`, with the timers of c[365]. "Core-seconds" are summed over ranks. Estimates are marked as such.

## Third round (2026-12-28, c[397]-c[402]): modules, threads, PARDISO

ITER case on 10 cores, two runs each. Conversion, checks and limits are in [shared_memory.md](shared_memory.md).

| Ranks x threads | Time | Memory, all ranks |
|---|---|---|
| second round, 10 ranks | 13.5-15 s | 12.0 GB |
| **1 x 10** | **8.5-9.0 s** | **4.9 GB** |
| 2 x 5 | 9.3-9.6 s | 5.4 GB |
| 3 x 3 (9 cores) | 9.1-9.7 s | 5.7 GB |
| 10 x 1 | 10.9-11.5 s | 9.7 GB |

- **PARDISO** takes 0.15 s for one LU at 300 x 600, UMFPACK 0.24 s.
- **Coefficients** are stored for one surface per thread, unless an option needs them later.
- **Left:** LU 2.9 s, ordering 0.8 s in the first step only, 1.2-1.7 s on one thread. The largest single item is still the LU; see "what is left" below.

## Second round (2026-12-27, c[390]-c[396]): memory, scaling, iterative solver

ITER case, 300 x 600, 60 surfaces, 2 species, gfortran with UMFPACK. Repeated runs differ by up to 2 s on 6 and 10 ranks.

| Ranks | Before: time, memory per rank | Now: time, memory per rank | Memory, all ranks |
|---|---|---|---|
| 3 | 32.6 s, 6.1 GB | 22.4 s, 2.0 GB | 6.0 GB |
| 6 | no faster than 3 ranks | 15 s, 1.4 GB | 8.6 GB |
| 10 | does not fit (60 GB) | 14 s, 1.2 GB | 12 GB |

"Before" is the state after the first round, measured again on the same day. What changed:
- **Each surface belongs to one rank** (`ownsurf.f`). Coefficients are neither sent nor stored elsewhere, and the power diagnostics are done once.
- **Memory only for options in use**, and Legendre tables only for own surfaces.
- **RF coefficient files**: each rank reads the planes of its own surfaces. So the files must be visible to all ranks.
- **Fusion-rate setup** (`sigsetup.f`) with the long loop inside: 10 times faster.

Mean time per rank now, on 6 ranks (14.9 s): LU 6.4 s, initialization 2.0, ordering 1.1, power diagnostics 1.0, barriers 0.9, everything else below 0.6 each. About 0.35 GB per rank are `f` and `f_`, which every rank needs.

### Iterative solver
Test 3 with radial diffusion solved together with velocity space (`it3drv`), 200 x 300, 15 surfaces, 2 steps:

| Preconditioner | Ranks | Time | Iterations per step |
|---|---|---|---|
| `ilut`, `gmres_tol=1e-5` | 1 (more do not help) | 58 s | |
| `ilut`, `gmres_tol=1e-7` | 1 | no convergence | |
| `lu` | 2 | 3.9 s | 9 |
| `lu` | 6 | 3.4 s | 9 |
| for comparison: `direct`, split transport | 6 | 3.5 s | |

The iterations do not depend on the number of ranks. `lu` keeps the factors of every surface, 110-135 MB each at 300 x 600.

### LU: what was tried, and what is left
On three matrices from the ITER run UMFPACK takes 0.18-0.22 s each when alone (10-13 GF/s), and about 0.3 s with 6 ranks at work. Block sizes 16 to 96, front allocation and aggressive absorption change this by less than 5%. METIS ordering needs 10% fewer operations but 20% more time, and 7 times the ordering time. Not tried:
- A multifrontal LU written for this grid (two passing arms and a trapped one, times speed), with most work in DGEMM. I guess a factor of 2 on the LU. Postponed by the user.
- Single precision with refinement. UMFPACK has no single-precision version, so it needs the item above.
- For runs with many steps: use the LU of an earlier step as preconditioner also for `itsol`. It saves most factorizations but needs the memory for all of them.

## First round (2026-12-27, c[378]-c[381])

Wall time of whole runs, in seconds. "Default" is a build without UMFPACK (OpenBLAS and the banded LU).

| Case, 300 x 600 | Ranks | Before | Default | With UMFPACK | Ratio |
|---|---|---|---|---|---|
| ITER, 60 surfaces, 2 species | 3 | 224 | 58 | 30 | 7.5x |
| Test 5, 30 surfaces, 2 species | 4 | 69.6 | | 19.2 | 3.6x |
| Test 3, 60 surfaces, 1 species | 4 | 78.1 | | 15.9 | 4.9x |

ITER kernels, in core-seconds (all ranks added). "Floor" is operations / 68 GF/s.

| Part | Before | Now | Ratio | Floor | Now / floor |
|---|---|---|---|---|---|
| Collision sums and bounce average | 113 | 1.3 | 86x | 0.8 | 1.6 |
| LU factorization, without ordering | 196 | 31 | 6.3x | 4.7 | 6.6 |
| LU ordering, once per surface | | 4.9 | | not determined | |
| Triangular solves | 8 | 2.1 | 4x | 0.05 | 42; limited by memory, bound not determined |
| Fusion rates in the time step | 15.4 | 1.3 | 12x | not determined | |
| Matrix assembly | 10 | 2.3 | 4x | not determined | |
| Reading the RF coefficient files (rank 0) | about 20 | about 3 | 7x | not determined | |

What changed: matrix products for the collision sums, Legendre moments and fusion rates (`cfpsumlm.f`, `cfplegm`, `sigv5d.f`); OpenBLAS; sparse LU (`lu_umfpack.f`); rank 0 does its share of the work; fast reader (`rdc_read.f`). All results agree with the references in the serial, gfortran MPI and ifx MPI builds, and the ITER distribution function agrees with the banded LU to 3e-11.

**What limited it then**
- **LU:** a third of the time. UMFPACK runs at 7-10 GF/s because most of its dense blocks are small. On the small regression grids it is slightly slower than the tuned banded LU.
- **Scaling:** 6 ranks take 30-38 s for ITER, no better than 3. Each rank still holds 6 GB (all surfaces), repeats the setup of the power diagnostics for every surface (`diagcoef`, `diagimpd`), and receives all coefficients.

The rest of this file is the audit as it was before all rounds. File names there are those of that time (`.f`).

## Summary

1. Two kernels take about 70% of the work of the ITER run: the banded LU and the collision sums.
2. **Collision sums: about 100x is available per core.** Written as matrix products they reach 63 GF/s, which is the floor, with the same result to 1.4e-15.
3. **LU: 100x is not available per core. The limit is about 54x.** A better elimination order needs 11.4 times fewer operations at full size. A stock sparse solver is already about 4x faster than the present code.
4. Rank 0 does no solver work and mostly waits. With 3 ranks, a third of the machine is idle.
5. Every rank holds full copies of the arrays: 6.7 GB per rank for ITER. That limits this machine to 6 ranks, so its 10 cores cannot all be used.
6. **Whole run:** my estimate is about 20x for ITER on this machine from items 1-3 of the list below plus faster input. Reaching 100x also needs initialization, fusion rates, assembly and diagnostics to be parallel and several times faster.

## Reference case: ITER (300 x 600 x 60, 2 general species, 1 step)

3 ranks (2 solve), `noplots`, input from `sample_data/iter_sn2` converted by `iter_input.py --duplicates`. Run time 227.7 s, 6.7 GB per rank. For comparison, the archived NERSC run took 93.8 s on 60 ranks.

| Part | Busiest rank, s | GF/s | Floor, core-s (now) | Distance from floor | Fix |
|---|---|---|---|---|---|
| Banded LU, `dgbtrf` | 98.9 | 14.4 | 3.6 (196) | 54x | sparse LU with a fill-reducing order |
| Collision sums, `cfpbavg` + `cfpsumm` | 56.7 | 0.8 / 2.2 | 1.1 (113) | 100x | matrix products |
| Initialization | 27.3 | | not determined | | see below |
| Fusion rates, `sigv` | 8.3 | | not determined | | |
| `impavnc0` outside its kernels | 5.1 | | 0 | | do not allocate and clear 1 GB per surface |
| Matrix assembly | 5.1 | | not determined | | assemble into sparse storage |
| Triangular solve, `dgbtrs` | 4.0 | 3.6 | 0.6 (8) | 13x | follows from the sparse LU |
| Power diagnostics, `diagimpd` + `diagcoef` | 4.8 | | not determined | | distribute by surface |
| Maxwellian background, `cfpmaxw` | 2.4 | | not determined | | |
| Rank 0 waiting to receive | 192 | | 0 | | let rank 0 solve too |

Floors use 68 GF/s (tuned DGEMM on one core) and 30 GB/s (triad). The LU floor uses the operation count of the best ordering. With the present ordering the floor is 41 core-s, 4.7x below today.

## Scaled regression tests (4 ranks, 3 solving, 1 step, 300 x 600)

| Seconds on the busiest rank | Test 5, 30 surfaces, 2 species | Test 3, 60 surfaces, 1 species |
|---|---|---|
| Run time | 69.6 | 78.1 |
| `dgbtrf` | 46.0 | 38.8 |
| Collision sums | off (`colmodl=1`) | 21.0 |
| Initialization | 7.8 | 3.2 |
| `impavnc0` remainder | 2.7 | 6.0 |
| Rank 0 waiting to receive | 57.7 | 71.6 |
| Memory per rank | 4.7 GB | 4.8 GB |

Test 5 at 300x600x60 was not run. RF kernels (`urfpack`, `urfb0`, `urfdamp1/2`) are at most 1% each of test 5 at full size, and 5% or less on small grids. I did not work out floors for them.

## Kernels

### Banded LU (`r8subs.f`, called from `impavnc0.f`)
Unblocked reference LAPACK/BLAS on one core. Matrices from test 3, solved in every order to the same answer (largest difference 8e-11):

| Grid (unknowns) | Band, Gflop | Minimum degree | Nested dissection | COLAMD | SuperLU time, factor + solve |
|---|---|---|---|---|---|
| 100 x 100 | 1x | 5.4x fewer | 4.2x | 2.0x | |
| 200 x 300 (51,600) | 3.12 | 7.0x | 7.2x | 2.1x | 0.10 + 0.004 s |
| 300 x 600 (154,800) | 20.9 | 11.4x | 8.6x | 2.6x | 0.36 + 0.013 s |

- The gain grows with the grid. Storage drops from 967 to 154 MB per matrix.
- SuperLU here ran at about 5 GF/s. A supernodal solver with tuned BLAS should do better, but I have not measured one.
- The pattern is the same every step, so the ordering and symbolic analysis can be done once per surface.
- Linking OpenBLAS alone gives 2x at 200x300 (33 against 17 GF/s) and is slower at 100x100 (6 against 17).
- Pivoting: tested with threshold 0.01 on test 3 matrices only. Check it on the trapped-passing rows of every test before switching.

### Collision sums (`cfpcoefn.f`, loops 360 and 410-460)
The loops run over `j` on arrays stored `(i,j)`, so every access is strided. They compute `sum over (l,m) of W(i,lm)*T(j,lm)`, which is a DGEMM. `bench/coll_floor.f90` compares both forms for one surface and species pair:

| iy x jx x lz | Present loops | Matrix products | Ratio |
|---|---|---|---|
| 300 x 600 x 60 | 454 ms | 9.5 ms (63 GF/s) | 48x |
| 100 x 300 x 32 | 18.5 ms | 0.9 ms | 20x |
| 100 x 150 x 30 | 8.1 ms | 0.5 ms | 16x |

The code gains about twice that in ITER, because the bounce average is repeated for each target species although only a constant factor changes. The symmetrization of the trapped region (loops 410-420) uses `abs` and `sign`. It is not in the benchmark and has to be shown equivalent first.

### Memory handling in `impavnc0.f`
`abd` (1.09 GB at 300x600) is allocated at line 43, cleared at 392 and 797, and freed on every call. The benchmark gives 0.19 s for the first clearing (page faults) and 0.06 s for the second.

### Initialization
In a 150x300x12 profile of test 5, 0.48 s of the 0.65 s spent in user code was the first call of `sigv` (fusion rates). The timer shows 1.77 s, so most of the time is outside user code, probably page faults from clearing new arrays. For ITER, rank 0 also reads two 1.4 GB text files. I did not time that separately. Test 5 without such files needs 7.8 s at the same velocity grid, so about 20 s is my estimate. A binary or netCDF file would remove most of it.

## MPI

Rank sweep, test 5 at 100x150x60, 2 steps: 8.1 s on 3 ranks, 6.2 on 5, 5.7 on 11, 14.8 on 20.

- **Rank 0** receives every surface and sends everything back to all ranks. Workers are ranks 1 to n-1 (`mpins_par.f`, `CMPIINSERT_MPIWORKER`).
- **Broadcasts.** After each step every rank gets `cal`...`cfl`, `eal`, `ebl` and more, about 2.4 GB per rank at ITER size. The reason is in the diagnostics: `diagimpd` spreads its 11 integrals over ranks by integral (`mpins_par.f:56`), and all ranks repeat `coefstup` to `coefwti` for every surface (`tdchief.f`, before `call diagimpd`). If the rank that solves a surface also does its diagnostics, only `f` and scalars need to move.
- **Barriers.** 20 ranks lose 36% of the time in barriers. That is more ranks than physical cores here.
- Measured rates for 100 MB arrays (`bench/bcast.c`), in GB/s of payload:

| Ranks | Broadcast | Gather | Allgather |
|---|---|---|---|
| 2 | 10.3 | 11.0 | 9.1 |
| 4 | 4.2 | 9.8 | 5.0 |
| 10 | 2.3 | 5.7 | 1.1 |
| 20 | 1.0 | 4.6 | 0.5 |

## Ranked list for the next phase

| # | Change | Saves in ITER (3 ranks, 224 s) | Risk |
|---|---|---|---|
| 1 | Sparse LU with fixed ordering; removes the 1 GB band matrix | about 75 s with a stock solver, up to 97 s | medium: new dependency, pivoting |
| 2 | Collision sums as matrix products | about 56 s | low to medium: symmetrization step |
| 3 | Rank 0 solves too; diagnostics by surface; drop the coefficient broadcasts | about a third of the solve time at 3 ranks, less at more ranks | medium: all `soln_method` and `ampfmod` paths use these blocks |
| 4 | OpenMP over surfaces, or distributed arrays, so all cores can be used | up to 3x here after 1-3 (10 cores instead of 3) | high: state is in common blocks |
| 5 | Read RF diffusion files in binary | about 20 s (estimate) | low |
| 6 | `sigv`, assembly, diagnostics: loop order and vectorization | up to about 20 s | low |

Results of items 1-3 will agree to roundoff, not bitwise. Use `compare_nc.py --tol` with the spread of the old code as the limit.

## Limits of these measurements
- One laptop, gfortran only for the profiles, no hardware counters. Operation counts come from formulas checked by single-stepping (`bench/flopcount.c`): within 3.5% for the collision kernels, 6-9% high for the LU on tiny grids.
- Orderings were tested on test 3 matrices, not on ITER matrices.
