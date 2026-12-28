# Performance: present state

Measured on 2026-12-28 on an i9-13900H (6 fast and 8 slow cores, WSL2, 46 GB), gfortran 11.4 at `-O3`. Case: ITER, 300 x 600 x 60 surfaces, 2 general species, 1 step, `noplots`, `lu_method="grid"`, binary RF coefficient files. History of the changes: c[378]-c[410] in `a_change.h`.

| Ranks x threads | Time | Memory, all ranks |
|---|---|---|
| **1 x 10** | **4.0-4.4 s** | **3.9 GB** |
| 1 x 10, RF coefficients from text files | 4.3-4.5 s | 3.9 GB |
| 2 x 5 | 4.2 s | 4.4 GB |
| 3 x 3 (9 cores) | 4.5-4.7 s | 4.6 GB |
| 10 x 1 | 5.8-5.9 s | 8.6 GB |
| for comparison: on the morning of 2026-12-28, 1 x 10 | 8.0-8.3 s | 4.9 GB |
| for comparison: at the start of the audit, 3 ranks | 224 s | 20 GB |

1 x 10 and 10 x 1 give the same output. Use threads within a machine, and MPI ranks to go beyond it. The first run after other work can take 1 s longer.

## Where the time goes (1 x 10, 4.1 s)

"Before" is the state of the morning of 2026-12-28.

| Part | Mean per thread | Before | Change |
|---|---|---|---|
| LU factorization | 1.57 s | 2.76 s | `lu_grid.f90`, c[405] |
| Waiting for parts that use one thread | 0.79 | 1.50 | c[404], c[407] |
| Ordering of the LU, first step only | 0.23 | 0.84 | c[405] |
| Power diagnostics, `diagimpd` and `diagcoef` | 0.34 | 0.97 | c[406] |
| Triangular solves | 0.19 | 0.23 | |
| Collision sums | 0.18 | 0.17 | |
| Matrix assembly | 0.15 | 0.37 | c[408] |
| Maxwellian background | 0.13 | 0.16 | c[408] |
| Legendre moments of f | 0.10 | 0.26 | c[409] |
| Waiting for the slowest thread | 0.08 | 0.10 | |
| Fusion rates | 0.06 | 0.46 | c[409] |

- **One thread only:** netCDF output (0.16 s, 184 MB written once), clearing of arrays that is not divided, field-line tracing, NBI Monte Carlo, `diaggnde`. Reading the RF coefficients (0.26 s) and `sigsetup` (0.11 s) use all threads.
- **One thread for the whole time step:** CQLP, `adimeth="enabled"`, `precond="ilut"`.
- **More threads than surfaces** in a rank are of no use.
- **Memory:** coefficients are stored for one surface per thread, unless an option needs them later (`ownalloc`). About 0.35 GB per rank are `f` and `f_`, which every rank needs complete.

## Sparse solvers
The code has two LU solvers: `lu_method="grid"` (`lu_grid.f90`, the default of the MPI build) and `"lapack"` (banded, the original one). PARDISO and UMFPACK were used before `grid`, and were removed on 2026-12-28 (c[410]), since `grid` is faster and needs no library. On the ITER matrices, with ordering and solution, `grid` took 1.8 s and PARDISO 3.9 s (1 x 10). The last commit that has them is caf3c81, with the benchmark `bench/lu_solvers.c` for this table (test 3 at 300 x 600, 154,800 unknowns):

| Solver | Analysis, 1 core | Factor, 1 core | Systems/s, 10 processes | Systems/s, 10 threads |
|---|---|---|---|---|
| **PARDISO, minimum degree** | 0.07 s | **0.147 s** | 39.7 | **39.8** |
| PARDISO, METIS | 0.28 s | 0.177 s | | |
| UMFPACK, OpenBLAS 0.3.20 | 0.09 s | 0.235 s | 22.2 | 15.6 |
| UMFPACK, MKL | 0.08 s | 0.225 s | 22.6 | 22.7 |
| UMFPACK, BLIS | 0.09 s | 0.273 s | 19.3 | 18.7 |
| MUMPS, AMD | 0.04 s | 0.301 s | | |
| MUMPS, METIS | 2.50 s | 0.222 s | | |
| SuperLU | 0.02 s | 0.423 s | | |

- **No single precision in the LU**, also not with refinement (decision of the user, 2026-12-28): the distribution spans too many decades.
- **Judge a solver by `f` point by point** (`bench/lu_accuracy.f90`). In test 5, below 1e-20 of the maximum, `f` from PARDISO had errors of up to 100% and more; `grid` agrees with LAPACK to 2e-6. A largest-element norm does not show this.
- **The CQLP trial run is ill-conditioned:** PARDISO and LAPACK already differ by 0.7% in `f` and 8% in currents.
- **OpenBLAS takes a global lock in every call.** With 10 threads an 8 x 8 `dgemm` runs at 0.25 GF/s, against 7.3 with 10 processes. From 64 x 64 on there is no difference.
- PETSc was not tested, since it calls these same solvers.
- The 10-worker PARDISO rates are with MKL 2026.3, everything else with MKL 2023.

## AMD processor
**`grid` has not been measured on AMD.** What follows was measured on 2026-12-28 with PARDISO and UMFPACK, which are no longer in the code. Their tables are in git: `git show 6b71deb:audit/performance.md`. Machine: Ryzen 9 5950X (16 cores, WSL2, 32 GB), gfortran 13.3, OpenBLAS 0.3.26, AOCL 6.0.0 compiled by `build_aocl.sh`. Case for a new measurement:

```bash
python3 audit/run_cases.py --exe ./xcql3d_mpi.wsl_gfortran --cases 3 --lrz 32 --set iy=300 --set jx=600 --np 1 --threads 8 --out DIR
```

- **OpenBLAS is the worse choice with many threads.** Its lock costs little with 8 threads, but took half of the speed of UMFPACK with 16. An 8 x 8 `dgemm` runs at 11 GF/s with one thread, and at 0.11 GF/s in each of 16 (`bench/peak.c`, `./peak small`). AOCL: 7.6. `grid` calls the library only for blocks from 48 x 48 on, so it should depend less on this.
- **AMD advises other memory switches** for calls from many threads (pools off, own allocator on). With them each `dtrsm` takes about 2.5 us more, also with one thread.
- **Large memory pages,** `GLIBC_TUNABLES=glibc.malloc.hugetlb=1`, saved 4 to 6% of the time.
- **MKL uses `libmkl_def` here, not `libmkl_avx2`,** and no setting changes that. A `dgemm` of 32 x 32 runs at 31 GF/s against 51 with OpenBLAS.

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

### `it3drv` on large grids (2026-12-28)

1 rank x 10 threads, i9-13900H, `gmres_tol=1e-5`. GMRES time in s, before and after c[413], timed alternately. D is the radial diffusion coefficient.

| Case | Iterations per step | Before | After | Whole run, after |
|---|---|---|---|---|
| Test 3i, 300 x 600 x 32, 2 steps, D = 1 m2/s | 12 | 5.2, 5.8 | 3.4, 3.8 | 9.3, 9.8 |
| Test 7i, 100 x 300 x 30, 3 steps, D = 100 m2/s | 42-49 | 6.6, 6.7 | 4.6, 4.6 | 5.7, 5.8 |
| Same with 50 surfaces | 73-78 | 17.3 | 11.8 | 13.6 |

- **Memory speed is the limit** on this machine: 5 threads take 3.7 s in the first case, 10 threads 3.2 s. Several threads for one surface would not help here.
- **The iterations grow with the number of surfaces and with D.** The slow parts of the error are smooth along the radius, which the red-black order over surfaces handles badly.

Iterations for a true error of 1e-5 in `f`, with the matrices of the code written to files and other preconditioners tried in Python:

| Preconditioner | 32 surfaces, D = 1 | D = 10 | D = 100 | 60 surfaces, D = 1 |
|---|---|---|---|---|
| Red-black (in the code) | 12 | 21 | 46 | 22 |
| **Coarser radial grids** | 4 | 4 | 5 | 4 |
| Red-black with a small system for functions smooth in speed and pitch angle | 6 | 17 | none | 11, none for 1e-7 |

- Solving along the radius for each speed and pitch angle first does not help: 48 instead of 42 iterations with D = 100 and 30 surfaces (by the residual).
- Coarser grids need three times the LU solves per iteration, and twice the LU memory: 3.5 GB more at 300 x 600 x 32. They pay off above about 15 iterations with red-black.
- Judge a preconditioner by the true error. The residual is measured after the preconditioner, so some look better by it than they are.
- **Coarser grids are not in the code, by decision of the user (2026-12-28):** diffusion that strong is an edge case.
- **Large time steps have the same effect as strong diffusion,** because D times the time step counts. Test 5 with 32 surfaces, D = 1 m2/s and steps of 1 s needs 50 to 100 iterations at `gmres_tol=1e-5`, and up to 245 at 1e-10.
- The stopping rule by the error (c[419]) adds about one iteration: 8 to 12% of the GMRES time in the first two cases above.

ITER, 300 x 600 x 60, two species, D = 1 m2/s, 3 steps of 5 ms, 1 rank x 10 threads:

| Transport | Whole run | GMRES | Iterations | Memory |
|---|---|---|---|---|
| `it3drv` | 39 s | 26.5 s | 15-16 for each species and step, one LU for all steps | 28 GB |
| split, `direct` | 14 s | | | 5.6 GB |

A new LU takes the time of 2 to 5 iterations (15 surfaces of 200 x 300: 2; 32 of 300 x 600: 5). The rule in c[417] uses 4.

Tried and dropped: a better start for GMRES, by adding the best multiple of the change of `f` in the step before. It costs one iteration and saves none in test 3i (12 steps, 8 instead of 7 iterations), and at most 4 of 49 in test 7i with 30 surfaces.

## What is left

Nothing large that is simple. The LU is 38% of the time.

| # | Change | Gain in ITER | Remarks |
|---|---|---|---|
| 1 | LU of an earlier step as preconditioner, also for `itsol` | none with 1 step | Saves most factorizations in runs with many steps, but needs memory for all factors |
| 2 | Several threads for one surface | none on 10 cores | For machines with more cores than surfaces, and faster memory |
| 3 | Plots | none with `noplots` | Not studied. Up to 7.8 s in the log of the 2023 ITER run |
| 4 | Assembled coefficients straight into the fronts of `lu_grid` | not measured, at most a part of the 0.15 s | Saves the sparse format in between |

Tried and dropped: keeping the coefficients of the solve for the power diagnostics (at most 0.11 s, for 25 MB per species and thread), and faster netCDF output (it is written once, without extra copies).

## Limits of these measurements
One laptop, and for the AMD section one desktop with up to 8 of its 16 cores. No hardware counters. Two or more runs for each time in the first table and in the AMD table, there one for 1 and 2 threads. Operation counts come from formulas, which were checked by single-stepping (`bench/flopcount.c`).
