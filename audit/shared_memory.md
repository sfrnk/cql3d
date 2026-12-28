# Fortran 90 modules and shared memory

Branch `f90-openmp`, started 2026-12-28 from `audit` at ad0cc79. Measured on an i9-13900H (10 cores, WSL2) with gfortran 11.4.

**Result:** done, see below. The rest of this file is the audit from before the conversion.

## What was done, 2026-12-28

The change log has the details, c[397]-c[402].

| Step | Check | Result |
|---|---|---|
| Free form, `implicit none` | compiled code of each file | the same |
| Data modules, one module per routine file, `mpi_m` | serial `.nc` files, all of `trial_runs.py` | bitwise identical, except for the bug fixes in c[397] |
| PARDISO | against LAPACK | same to roundoff |
| Threads in the time step, memory, threads elsewhere | 1 against 10 threads, 5 repeats | bitwise identical |
| All | regression tests, MPI build with 1 x 10 and 2 x 5 (ranks x threads) | passed |
| All | bounds checks, 4 threads | no errors |

**ITER on 10 cores**, two runs each:

| Ranks x threads | Time | Memory, all ranks |
|---|---|---|
| before, 10 ranks | 13.5-15 s | 12.0 GB |
| **1 x 10** | **8.5-9.0 s** | **4.9 GB** |
| 2 x 5 | 9.3-9.6 s | 5.4 GB |
| 3 x 3 (9 cores) | 9.1-9.7 s | 5.7 GB |
| 10 x 1 | 10.9-11.5 s | 9.7 GB |

The output of all four is the same for every variable. The estimate had been 5-7 GB and about 10 s.

- **Use threads within a machine**, and MPI ranks to go beyond it.
- **What limits it now:** 1.2-1.7 s of the run use one thread (reading and plots, setup of the meshes, clearing of arrays, netCDF), and the LU is about 35% of the time. More threads than surfaces per rank are of no use.
- **One thread only:** CQLP, `adimeth="enabled"`, and `precond="ilut"`.
- **Left out on purpose**, because the gain is small: `micxinit`/`micxinil` (0.3 s), clearing of arrays (0.25 s), `diaggnde`, netCDF. The statement functions in `advnce.h`, `trans.h` and `wpadvnc.h` stay as they are.

**Bug found on the way (c[401]):** with `pltprpp="enabled"` and more than one surface, plots changed the mesh that the knock-on source uses. After the first plot the source was wrong by factors of 2 to 3 for some surfaces, on rank 0 only. Earlier knock-on runs with these plots should be repeated.

**Not checked:**
- The Intel and Perlmutter makefiles since the conversion, and PARDISO on AMD processors.
- 133 routines that no trial run enters (`coverage.md`). Their compiled code was compared after the first step only; after that the compiler checked the calls.
- Threads in options without a trial run, except by `shared_writes.py`. It found all nine races that I put in as a test, but it works on text and can miss others.

## What has to change

| What | Count | Meaning |
|---|---|---|
| Fixed-form files / routines | 311 / 519, 100,600 lines | scripted conversion |
| Shared variables in `comm.h` and `name_decl.h` | 1,780, included by 251 files | become data modules |
| Circular dependencies between files | 4 groups of 2 to 5 files | one module per file works; one per name prefix does not |
| Routines under the surface solve | 105, about 7,600 statements | must become thread-safe |
| Shared variables they write | about 215, and 40 passed as arguments | mostly scratch or current-surface state: one copy per thread |
| Routines with a blanket `save` | 146, 31 of them under the solve | every local variable is shared between threads |
| MPI preprocessor comments | 962 in 93 files | replaced by code and one MPI module |

## Where threads help (ITER, 300 x 600, 60 surfaces, 2 species)

| Ranks | Time | Memory, all ranks | LU rate per core |
|---|---|---|---|
| 3 | 22 s | 6.0 GB | 9.9 GF/s |
| 6 | 15-16 s | 8.6 GB | 6.9 GF/s |
| 10 | 13.5-15 s | 12.0 GB | 6.0 GF/s |

- **Memory.** Each extra rank costs 0.86 GB. And 2.4 GB of coefficients (`cal`...`cfl`, `eal`, `ebl`, `scal`, `di`, `dj`, `fxsp`) are stored for all surfaces, but normally needed only while one surface is solved and diagnosed: 40 MB per thread.
- **Setup and waiting.** On 10 ranks, 2.8 s of setup is repeated by every rank, and 1.2 s is spent in barriers.
- **LU.** Threads do not make it faster by themselves. The solver does, see below.

## Sparse solver

`bench/lu_solvers.c`, four matrices of test 3 at 300 x 600 (154,800 unknowns). All solvers reach the same error against CQL3D's own solution.

| Solver | Analysis, 1 core | Factor, 1 core | Systems/s, 10 processes | Systems/s, 10 threads |
|---|---|---|---|---|
| UMFPACK, OpenBLAS 0.3.20 (before) | 0.09 s | 0.235 s | 22.2 | 15.6 |
| UMFPACK, MKL | 0.08 s | 0.225 s | 22.6 | 22.7 |
| UMFPACK, BLIS | 0.09 s | 0.273 s | 19.3 | 18.7 |
| PARDISO, METIS | 0.28 s | 0.177 s | | |
| **PARDISO, minimum degree** | 0.07 s | **0.147 s** | 39.7 | **39.8** |
| MUMPS, AMD | 0.04 s | 0.301 s | | |
| MUMPS, METIS | 2.50 s | 0.222 s | | |
| SuperLU | 0.02 s | 0.423 s | | |

- **OpenBLAS takes a global lock in every call.** With 10 threads an 8 x 8 `dgemm` runs at 0.25 GF/s, against 7.3 with 10 processes. From 64 x 64 on there is no difference.
- **PARDISO keeps about 110 MB of analysis per surface.** So: one solver per thread, and only the ordering stored for each surface. The rest of the analysis then takes 0.06 s, or 0.10 s with 10 threads. The result is bitwise the same with 1, 6 and 10 threads.
- **Several threads for one surface** work with PARDISO: 0.147 s on 1 thread, 0.060 on 4, 0.052 on 10.
- PETSc was not tested, since it calls these same solvers. PARDISO was not tested on AMD processors.
- The 10-worker PARDISO rates are with MKL 2026.3, everything else with MKL 2023.
