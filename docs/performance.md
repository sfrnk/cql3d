# Performance: present state

Measured on 2026-12-28 on an i9-13900H (6 fast and 8 slow cores, WSL2, 46 GB), gfortran 11.4 at `-O3`. Case: ITER, 300 x 600 x 60 surfaces, 2 general species, 1 step, `noplots`, `lu_method="grid"`, binary RF coefficient files. History of the changes: c[378]-c[423] in `a_change.h`.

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

**The solver and transport work after this table, c[411]-c[423], did not change these times.** In the evening of 2026-12-28 the version of the table (d42e291) and c[423] were run in turn, four times each, 1 x 10, with text files: 4.46-4.62 s and 4.45-4.72 s by the timers in the code. The machine was slightly slower then than when the table was made.

**With radial transport** (`it3drv`) the best layout is the same. `layout_scan.py`, test 3 at 300 x 600 x 32 surfaces, D = 1 m2/s, 2 steps, c[423]:

| Ranks x threads | Time steps | GMRES | Whole run | Memory, all ranks | Runs |
|---|---|---|---|---|---|
| **1 x 10** | 3.9 s | 1.8 s | 7.2 s | 8.5 GB | 2 |
| 2 x 5 | 4.1 s | 1.9 s | 7.4 s | 9.6 GB | 2 |
| 1 x 5 | 5.0 s | 2.1 s | 8.1 s | 7.9 GB | 1 |
| 5 x 2 | 5.6 s | 2.7 s | 9.8 s | 12.9 GB | 1 |
| 10 x 1 | 9.0 s | 3.1 s | 15.0 s | 18.5 GB | 1 |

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

- **One thread only:** netCDF output (0.16 s, 184 MB written once), clearing of arrays that is not divided, field-line tracing, `diaggnde`. Reading the RF coefficients (0.26 s) and `sigsetup` (0.11 s) use all threads.
- **Neutral beams** use all ranks and threads since c[443]. NSTX-like case, 250,000 particles, both calls: 0.97 s before, now 0.48 s (1 x 1), 0.10 s (1 x 10), 0.11 s (2 x 5). `-Ofast` would gain about 5% more for these routines; not used.
- **One thread for the whole time step:** CQLP, `adimeth="enabled"`.
- **More threads than surfaces** in a rank are of no use.
- **Memory:** coefficients are stored for one surface per thread, unless an option needs them later (`ownalloc`). About 0.35 GB per rank are `f` and `f_`, which every rank needs complete.

## Perlmutter, one CPU node
The settings to use are in [perlmutter.md](perlmutter.md); this section has the measurements behind them.

Measured on 2026-12-29 (c[457]-c[459]) with `BUILD=perlmutter-gnu`: gfortran 14.3 at `-O3`, OpenBLAS 0.3.34. A node has two EPYC 7763 with 128 cores: 8 NUMA domains of 16 cores, and an L3 cache for each 8 cores. Versions to be compared ran in turn, one at a time. Times are medians of the whole run by the timers in the code; starting the run takes 2-3 s more.

**One rank with one thread for each surface is the fastest,** for all cases tried: `srun -n 1 -c 256 --cpu-bind=cores`, `OMP_NUM_THREADS=` number of surfaces, `OMP_PLACES=cores`, `OMP_PROC_BIND=spread`, as in `make/perlmutter/perl_batchscript_mpi_gnu`. One rank for each NUMA domain, which one would expect to suit the memory, is slower.

ITER, 1 step, 4 runs each:

| Ranks x threads | Whole run | Memory, all ranks |
|---|---|---|
| **1 x 60** | **3.2 s** | 15 GB |
| 1 x 32 | 3.1 s | 9 GB |
| 2 x 30 | 3.3 s | 16 GB |
| 4 x 15 | 3.9 s | 17 GB |
| 8 x 8 | 4.1 s | 19 GB |
| 8 x 4 | 4.6 s | 13 GB |
| 16 x 4 | 5.4 s | 24 GB |
| 32 x 2, one run | 14.4 s | |
| 128 x 1, the old batch script, one run | 47.7 s | 85 GB |

ITER is over after one step, and 1 x 32 is as fast only because reading and output take most of the time: the step takes 0.45 s with 60 threads and 0.67 s with 32.

Test 3 at 300 x 600, 2 steps, `iactst="enabled"`, whole run (4 runs each for 24 surfaces, 3 and 2 for 60):

| Surfaces | Solver | One rank, a thread for each surface | 2 ranks | 8 ranks |
|---|---|---|---|---|
| 24 | `direct` | **3.7 s** (1 x 24) | 3.9 s (2 x 12) | 4.6 s (8 x 3) |
| 24 | `it3drv` | **4.6 s** (1 x 24) | 4.9 s (2 x 12) | 6.5 s (8 x 3) |
| 60 | `direct` | **5.4 s** (1 x 60) | 5.7 s (2 x 30) | 6.7 s (8 x 8) |
| 60 | `it3drv` | 6.6 s (1 x 60) | 6.5 s (2 x 30) | 8.0 s (8 x 8) |

- **More ranks are slower** because the others wait while rank 0 writes, each rank repeats the setup, and opening files on Lustre takes up to 0.9 s with several ranks.
- **Binding:** with `OMP_PROC_BIND=close` (threads packed in neighboring caches) the part without output took 16-27% longer. Huge pages, `--mem-bind=local`, and no binding at all make no difference beyond the scatter for one rank. Interleaved memory (`numactl --interleave=all`) gained 5% in test 3 with 60 surfaces, within the scatter, and nothing in ITER or with 24 surfaces.
- **`iactst="enabled"`** is a check for debugging, and is on in several of the test inputs. In runs with radial transport it takes 0.46 s per step with 60 surfaces and 0.17 s with 24, on one thread. Leave it off otherwise.
- **RF files on scratch:** the first read of the two binary files (1.2 GB) takes 0.4 s longer than later ones, once 4 s. Striping (`lfs setstripe`) makes no difference.

**BLAS: not LibSci.** LU factorizations in LibSci 26.03 are not safe when several threads call them at the same time, which is what the code does. Of 240 factorizations with 8 threads, 135 (`dgetrf`) and 203 (`dgbtrf`) were wrong, also with the version without threads of its own; tests 3i and 7i crashed. It shows only with `lu_method="lapack"` and with the coarse solution of `it3drv`. OpenBLAS (`make/build_openblas.sh`) had no error with 8 and 16 threads, and passes all tests. AOCL had none in that test either, but its LAPACK starts threads of its own, and test 3i crashed with 8 and 10 threads. OpenBLAS and AOCL are equally fast (ITER 3.3 and 3.1 s, within the scatter).

**Several threads for one surface in the LU** were tried, since 104 cores have no surface with 24 of them: `lu_grid` gives the independent parts of the grid to threads that wait (OpenMP tasks). Results are the same, bit by bit. The LU alone, 154,800 unknowns:

| Surfaces at a time | 1 thread each | 2 | 4 | 5 | 8 | 16 |
|---|---|---|---|---|---|---|
| 1 | 104 ms | 72 | 57 | | 48 | 46 |
| 8 | 114 ms | 111 | 68 | | 55 | 52 |
| 16 | 117 ms | 118 | 76 | | 64 | |
| 24 | 135 ms | 124 | 85 | 80 | | |

It stops at about a factor of 2, because the last fronts are done by one thread; dividing these too was slower. The LU is only a part of a step, so runs gain less. Test 3 with 12 steps, 2 to 3 runs each, `iactst="disabled"`:

| Surfaces | Threads | Without output | Whole run |
|---|---|---|---|
| 8 | 8, now 32 | 4.57 -> 3.47 s (-24%) | 8.7 -> 7.5 s |
| 24 | 24, now 48 | 5.67 -> 5.14 s (-9%) | 8.8 -> 8.5 s |
| 60 | 60 | 9.12 -> 8.93 s | 14.0 -> 13.7 s |

This is not in the code: the gain is too small for about 124 more lines in `lu_grid.f90` (decided on 2026-12-29).

## Sparse solvers
The code has two LU solvers: `lu_method="grid"` (`lu_grid.f90`, the default of the MPI build) and `"lapack"` (banded, the original one). PARDISO and UMFPACK were used before `grid`, and were removed on 2026-12-28 (c[410]), since `grid` is faster and needs no library. On the ITER matrices, with ordering and solution, `grid` took 1.8 s and PARDISO 3.9 s (1 x 10). The last commit that has them is 0657d55, with the benchmark `bench/lu_solvers.c` for this table (test 3 at 300 x 600, 154,800 unknowns):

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
Measured on 2026-12-29 with c[441] and c[442] (same results, bit by bit) on a Ryzen 9 5950X (Zen 3, 16 cores, WSL2, 31 GB), gfortran 13.3 at `-O3 -march=native`, OpenBLAS 0.3.26. **All times are with the flags of `BUILD=mpi`, except where `-flto` (link-time optimization) is given.** The builds do not use `-flto`. Nothing else was running, and versions to be compared ran in turn. Times are by the timers in the code, as smallest / median / largest; the whole run takes 0.5 s longer in ITER and 1 to 2 s longer in test 3. Single runs of ITER scatter by 3%, and two series with the same executable differ by 1 to 5%.

**ITER**, the case of the first table, 4 runs each:

| Ranks x threads | Time | LU | Memory, all ranks |
|---|---|---|---|
| 1 x 4 | 6.1 / 6.2 / 6.3 s | 2.4 s | 2.4 GB |
| 1 x 8 | 4.8 / 4.9 / 5.0 s | 1.6 s | 3.3 GB |
| **1 x 10** | **4.5 / 4.5 / 4.6 s** | **1.4 s** | **3.8 GB** |
| 1 x 12 | 4.5 / 4.6 / 4.8 s | 1.3 s | 4.3 GB |
| 1 x 16 | 4.6 / 5.0 / 5.2 s | 1.3 s | 5.3 GB |
| 2 x 8 | 5.0 / 5.3 / 5.5 s | | 5.8 GB |
| 4 x 4 | 5.3 / 5.5 / 5.5 s | | 6.8 GB |
| 16 x 1 | 6.7 / 6.8 / 7.0 s | | 13.1 GB |

- **The best layout is the same as on the laptop, 1 x 10,** and nearly as fast: 4.45 s is the median of 42 runs over the day, against 4.0-4.4 s there.
- **Memory speed is the limit.** One LU takes 122 ms with 8 threads at work and 196 ms with 16. More than 10 to 12 threads gain nothing.
- RF coefficients from text files take 0.5 s more (3 runs each, with `-flto`).
- The input was made from the files of TORIC (`handoff.md`, "Not in git"). The RF power is 8.948 MW, against 8.95 MW in `examples/README.md`.

**Test 3** at 300 x 600 x 32 surfaces, 1 species, 10 steps, 1 rank, 4 runs each, all on the same day:

```bash
python3 python/dev/run_cases.py --exe exec/xcql3d_mpi --cases 3 --lrz 32 --set iy=300 --set jx=600 --set nstop=10 --np 1 --threads 8 --out DIR
```

| Version | Threads | Time | LU | Ordering | Solution | Memory |
|---|---|---|---|---|---|---|
| present, OpenBLAS | 8 | 16.2 / 16.6 / 16.8 s | 3.5 s | 1.3 s | 0.4 s | 3.0 GB |
| present, AOCL | 8 | 16.3 / 16.5 / 16.6 s | 3.5 s | 1.3 s | 0.4 s | 3.0 GB |
| present, `-flto` | 8 | 15.2 / 15.3 / 15.5 s | 3.6 s | 1.3 s | 0.4 s | 3.0 GB |
| c[410] | 8 | 17.0 / 17.2 / 17.3 s | 3.5 s | 1.3 s | 0.5 s | 3.0 GB |
| present, OpenBLAS | 16 | 14.7 / 15.0 / 15.6 s | 2.6 s | 1.1 s | 0.4 s | 4.8 GB |
| present, AOCL | 16 | 14.4 / 14.6 / 14.8 s | 2.5 s | 1.1 s | 0.4 s | 4.8 GB |
| present, `-flto` | 16 | 14.0 / 14.2 / 14.4 s | 2.6 s | 1.2 s | 0.5 s | 4.8 GB |
| c[410] | 16 | 15.4 / 15.5 / 16.5 s | 2.6 s | 1.1 s | 0.4 s | 4.8 GB |

LU, ordering and solution are means per thread. The changes from c[411] to c[441] made this case 3 to 4% faster. PARDISO and UMFPACK, both removed since, took 34 s for the whole run with 8 threads (2026-12-28).

**`it3drv`**, `layout_scan.py` with its default case, 300 x 600 x 32:

| Ranks x threads | Time steps | GMRES | Whole run | Memory, all ranks |
|---|---|---|---|---|
| 1 x 8 | 4.7 s | 2.3 s | 8.4 s | 8.2 GB |
| 1 x 16 | 4.7 s | 2.4 s | 8.6 s | 8.9 GB |
| 2 x 8 | 4.7 s | 2.3 s | 8.7 s | 10.1 GB |
| 4 x 4 | 5.9 s | 2.5 s | 9.9 s | 12.3 GB |
| 8 x 2 | 7.0 s | 2.8 s | 12.0 s | 16.7 GB |
| 1 x 10, `-flto` | 4.3 s | 2.1 s | 7.8 s | 8.4 GB |
| 1 x 16, `-flto` | 4.4 s | 2.3 s | 7.9 s | 8.9 GB |

1 x 10 was only run with `-flto`, and 16 x 1 not at all, since it may need 26 GB.

### Compiler settings on AMD
The aim was a gain of at least 2% in both ITER and test 3, and more than the scatter. Nothing reached it.

**Link-time optimization (`-flto`) comes closest.** It was the default on AMD in c[442] and was removed in c[447], so that all processors have the same build (decision of the user, 2026-12-29). With gfortran 11 on the Intel laptop it missed the limit of one variable in test 5: `powers_int` 2.0e-6, limit 1.6e-6.

| Case | Runs, without / with | Change of the mean | 95% interval |
|---|---|---|---|
| ITER, 1 x 10 | 38 / 23 | -1.9% | -3.3 to -0.6% |
| Test 3, 3 steps, 1 x 16 | 18 / 9 | -5.7% | -7.8 to -3.6% |
| Test 3, 10 steps, 1 x 8, two series | 4 / 4 each | -7.5%, -8.2% (medians) | |
| Test 3, 10 steps, 1 x 16, two series | 4 / 4 each | -5.0%, -5.7% (medians) | |

The gain is in `impavnc0`: 2.6 s before and 1.7 s after, for each thread in test 3 with 10 steps. Small routines of other files are inlined there. So it grows with the number of steps, while ITER was run for one step only.

The others, change of the median against `-O3 -march=native`, 4 or 5 runs each. The same executable run again gave -2.1 to +4.9%:

| Setting | ITER | Test 3, 3 steps |
|---|---|---|
| `-O2` | -0.2% | +6.4% |
| `-funroll-loops` | -0.8% | +2.7% |
| `-fvect-cost-model=unlimited` | -3.3% | +0.8% |
| `-mprefer-vector-width=128` | +0.7% | -1.1% |
| `-fno-trapping-math` | +1.6% | -0.5% |
| profile-guided | +4.3% | +2.5% |
| `-flto` and `-fvect-cost-model=unlimited` | +0.3% | +2.8% |
| gfortran 14.2 | -2.4% | -1.3% |
| gfortran 14.2 with `-flto` | +1.5% | -6.3% |
| AOCL 6.0.0 (`BLAS=aocl`) | -2.6%; -0.9% in 10 runs | -0.2% |
| AOCC 6.0.0 (`aof`) | stops | +38% |
| flang 20.1 | stops | +290% |

- `-fvect-cost-model=dynamic` and `-mprefer-vector-width=256` give the same machine code as `-O3`. `-ffast-math` and the like were not tried: the tail of `f` spans too many decades.
- **AOCC and flang** need changes in two and three source files, and do not read `iy=80!` in a namelist (a comment right after a number), which stops test 4. In ITER both stop, AOCC because it does not let several threads open the same RF file. AOCC also failed test 5, by 2.3e-6 in a power with a limit of 1.6e-6.
- **Threads on fixed cores,** neighbouring or spread out: no effect with 8 threads, nor with 16. **32 threads** on the 16 cores are slower, by 22% in ITER and 8% in test 3.
- **Large memory pages** (`GLIBC_TUNABLES=glibc.malloc.hugetlb=1`) and AMD's memory allocator gain nothing.
- **Block sizes of `lu_grid`:** `nleaf` from 12 to 48, `nsmall` 16 to 32 and `ngemm` 32 to 96 are at most 3% faster than the present 24, 24 and 48 with 16 threads, and slower with 8.

## Iterative solver
Test 3 with radial diffusion solved together with velocity space (`it3drv`), 200 x 300, 15 surfaces, 2 steps, measured with UMFPACK before there were threads. The old preconditioner `ilut` took 58 s, or did not converge; it was removed in c[423].

| Preconditioner | Ranks | Time | Iterations per step |
|---|---|---|---|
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
| Red-black (before c[420]) | 12 | 21 | 46 | 22 |
| **Red-black after a coarse solution** (in the code since c[420]) | 3 | 7 | 15 | 5 |
| Coarser radial grids | 4 | 4 | 5 | 4 |
| Split step (velocity, then radius) | 27-43 | 55 or more | | 48 or more |

- Solving along the radius for each speed and pitch angle first does not help: 48 instead of 42 iterations with D = 100 and 30 surfaces (by the residual).
- Coarser grids need three times the LU solves per iteration, and twice the LU memory: 3.5 GB more at 300 x 600 x 32. They pay off above about 15 iterations with red-black.
- Judge a preconditioner by the true error. The residual is measured after the preconditioner, so some look better by it than they are.
- **Coarser grids are not in the code, by decision of the user (2026-12-28):** diffusion that strong is an edge case.
- **Large time steps have the same effect as strong diffusion,** because D times the time step counts. Test 5 with 32 surfaces, D = 1 m2/s and steps of 1 s needs 50 to 100 iterations at `gmres_tol=1e-5`, and up to 245 at 1e-10.
- The stopping rule by the error (c[419]) adds about one iteration: 8 to 12% of the GMRES time in the first two cases above.

### Coarse solution (c[420])
`it3dcrs.f90`: about 200 functions for each surface, smooth in speed (16 nodes) and pitch angle (3 intervals each for co-passing, trapped and counter-passing), times the shape of `f`. The equations for them, summed over velocity space, are block tridiagonal along the radius. Two things decide whether it works:
- **Solve surface by surface, with pivoting inside a surface only.** A general sparse LU raised roundoff by up to 1e7, and the iterations stopped at an error of 1e-3.
- **The shape is `f` after a step of radial transport alone** (`tdtrsweep`), so that it is right where transport fills a tail. With `f` itself, the first step of test 7 took 119 iterations instead of 28.

It needs little memory (3 blocks of 200 x 200 for each surface) and is made new in each step. ITER, 300 x 600 x 60, two species, D = 1 m2/s, 3 steps of 5 ms, 1 rank x 10 threads, measured one after the other:

| Transport | Whole run | GMRES | Iterations for each species and step | Memory |
|---|---|---|---|---|
| `it3drv` before c[420] | 34.7 s | 24.2 s | 16 | 28 GB |
| `it3drv` | 26.3 s | 14.1 s | 6-9 | 27 GB |
| `it3drv`, `gmres_tol=1e-3` | 18.5 s | 7.1 s | 4-5 | 27 GB |
| split, `direct` | 12.2 s | | | 5.6 GB |

Other cases, GMRES time before and after, two runs each: test 3i at 300 x 600 x 32, D = 1: 3.4, 3.4 and 1.8, 1.6 s. Test 7i with 30 surfaces, D = 100: 4.8, 4.6 and 4.8, 4.9 s. At such strong diffusion each speed and pitch angle has its own radial profile, which smooth functions cannot follow.

At `gmres_tol=1e-5` the far tail (`f` below 1e-12 of its maximum) can have larger errors than before in the first steps with D = 100, by factors of up to 1e4 at some points; the median is smaller.

Start and end of the work of 2026-12-28 (d42e291 and c[423]): test 3, 300 x 600 x 32, one species, D = 1 m2/s, 3 steps of 5 ms, `chang="enabled"`, 1 x 10 threads, two runs each:

| | Whole run | Time steps | GMRES | Iterations per step |
|---|---|---|---|---|
| `it3drv` at the start, 1e-5 (default then) | 16.7, 17.2 s | 14.1, 14.6 s | 9.8, 10.2 s | 17 |
| `it3drv`, 1e-5 | 9.8, 9.4 s | 7.3, 6.9 s | 3.2, 3.0 s | 7 |
| `it3drv`, 1e-3 (default now) | 8.7, 8.6 s | 6.1, 6.1 s | 2.2, 2.2 s | 5 |
| `direct`, split, at the start | 9.7, 9.9 s | 7.2, 7.3 s | | |
| `direct`, split | 9.2, 8.9 s | 6.6, 6.3 s | | |

### Which time step, and which tolerance
ITER, 100 x 200 x 60, two species, D = 1 m2/s, RF, `lbdry="conserv"`, error after 40 ms against `it3drv` with steps of 0.6 ms. f: root mean square; current: largest error of the profile.

| Step (ms) | f, split | f, `it3drv` | Current, split | Current, `it3drv` |
|---|---|---|---|---|
| 20 | 6.8e-2 | 6.5e-3 | 33% | 10% |
| 10 | 4.3e-2 | 3.2e-3 | 20% | 5% |
| 5 | 2.9e-2 | 1.5e-3 | 11% | 2.3% |
| 2.5 | 2.1e-2 | 6.5e-4 | 6% | 1% |
| 0.6 | 1.1e-2 | | | |

**The gain comes from diffusion, not from RF.** ITER, 100 x 160 x 60, error after 20 ms against `it3drv` with 1.25 ms (c[423]). The errors of `f` are the same with and without RF. RF makes them important, since it drives the current:

| Step (ms) | f, split | f, `it3drv` | Current with RF, split | Current with RF, `it3drv` |
|---|---|---|---|---|
| 10 | 3.8e-2 | 5.3e-3 | 24% | 11% |
| 5 | 2.6e-2 | 2.4e-3 | 13% | 5% |
| 1.25 | 1.4e-2 | reference | 3% | reference |

Without radial diffusion, the iterative solvers solve the same equations as `direct` and allow no longer steps.

Splitting converges to the same result, but slowly, most of all near the axis. So `it3drv` with steps of 20 ms is better than splitting with 2.5 ms in `f`, but not in the current. With steps of 5 ms, `gmres_tol` of 1e-2, 1e-3, 1e-4 and 1e-5 changes the current by 9e-4, 7e-5, 1e-6 and 4e-8, with 37, 62, 97 and 136 iterations in 8 steps for both species: 1e-3 is far below the error of the time step, and since c[422] it is the default, except with `chang="noneg"`, which needs 1e-7 with strong RF (`gmres_tol` in `cqlinput_help`). In the table of c[420] above, `gmres_tol=1e-7` takes 32.5 s, with 11-15 iterations.

A new LU takes the time of 2 to 5 iterations (15 surfaces of 200 x 300: 2; 32 of 300 x 600: 5). The rule in c[417] uses 4.

Tried and dropped: a better start for GMRES, by adding the best multiple of the change of `f` in the step before. It costs one iteration and saves none in test 3i (12 steps, 8 instead of 7 iterations), and at most 4 of 49 in test 7i with 30 surfaces.

## RF with many rays

EAST LH case: 400 rays x 10000 elements, 96 surfaces, 250 x 400, electrons, one mode, `urfdmp="secondd"`, 35 steps, 1 rank x 10 threads, measured on 2026-12-30 on the same machine. c[461]-c[464].

| | Before c[460] | c[460] | Now |
|---|---|---|---|
| RF, all steps (`urfchief`) | about 3080 s | 200 s | **6.1 s** |
| One step after the first | about 90 s | 4.9 s | 0.16 s |
| Whole run | 3159 s | 284 s | 75 s |
| Memory | | 16.6 GB | 4.0 GB |

The parts add up to the 6.1 s of `urfchief`:

| Part | Time | What it does |
|---|---|---|
| `urfpass` | 5.01 s | damping and coefficients along the rays, 53 passes: 35 steps, and 18 short ones for rays that get further than before |
| `urfsum` | 0.32 s | sum over the batches, `urfb`, `urfc` |
| `urfwgt` | 0.31 s | average of `f`, weights for the damping |
| `urfread` | 0.23 s | ray data, Bessel tables |
| `urfelem` | 0.13 s | data of the elements, batches |
| `urfdamp0` | 0.09 s | one thread |

With 3 steps, `urfchief` takes 1.05 s with 5 threads, 0.89 s with 10, 0.92 s with 20, and 1.07 s with 2 ranks x 5.

### Why it is close to the limit

One pass has 467,042 elements with power, 5.1e8 terms and 1.43e8 vectors of 4 speeds. Each term has its own Bessel index and edge weight, so none can be shared. Times for one pass:

| Threads | Inner loop alone, data in L1 | Same elements in the run, data in L1 | Pass in the run | Ratio of the last two |
|---|---|---|---|---|
| 1 | 0.51 s | 0.56 s | 0.63 s | 1.13 |
| 5 | 0.15 s | 0.16 s | 0.19 s | 1.19 |
| **10** | **0.11 s** | **0.123 s** | **0.144 s** | **1.18** |
| 20 | 0.09 s | 0.108 s | 0.129 s | 1.20 |

- **First column:** 1.43e8 vectors at the rate of `bench/urf_kernel.f90`, with resonances like those of LH waves. **Second:** each element was repeated in the run, so that all its data were in the cache.
- **What is left between the last two** is loading of data and waiting for the slowest thread (0.009 s).
- **100 times faster than c[460] is not possible here.** It needs 0.049 s for a step. The inner loop alone takes twice that.
- **The inner loop** needs 19-20 cycles for each vector on a fast core. The two lookups in the Bessel tables alone take 9. The columns are short, 3.7 vectors, and each new one costs about as much as a vector. For long columns (wide resonances) it is 12 cycles.
- **`urfsum` and `urfwgt`** move about 200 MB each per step, in 8 to 9 ms. At the full speed of the memory (75 GB/s with 10 threads) it would be 3 ms, so at most 0.4 s of the 75 s could still be gained.

What would still be faster, and is not in the code:

| Change | Time of a pass, 10 threads | Why not |
|---|---|---|
| Keep the kernel of each element | 0.105 s instead of 0.143 | 4.6 GB more memory, and the first pass takes 0.51 s. It would save 1.3 s of 75 |
| Inner loop by hand, in C with AVX2 | loop 10-15% faster | A second language for 0.5 s of 75, and not for other processors |

Slower, or no gain: two passes, over elements sorted by surface (0.17 s); columns of fixed length; other numbers and sizes of batches (24 to 34 are equal). Not tried, since results would change by more than roundoff: single precision, merging of neighbouring elements, a higher limit for the end of a ray.

**In this case the LU, collisions and power diagnostics are now the largest parts;** RF is 8% of the run.

## What is left

Nothing large that is simple. The LU is 38% of the time.

| # | Change | Gain in ITER | Remarks |
|---|---|---|---|
| 1 | LU of an earlier step as preconditioner, also for `itsol` | none with 1 step | Saves most factorizations in runs with many steps, but needs memory for all factors |
| 2 | Several threads for one surface | none on 10 cores | Tried on Perlmutter: 9% with 24 surfaces, 24% with 8, without output. Left out, see there |
| 3 | Plots | none with `noplots` | Since c[428] the code only writes data: 0.7 s with default switches, of which 0.65 s for `pltprpp`, 1.4 s with everything on for 6 surfaces, 4.8 s for 60. Before: 0.9 s and 3.1 s for 6 surfaces, and about 5 s more outside of the timer |
| 4 | Assembled coefficients straight into the fronts of `lu_grid` | not measured, at most a part of the 0.15 s | Saves the sparse format in between |

Tried and dropped: keeping the coefficients of the solve for the power diagnostics (at most 0.11 s, for 25 MB per species and thread), and faster netCDF output (it is written once, without extra copies).

## Limits of these measurements
One laptop, one desktop for the AMD section, and single nodes of Perlmutter. No hardware counters. Two or more runs for each time in the first table; the number of runs on AMD is given there. Operation counts come from formulas, which were checked by single-stepping (`bench/flopcount.c`).
