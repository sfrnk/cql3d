# CQL3D audit, December 2026

Branch `audit`, local. The audit itself changed only the timers (c[365]), which leave results unchanged.

**Update 2026-12-27:** the confirmed bugs are fixed (c[366]-c[377], see the status column in [formulation.md](formulation.md)), `colmodl=3` adds missing Maxwellian species itself, and the regression tests have new references with an automatic check (`00_Cql3d_Regression_Tests/check_results.py`). The first round of optimization (c[378]-c[381]) took the ITER case from 224 s to 30 s on 3 ranks, or 58 s without the UMFPACK library; see [performance.md](performance.md). Dead code, old makefiles and commented-out code are removed (c[382]-c[385]), about 72,000 lines, with unchanged results; see [dead_code.md](dead_code.md). The second round (c[386]-c[396]) cut the memory from 6.1 to 2.0 GB per rank on 3 ranks, made 6 and 10 ranks useful (ITER in 15 and 14 s), and gave the iterative solvers a parallel LU preconditioner.

**Update 2026-12-28, branch `f90-openmp`:** the code is now free-form Fortran 90 with modules and OpenMP threads, and has PARDISO as a faster solver. ITER on 10 cores takes 9 s and 4.9 GB; see [shared_memory.md](shared_memory.md).

The findings below describe the code before these changes, so their line numbers fit commit f4868a9.

| Report | Content |
|---|---|
| [shared_memory.md](shared_memory.md) | conversion to modules and threads: results, limits, comparison of solvers |
| [performance.md](performance.md) | where time goes, floors, ranked optimization list |
| [formulation.md](formulation.md) | differences from the manual, papers and help; suspected bugs |
| [coverage.md](coverage.md) | what the tests do not run, smoke runs, proposed tests |
| [dead_code.md](dead_code.md) | what was deleted, what is still open |

## Main findings

1. **Speed.** The banded LU and the collision sums take about 70% of the ITER run. The collision sums can become about 100x faster per core. The LU cannot: its limit is about 54x, and a stock sparse solver gives about 4x now.
2. **MPI.** Rank 0 does no solver work, and each rank holds 6.7 GB for ITER, so this machine fits 6 ranks at most. The large broadcasts exist only because the diagnostics are split by integral instead of by surface.
3. **Whole-run estimate for ITER on this machine: about 20x**, from 224 s to roughly 10 s. 100x also needs faster input, fusion rates, assembly and diagnostics.
4. **Results affected today.** The outermost radial bin is 4-10% too small, three mesh arrays in the .nc file are scrambled, FREYA looks up the wrong zone, and Zeff counts some species twice. The Ampere-Faraday area is about 30% too small in shaped plasmas.
5. **The archived ITER run left out part of the He3 and T collisions.** With matching Maxwellian species, net He3 power is 5.73 MW instead of 6.42 MW.
6. **Tests run 44% of the code.** Knock-on electrons, the fully relativistic operator, and all four modes you want kept are in no regression test. In smoke runs most work; `vlfmod` for electron cyclotron waves and `soln_method="itsol1"` stop.
7. **Dead code.** 118 routines (about 8,140 lines), about 5,800 commented-out lines and 24,928 lines of backup copies can go. Done.

## Order I recommend for the next phase

1. Fix the confirmed bugs D2, D3, D5 and D6 first, one commit each, so that new reference results are right.
2. Add tests 1, 2, 8 and 12 from `coverage.md`, with an automatic comparison.
3. Delete the "safe" group. Serial output must stay bitwise identical. Done.
4. Collision sums as matrix products.
5. Sparse LU.
6. Rank 0 solves, diagnostics by surface, then threads or distributed arrays.

## Decisions needed from you

| # | Question | My recommendation |
|---|---|---|
| 1 | Fix the bugs before optimizing? This changes reference results. | Decided: yes. Done |
| 2 | Is a new library allowed for the sparse LU (for example SuperLU, UMFPACK or MUMPS), and tuned BLAS? | Decided: yes, with the present solver kept as an option |
| 3 | Was leaving out the He3-T like-species collisions in the ITER run intended? | Decided: no. The code now adds the missing species |
| 4 | Is the doubled first half-cell in the bounce time (`taunew`, D7) wanted? | |
| 5 | Which meaning of `fbcur` is right (D8)? | Follow cql3d-m |
| 6 | The "your decision" list in `dead_code.md` | Decided for most; the rest is under "Still open" there |

## Files that would help
To be asked from B. Harvey and Yu. Petrov; also noted in the source (`freya.f90`, `vlf.f90`, `sourceko.f90`, `ampfar.f90`) and in `README_cql3d_tests`.
- `g128742.00335`, the equilibrium for `cqlinput_nstx_freya`. I used another NSTX equilibrium in its place.
- A working electron-cyclotron input for `vlfmod`, and runs with knock-on electrons, Ampere-Faraday or pellets that you trust.

## Reproducing

```bash
python3 audit/run_cases.py --help                    # stage and run cases; ITER needs sample_data/iter_sn2
python3 00_Cql3d_Regression_Tests/check_results.py DIR # pass/fail against the reference results
python3 audit/trial_runs.py --help                   # tests and untested options at once, compared with an earlier run
python3 audit/compare_nc.py A.nc B.nc                # compare two outputs
python3 audit/timing_report.py RUN_timing.csv        # timer table
python3 audit/coverage.py GCNO_DIR GCDA_ROOT         # coverage, needs a --coverage build
python3 audit/dead_code.py; python3 audit/check_help.py
python3 audit/shared_writes.py                       # data that threads would share by mistake; must print 0 items
python3 audit/to_f90.py --help                       # convert a fixed-form file of the original authors
```

Benchmarks are in `bench/`; the header of each file says how to build or use it.

## Verification of the timers
- Serial output is bitwise identical to f4868a9 for tests 1-7. MPI output (gfortran tests 1-7, ifx tests 1-3 and 5-7) differs only in `powers` and `powers_int`, by 4e-16 or less, as repeated runs of the old version do.
- Overhead is about 0.03%. Exclusive times add up to the total on every rank.
