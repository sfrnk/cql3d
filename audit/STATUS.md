# Audit status, 2026-12-27 (paused)

Interim notes, to be replaced by the reports of steps 3-7. Branch `audit`, local only.

| Step | State |
|---|---|
| 1. Baseline and comparison scripts | done (7c4dfe5) |
| 2. Timers | done (dd3a67a) |
| 3. Performance audit | measurements partly done, report not written |
| 4. Formulation audit | input-reference check and triage of old bug notes started; comparison with the manual and papers not done |
| 5. Coverage audit (gcov, synthetic test specs) | not started |
| 6. Dead-code inventory | static scan done, not yet sorted or combined with coverage |
| 7. Summary | not started |

## Timers: verification
- Serial output is bitwise identical to f4868a9 for tests 1-7. MPI output (gfortran tests 1-7, ifx tests 1-3 and 5-7) differs only in `powers`/`powers_int`, by 4e-16 or less, as repeated runs of the old version do.
- One start/stop pair costs 37 ns; at most 8,500 pairs per second in the tests, so overhead is about 0.03%.
- Operation counts were checked by single-stepping (`bench/flopcount.c`): collision kernels within 3.5%, LU formula 6-9% high on tiny grids.

## Suspected bugs (reported, not fixed)
1. **Outermost radial bin is too small.** `tdrmshst.f`, the `endif` marked "YuP[2021-02-26] Moved this if": the last bin is now extended to the plasma edge only when `lrzmax=3`. In test 5 the last `dvol` is 1.228e6 instead of 1.371e6 (-10%), and `powers_int` changes by up to 8%. Confirmed: moving the `endif` back in a scratch build restores the 2020 values, and test 5 then matches the 2020 archive to about 4e-10 except for `powers` (2.5%, not investigated), item 2 and new variables. Commit 83cd084 is still right; a1ea4e9 is not.
2. **`pol`, `z` and `bbpsi` are scrambled in the main .nc file.** Allocated `(lz+1,lrzmax)` in `ainalloc.f:500,516,524`, but packed with leading dimension `lz` in `netcdfrw2.f:2623,2643,2648`.
3. **Coulomb logarithm in the wrong units.** `tdtrdfus.f:400` uses the temperature in keV where the NRL formula wants eV. A 2022 comment there already says so.
4. `CMPIINSERT_STARTTIMESTEP` in `tdchief.f` matches no block in `mpins_par.f`, so it does nothing.
5. `ampferr` (Ampere-Faraday tolerance) is read but never used. `cqlinput_help` says so; `nampfmax` alone ends the iteration.
6. Still open from earlier notes in the source: `cfpcoefn.f:1267` (Kerbel 2005, nonlinear versus linear coefficients), `sourceko.f:394,436`, `wptramu.f:492`, and `sgxn` indexing in `zfreya.f`.

Not explained: test 3 `nuestar`/`taueeh` differ by 12% from the 2020 archive.

## Performance so far
Machine: i9-13900H under WSL2, 10 cores, 46 GB. One core: 82 GF/s FMA, 68 GF/s OpenBLAS DGEMM, 30 GB/s triad. All cores: about 390 GF/s DGEMM and 67 GB/s, with bandwidth saturated from 4-6 processes.

Full-size grid, iy=300, jx=600, 4 ranks (3 workers), one time step, gfortran. Seconds are for the busiest rank:

| | Test 5, 30 surfaces, 2 species | Test 3, 60 surfaces, 1 species |
|---|---|---|
| Run time | 69.6 s | 78.1 s |
| Banded LU (`dgbtrf`) | 46.0 s at 12.7 GF/s | 38.8 s at 11.7 GF/s |
| Collision sums (`cfpbavg`, `cfpsumm`) | off (`colmodl=1`) | 11.1 s at 0.7 GF/s, 10.0 s at 1.5 GF/s |
| Rank 0 waiting to receive | 57.7 s | 71.6 s |
| Memory per rank | 4.7 GB | 4.8 GB |

- **LU.** OpenBLAS alone gives about 2x at 200x300 (33 against 17 GF/s) and is slower at 100x100. A better elimination order gives the same solution with fewer operations: 5.4x fewer on a real 100x100 matrix from test 3, solution equal to 1e-11 (`bench/sparse_lu.py`). Not yet measured at full size. Whether changing the order counts as keeping the solver algorithm is a decision for the user.
- **Collision sums.** The sums over Legendre order and poloidal position can be written as matrix products (DGEMM). Rough estimate for test 3: about 0.5 ms per surface against about 100 ms now. An estimate from the operation count, not a measurement.
- **MPI.** Test 5 at 100x150x60, 2 steps: 8.1 s on 3 ranks, 6.2 on 5, 5.7 on 11, 14.8 on 20. Rank 0 does no solver work, and every rank keeps full copies of the mesh arrays. 300x600x60 with 2 species needs about 9 GB per rank (extrapolated), so about 4 ranks fit here.

## Input reference and dead code
- `check_help.py`: 692 namelist variables. It lists those that `cqlinput_help` never mentions, those read but not used, and documented defaults that differ from the code (for example `ineg`, `nampfmax`, `nrskip`, `roveram`, `soucoord`, `pltso`). Text matching: check each hit.
- `dead_code.py`: 121 of 644 routines cannot be reached (8,338 lines), about 5,800 lines of commented-out code, and unused names in the shared headers. Much of it is the unused HEXNB part of `zfreya.f`. Not yet reviewed.

## To resume
1. Rebuild in scratch copies (the old ones are in /tmp and may be gone).
2. Finish step 3: test 5 at 300x600x60 (stopped before finishing), `bench/sparse_lu.py` at larger grids (needs a build that writes the matrix before `dgbtrf`; format in its header), `bench/bcast.c`, floors for the RF and diagnostic kernels, and what the untimed parts `init` and `impavnc` spend time on.
3. Redo the comparison with the manual and papers. The reviews were stopped before producing results.

Waiting for the user: ITER case inputs (`cqlinput`, eqdsk, ray or beam files, usual rank count).
