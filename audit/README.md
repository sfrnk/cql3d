# CQL3D audit

State of 2026-12-28, branch `f90-openmp`. These reports list only what is still true and still open. What was fixed or changed is in `a_change.h`, c[365]-c[409]. The complete original audit, with line numbers and measurements from before the changes, is in git: `git show bca8501:audit/formulation.md`, and the same for the other reports.

| Report | Content |
|---|---|
| [formulation.md](formulation.md) | open differences from the manual, papers and help; input traps |
| [performance.md](performance.md) | present speed and memory, what limits them, what is left to do |
| [coverage.md](coverage.md) | what the tests do not run, options that do not work, proposed tests |
| [dead_code.md](dead_code.md) | what looks unused but must stay, and what could still go |

## Open, in the order I recommend

1. **Repeat earlier knock-on runs** that had `pltprpp="enabled"` and more than one flux surface. Their source was wrong after the first plot, by factors of 2 to 3 on some surfaces (fixed in c[401]).
2. **Decide** D7, D8, D29, D34 and D35 in `formulation.md`.
3. **Try the Intel and Perlmutter makefiles**, on Perlmutter for the latter. They have not been used since the conversion to modules and threads.
4. **Tests with a pass criterion** for the ITER case, collisions and power balance (1, 8 and 13 in `coverage.md`). The first is ready to run.
5. **Binary RF files:** change TORIC and AORSA as described in `doc/rdc_binary_format.md`.
6. **Decide** about `hibrz`, which is missing in the netCDF output (`coverage.md`).

## Needed from B. Harvey and Yu. Petrov
Also noted in `freya.f90`, `vlf.f90`, `sourceko.f90`, `ampfar.f90` and `README_cql3d_tests`.
- `g128742.00335`, the equilibrium for `cqlinput_nstx_freya`. Another NSTX equilibrium is used in its place.
- A working electron-cyclotron input for `vlfmod`, and trusted runs with knock-on electrons, Ampere-Faraday or pellets.
- Answers on D18, D27, D28 and D33 in `formulation.md`.

## Tools

```bash
python3 audit/run_cases.py --help                      # stage and run cases; ITER needs sample_data/iter_sn2
python3 00_Cql3d_Regression_Tests/check_results.py DIR # pass/fail against the reference results
python3 audit/trial_runs.py --help                     # tests and untested options at once, compared with an earlier run
python3 audit/compare_nc.py A.nc B.nc                  # compare two outputs
python3 audit/shared_writes.py                         # data that threads would share by mistake; must print 0 items
python3 audit/timing_report.py RUN_timing.csv          # timer table
python3 audit/rdc_text2bin.py TEXTFILE BINARYFILE      # RF coefficients (rdcfile) from text to binary
python3 audit/coverage.py GCNO_DIR GCDA_ROOT           # coverage, needs a --coverage build
python3 audit/dead_code.py; python3 audit/check_help.py
python3 audit/to_f90.py --help                         # convert a fixed-form file of the original authors
```

Benchmarks are in `bench/`; the header of each file says how to build or use it.
