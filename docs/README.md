# Documents

Guides for users are listed in the main [README](../README.md): `cqlinput_help` (all input variables), [changes_since_251215.md](changes_since_251215.md) (results and inputs that are different now), [perlmutter.md](perlmutter.md) (best settings on Perlmutter), [plot_data.md](plot_data.md) and [rdc_binary_format.md](rdc_binary_format.md). The physics is in `cql3d_manual.pdf` and `papers/` (Ampere-Faraday: Harvey 2019; finite orbit width: Petrov 2016). `a_change.h` is the change log.

**Reports for developers**, state of 2026-12-29. They list only what is still true and still open. What was fixed or changed is in `a_change.h`, from c[365] on. The complete audit of December 2026, with line numbers and measurements from before the changes, is in git: `git show a76f640:audit/formulation.md`, and the same for the other reports.

| Report | Content |
|---|---|
| [handoff.md](handoff.md) | **start here:** what is left to do, who has to do it, decisions that stand |
| [formulation.md](formulation.md) | open differences from the manual, papers and help; input traps |
| [performance.md](performance.md) | present speed and memory, what limits them, what is left to do |
| [coverage.md](coverage.md) | what the tests do not run, options that do not work, proposed tests |
| [dead_code.md](dead_code.md) | what looks unused but must stay, and what could still go |

## Tools for developers

Run them from the main directory. Those for users are described in the main README.

```bash
python3 python/dev/run_cases.py --help                      # stage and run cases; ITER needs sample_data/iter_sn2
python3 00_Cql3d_Regression_Tests/check_results.py DIR      # pass/fail against the reference results
make check                                                  # all of those below that say PASSED or FAILED, or 0 items
python3 python/dev/trial_runs.py --help                     # tests and untested options at once: known results, and changes since an earlier run
python3 python/dev/diffusion_test.py --exe EXE              # radial transport against a 1D equation, and the pinch; PASSED or FAILED
python3 python/dev/tolerance_test.py --exe EXE              # it3drv at its default gmres_tol against 1.d-12; PASSED or FAILED
python3 python/dev/compare_nc.py A.nc B.nc                  # compare two outputs
python3 python/dev/shared_writes.py                         # data that threads would share by mistake; must print 0 items
python3 python/dev/error_sites.py                           # stop, unchecked calls, printed warnings outside of error_m; must print 0 items
python3 python/dev/error_test.py --exe EXE                  # runs that must fail with one message and exit status 1; PASSED or FAILED
python3 python/dev/terminal_test.py DIR                     # cql3d_pre.py and cql3d_post.py against the runs in DIR; PASSED or FAILED
python3 python/dev/timing_report.py RUN_timing.csv          # timer table
python3 python/dev/layout_scan.py --exe EXE                 # fastest number of ranks and threads on this machine
python3 python/rdc_text2bin.py TEXTFILE BINARYFILE          # RF coefficients (rdcfile) from text to binary
python3 python/dev/coverage.py GCNO_DIR GCDA_ROOT           # coverage, needs a --coverage build
python3 python/dev/dead_code.py                             # routines and shared variables that nothing uses
python3 python/dev/check_help.py                            # namelists against cqlinput_help and the code; must print 0 items
python3 python/dev/to_f90.py --help                         # convert a fixed-form file of the original authors
```

Benchmarks are in `python/dev/bench/`; the header of each file says how to build or use it.
