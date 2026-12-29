#!/usr/bin/env python3
"""Is the default gmres_tol of it3drv accurate enough?

  python3 python/dev/tolerance_test.py --exe exec/xcql3d_mpi [--out DIR]

Runs tests 3, 5 and 7 with radial diffusion and soln_method="it3drv", with the default
gmres_tol (1.d-3, or 1.d-9 for chang="noneg") and with 1.d-12, and compares energy and
current of the general species after the last step. Test 5 is the hard one: strong RF and a
beam start in the first step, f has negative values, and chang="noneg" and ineg="enabled"
react to their sign. It also runs with two other seeds of the beam: a wrong solution that
the solver took as converged showed only with some of them (c[448]). The energy is
compared at each surface, the current with its largest
value. An error that is the same with any gmres_tol is not seen here: for that, compare
tests 3i, 5i and 7i with the references (check_results.py), which come from another solver.
Takes 45 s.
"""
import argparse, concurrent.futures, glob, os, subprocess, sys, tempfile
import numpy as np
from scipy.io import netcdf_file

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DIFF = ["transp='enabled'", "pinch='disabled'", 'difusr=1.e4', 'dtr=0.005']
# name, test, namelist changes, limits for the energy and the current
CASES = [('test 3', '3', DIFF + ['nstop=8'], 1e-4, 1e-4),
         ('test 3, chang=enabled', '3', DIFF + ['nstop=8', "chang='enabled'"], 1e-4, 1e-3),
         ('test 5', '5', DIFF + ['nstop=5'], 5e-3, 2e-3),
         ('test 5, ranseed=8', '5', DIFF + ['nstop=5', 'frsetup:ranseed=8'], 5e-3, 2e-3),
         ('test 5, ranseed=16', '5', DIFF + ['nstop=5', 'frsetup:ranseed=16'], 5e-3, 2e-3),
         ('test 5, chang=enabled', '5', DIFF + ['nstop=5', "chang='enabled'"], 5e-3, 2e-3),
         ('test 5, no RF', '5', DIFF + ['nstop=5', "urfmod='disabled'", "chang='enabled'"], 1e-3, 1e-3),
         ('test 7', '7', [], 1e-4, 1e-4),
         ('test 7, chang=enabled', '7', ["chang='enabled'"], 1e-3, 1e-3)]

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--exe', required=True)
p.add_argument('--out', help='directory for the runs (default: a temporary one)')
p.add_argument('--threads', type=int, default=4)
p.add_argument('--jobs', type=int, default=4, help='runs at the same time')
a = p.parse_args()
tmp = None if a.out else tempfile.TemporaryDirectory()
base = os.path.abspath(a.out or tmp.name)


def run(job):
    (name, test, changes, _, _), tol = job
    out = os.path.join(base, name.replace(' ', '_').replace(',', '') + (tol or '_default'))
    c = [sys.executable, os.path.join(REPO, 'python/dev/run_cases.py'), '--exe', a.exe, '--out', out, '--cases', test,
         '--first', '--np', '1', '--threads', str(a.threads)]
    for s in changes:
        c += ['--add' if ':' in s else '--set', s]
    c += ['--add', 'setup:soln_method="it3drv"' + (f',gmres_tol={tol}' if tol else '')]
    r = subprocess.run(c, cwd=REPO, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    nc = [f for f in glob.glob(f'{out}/test{test}/*.nc') if 'krf' not in f and '_flux_' not in f and
          not os.path.basename(f).startswith(('drrd', 'genray'))]
    if r.returncode or not nc:
        return r.stdout
    v = netcdf_file(nc[0], mmap=False).variables
    ng = v['curr'].shape[1] if v['curr'][:].ndim == 3 else 1
    return v['energy'][:][-1, :, :ng] * 1.0, v['curr'][:][-1] * 1.0


jobs = [(c, t) for c in CASES for t in ('', '1.d-12')]
with concurrent.futures.ThreadPoolExecutor(a.jobs) as ex:
    res = list(ex.map(run, jobs))
bad = 0
for i, (name, _, _, emax, cmax) in enumerate(CASES):
    x, y = res[2 * i:2 * i + 2]
    if isinstance(x, str) or isinstance(y, str):
        print(f'{name:22s} FAIL, no output\n{x if isinstance(x, str) else y}')
        bad += 1
        continue
    e, c = (np.abs(x[0] - y[0]) / np.abs(y[0])).max(), np.abs(x[1] - y[1]).max() / np.abs(y[1]).max()
    ok = e < emax and c < cmax  # also False for NaN
    bad += not ok
    print(f'{name:22s} error of the energy {e:.1e} (limit {emax:.0e}), of the current {c:.1e} '
          f'({cmax:.0e})  {"ok" if ok else "FAIL"}')
print('FAILED' if bad else 'PASSED')
sys.exit(bool(bad))
