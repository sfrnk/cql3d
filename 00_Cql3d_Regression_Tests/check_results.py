#!/usr/bin/env python3
"""Compare regression test results with the reference results. Pass/fail.

  python3 python/dev/run_cases.py --exe exec/xcql3d_mpi --np 4 --out DIR
  python3 00_Cql3d_Regression_Tests/check_results.py DIR

DIR has one directory per test (test1.0, test1.1, test2, ... test7), as made by
run_cases.py. Tests that were not run are skipped. For each variable in the .nc
files, max|a-b| / max|reference| must be below the tolerance in the reference
archive. Tolerances come from the spread between three builds (gfortran serial,
gfortran MPI, Intel MPI): 5 times the spread, at least 1e-6. Variables that are
only roundoff (spread above 1%) are listed in the archive with tolerance null,
and not checked.

After an intended change of results, make a new archive from runs of the three
builds, the first one being the reference:
  check_results.py --make test_results_YYMMDD.zip DIR_serial DIR_mpi DIR_intel
Requires numpy and scipy.
"""
import argparse, io, json, os, sys, warnings, zipfile
import numpy as np
from scipy.io import netcdf_file

HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(HERE, 'test_results_261229.zip')
SKIP = ('_krf', 'genray', '_flux_')      # ray data copies and flux plots
FLOOR, FACTOR, NOISE = 1e-6, 5.0, 1e-2


def variables(source):
    warnings.simplefilter('ignore')
    v = netcdf_file(source, 'r', mmap=False).variables
    return {k: np.array(x.data, dtype=float) if x.data.dtype.kind in 'fiu' else x.data.tobytes()
            for k, x in v.items() if k != 'version'}


def difference(a, b):
    """max|a-b|/max|a|, or inf if shape or type differ or a NaN is only in one"""
    if isinstance(a, bytes) or isinstance(b, bytes):
        return 0.0 if type(a) is type(b) and a == b else np.inf
    if a.shape != b.shape:
        return np.inf
    if a.size == 0 or np.array_equal(a, b, equal_nan=True):
        return 0.0
    if not np.array_equal(np.isfinite(a), np.isfinite(b)):
        return np.inf
    ok = np.isfinite(a)
    big = np.abs(a[ok]).max(initial=0.0)
    d = np.abs(a[ok] - b[ok]).max(initial=0.0)
    return d / big if big > 0 else (0.0 if d == 0 else np.inf)


def files(d):
    for test in sorted(os.listdir(d)):
        p = os.path.join(d, test)
        if test.startswith('test') and os.path.isdir(p):
            for f in sorted(os.listdir(p)):
                if f.endswith('.nc') and not os.path.islink(os.path.join(p, f)) \
                        and not any(s in f for s in SKIP):
                    yield f'{test}/{f}'


def make(out, dirs):
    tol = {}
    with zipfile.ZipFile(out, 'w', zipfile.ZIP_DEFLATED, compresslevel=9) as z:
        for f in files(dirs[0]):
            ref = variables(os.path.join(dirs[0], f))
            others = [variables(os.path.join(d, f)) for d in dirs[1:]]
            tol[f] = {}
            for k, a in ref.items():
                s = max([difference(a, o[k]) for o in others] or [0.0])
                tol[f][k] = None if s > NOISE else max(FLOOR, FACTOR * s)
            z.write(os.path.join(dirs[0], f), f)
        for t in sorted({f.split('/')[0] for f in tol}):
            for g in sorted(os.listdir(os.path.join(dirs[0], t))):
                if g.startswith('log'):
                    z.write(os.path.join(dirs[0], t, g), f'{t}/{g}')
        z.writestr('tolerances.json', json.dumps(tol, indent=1))
    n = sum(len(v) for v in tol.values())
    off = sorted({f'{f.split("/")[0]}:{k}' for f, v in tol.items() for k, t in v.items() if t is None})
    print(f'{out}: {len(tol)} files, {n} variables, {len(off)} not checked: {" ".join(off)}')


def check(d, ref, top, quiet=False):
    """Number of files with differences. quiet: print only these, and count it as one if nothing was compared"""
    bad = done = 0
    with zipfile.ZipFile(ref) as z:
        tol = json.loads(z.read('tolerances.json'))
        for f, limits in tol.items():
            if not os.path.isdir(os.path.join(d, f.split('/')[0])):
                if not quiet:
                    print(f'skip  {f} (test not run)')
                continue
            done += 1
            path = os.path.join(d, f)
            if not os.path.exists(path):
                print(f'FAIL  {f}: no such file')
                bad += 1
                continue
            a, b = variables(io.BytesIO(z.read(f))), variables(path)
            # A text that is empty in the reference was not written then: mnemonic with more than
            # 64 characters, before c[436]
            fails = [(difference(a[k], b[k]) if k in b else np.inf, k, t)
                     for k, t in limits.items() if t is not None
                     and not (isinstance(a[k], bytes) and not a[k].strip(b'\0'))]
            fails = sorted((x for x in fails if not x[0] <= x[2]), reverse=True)
            bad += bool(fails)
            if fails or not quiet:
                print(f'{"FAIL" if fails else "ok  "}  {f}' + (f': {len(fails)} variables' if fails else ''))
            for e, k, t in fails[:top]:
                print(f'        {k:20s} {e:9.2e}  tolerance {t:.1e}')
    if quiet:
        return bad if done else 1
    print('FAILED' if bad else 'PASSED')
    return bad


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('dirs', nargs='+')
    p.add_argument('--ref', default=REF)
    p.add_argument('--make', metavar='ZIP')
    p.add_argument('--top', type=int, default=8, help='failed variables to list per file')
    a = p.parse_args()
    if a.make:
        make(a.make, a.dirs)
    else:
        sys.exit(1 if check(a.dirs[0], a.ref, a.top) else 0)
