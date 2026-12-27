#!/usr/bin/env python3
"""Compare CQL3D netCDF output, variable by variable.

  compare_nc.py A B [--tol 0] [--ignore version] [--top 15] [--quiet]

A and B are two .nc files, or two directory trees written by run_cases.py, in
which case every .nc file under A is compared with the same path under B.
For each variable that differs it prints max|a-b| relative to max|a|.
Exit status is 1 if any variable differs by more than --tol, or is missing.
"""
import argparse, os, sys
import numpy as np
from scipy.io import netcdf_file


def load(path):
    f = netcdf_file(path, 'r', mmap=False)
    return {k: np.array(v.data) for k, v in f.variables.items()}


def compare(pa, pb, a):
    va, vb = load(pa), load(pb)
    rows, same = [], 0
    for k in sorted(set(va) | set(vb)):
        if k in a.ignore:
            continue
        if k not in va or k not in vb:
            rows.append((np.inf, k, 'only in ' + ('A' if k in va else 'B')))
            continue
        x, y = va[k], vb[k]
        if x.shape != y.shape:
            rows.append((np.inf, k, f'shape {x.shape} vs {y.shape}'))
        elif x.tobytes() == y.tobytes():
            same += 1
        elif x.dtype.kind in 'SU':
            rows.append((np.inf, k, 'text differs'))
        else:
            x, y = x.astype(float), y.astype(float)
            nan = np.isnan(x) != np.isnan(y)
            if nan.any():
                rows.append((np.inf, k, f'{nan.sum()} NaN mismatches'))
                continue
            ok = ~np.isnan(x)
            d = np.abs(x[ok] - y[ok])
            scale = np.abs(x[ok]).max() if ok.any() else 0.0
            rel = d.max() / scale if d.size and scale > 0 else (d.max() if d.size else 0.0)
            rows.append((rel, k, f'max|a-b|/max|a| = {rel:.2e}, max|a| = {scale:.3e}'))
    rows.sort(key=lambda r: -r[0])
    worst = rows[0][0] if rows else 0.0
    print(f'{os.path.basename(pa)}: {same} identical, {len(rows)} differ, worst {worst:.2e}')
    if not a.quiet:
        for r in rows[:a.top]:
            print(f'    {r[1]:20s} {r[2]}')
    return worst <= a.tol


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('A')
    p.add_argument('B')
    p.add_argument('--tol', type=float, default=0.0)
    p.add_argument('--ignore', default='version', help='comma-separated variable names')
    p.add_argument('--top', type=int, default=15)
    p.add_argument('--quiet', action='store_true')
    a = p.parse_args()
    a.ignore = set(a.ignore.split(','))
    if os.path.isdir(a.A):
        pairs = []
        for root, _, files in sorted(os.walk(a.A)):
            for f in sorted(files):
                full = os.path.join(root, f)
                if f.endswith('.nc') and not os.path.islink(full):
                    pairs.append((full, os.path.join(a.B, os.path.relpath(full, a.A))))
    else:
        pairs = [(a.A, a.B)]
    good = bool(pairs)
    for pa, pb in pairs:
        if not os.path.exists(pb):
            print(f'{os.path.basename(pa)}: missing in B')
            good = False
        else:
            good = compare(pa, pb, a) and good
    print('PASS' if good else 'DIFFERENT')
    sys.exit(not good)


if __name__ == '__main__':
    main()
