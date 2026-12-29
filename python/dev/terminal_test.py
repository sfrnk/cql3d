#!/usr/bin/env python3
"""Test cql3d_pre.py and cql3d_post.py with the runs in a directory.

  python3 python/dev/trial_runs.py --exe exec/xcql3d_serial --jobs 8 --out DIR
  python3 python/dev/terminal_test.py DIR                     half a minute

For every cqlinput with an .nc file below DIR:
- profiles, meshes and flux surfaces of cql3d_input.py, which rebuilds in Python what the code sets
  up, are compared with those of the first step in the .nc file. Run this after changing aindflt,
  aindfpa, ainsetva, profiles, tdxinitl, micxinit, eqorbit or the default of a namelist variable;
- all plots of both programs are drawn at two sizes: no error, and no line that is too wide.
  A message that the run has no such data, for example no RF power, is not an error. In a
  directory of trial_runs.py this is done for the runs in DRAW, which differ in their data
  (--all: for all runs), in another directory for all.
The last line is PASSED or FAILED.
"""
import argparse
import concurrent.futures as cf
import os
import re
import subprocess
import sys

import numpy as np
from scipy.io import netcdf_file

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, HERE)
import cql3d_input as ci  # noqa: E402

LIMIT = {'q': 1e-2, 'bmin': 1e-2, 'R out': 1e-2, 'rho max': 1e-2, 'radius (cm)': 1e-2, 'boundary': 1}     # others: 1e-9
SIZES = (('80x24', '--no-color'), ('150x45', '--color'))
INTENDED = ('No power from beams or RF', 'No current or electric field', 'the file does not have f (netcdfshort',
            'profiles need a run with more than one surface')        # messages for runs without these data
ENV = dict(os.environ, PYTHONIOENCODING='utf-8', OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
# Of trial_runs.py: ohmic, RF with one species, no up-down symmetry, beam and RF with two species,
# transport (three files), no data for plots, CQLP, one surface, f on some surfaces only, restart,
# no eqdsk, RF coefficients from files
DRAW = ('t2', 't3', 't4', 'plot5', 't7', 'noplot', 'cqlp', 'one', 'part', 'restart', 'miller', 'iters')
POST = ('summary', 'profiles', 'history', 'power', 'current', 'contours', 'cuts')


def find(top):
    """(cqlinput, its main .nc files) of all runs below top"""
    for path, _, files in sorted(os.walk(top)):
        if 'cqlinput' not in files:
            continue
        ncs = []
        for name in sorted(files):
            full = os.path.join(path, name)
            if name.endswith('.nc') and not os.path.islink(full):
                try:
                    if {'lrindx', 'density', 'rya'} <= set(netcdf_file(full, mmap=False).variables):
                        ncs.append(full)
                except (TypeError, ValueError):                     # netCDF-4, or not a complete file
                    pass
        yield os.path.join(path, 'cqlinput'), ncs


def rel(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.nanmax(np.abs(a - b) / np.maximum(np.abs(b), 1e-30)))


def compare(cqlinput, nc):
    """{quantity: largest relative difference}, and what cannot be compared"""
    v = netcdf_file(nc, mmap=False).variables
    inp = ci.Input(cqlinput)
    if os.path.basename(nc) != inp.mnemonic + '.nc':                 # test 7 makes three files in turn
        return {}, 'from another cqlinput'
    if inp.nlrestrt != 'disabled':
        return {}, 'restart'
    p = ci.Plasma(inp)
    eq = ci.Equilibrium(inp, p.rya[1:])
    n, nt, out = p.nr, v['density'].data.shape[-1], {}
    if nt != p.n:
        return {'number of species': float(abs(nt - p.n))}, ''
    if n > 1:                                                        # with one, the file has the unused rya
        out['rya'] = rel(p.rya[1:], v['rya'].data)
    den = v['density'].data[0].reshape(-1, nt)
    m = min(len(den), n)
    out['density'] = max(rel(p.density[k][1:][:m], den[:m, k]) for k in range(nt))
    if 'temp' in v:
        temp = v['temp'].data
        temp = (temp[0] if temp.ndim == 3 else temp).reshape(-1, nt)[-n:]
        out['temperature'] = max(rel(p.temp[k][1:], temp[:, k]) for k in range(nt))
    if p.zeff is not None:
        out['Zeff'] = rel(p.zeff[1:], v['zeff'].data[0])
    field = v['elecfld'].data[0][-n:]
    out['electric field'] = float(np.abs(p.elecfld[1:] - field).max() / max(np.abs(field).max(), 1e-30))
    x, vnorm, _ = p.momentum()
    out['momentum mesh'] = max(rel(x[1:], v['x'].data[1:]), rel(vnorm, v['vnorm'].data))
    if np.any(v['qsafety'].data):                                    # not set for eqsource="miller"
        out['q'] = rel(eq.q if eq.qfile is None else eq.qfile, v['qsafety'].data)
    out['bmin'] = rel(eq.bmin, v['bmidplne'].data)
    out['R out'] = rel(eq.rout, v['solrz'].data.max(1))
    out['rho max'] = rel(eq.rho_max, v['rhomax'].data)
    if 'rz' in v:                                                    # since c[455]
        out['radius (cm)'] = rel(eq.rz, v['rz'].data[-n:])
    if inp.cqlpmod != 'enabled':
        solved = v['lrindx'].data[-len(v['itl'].data):] - 1          # lrzmax > lrz: f on some surfaces only
        out['boundary'] = float(np.abs(p.pitch(eq)[1][solved] - v['itl'].data).max())
    return out, ''


def draw(program, *args):
    """What is wrong with the output of a program, or ''"""
    for size, color in SIZES:
        r = subprocess.run([sys.executable, os.path.join(HERE, program), *args, '--size', size, color],
                           capture_output=True, text=True, env=ENV)
        width = max(len(s) for s in re.sub(r'\x1b\[[0-9;]*m', '', r.stdout).split('\n'))
        if len(r.stderr.strip().split('\n')) == 1 and any(s in r.stderr for s in INTENDED):
            return ''
        if r.returncode or r.stderr:
            return f'{program} {" ".join(args[:-1])}: status {r.returncode}, {r.stderr.strip()[-300:]}'
        if width > int(size.split('x')[0]):
            return f'{program} {" ".join(args[:-1])}: {width} columns at {size}'
    return ''


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('directory', help='directory with runs, for example from trial_runs.py')
    parser.add_argument('--jobs', type=int, default=8, help='plots drawn at once (default 8)')
    parser.add_argument('--all', action='store_true', help='draw the plots of all runs')
    args = parser.parse_args()
    runs = list(find(args.directory))
    if not runs:
        parser.error(f'no cqlinput below {args.directory}')
    bad = 0
    print(f'{"run":22} largest difference (relative; boundary: mesh points)')
    for cqlinput, ncs in runs:
        name = os.path.relpath(os.path.dirname(cqlinput), args.directory)
        for nc in ncs:
            try:
                diff, why = compare(cqlinput, nc)
            except ci.NotCovered as e:
                diff, why = {}, f'not covered: {e}'
            off = {k: d for k, d in diff.items() if not d <= LIMIT.get(k, 1e-9)}
            bad += bool(off)
            large = {k: d for k, d in diff.items() if d > 1e-9}
            print(f'{name:22} ' + ('FAIL ' if off else 'ok   ') + (why or ', '.join(
                f'{k} {d:.1g}' for k, d in (off or large).items()) or 'exact'))
    some = [r for r in runs if os.path.relpath(r[0], args.directory).split(os.sep)[0] in DRAW]
    some = runs if args.all or not some else some
    jobs = [('cql3d_pre.py', c) for c, _ in some] + [('cql3d_post.py', w, nc) for _, ncs in some for nc in ncs for w in POST]
    with cf.ThreadPoolExecutor(args.jobs) as pool:
        wrong = [w for w in pool.map(lambda job: draw(*job), jobs) if w]
    print('\n'.join([f'{len(jobs)} plots of {len(some)} runs drawn, {len(wrong)} with errors'] + wrong))
    print('FAILED' if bad or wrong else 'PASSED')
    return 1 if bad or wrong else 0


if __name__ == '__main__':
    sys.exit(main())
