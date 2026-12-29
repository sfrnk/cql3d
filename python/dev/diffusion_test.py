#!/usr/bin/env python3
"""Radial transport against a one-dimensional diffusion equation.

  python3 python/dev/diffusion_test.py --exe exec/xcql3d_mpi [--out DIR]

With a diffusion coefficient that does not depend on velocity, the density must
follow V' dn/dt = d/drho (V' D dn/drho). This runs test 3 for 40 steps of 5 ms
with D=1 m2/s, without RF and pinch, with splitting and with it3drv, and for the
boundary conditions at the outer edge (f_bc_out), and solves the 1D equation with
the same mesh and time step. Test 5 does the same for two general species, H and D,
without beam. PASSED needs the number of particles within 1% and
the profile within 5%. The last cases have a pinch, which must hold the initial density
of each species: within 2%, or 1e-5 where it can be exact ("n" options and it3drv).
pinch="simple" corrects nothing; its error grows to 2.5% and stays there: limit 5%. The profile differs by 2 to 4% because of the mesh in pitch
angle: with f_bc_out=1 by 2.4, 0.6 and 0.05% for iy=80, 160 and 320. Takes 30 s.
"""
import argparse, glob, os, subprocess, sys, tempfile
import numpy as np
from scipy.io import netcdf_file

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PINCH = [('3', 'direct', 'simple', 0.05), ('3', 'direct', 'case3', 0.02), ('3', 'direct', 'case2n', 1e-5),
         ('3', 'it3drv', 'case2', 1e-5), ('5', 'direct', 'case3n', 1e-5), ('5', 'it3drv', 'case3', 1e-5)]
CASES = [('3', 'direct', -1.0), ('3', 'direct', 0.0), ('3', 'direct', 0.8), ('3', 'direct', 1.0),
         ('3', 'it3drv', -1.0), ('3', 'it3drv', 0.8), ('5', 'direct', 0.8), ('5', 'it3drv', -1.0),
         ('5', 'it3drv', 0.8)]
D, DT, STEPS = 1.0e4, 5.0e-3, 40


def command(a, out, case, soln, edge, pinch):
    c = [sys.executable, os.path.join(REPO, 'python/dev/run_cases.py'), '--exe', a.exe, '--out', out,
         '--cases', case, '--lrz', '15']
    if a.np:
        c += ['--np', str(a.np), '--threads', str(a.threads)]
    for s in ('iy=80', 'jx=120', f'nstop={STEPS}', 'nplot=99', 'nrstrt=1', f'dtr={DT}',
              "transp='enabled'", 'tfac=-1.', "lbdry(1)='conserv'", 'colmodl=1', f'difusr={D}',
              "urfmod='disabled'", f"pinch='{pinch}'", "relaxtsp='disabled'"):
        c += ['--set', s]
    if case == '5':
        c += ['--set', "frmod='disabled'", '--add', "setup:lbdry(2)='conserv',lossmode(1)='disabled','disabled'"]
    return c + ['--add', 'trsetup:difus_rshape(1)=1.,difus_rshape(2)=0.,difus_rshape(5)=0.,'
                f'f_bc_out={edge}', '--add', f'setup:soln_method="{soln}",gmres_tol=1.d-9']


def diffusion(v, edge, k):
    n0 = v['density'][:][0, :, k] * 1.0
    m = len(n0)
    dvol, h = v['dvol'][:] * 1.0, v['h_r'][:][-m:] * 1.0
    rho = v['rya'][:] * float(v['rhomax'].data)
    dr = np.append(np.diff(rho), rho[-1] - rho[-2])
    g = 4 * np.pi**2 * float(v['radmaj'].data) * h * D / dr      # conductance of the outer faces
    a = np.zeros((m, m))
    for l in range(m - 1):
        a[l, l] -= g[l]
        a[l, l + 1] += g[l]
        a[l + 1, l + 1] -= g[l]
        a[l + 1, l] += g[l]
    a[-1, -1] -= g[-1] * (1 - edge)
    if edge < 0:
        a[-1] = 0.0                                               # density held
    a = np.eye(m) - DT * a / dvol[:, None]
    n = n0
    for _ in range(STEPS):
        n = np.linalg.solve(a, n)
    return n0 @ dvol, n, dvol


p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--exe', required=True)
p.add_argument('--out', help='directory for the runs (default: a temporary one)')
p.add_argument('--np', type=int, default=1, help='MPI ranks, 0 for the serial version')
p.add_argument('--threads', type=int, default=3)
p.add_argument('--jobs', type=int, default=3, help='runs at the same time')
a = p.parse_args()
tmp = None if a.out else tempfile.TemporaryDirectory()
base = os.path.abspath(a.out or tmp.name)
os.makedirs(base, exist_ok=True)
bad = 0
cases = [(c, s, e, 'disabled', 0.0) for c, s, e in CASES] + [(c, s, -1.0, w, tol) for c, s, w, tol in PINCH]
for i in range(0, len(cases), a.jobs):
    runs = []
    for case, soln, edge, pinch, tol in cases[i:i + a.jobs]:
        out = os.path.join(base, f'{case}_{soln}_{edge}_{pinch}')
        runs.append((case, soln, edge, pinch, tol, out, subprocess.Popen(
                     command(a, out, case, soln, edge, pinch), cwd=REPO,
                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)))
    for case, soln, edge, pinch, tol, out, r in runs:
        name = f'test {case} {soln:7s} ' + (f'f_bc_out={edge:4.1f}' if pinch == 'disabled' else f'pinch={pinch:7s}')
        text = r.communicate()[0]
        nc = [f for f in glob.glob(f'{out}/test{case}/*.nc') if 'krf' not in f and '_flux_' not in f and
              not os.path.basename(f).startswith(('drrd', 'genray'))]
        if r.returncode or not nc:
            print(f'{name}  FAIL, no output\n{text}')
            bad += 1
            continue
        v = netcdf_file(nc[0], mmap=False).variables
        for k in range(2 if case == '5' else 1):
            if pinch != 'disabled':
                n = v['density'][:][:, :, k] * 1.0
                change = np.abs(n[-1] / n[0] - 1).max()
                ok = change < tol
                bad += not ok
                print(f'{name} species {k + 1}: largest change of the density '
                      f'{change:.1e}  {"ok" if ok else "FAIL"}')
                continue
            total, n1, dvol = diffusion(v, edge, k)
            n = v['density'][:][-1, :, k]
            left, left1, prof = n @ dvol / total, n1 @ dvol / total, np.abs(n / n1 - 1).max()
            ok = abs(left / left1 - 1) < 0.01 and prof < 0.05
            bad += not ok
            print(f'{name} species {k + 1}: particles left {left:.4f}, 1D equation {left1:.4f}, '
                  f'largest difference of the profile {100 * prof:.1f}%  {"ok" if ok else "FAIL"}')
print('FAILED' if bad else 'PASSED')
sys.exit(bool(bad))
