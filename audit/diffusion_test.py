#!/usr/bin/env python3
"""Radial transport against a one-dimensional diffusion equation.

  python3 audit/diffusion_test.py --exe ./xcql3d_mpi.wsl_gfortran [--out DIR]

With a diffusion coefficient that does not depend on velocity, the density must
follow V' dn/dt = d/drho (V' D dn/drho). This runs test 3 for 40 steps of 5 ms
with D=1 m2/s, without RF and pinch, with splitting and with it3drv, and for the
boundary conditions at the outer edge (f_bc_out), and solves the 1D equation with
the same mesh and time step. PASSED needs the number of particles within 1% and
the profile within 5%. The profile differs by 2 to 4% because of the mesh in pitch
angle: with f_bc_out=1 by 2.4, 0.6 and 0.05% for iy=80, 160 and 320. Takes 10 s.
"""
import argparse, glob, os, subprocess, sys, tempfile
import numpy as np
from scipy.io import netcdf_file

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CASES = [('direct', -1.0), ('direct', 0.0), ('direct', 0.8), ('direct', 1.0),
         ('it3drv', -1.0), ('it3drv', 0.8)]
D, DT, STEPS = 1.0e4, 5.0e-3, 40


def command(a, out, soln, edge):
    c = [sys.executable, os.path.join(REPO, 'audit/run_cases.py'), '--exe', a.exe, '--out', out,
         '--cases', '3', '--lrz', '15']
    if a.np:
        c += ['--np', str(a.np), '--threads', str(a.threads)]
    for s in ('iy=80', 'jx=120', f'nstop={STEPS}', 'nplot=99', 'nrstrt=1', f'dtr={DT}',
              "transp='enabled'", 'tfac=-1.', "lbdry(1)='conserv'", 'colmodl=1', f'difusr={D}',
              "urfmod='disabled'", "pinch='disabled'", "relaxtsp='disabled'"):
        c += ['--set', s]
    return c + ['--add', 'trsetup:difus_rshape(1)=1.,difus_rshape(2)=0.,difus_rshape(5)=0.,'
                f'f_bc_out={edge}', '--add', f'setup:soln_method="{soln}",gmres_tol=1.d-9']


def diffusion(v, edge):
    n0 = v['density'][:][0, :, 0] * 1.0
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
for i in range(0, len(CASES), a.jobs):
    runs = []
    for soln, edge in CASES[i:i + a.jobs]:
        out = os.path.join(base, f'{soln}_{edge}')
        runs.append((soln, edge, out, subprocess.Popen(command(a, out, soln, edge), cwd=REPO,
                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)))
    for soln, edge, out, r in runs:
        text = r.communicate()[0]
        nc = [f for f in glob.glob(f'{out}/test3/*.nc') if 'krf' not in f and '_flux_' not in f]
        if r.returncode or not nc:
            print(f'{soln:7s} f_bc_out={edge:4.1f}  FAIL, no output\n{text}')
            bad += 1
            continue
        v = netcdf_file(nc[0], mmap=False).variables
        total, n1, dvol = diffusion(v, edge)
        n = v['density'][:][-1, :, 0]
        left, left1, prof = n @ dvol / total, n1 @ dvol / total, np.abs(n / n1 - 1).max()
        ok = abs(left / left1 - 1) < 0.01 and prof < 0.05
        bad += not ok
        print(f'{soln:7s} f_bc_out={edge:4.1f}  particles left {left:.4f}, 1D equation {left1:.4f}, '
              f'largest difference of the profile {100 * prof:.1f}%  {"ok" if ok else "FAIL"}')
print('FAILED' if bad else 'PASSED')
sys.exit(bool(bad))
