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
angle: with f_bc_out=1 by 2.4, 0.6 and 0.05% for iy=80, 160 and 320. At the end test 3 is
repeated with the same surfaces and profiles, but named by the poloidal flux
(radcoord="sqpolflx" and "polflx"): density and f must agree within 0.1%. Takes 40 s.
"""
import argparse, glob, os, subprocess, sys, tempfile
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.io import netcdf_file

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PINCH = [('3', 'direct', 'simple', 0.05), ('3', 'direct', 'case3', 0.02), ('3', 'direct', 'case2n', 1e-5),
         ('3', 'it3drv', 'case2', 1e-5), ('5', 'direct', 'case3n', 1e-5), ('5', 'it3drv', 'case3', 1e-5)]
CASES = [('3', 'direct', -1.0), ('3', 'direct', 0.0), ('3', 'direct', 0.8), ('3', 'direct', 1.0),
         ('3', 'it3drv', -1.0), ('3', 'it3drv', 0.8), ('5', 'direct', 0.8), ('5', 'it3drv', -1.0),
         ('5', 'it3drv', 0.8)]
D, DT, STEPS = 1.0e4, 5.0e-3, 40


def command(a, out, case, soln, edge, pinch, extra=()):
    c = [sys.executable, os.path.join(REPO, 'python/dev/run_cases.py'), '--exe', a.exe, '--out', out,
         '--cases', case]
    c += ['--add', 'setup0:lrz=15,lrzmax=15'] if extra else ['--lrz', '15']      # --lrz would replace rya
    if a.np:
        c += ['--np', str(a.np), '--threads', str(a.threads)]
    for s in ('iy=80', 'jx=120', f'nstop={STEPS}', 'nplot=99', 'nrstrt=1', f'dtr={DT}',
              "transp='enabled'", 'tfac=-1.', "lbdry(1)='conserv'", 'colmodl=1', f'difusr={D}',
              "urfmod='disabled'", f"pinch='{pinch}'", "relaxtsp='disabled'"):
        c += ['--set', s]
    if case == '5':
        c += ['--set', "frmod='disabled'", '--add', "setup:lbdry(2)='conserv',lossmode(1)='disabled','disabled'"]
    for s in extra:
        c += ['--add', s]
    return c + ['--add', 'trsetup:difus_rshape(1)=1.,difus_rshape(2)=0.,difus_rshape(5)=0.,'
                f'f_bc_out={edge}', '--add', f'setup:soln_method="{soln}",gmres_tol=1.d-9']


def diffusion(v, edge, k):
    n0 = v['density'][:][0, :, k] * 1.0
    m = len(n0)
    dvol, h = v['dvol'][:] * 1.0, v['h_r'][:][-m:] * 1.0
    rho = v['rz'][:] * 1.0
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


def output(out, case):
    """The .nc file of a run"""
    nc = [f for f in glob.glob(f'{out}/test{case}/*.nc') if 'krf' not in f and '_flux_' not in f and
          not os.path.basename(f).startswith(('drrd', 'genray'))]
    return netcdf_file(nc[0], mmap=False).variables if nc else None


def labels(a, base):
    """The same surfaces with different radcoord. Returns the number of failures"""
    def start(name, soln, pinch, rya, x):
        """x: the label at 41 values t of the toroidal radius, for the profiles"""
        t = np.linspace(0, 1, 41)
        n, temp = 2.6e13 * (1 - .8 * t**2)**1.2 + 1e12, 2. * (1 - .9 * t**2) + .1
        text = [','.join(f'{q:.12g}' for q in r) for r in (rya, x, n, temp)]
        s = (f'setup:radcoord="{name}",rya(1)={text[0]},iprone="spline",iprote="spline",iproti="spline",njene=41,'
             f'ryain(1)={text[1]},tein(1)={text[3]},tiin(1)={text[3]},zeffin(1)=41*1.5,elecin(1)=41*0.,'
             + ','.join(f'enein(1,{k})={text[2]}' for k in range(1, 7)))
        out = os.path.join(base, f'label_{name}_{soln}_{pinch}')
        return out, subprocess.Popen(command(a, out, '3', soln, -1.0, pinch, [s]), cwd=REPO,
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)

    def finish(run):
        text = run[1].communicate()[0]
        v = output(run[0], '3')
        if run[1].returncode or v is None:
            print(text)
            return None
        return v

    kinds, rya = (('direct', 'disabled'), ('it3drv', 'case3')), .01 + .96 * (np.arange(15) + .5) / 15
    ref = [finish(r) for r in [start('sqtorflx', *k, rya, np.linspace(0, 1, 41)) for k in kinds]]
    if None in ref:
        print('radcoord  FAIL, no output')
        return 1
    v, bad = ref[0], 0
    axis, edge = float(v['psimag'].data), float(v['psilim'].data)
    s = np.sqrt((axis - v['equilpsi'].data[-15:]) / (axis - edge))         # square root of the poloidal flux
    x = CubicSpline(np.r_[0., rya, 1.], np.r_[0., s, 1.])(np.linspace(0, 1, 41))
    x[0], x[-1] = 0., 1.
    runs = [(name, k, ref[i], start(name, *kinds[i], s**p, x**p))
            for i, k in enumerate(kinds) for name, p in (('sqpolflx', 1), ('polflx', 2))]
    for name, k, r, run in runs:
        v = finish(run)
        text = f'test 3 {k[0]:7s} radcoord={name:8s} pinch={k[1]:8s} '
        if v is None:
            print(text + 'FAIL, no output')
            bad += 1
            continue
        n, m = r['density'].data[-1, :, 0], v['density'].data[-1, :, 0]
        if np.abs(v['equilpsi'].data - r['equilpsi'].data).max() > 1e-3 * abs(axis - edge):
            print(text + 'FAIL, the surfaces are not the same')
            bad += 1
            continue
        dn, df = np.abs(n - m).max() / n.max(), np.abs(r['f'].data - v['f'].data).max() / r['f'].data.max()
        ok = dn < 1e-3 and df < 1e-3
        bad += not ok
        print(f'{text}n(0) {r["density"].data[0, 0, 0]:.3e} to {m[0]:.3e}, with "sqtorflx" {n[0]:.3e}; largest '
              f'difference of n {dn:.1e}, f {df:.1e}  {"ok" if ok else "FAIL"}')
    return bad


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
        v = output(out, case)
        if r.returncode or v is None:
            print(f'{name}  FAIL, no output\n{text}')
            bad += 1
            continue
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
bad += labels(a, base)
print('FAILED' if bad else 'PASSED')
sys.exit(bool(bad))
