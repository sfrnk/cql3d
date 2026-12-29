#!/usr/bin/env python3
"""What a cqlinput will give, in the terminal, before a run.

  cql3d_pre.py                          all, from cqlinput in this directory
  cql3d_pre.py summary run1/cqlinput
  cql3d_pre.py profiles --time 0,0.01   for time-dependent profiles
  cql3d_pre.py equil --harmonics 5

summary   species, meshes, time steps, what is switched on, input files, and mistakes
equil     flux surfaces of the radial mesh, limiter, rays, cyclotron resonances, q and |B|
profiles  density and temperature of all species, Zeff and electric field
mesh      radial, momentum and pitch angle mesh, and how well it resolves the thermal particles

Mesh, equilibrium and profiles are built like in the code (cql3d_input.py). What cannot be
built before a run is said, for example profiles from TSC or NIMROD files.

Needs numpy, scipy and plotext 5.3 (python3 -m pip install --user 'plotext>=5.3,<6').
"""
import argparse
import os
import sys
import textwrap

import numpy as np
from scipy.io import netcdf_file

import cql3d_input as ci
from cql3d_post import head, numbers, show, titled
from termplot import E_COLOR, GRAY, GREEN, ION_COLORS, RED, Curve, Screen, beside

PLOTS = ('summary', 'equil', 'profiles', 'mesh')
COLORS = [E_COLOR] + ION_COLORS


class Case:
    """Input, plasma and equilibrium; built when first used. problems: why something is missing"""

    def __init__(self, file):
        self.inp = ci.Input(file)
        self._plasma, self._eq = {}, None

    def plasma(self, t=0.):
        if t not in self._plasma:
            self._plasma[t] = ci.Plasma(self.inp, t)
        return self._plasma[t]

    @property
    def eq(self):
        if self._eq is None:
            self._eq = ci.Equilibrium(self.inp, self.plasma().rya[1:])
        return self._eq

    def color(self, j):
        """One color for the electrons, others for the ions with the same mass and charge"""
        p = self.plasma()
        if p.electron[j]:
            return E_COLOR
        kinds = list(dict.fromkeys((round(m / ci.PROTON, 1), z) for m, z, e in zip(p.mass, p.z, p.electron) if not e))
        return ION_COLORS[kinds.index((round(p.mass[j] / ci.PROTON, 1), p.z[j])) % len(ION_COLORS)]


def on(value):
    return str(value).strip() not in ('disabled', 'notset', '')


def wrap(screen, title, items):
    """title: item, item, ... over several lines"""
    return textwrap.wrap(f'{title}: ' + ',  '.join(items), screen.width, initial_indent='  ',
                         subsequent_indent='    ', break_on_hyphens=False) if items else []


def fold(screen, lines, mark=None):
    """Long lines broken at blanks, with their indentation. mark: before the text, for warnings"""
    out = []
    for s in lines:
        indent = s[:len(s) - len(s.lstrip())]
        if mark:
            out += [screen.paint(t, RED) for t in textwrap.wrap(s, screen.width, initial_indent=f'  {mark} ',
                                                                subsequent_indent='    ')]
        else:
            out += [s] if len(s) <= screen.width else textwrap.wrap(
                s.strip(), screen.width, initial_indent=indent, subsequent_indent=indent + '    ')
    return out


# --------------------------------------------------------------------------- summary

def rf_files(inp):
    """Names of the ray files of each wave type (urfinitl)"""
    types = [str(t).strip() for t in inp.rftype.data if on(t)]
    names = [str(f).strip() for f in inp.rffile.data[:len(types)]]
    nc = inp.rfread == 'netcdf'
    if nc and names and names[0] == 'mnemonic':
        return types, [f'{inp.mnemonic}_rf' + (f'.{k}' if k else '') + '.nc' for k in range(len(types))]
    return types, [f if f != 'notset' else {'ec': 'rayech'}.get(t, 'ray' + t) + ('.nc' if nc else '')
                   for t, f in zip(types, names)]


def files(inp):
    """(name, what it is) of all files that the run will read"""
    out = []
    if inp.eqmod == 'enabled' and inp.eqsource == 'eqdsk':
        out.append((inp.eqdskin, 'equilibrium'))
    if inp.eqmod == 'enabled' and inp.eqsource in ('topeol', 'tsc'):
        out.append(({'topeol': 'topeol', 'tsc': 'tscinp'}[inp.eqsource], 'equilibrium'))
    if inp.urfmod == 'enabled':
        types, names = rf_files(inp)
        out += [(f, f'rays, {t}') for t, f in zip(types, names)]
    if on(inp.rdcmod):
        out += [(str(f), 'RF coefficients') for f in inp.rdcfile.data[:inp.nrdc] if on(f)]
    if inp.transp == 'enabled' and str(inp.difus_io[1]).startswith('drrdrin') or inp.difus_io[1] == 'drrin':
        out.append((inp.difus_io_file, 'transport coefficients'))
    out += [(str(inp.lossfile[k]), 'losses') for k in range(1, inp.ngen + 1) if inp.lossmode[k] == 'frm_file']
    if on(inp.nlrestrt):
        out.append(('distrfunc.nc', 'f for the restart'))
    if on(inp.read_data):
        out += [(str(f), 'data') for f in inp.read_data_filenames.data if on(f)]
    if inp.frmod == 'enabled' and inp.read_birth_pts == 'enabled':
        out += [(str(f), 'birth points') for f in inp.birth_pts_files.data[:inp.nbirth_pts_files]]
    elif inp.frmod == 'enabled' and inp.iexcit == 5 and not os.path.isdir('/usr/local/adas_dir'):
        out.append(('adas_dir', 'cross sections for the beams'))
    return list(dict.fromkeys(out))


def included(inp):
    """What is switched on"""
    out = []
    if inp.urfmod == 'enabled':
        types = rf_files(inp)[0]
        out.append('RF from ray data (' + (', '.join(types) or 'no rftype!') + ')')
    if on(inp.rdcmod):
        out.append(f'RF from diffusion coefficients (rdcmod="{inp.rdcmod}", {inp.nrdc} file{"s" * (inp.nrdc > 1)})')
    if on(inp.vlfmod):
        out.append(f'simple RF model vlf ({inp.vlfmodes:g} mode{"s" * (inp.vlfmodes > 1)})')
    if on(inp.vlhmod):
        out.append('simple LH model vlh')
    if inp.frmod == 'enabled':
        n = inp.nbeams
        e, p = [' and '.join(dict.fromkeys(f'{x:.4g}' for x in a)) for a in (inp.ebkev.data[:n], inp.bptor.data[:n] * 1e-6)]
        out.append(f'{n} neutral beam{"s" * (n > 1)}, {p} MW, {e} keV' +
                   (f', from {inp.beampon:g} to {inp.beampoff:g} s' if inp.beamplse == 'enabled' else ''))
    if inp.transp == 'enabled':
        out.append(f'radial transport (difusr={inp.difusr:.4g} cm^2/s' + (f', pinch "{inp.pinch}")' if on(inp.pinch) else ')'))
    for name, text in (('bootst', 'bootstrap current, formula'), ('bootcalc', 'bootstrap current, computed'),
                       ('ampfmod', 'Ampere-Faraday equations'), ('knockon', 'knock-on electrons'),
                       ('syncrad', 'synchrotron radiation'), ('bremsrad', 'bremsstrahlung'),
                       ('sigmamod', 'fusion rates'), ('softxry', 'soft X-rays'), ('npa_diag', 'neutral particle analyzer'),
                       ('nlrestrt', 'restart'), ('imp_depos_method', 'impurity deposition'), ('tavg', 'time averages')):
        if on(getattr(inp, name)):
            value = str(getattr(inp, name))
            out.append(text + (f' ({name}="{value}")' if value != 'enabled' else ''))
    if inp.efswtch in ('method2', 'method3', 'method4', 'method5', 'method6'):
        out.append(f'electric field from a target current (efswtch="{inp.efswtch}")')
    for k in range(1, inp.ngen + 1):
        if on(inp.lossmode[k]):
            out.append(f'losses of species {k} ("{inp.lossmode[k]}")')
        if on(inp.torloss[k]):
            out.append(f'radial losses of species {k} ("{inp.torloss[k]}")')
    asorz = inp.asorz.data
    if inp.soucoord != 'disabled' and asorz.max() > 0.:
        out.append('particle source for species ' + ', '.join(str(k + 1) for k in range(inp.ngen) if asorz[k].max() > 0.))
    return out


def summary(case, screen, args):
    v = case.inp
    mode = '  (CQLP: along the magnetic field)' if v.cqlpmod == 'enabled' else ''
    head(screen, f'{min(os.path.relpath(v.file), v.file, key=len)}: output {v.mnemonic}.nc{mode}')
    out, bad = [], []
    try:
        p = case.plasma()
    except ci.NotCovered as error:
        p = None
        bad.append(f'Not shown before a run: {error}')
    lrz, ls = v.lrz or v.source.par['lrza'], v.ls or v.source.par['lsa']
    if p is not None:
        out += ['', '                                  density (cm^-3)      temperature (keV)',
                '    species    role         Z  mass    axis      edge      axis      edge']
        for j, name in enumerate(p.names):
            m = f'{p.mass[j] / ci.PROTON:5.4g}' if not p.electron[j] else f'1/{ci.PROTON / p.mass[j]:.0f}'
            role = 'general' if j < p.ngen else 'added' if j in p.added else 'Maxwellian'
            d, t = p.density[j], p.temp[j]
            out.append(f'  {j + 1:<2d}{name[:9]:9s}  {role:10s} {p.z[j]:4g} {m:>6s} {d[1]:9.2e} {d[-1]:9.2e} {t[1]:9.4g} {t[-1]:9.4g}')
    out.append('')
    table, out = out, []
    try:
        x, _, energy = p.momentum() if p else (None, None, None)
        top = '' if not p else ', up to ' + ', '.join(dict.fromkeys(
            f'{energy[j][-1]:.5g} keV ({p.names[j]})' for j in range(p.ngen)))
    except ci.NotCovered as error:
        top = ''
        bad.append(f'Not shown before a run: {error}')
    if v.cqlpmod == 'enabled':
        out.append(f'  Mesh: {ls} positions along the field, {v.jx} momenta, {v.iy + v.iy % 2} pitch angles{top}')
    else:
        out.append(f'  Mesh: {lrz} surface{"s" * (lrz != 1)}, {v.jx} momenta, {v.iy + v.iy % 2} pitch angles{top}')
        if v.lrzmax > lrz:
            out.append(f'  Solution on {lrz} of {v.lrzmax} surfaces (lrindx)')
    n = (ls if v.cqlpmod == 'enabled' else lrz) * v.jx * (v.iy + v.iy % 2)
    size = 8e-6 * n * v.ngen
    out.append(f'  {n / 1e6:.3g} million unknowns for each of {v.ngen} general species; one f takes ' +
               (f'{size:.0f} MB' if size > 10 else f'{size:.2g} MB'))
    t = v.dtr_steps()
    changes = [f'{d:g} s from step {i}' for i, d in sorted(zip(v.nondtr1.data, v.dtr1.data)) if 0 < i <= v.nstop]
    out.append(f'  Time: {v.nstop} step{"s" * (v.nstop != 1)} of {v.dtr:g} s' + ''.join(', ' + c for c in changes) +
               f', until {t[-1]:.4g} s')
    solver = {'direct': f'LU on each surface (lu_method="{v.lu_method}")', 'itsol': 'GMRES on each surface',
              'it3dv': 'GMRES for all surfaces', 'it3drv': 'GMRES for all surfaces with transport'}
    split = v.transp == 'enabled' and v.soln_method != 'it3drv'
    out += wrap(screen, 'Solver', ['operator splitting (implct="disabled")' if v.implct == 'disabled' else
                                   solver.get(v.soln_method, v.soln_method)] + ['transport by splitting'] * split)
    f = {'disabled': 'of the last step', 'enabled': 'none', 'longer_f': 'of all steps',
         'lngshrtf': 'of the steps ' + ', '.join(str(i) for i in v.nsave.data if 0 <= i <= v.nstop)}
    out += wrap(screen, 'Output', [f'f {f.get(v.netcdfshort, v.netcdfshort)}' if v.netcdfnm != 'disabled' else 'no .nc file'] +
                (['no plots'] if v.noplots == 'enabled1' else []))
    out += wrap(screen, 'Included', included(v) or ['collisions only'])
    if p is not None:
        bad += p.notes

    # files and mistakes
    names = files(v)
    ok = [f'{name} ({what})' for name, what in names if os.path.exists(v.path(name))]
    missing = [f'{name} ({what})' for name, what in names if not os.path.exists(v.path(name))]
    out += wrap(screen, 'Files', ok)
    if missing:
        bad.append('Files that are missing: ' + ',  '.join(missing))
    if v.removed:
        bad.append('Variables that were removed, the run will stop: ' + ', '.join(dict.fromkeys(v.removed)) +
                   '. Convert the file with update_cqlinput.py')
    if v.unknown:
        bad.append('Unknown variables, the run will stop: ' + ', '.join(dict.fromkeys(v.unknown)))
    if v.errors:
        bad.append('Values that cannot be read: ' + '; '.join(v.errors))
    if v.nbctime > 0:
        times = (v.bctime[1:v.nbctime] - v.bctshift) * v.bctimescal
        if times[-1] < t[-1]:
            bad.append(f'The profiles are given until {times[-1]:.4g} s, and constant after it')
    if v.netcdfshort == 'lngshrtf' and not any(0 <= i <= v.nstop for i in v.nsave.data):
        bad.append('No step of nsave is reached: f is not written')
    screen.show(table + fold(screen, out) + fold(screen, bad, '!') + [''])


# --------------------------------------------------------------------------- equilibrium

def rays(inp):
    """(R, Z) of all rays, the frequencies in Hz, and what could not be read"""
    lines, freq, notes = [], [], []
    if on(inp.vlfmod):
        freq += list(inp.vlffreq.data[:int(inp.vlfmodes)])
    if inp.urfmod == 'enabled':
        for name in dict.fromkeys(rf_files(inp)[1]):
            if inp.rfread != 'netcdf':
                notes.append(f'rays of {name} not shown: only from netCDF files (rfread="netcdf")')
                continue
            try:
                with netcdf_file(inp.path(name), mmap=False) as f:
                    d = {k: np.array(f.variables[k].data) for k in ('wr', 'wz', 'nrayelt', 'freqcy')}
            except (OSError, KeyError, TypeError) as error:
                notes.append(f'rays of {name} not shown: {getattr(error, "strerror", None) or "not a ray file"}')
                continue
            freq.append(float(d['freqcy'].flat[0]))
            lines += [(r[:n], z[:n]) for r, z, n in zip(d['wr'], d['wz'], np.atleast_1d(d['nrayelt'])) if n > 1]
    return lines, sorted(set(freq)), notes


def resonances(case, freq, nmax):
    """List of dict(name, x, z, b, r0, color, style): cyclotron resonances in the plasma"""
    p, (r, z, b) = case.plasma(), case.eq.mesh()
    out = []
    for f in freq:
        for j in range(p.n):
            if j in p.added and p.z[j] > 90:
                continue
            for n in range(1, nmax + 1):
                value = 2 * np.pi * f * p.mass[j] * ci.CLIGHT / (n * abs(p.z[j]) * ci.CHARGE)
                text = p.names[j] + (f' n={n}' if n > 1 else '') + (f' ({f / 1e6:.4g} MHz)' if len(freq) > 1 else '')
                old = [a for a in out if abs(a['b'] / value - 1.) < 2e-2]
                if old:
                    if text not in old[0]['name'].split(', '):
                        old[0]['name'] += ', ' + text
                    continue
                x, y = ci.crossings(r, z, b, value)
                if len(x) < 5:
                    continue
                k = np.argsort(y)
                x, y = x[k], y[k]
                out.append(dict(name=text, x=x, z=y, b=value, r0=float(np.interp(case.eq.zaxis, y, x)),
                                color=case.color(j), style='line' if n == 1 else 'dashed'))
    return sorted(out, key=lambda a: a['r0'])


def equil(case, screen, args):
    v, e, rho = case.inp, case.eq, case.plasma().rya[1:]
    head(screen, f'Equilibrium: {e.kind}')
    out = [f'  magnetic axis at R = {e.raxis:.1f} cm with {e.baxis / 1e4:.4g} T,  plasma from R = {min(e.edge[0]):.1f} to {max(e.edge[0]):.1f} cm',
           f'  {len(rho)} surface{"s" * (len(rho) != 1)}, rho = {rho[0]:.3g} to {rho[-1]:.3g} ({v.radcoord if v.eqmod == "enabled" else "r/a"}), '
           f'{case.plasma().mesh}',
           f'  on the outer midplane R = {e.rout[0]:.1f} to {e.rout[-1]:.1f} cm,  q = {e.q[0]:.3g} to {e.q[-1]:.3g}']
    bad = []
    if e.qfile is not None:                                          # near the axis neither is accurate
        off = np.abs(np.abs(e.qfile) / e.q - 1.) * (rho > .2)
        i = int(np.argmax(off))
        if off[i] > .1:
            bad = [f'q in {v.eqdskin} does not agree with its flux surfaces: {e.qfile[i]:.3g} at rho = {rho[i]:.3g}, not {e.q[i]:.3g}']
    curves = []
    closed = lambda a: np.append(a, a[0])
    shown = np.unique(np.linspace(0, len(rho) - 1, min(len(rho), max(4, screen.height // 5))).round().astype(int))
    for i in shown:
        curves.append(Curve(closed(e.r[i]), closed(e.z[i]), '', GRAY, 'thin'))
    curves.append(Curve(closed(e.edge[0]), closed(e.edge[1]), 'plasma edge', None))
    if e.limiter is not None:
        curves.append(Curve(closed(e.limiter[0]), closed(e.limiter[1]), 'limiter', GRAY))
    lines, freq, notes = rays(v)
    some = lines[::-(-len(lines) // max(args.rays, 1))] if args.rays > 0 and lines else []
    for i, (r, z) in enumerate(some):
        curves.append(Curve(r, z - e.zshift, f'{len(some)} of {len(lines)} rays' if i == 0 else '', GREEN, 'line' if i == 0 else 'thin'))
    if freq:
        res = resonances(case, freq, args.harmonics)
        curves += [Curve(a['x'], a['z'], a['name'], a['color'], a['style']) for a in res]
        out += wrap(screen, 'cyclotron resonances for ' + ', '.join(f'{f / 1e6:.5g}' for f in freq) + ' MHz',
                    [f"{a['name']} at R = {a['r0']:.1f} cm" for a in res] or [f'none in the plasma up to n = {args.harmonics}'])
    screen.show(fold(screen, out) + fold(screen, bad + notes, '!') + [''])

    # cross-section on the left, q and |B| on the right
    rr = np.concatenate([c.x for c in curves if c.label in ('plasma edge', 'limiter')])
    zz = np.concatenate([c.y for c in curves if c.label in ('plasma edge', 'limiter')])
    height = min(screen.height, 46)
    many = len(rho) > 1
    limit = int(.6 * screen.width) if many and screen.width >= 100 else screen.width
    width = max(min(int(2 * (height - 7) * np.ptp(rr) / np.ptp(zz)) + 12, limit), min(44, limit))
    pad = .03 * np.ptp(rr)
    left = titled(screen, 'Poloidal cross-section', width, height, curves, xlabel='R (cm)', equal=True,
                  xlim=(rr.min() - pad, rr.max() + pad), ylim=(zz.min() - pad, zz.max() + pad))
    if not many:
        screen.show(left + [''])
        return
    qc = [Curve(rho, e.q, 'from the surfaces' if len(out) and e.qfile is not None else '', E_COLOR)]
    if e.qfile is not None:
        qc.append(Curve(rho, np.abs(e.qfile), 'in the file', ION_COLORS[1], 'dashed'))
    bc = [Curve(rho, e.bmin / 1e4, 'smallest', E_COLOR), Curve(rho, e.bmax / 1e4, 'largest', ION_COLORS[0])]
    axis = f'rho ({v.radcoord if v.eqmod == "enabled" else "r/a"})'
    plots = [lambda w, h: titled(screen, 'Safety factor q', w, h, qc, xlabel=axis, ylim=(min(0., e.q.min()), None)),
             lambda w, h: titled(screen, '|B| on the surfaces (T)', w, h, bc, xlabel=axis, ylim=(0., None))]
    if screen.width >= 100:
        rest = screen.width - width - 2
        screen.show(beside(left, plots[0](rest, height // 2) + plots[1](rest, height - height // 2)) + [''])
    else:
        screen.show(left + [''])
        show(screen, plots)


# --------------------------------------------------------------------------- profiles

def profiles(case, screen, args):
    v = case.inp
    if case.plasma().nr == 1:
        raise ValueError('profiles need more than one surface. The values are in the summary')
    for t in args.time or [0.]:
        p = case.plasma(t)
        rho = p.rya[1:]
        what = f'density {v.iprone}, electrons {v.iprote}, ions {v.iproti}, Zeff {v.iprozeff}, field {v.iproelec}'
        head(screen, 'Profiles' + (f' at t = {t:g} s' if v.nbctime > 0 else '') + f': {what}')
        screen.show(fold(screen, p.notes, '!') + [''])

        def curves(y):
            """One curve for species with the same profile"""
            out = []
            for j in range(p.n):
                same = [c for c in out if np.allclose(c[0], y[j][1:], rtol=1e-3)]
                if same:
                    same[0][1].append(j)
                else:
                    out.append((y[j][1:], [j]))
            return [Curve(rho, a, ', '.join(f'{j + 1} ({p.names[j]})' for j in js), case.color(js[0]),
                          'line' if js[0] < p.ngen or args.log else 'dashed') for a, js in out]

        def plot(title, c, log=False, zero=True):
            top = max(np.nanmax(a.y) for a in c)
            low = min([a.y[a.y > 0.].min() for a in c if (a.y > 0.).any()], default=1.)
            lim = (np.log10(max(low, 1e-6 * top)) - .1, np.log10(top) + .1) if log else (0. if zero else None, None)
            return lambda w, h: titled(screen, title, w, h, c, xlabel=axis, ylim=lim, log=log)
        axis = f'rho ({v.radcoord if v.eqmod == "enabled" else "r/a"})'
        plots = [plot('Density (cm^-3)', curves(p.density), args.log), plot('Temperature (keV)', curves(p.temp), args.log)]
        if p.zeff is not None:
            z = p.zeff[1:]
            flat = np.ptp(z) < 1e-6 * z[0]
            if flat:
                screen.show([f'  Zeff = {z[0]:.4g} on all surfaces', ''])
            else:
                plots.append(plot('Zeff', [Curve(rho, z, '', E_COLOR)], zero=False))
        if np.abs(p.elecfld).max() < 1e-9:
            screen.show(['  Electric field: ' + ('none' if not p.elecfld.any() else f'{np.abs(p.elecfld).max():.2g} V/cm at most'), ''])
        else:
            plots.append(plot('Electric field (V/cm)', [Curve(rho, p.elecfld[1:], '', E_COLOR)], zero=p.elecfld[1:].min() >= 0.))
        show(screen, plots)


# --------------------------------------------------------------------------- meshes

def mesh(case, screen, args):
    v, p = case.inp, case.plasma()
    x, vnorm, energy = p.momentum()
    rho, uth = p.rya[1:], [np.sqrt(p.temp[j][1:] * ci.KEV / p.mass[j]) / vnorm for j in range(p.ngen)]
    below = [np.searchsorted(x, u) for u in uth]                     # points below the thermal momentum
    bound, itl, half = p.pitch(case.eq)
    gamma = np.sqrt(1. + (vnorm / ci.CLIGHT) ** 2)
    head(screen, 'Meshes')
    out = [f'  momentum: {len(x)} points up to u/c = {vnorm / ci.CLIGHT:.4g}, gamma = {gamma:.4g}, in steps of {x[1]:.3g} to {np.diff(x).max():.3g} of it']
    out += [f'    {p.names[j]}: up to {energy[j][-1]:.5g} keV, first step {energy[j][1] * 1e3:.3g} eV' for j in range(p.ngen)]
    out.append(f'  pitch angle: {2 * half[0]} points' + (f' to {2 * half[-1]}' if half[-1] != half[0] else '') + f', meshy="{v.meshy}"')
    out.append(f'  radius: {len(rho)} surfaces, {p.mesh}')
    out = fold(screen, out)
    out += ['', '            R out    T (keV)  momenta below   boundary    pitch angles',
            '      rho    (cm)  species 1    the thermal      (deg)  passing  trapped']
    for i in np.unique(np.linspace(0, len(rho) - 1, min(len(rho), 8)).round().astype(int)):
        out.append(f'  {rho[i]:7.4f} {case.eq.rout[i]:7.1f} {p.temp[0][i + 1]:10.4g} ' + '/'.join(str(b[i]) for b in below).rjust(14) +
                   f' {np.degrees(bound[i]):10.1f} {2 * itl[i]:8d} {2 * (half[i] - itl[i]):8d}')
    few = [j for j in range(p.ngen) if below[j].min() < 2]           # as in micxinit
    if few:
        out += fold(screen, ['The momentum mesh is too coarse for the thermal particles of ' + ', '.join(p.names[j] for j in few) +
                             ': the solution may become unstable. Use a larger jx, or a smaller xfac or enorm'], '!')
    screen.show(out + [''])
    if len(rho) < 2:
        return
    axis = f'rho ({v.radcoord if v.eqmod == "enabled" else "r/a"})'
    c = [Curve(rho, b, f'{j + 1} ({p.names[j]})', COLORS[j % len(COLORS)]) for j, b in enumerate(below)]
    show(screen, [
        lambda w, h: titled(screen, 'Momenta below the thermal momentum', w, h, c, xlabel=axis, ylim=(0., None)),
        lambda w, h: titled(screen, 'Pitch angle of the trapped-passing boundary (deg)', w, h,
                            [Curve(rho, np.degrees(bound), '', E_COLOR)], xlabel=axis, ylim=(0., 90.)),
        lambda w, h: titled(screen, 'Momentum step / u_max', w, h, [Curve(.5 * (x[1:] + x[:-1]), np.diff(x), '', E_COLOR)],
                            xlabel='u/u_max', ylim=(0., None)),
        lambda w, h: titled(screen, 'Radial step, outer midplane (cm)', w, h, [
            Curve(.5 * (rho[1:] + rho[:-1]), np.diff(case.eq.rout), '', E_COLOR)], xlabel=axis, ylim=(0., None))])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('what', nargs='*', help=f"any of {', '.join(PLOTS)}, and files (default: all, cqlinput)")
    parser.add_argument('--time', type=numbers(float), metavar='T', help='times (s) for the profiles (default 0)')
    parser.add_argument('--harmonics', type=int, default=3, metavar='N', help='largest harmonic of the resonances (default 3)')
    parser.add_argument('--rays', type=int, default=6, metavar='N', help='show at most N rays (default 6)')
    parser.add_argument('--log', action='store_true', help='logarithmic scale for the profiles')
    Screen.options(parser)
    args = parser.parse_intermixed_args()
    plots = [w for w in args.what if w in PLOTS]
    screen = Screen.from_args(args)
    status = 0
    for file in [w for w in args.what if w not in PLOTS] or ['cqlinput']:
        if os.path.isdir(file):
            file = os.path.join(file, 'cqlinput')
        if not os.path.exists(file):
            sys.exit(f'cql3d_pre.py: there is no file {file}, and no plot with this name')
        try:
            case = Case(file)
            for name in plots or PLOTS:
                try:
                    globals()[name](case, screen, args)
                except (OSError, ValueError) as error:               # the other plots may still work
                    what = 'not shown before a run: ' if isinstance(error, ci.NotCovered) else ''
                    text = f'{error.filename}: {error.strerror}' if isinstance(error, OSError) and error.strerror else error
                    if isinstance(error, BrokenPipeError):
                        raise
                    if name in plots or not isinstance(error, ci.NotCovered) and case.plasma().nr > 1:
                        status = 1
                    screen.show([screen.paint(f'{name}: {what}{text}', RED), ''])
        except BrokenPipeError:                                      # output to head or less
            sys.stderr.close()
            sys.exit(0)
        except (OSError, ValueError) as error:
            sys.exit(f'cql3d_pre.py: {file}: {error}')
    sys.exit(status)


if __name__ == '__main__':
    main()
