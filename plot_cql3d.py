#!/usr/bin/env python3
"""Plots of a CQL3D run, from its netCDF file, in one PDF.

  plot_cql3d.py RUN.nc [-o RUN.pdf] [--pages profiles,contours] [--surfaces 1,5]
                [--species 1] [--steps last] [--axis energy --xmax 80]

RUN.nc is the main output file of the code, <mnemonic>.nc. RF files next to it
(<mnemonic>_krfNNN.nc, <mnemonic>_rdc*.nc) are used too. Needed: numpy, scipy,
matplotlib.

What can be plotted depends on the input of the run: noplots and the plt*
variables of cqlinput choose the data that the code writes for this script (the
variables plt_* in the file, see doc/plot_data.md). netcdfshort and nsave choose
the time steps for which the file has the distribution function f. Pages without
data are left out, so older files can be plotted too.

Pages (--pages):
  geometry      flux surfaces, plasma boundary, limiter, rays, sight lines
  beam          birth points of the neutral beam
  density, energy, current, power, fusion, conservation    radial profiles
  runaway       runaway electrons against time
  spectra       X-ray and neutral particle spectra
  traces        powers, field, current, resistivity against time
  cuts          f against u at some pitch angles, f(u_par), j(u), RF power p(u)
  contours      f and its change, source, losses, diffusion coefficients
  flux          fluxes in velocity space: arrows, and stream lines
  fluxcuts      fluxes against u at some pitch angles
  orbit         density along the magnetic field line
  field_line    profiles along the magnetic field line (CQLP)
  input         the text of cqlinput

To add a page: write a generator that yields Page objects, and enter it in PAGES.
Pages are built as plain data (Panel) first and drawn by draw_page, so the
numbers can be checked without looking at pictures.
"""
import argparse
import glob
import itertools
import os
import sys
import textwrap

import numpy as np
from scipy.io import netcdf_file
from scipy.ndimage import map_coordinates

CLIGHT = 2.99792458e10    # cm/s
ERGTKEV = 1.6022e-9       # erg/keV
CHARGE = 4.8032e-10       # statcoulomb

# Colors: for curves in this fixed order; one hue for magnitudes; two for signs
CURVES = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17', '#6a4ce2', '#ec4647']
RAMP = ['#cce3fd', '#b6d5f8', '#9dc8f7', '#84b9f3', '#6aabf1', '#519ced', '#338ced', '#257de0',
        '#2370cd', '#1b64be', '#1757ac', '#0f4a96', '#0e3d7e']
SIGNED = ['#a32a2b', '#ec4647', '#f6a9a5', '#ececea', '#9dc8f7', '#257de0', '#0f4a96']
TEXT, TEXT2, GRID = '#191919', '#666666', '#e4e4e2'

# Components of "powers" in the file, in its order
POWERS = ['collisions, Maxwellian e', 'collisions, Maxwellian i', 'electric field',
          'collisions, general species', 'RF', 'particle source', 'losses (lossmode)',
          'losses (torloss)', 'runaways', 'synchrotron', 'negative f set to 0',
          'energy loss (tauegy)', 'sum']
FLUXES = [('total', 'total'), ('coll', 'collisions'), ('efld', 'electric field'), ('rf', 'RF'),
          ('sync', 'synchrotron'), ('rad', 'bremsstrahlung, energy loss')]
FUSION = ['D+T -> alpha+n', 'D+He3 -> alpha+p', 'D+D -> T+p', 'D+D -> He3+n']


class Panel:
    """One plot, as data. curves: (x, y, label, options), with the options of
    matplotlib and color as an index of CURVES. field: dict with th, r, z(th,r),
    kind (log, signed), decades. arrows: (x, y, vx, vy), lengths up to 1."""

    def __init__(self, title='', xlabel='', ylabel='', **kw):
        self.title, self.xlabel, self.ylabel = title, xlabel, ylabel
        self.curves, self.points, self.arrows, self.field, self.levels = [], [], None, None, None
        self.xlim = self.ylim = None
        self.log = self.equal = False
        self.zero = False         # include y=0
        self.decades = 12
        self.note = ''
        self.__dict__.update(kw)

    def add(self, x, y, label='', color=None, **kw):
        x, y = np.asarray(x, float), np.asarray(y, float)
        if color is None:
            color = sum(1 for c in self.curves if not c[3].get('reference'))
        if np.isfinite(y).any():
            self.curves.append((x, y, label, dict(kw, color=color)))
        return self

    @property
    def empty(self):
        return not (self.curves or self.points or self.field or self.arrows)


class Page:
    def __init__(self, kind, title, panels, columns=2, **where):
        self.kind, self.title, self.columns = kind, title, columns
        self.panels = [p for p in panels if p is not None and not p.empty]
        self.where = where        # surface, species, step: for checks


class Run:
    """The files of a run. Indices of surfaces and species count from 0."""

    def __init__(self, name, args):
        if not os.path.exists(name):
            sys.exit(f'plot_cql3d.py: no file {name}. The code writes it with netcdfnm="enabled".')
        self.name, self.args = name, args
        self.file = netcdf_file(name, 'r', mmap=False)
        self.vars = self.file.variables
        if 'lrindx' not in self.vars or 'x' not in self.vars:
            sys.exit(f'plot_cql3d.py: {name} is not the main output file of CQL3D')
        self.base = name[:-3] if name.endswith('.nc') else name
        self.cache = {}
        self.mirror = getattr(self.file, 'machine', b'') == b'mirror'
        self.x = self.get('x')
        self.uoc = self.get('uoc')
        if self.uoc is None:
            self.uoc = self.x*float(self.get('vnorm'))/CLIGHT
        self.vnorm = float(self.get('vnorm'))
        self.time = np.atleast_1d(self.get('time'))
        # a run that stopped early has fill values in the later records
        good = np.isfinite(self.time)
        self.nlast = int(np.nonzero(good)[0][-1])
        self.lrindx = np.atleast_1d(self.get('lrindx')).astype(int)-1
        self.ngen = int(self.get('ngen'))
        self.ntotal = int(self.get('ntotal'))
        self.rho = np.atleast_1d(self.get('rya'))
        self.R = np.atleast_1d(self.get('Rp'))
        self.fmass = np.atleast_1d(self.get('fmass'))
        self.species = []
        for k in range(self.ntotal):
            s = self.vars['kspeci'][k]
            self.species.append(b''.join(np.ravel(s[0])).decode().strip('\0 '))
        ysize = self.vars['y'].shape[0]
        self.cqlp = 'plt_lsindx' in self.vars or self.vars['y'].dimensions[0] == 'zdim'
        self.nsurf = ysize if self.cqlp else len(self.lrindx)
        if 'plt_lsindx' in self.vars:
            self.lsindx = np.atleast_1d(self.get('plt_lsindx')).astype(int)-1
        elif self.cqlp:
            self.lsindx = np.arange(self.nsurf)
        self.choose()

    # ---- data
    def get(self, name):
        """Variable as float array, missing values as nan. None if not there."""
        if name not in self.vars:
            return None
        if name not in self.cache:
            a = np.array(self.vars[name][...], float)
            a[np.abs(a) > 9.e36] = np.nan
            a[a == -2147483647.] = np.nan
            self.cache[name] = a
        return self.cache[name]

    def gen(self, name, k):
        """Variable with a dimension for the general species, which some files
        do not have for one species: the values for species k"""
        a = self.get(name)
        if a is None:
            return None
        dims = self.vars[name].dimensions
        for d in ('gen_species_dim', 'species_dim'):
            if d in dims:
                return np.take(a, k, axis=dims.index(d))
        return a if k == 0 else None

    def gamma(self):
        """Relativistic factor on the mesh, 1 for relativ="disabled". The file
        does not have relativ, but the energy of the first species"""
        g, e = np.sqrt(1.+self.uoc**2), self.get('enerkev')
        if e is None:
            return g
        e = e[-1]*ERGTKEV/(self.fmass[0]*CLIGHT**2)
        return g if abs(e-(g[-1]-1.)) < abs(e-.5*self.uoc[-1]**2) else np.ones_like(g)

    def upar(self):
        """Mesh in u_par of fl. In the file, xl starts one point too early"""
        a = self.get('xl')
        return np.append(a[1:], np.nan) if abs(a[0]) > abs(a[-1]) else a

    def dims(self, name):
        return self.vars[name].dimensions if name in self.vars else ()

    def flag(self, name):
        return self.vars[name][...].tobytes().decode().strip('\0 ') if name in self.vars else ''

    # ---- what to plot
    def choose(self):
        a = self.args
        self.psurf = self.get('plt_psurf')
        self.psurf = [] if self.psurf is None else [int(s)-1 for s in np.atleast_1d(self.psurf)]
        if a.surfaces == 'all':
            self.surfaces = list(range(self.nsurf))
        elif a.surfaces:
            self.surfaces = [int(s)-1 for s in a.surfaces.split(',')]
        elif self.psurf:
            self.surfaces = self.psurf
        else:
            m = min(6, self.nsurf)
            self.surfaces = sorted({int(round(s)) for s in np.linspace(0, self.nsurf-1, m)})
        if any(s < 0 or s >= self.nsurf for s in self.surfaces):
            sys.exit(f'plot_cql3d.py: --surfaces: the run has the surfaces 1 to {self.nsurf}')
        self.kgen = [int(k)-1 for k in a.species.split(',')] if a.species else range(self.ngen)
        if any(k < 0 or k >= self.ngen for k in self.kgen):
            sys.exit(f'plot_cql3d.py: --species: the run has the general species 1 to {self.ngen}')

        self.fstep = self.fsteps()
        self.plot_n = self.steps_of('plt_plot_n')
        self.prof_n = self.steps_of('plt_prof_n')
        last = self.nlast
        if a.steps == 'last':
            self.steps = self.psteps = [last]
        elif a.steps == 'all':
            self.steps = sorted(set(self.fstep) | set(self.plot_n))
            self.psteps = list(range(last+1))
        elif a.steps:
            self.steps = self.psteps = [int(n) for n in a.steps.split(',')]
            if any(n < 0 or n > last for n in self.steps):
                sys.exit(f'plot_cql3d.py: --steps: the run has the steps 0 to {last}')
        else:
            few = set(self.fstep) if len(self.fstep) <= 10 or not self.plot_n else set()
            if len(few) > 10:
                few = {max(few)}
            self.steps = sorted(few | set(self.plot_n)) or [last]
            self.psteps = sorted(self.prof_n) or [0, last]

    def steps_of(self, name):
        a = self.get(name)
        return {} if a is None else {int(n): i for i, n in enumerate(np.atleast_1d(a)) if n >= 0}

    def fsteps(self):
        """The time steps for which the file has f: {step: index}"""
        if 'f' not in self.vars:
            return {}
        d = self.dims('f')[0]
        if d == 'tdim':
            return {n: n for n in range(self.nlast+1)}
        if d == 'tsavedim':
            ts, out = np.atleast_1d(self.get('tsave')), {}
            for i, t in enumerate(ts):
                if np.isfinite(t):
                    out[int(np.nanargmin(np.abs(self.time-t)))] = i
            return out
        return {self.nlast: None}

    def f(self, s, k, n):
        """Distribution (pitch, u) at surface s and step n, None if not saved"""
        if n not in self.fstep:
            return None
        return self.velocity('f', s, k, self.fstep[n])

    def velocity(self, name, s, k, it):
        """Array (pitch, u) from a variable of the file itself"""
        a = self.vars[name]
        ix = []
        for d in a.dimensions[:-2]:
            ix.append({'tdim': it, 'tsavedim': it, 'gen_species_dim': k}.get(d, s))
        z = np.array(a[tuple(ix)], float).T
        z[np.abs(z) > 9.e36] = np.nan
        return z[:len(self.pitch(s))]

    def plt(self, name, s, k, n):
        """Variable plt_<name> for the surface, species and step, None if not
        there. Dimensions with other names are kept."""
        name = 'plt_'+name
        if name not in self.vars or s not in self.psurf:
            return None
        ix = []
        for d in self.vars[name].dimensions:
            if d == 'plt_plot':
                if n not in self.plot_n:
                    return None
                ix.append(self.plot_n[n])
            elif d == 'gen_species_dim':
                ix.append(k)
            elif d == 'plt_psurf':
                ix.append(self.psurf.index(s))
            else:
                ix.append(slice(None))
        z = np.array(self.vars[name][tuple(ix)], float)
        z[np.abs(z) > 9.e36] = np.nan
        if not np.isfinite(z).any():
            return None
        if self.vars[name].dimensions[-2:] == ('xdimf', 'ydimf'):
            z = z.T[:len(self.pitch(s))]
        return z

    # ---- meshes
    def pitch(self, s):
        iy = np.atleast_1d(self.get('iy_'))
        return self.get('y')[s][:int(iy[min(s, len(iy)-1)])]

    def tp_index(self, s):
        """Index of the trapped-passing boundary (lower and upper)"""
        if self.cqlp:
            y = self.pitch(s)
            i = int(np.argmin(np.abs(y-self.tp_angle(s))))
            return i, len(y)-1-i
        return int(self.get('itl')[s])-1, int(self.get('itu')[s])-1

    def tp_angle(self, s):
        """Pitch angle of the trapped-passing boundary at this position"""
        b = self.get('bbpsi')
        if b is None:
            return None
        lr = self.lr(s)
        here = b[lr][self.lsindx[s]] if self.cqlp else 1.
        return np.arcsin(np.sqrt(min(1., here/np.nanmax(b[lr]))))

    def lr(self, s):
        return self.lrindx[0 if self.cqlp else s]

    def energy(self, k):
        e = self.get('enerkev')         # for the first species
        if e is not None:
            return e*self.fmass[k]/self.fmass[0]
        return self.fmass[k]*CLIGHT**2/ERGTKEV*(np.sqrt(1.+self.uoc**2)-1.)

    def uaxis(self, k):
        """Mesh in u for curves, its label, and the number of points plotted"""
        a = self.args.axis
        u, label = {'x': (self.x, 'u/vnorm'), 'u/c': (self.uoc, 'u/c'),
                    'energy': (self.energy(k), 'energy (keV)')}[a]
        m = len(u) if self.args.xmax is None else max(2, np.searchsorted(u, self.args.xmax, 'right'))
        return u, label, m

    def uplane(self, k):
        """Mesh in u for contours, name of the unit, upper limit"""
        _, _, m = self.uaxis(k)
        if self.args.axis == 'x':
            return self.x, 'u/vnorm', self.x[m-1]
        return self.uoc, 'u/c', self.uoc[m-1]

    def vth(self, s, k, n):
        """Thermal velocity sqrt(T/m) over the unit of uplane"""
        a = self.plt('vth', s, k, n)
        if a is not None:
            v = a[k]
        else:
            t = self.get('temp')
            v = np.sqrt(t[min(n, len(t)-1), self.lr(s), k]*ERGTKEV/self.fmass[k])
        return v/(self.vnorm if self.args.axis == 'x' else CLIGHT)

    def radius(self):
        """Radial coordinate for profiles (all surfaces), and its label"""
        if self.args.radius == 'R':
            return self.R, 'R, outer midplane (cm)'
        if self.args.radius == 'psi':
            a, e = float(self.get('psimag')), float(self.get('psilim'))
            return (self.get('equilpsi')-a)/(e-a), 'normalized poloidal flux'
        return self.rho, f"rho ({self.flag('radcoord') or 'normalized radius'})"

    # ---- titles
    def place(self, s):
        if self.cqlp:
            return f"position {s+1} along the field, s = {self.get('z')[self.lr(s)][self.lsindx[s]]:.4g} cm"
        return f'surface {s+1}, rho = {self.rho[self.lr(s)]:.3f}, R = {self.R[self.lr(s)]:.1f} cm'

    def when(self, n):
        return f'step {n}, t = {self.time[n]:.4g} s'

    def spec(self, k):
        return f'species {k+1} ({self.species[k]})'

    def title(self, what, s=None, k=None, n=None):
        t = [what]
        if k is not None:
            t.append(self.spec(k))
        if s is not None:
            t.append(self.place(s))
        if n is not None:
            t.append(self.when(n))
        return t[0]+': '+', '.join(t[1:]) if t[1:] else t[0]

    def beside(self, pattern):
        """Other files of the run"""
        out = []
        for name in sorted(glob.glob(glob.escape(self.base)+pattern)):
            out.append((name, netcdf_file(name, 'r', mmap=False)))
        return out


def some(a):
    """Is there anything to plot?"""
    return a is not None and bool(np.any(np.nan_to_num(np.asarray(a, float))))


# --------------------------------------------------------------- whole plasma

def surfaces_panel(run, title=''):
    p = Panel(title, 'X (cm)' if run.mirror else 'R (cm)', 'Z (cm)', equal=True)
    m, r, z = run.get('plt_lorbit'), run.get('plt_solr'), run.get('plt_solz')
    if r is None:      # older files: the points of the mesh along the field
        r, z = run.get('solrz'), run.get('solzz')
        if r is None:
            return p
        m = np.full(len(r), r.shape[1])
    half = run.flag('eqsym') not in ('none', '')
    for l in range(len(r)):
        i = int(m[l])
        style = dict(color=TEXT2, linewidth=.6, reference=True)
        p.add(r[l][:i], z[l][:i], 'flux surfaces' if l == 0 else '', **style)
        if half and run.vars.get('plt_solr') is not None:
            p.add(r[l][:i], -z[l][:i], '', **style)
    if run.cqlp and run.get('plt_solrs') is not None:
        p.points.append((run.get('plt_solrs'), run.get('plt_solzs'), 'positions of the run', 0))
    if run.get('plt_rcontr') is not None:
        p.add(run.get('plt_rcontr'), run.get('plt_zcontr'), 'last closed surface',
              color=TEXT, linewidth=1.2, reference=True)
    if run.get('plt_rlimiter') is not None:
        p.add(run.get('plt_rlimiter'), run.get('plt_zlimiter'), 'limiter', color=TEXT,
              linewidth=1., linestyle='--', reference=True)
    if run.mirror:                     # the other side of the axis
        for r, z, _, style in p.curves[:]:
            p.add(-r, z, '', **style)
    return p


def geometry(run):
    panels = [surfaces_panel(run, 'Flux surfaces')]
    for name, d in run.beside('_krf[0-9]*.nc'):
        v = d.variables
        if 'wr' not in v:
            continue
        kind = [w for w in ('lh', 'ech', 'fw') if w in v and v[w][...].tobytes().startswith(b'enabled')]
        p = surfaces_panel(run, ' '.join([f'Rays, wave type {int(name[-6:-3])}']+kind))
        freq = v['freqcy'][...] if 'freqcy' in v else None
        if freq is not None and np.size(freq) == 1:
            p.title += f', {float(np.ravel(freq)[0])/1.e6:.5g} MHz'
        # the flux surfaces here are shifted, if the equilibrium is not centered at Z=0
        ne, wr, wz = v['nrayelt'][...], v['wr'][...], v['wz'][...]-float(run.get('zshift') or 0.)
        for i in range(len(ne)):
            p.add(wr[i][:ne[i]], wz[i][:ne[i]], 'rays' if i == 0 else '', color=0, linewidth=.9)
        panels.append(p)
    for view, label in (('sxr', 'X-ray'), ('npa', 'neutral particle')):
        r, z = run.get(f'plt_{view}_r'), run.get(f'plt_{view}_z')
        if some(r):
            p = surfaces_panel(run, f'Sight lines of the {label} diagnostic')
            for i in range(len(r)):
                p.add(r[i], z[i], 'sight lines' if i == 0 else '', color=1, linewidth=1.2)
            panels.append(p)
    for i in range(0, len(panels), 4):
        yield Page('geometry', 'Geometry', panels[i:i+4])


def beam(run):
    b = run.get('plt_birth')
    if b is None:
        return
    for n, i in run.prof_n.items():
        if n not in run.psteps:
            continue
        for k in run.kgen:
            x, y, z, rb = b[i, k, 0:4]      # R at birth; x, y may be shifted by the gyroradius
            if not some(x):
                continue
            p = surfaces_panel(run, 'In the poloidal plane')
            p.points.append((x if run.mirror else rb, z, 'birth points', 0))
            q = Panel('From above', 'X (cm)', 'Y (cm)', equal=True)
            a = np.linspace(0., 2.*np.pi, 181)
            r = run.get('plt_rcontr')
            if r is None:
                r = run.R
            for c, label in ((np.nanmax(r), 'plasma boundary'), (np.nanmin(r), '')):
                if c > 0:
                    q.add(c*np.cos(a), c*np.sin(a), label, color=TEXT, reference=True, linewidth=1.)
            q.points.append((x, y, 'birth points', 0))
            yield Page('beam', run.title('Beam deposition', k=k, n=n), [p, q], species=k, step=n)


def radial(run, title, ylabel, **kw):
    return Panel(title, run.radius()[1], ylabel, **kw)


def density(run):
    r, _ = run.radius()
    den, sr = run.get('density'), r[run.lrindx]
    for n in run.psteps:
        i, panels = run.prof_n.get(n), []
        for k in range(run.ntotal):
            p = radial(run, run.spec(k), 'density (cm$^{-3}$)', zero=True)
            p.add(r, den[n, :, k], 'midplane' if k < run.ngen else '')
            if k < run.ngen and i is not None and not run.cqlp and 'plt_dens_fsa' in run.vars:
                p.add(r, run.get('plt_dens_fsa')[i, :, k], 'flux-surface average')
                p.add(sr, run.get('plt_dens_nl')[i, :, k], 'midplane, without the loss region')
            panels.append(p)
        if len(r) > 2:
            yield from split('density', run.title('Density', n=n), panels, 6, step=n)


def energy(run):
    r, _ = run.radius()
    e, em, t = run.get('energy'), run.get('energym'), run.get('temp')
    for n in run.psteps:
        panels = []
        for k in range(run.ntotal):
            p = radial(run, run.spec(k), 'energy per particle (keV)', zero=True)
            if k < run.ngen:
                p.add(r, e[n, :, k], 'flux-surface average')
                m = run.gen('energym', k)
                if m is not None:
                    p.add(r, m[n], 'midplane')
            else:
                p.add(r, 1.5*t[n, :, k] if n > 0 else e[n, :, k])
            panels.append(p)
        if len(r) > 2:
            yield from split('energy', run.title('Energy', n=n), panels, 6, step=n)


def split(kind, title, panels, m, columns=2, **where):
    panels = [p for p in panels if not p.empty]
    for i in range(0, len(panels), m):
        yield Page(kind, title, panels[i:i+m], columns, **where)


def bootstrap(run, which, n):
    """Bootstrap current of e or i: with the general species, if there is one"""
    for case in ('gen', 'maxw'):
        a = run.get(f'bscurr_{which}_{case}')
        if a is not None and some(a[n]):
            return a[n]
    return None


def currents(run, n):
    """(label, profile) of the current densities, in A/cm**2"""
    out, total = [], 0.
    for k in range(run.ngen):
        c = run.gen('curr', k)[n]
        out.append((run.spec(k), c))
        total = total+np.nan_to_num(c)
    for w, name in (('e', 'bootstrap, electrons'), ('i', 'bootstrap, ions')):
        b = bootstrap(run, w, n)
        if b is not None:
            out.append((name, b))
            total = total+np.nan_to_num(b)
    a, b = run.get('currpar_starnue'), run.get('currpar_starnue0')
    if a is not None and some(a[n]-b[n]):
        out.append(('ohmic, change due to collisionality', a[n]-b[n]))
        total = total+np.nan_to_num(a[n]-b[n])
    if len(out) > 1:
        out.append(('sum', total))
    return out


def current(run):
    r, _ = run.radius()
    if len(r) <= 2:
        return
    area = run.get('darea')
    elec = run.get('elecfld')
    for n in run.psteps:
        i, panels = run.prof_n.get(n), []
        cur = currents(run, n)
        if some([c for _, c in cur]):
            p = radial(run, 'Current density', 'current density (A/cm$^2$)', zero=True)
            q = radial(run, 'Current inside', 'current (A)', zero=True)
            for label, c in cur:
                style = dict(color=TEXT, linestyle='--', reference=True) if label == 'sum' else {}
                p.add(r, c, label, **style)
                q.add(r, np.cumsum(np.nan_to_num(c)*area), label, **style)
            panels = [p, q]
            if i is not None and some(run.get('plt_currv_')):
                p = radial(run, 'Effect of the radial transport', 'current density (A/cm$^2$)', zero=True)
                for k in run.kgen:
                    p.add(r, run.get('plt_currv_')[i, :, k], run.spec(k)+', before transport')
                    p.add(r, run.gen('curr', k)[n], run.spec(k)+', after transport')
                panels.append(p)
            if i is not None and 'plt_currtpz' in run.vars:
                p = radial(run, 'Current of the general ions', 'current density (A/cm$^2$)', zero=True)
                p.add(r, sum(run.gen('curr', k)[n] for k in range(run.ngen)), 'ions')
                p.add(r, run.get('plt_currtpz')[i], 'with the current of electrons dragged along')
                panels.append(p)
                p = radial(run, 'Current of the general ions, inside', 'current (A)', zero=True)
                p.add(r, np.cumsum(sum(run.gen('curr', k)[n] for k in range(run.ngen))*area), 'ions')
                p.add(r, np.cumsum(run.get('plt_currtpz')[i]*area), 'with the current of electrons dragged along')
                panels.append(p)
        if n > 0 and elec is not None:
            p = radial(run, 'Electric field at some times', 'E (V/cm)', zero=True)
            for m in sorted({0, n//3, 2*n//3, n}):
                p.add(r, elec[m, 1:], run.when(m))
            panels.append(p)
        yield Page('current', run.title('Current and electric field', n=n), panels, step=n)


def powers_of(run, n):
    """Profiles of absorbed power, W/cm**3, on the surfaces of the run"""
    out = {'source': [], 'rf': [], 'mode': [], 'sum': None, 'rft': None}
    p, i = run.get('powers'), run.prof_n.get(n)
    for k in range(run.ngen):
        if p is not None and some(p[n, k, 4]):
            out['rf'].append((run.spec(k), p[n, k, 4]))
        nbi = run.get('plt_sorpw_nbi')
        if i is not None and nbi is not None and some(nbi[i, :, k]):
            out['source'].append((run.spec(k), nbi[i, run.lrindx, k]))
    a = run.get('rfpwr')
    if a is not None:
        a = a[n] if a.ndim == 3 else a
        for m in range(len(a)-3):
            if some(a[m]):
                out['mode'].append((f'mode {m+1}', a[m]))
        out['rft'], out['sum'] = a[-3], a[-2]
    elif out['source'] or out['rf']:    # no ray data
        out['sum'] = sum(b for _, b in out['source']+out['rf'])
    return out


def power(run):
    r, _ = run.radius()
    if len(r) <= 2 or run.cqlp:
        return
    r, vol = r[run.lrindx], run.get('dvol')[run.lrindx]
    for n in run.psteps:
        w = powers_of(run, n)
        panels = []
        dens = radial(run, 'Absorbed power density', 'power density (W/cm$^3$)', zero=True)
        cumu = radial(run, 'Power inside', 'power (W)', zero=True)
        if some(w['sum']):
            for p, scale in ((dens, None), (cumu, vol)):
                def add(a, label, **kw):
                    p.add(r, a if scale is None else np.cumsum(np.nan_to_num(a)*scale), label, **kw)
                name = 'beam' if run.flag('frmod') == 'enabled' else 'knock-on'
                for label, a in w['source']:
                    add(a, f'{name}, {label}')
                for label, a in w['rf']:
                    add(a, f'RF, {label}')
                add(w['sum'], 'sum', color=TEXT, linestyle='--', reference=True)
                if some(w['rft']):
                    add(w['rft'], 'RF, all species, from the ray data', color=TEXT2, linestyle=':',
                        reference=True)
            panels = [dens, cumu]
        if len(w['mode']) > 1:
            big = sorted(w['mode'], key=lambda m: -np.nansum(np.abs(m[1])*vol))
            p = radial(run, 'RF power density by mode', 'power density (W/cm$^3$)', zero=True)
            for label, a in big[:7]:
                p.add(r, a, label)
            if len(big) > 7:
                p.add(r, sum(a for _, a in big[7:]), 'other modes')
            panels.append(p)
        a = run.get('powers')
        for k in run.kgen:
            if a is not None and some(a[n, k, 9]):
                p = radial(run, f'Synchrotron radiation, {run.spec(k)}', 'power density (W/cm$^3$)', zero=True)
                panels.append(p.add(r, a[n, k, 9]))
        if panels:
            yield Page('power', run.title('Power', n=n), panels, step=n)


def fusion(run):
    r, _ = run.radius()
    p, q = run.get('fuspwrv'), run.get('plt_fuspwrm')
    rate = run.get('sigftt')
    panels = []
    for m in range(4):
        if p is not None and some(p[m]) and len(r) > 2:
            a = radial(run, f"{FUSION[m]}, total {float(run.get('fuspwrvt')[m]):.4g} W",
                       'fusion power density (W/cm$^3$)', zero=True)
            a.add(r, p[m], 'from the distributions')
            i = run.prof_n.get(run.nlast)
            if q is not None and i is not None:
                a.add(r[run.lrindx], q[i, :, m], 'Maxwellians of the same energy')
            panels.append(a)
    if some(rate):
        a = Panel('Reaction rates', 'time (s)', 'reactions per second', zero=True)
        for m in range(4):
            if some(rate[:, m]):
                a.add(run.time, rate[:, m], FUSION[m])
        panels.append(a)
    if panels:
        yield from split('fusion', run.title('Fusion', n=run.nlast), panels, 6)


def by_surface(run, panel, t, a):
    """Curves for the surfaces selected, a(time, surface), from light to dark"""
    m = len(run.surfaces)
    for i, s in enumerate(run.surfaces):
        label = f'{run.rho[run.lr(s)]:.3f}' if m <= 8 or i % (m//6) == 0 else ''
        c = RAMP[int(round(3+i*(len(RAMP)-4)/max(1, m-1)))]
        panel.add(t, a[:, s], label, color=c)
    panel.note = 'rho'
    return panel


def conservation(run):
    c = run.get('consn')
    if c is None or run.cqlp:
        return
    c = c[:, run.lrindx]
    p = Panel('Error of the particle balance', 'time (s)', '(change - gain)/density', zero=True)
    by_surface(run, p, run.time, c)
    panels = [p]
    r, _ = run.radius()
    if len(run.lrindx) > 2:
        q = radial(run, 'At some times', '(change - gain)/density', zero=True)
        for n in sorted({int(round(i)) for i in np.linspace(0, run.nlast, 5)}):
            q.add(r[run.lrindx], c[n], run.when(n))
        panels.append(q)
    yield Page('conservation', 'Conservation of particles', panels)


def runaway_data(run):
    """(label, unit, array (time, surface)) of the runaway quantities"""
    lr = run.lrindx
    den, cur = run.gen('density', 0)[:, lr], run.gen('curr', 0)
    cur = cur[:, lr] if cur is not None else None
    a, c, u = (run.get(v) for v in ('denra', 'curra', 'ucrit'))
    e, d, eoe0 = run.get('elecfld'), run.get('edreicer'), run.get('eoe0')
    with np.errstate(divide='ignore', invalid='ignore'):
        if eoe0 is None and u is not None:   # only with knock-on in the file. ucrit is 1.e20 for E < E0
            eoe0 = np.where(u < 1.e19, 1.+(CLIGHT/run.vnorm/u)**2, np.nan)
        out = [('Density of runaways', 'cm$^{-3}$', a), ('Current density of runaways', 'A/cm$^2$', c),
               ('Fraction of the density', '', None if a is None else a/den),
               ('Fraction of the current', '', None if c is None else c/cur),
               ('Critical momentum', 'u/vnorm', u),
               ('E/E$_{Dreicer}$', '', None if d is None else e[:, 1:][:, lr]/d[:, lr]),
               ('E/E$_0$ (critical field)', '', eoe0),
               ('Knock-on source', 'cm$^{-3}$ s$^{-1}$', run.get('srckotot'))]
    return out


def runaway(run):
    if run.cqlp or not run.species[0].startswith('e') or not some(run.get('elecfld')):
        return
    panels = []
    for label, unit, a in runaway_data(run):
        if some(a) and np.nanmax(np.abs(a[np.isfinite(a)])) > 1.e-20:
            p = Panel(label, 'time (s)', unit or 'ratio', log=True, decades=8)
            panels.append(by_surface(run, p, run.time, np.abs(a)))
    yield from split('runaway', 'Runaway electrons', panels, 8)


def spectra(run):
    for name, title, unit in (('eflux', 'X-ray spectrum', 'erg'), ('eflux_npa', 'Neutral particle spectrum', '')):
        a, en = run.get(name), run.get('en_')
        if a is None or en is None:
            continue
        panels = []
        for i, when in ((0, run.when(0)), (len(a)-1, run.when(run.nlast))):
            p = Panel(when, 'energy (keV)', f"flux ({unit or 'particles'}/cm$^2$/s/ster/eV)", log=True, decades=6)
            for m in range(min(a.shape[1], 8)):
                if some(a[i, m]):
                    p.add(en, np.abs(a[i, m]), f'sight line {m+1}')
            panels.append(p)
        page = Page('spectra', title, panels)
        if page.panels:
            yield page


# ------------------------------------------------------- each surface: against time

def traces(run):
    t = run.time
    pw = run.get('powers')
    for s in run.surfaces:
        for k in run.kgen:
            lr, panels = run.lr(s), []
            here = not run.cqlp or s == 0        # CQLP: some data for the midplane only
            a = pw[:, k, :, s] if pw is not None and s < pw.shape[-1] else None
            if run.get('plt_powers_t') is not None:
                a = run.get('plt_powers_t')[s, k].T
            if a is not None:
                groups = [('Power, total', [12]), ('Power, drive', [4, 2, 5]),
                          ('Power, collisions', [0, 1, 3]), ('Power, losses', [6, 7, 8, 9, 10, 11])]
                small = 1.e-12*np.nanmax(np.abs(a))      # leave out what is only roundoff
                for title, comp in groups:
                    p = Panel(title, 'time (s)', 'power density (W/cm$^3$)', zero=True)
                    for c in comp:
                        if np.nanmax(np.abs(np.nan_to_num(a[:, c]))) > small:
                            p.add(t, a[:, c], POWERS[c] if c < 12 else 'sum of all terms')
                    if comp == [12] and some(run.get('plt_power_dfdt')):
                        p.add(t, run.get('plt_power_dfdt')[s, k], 'from df/dt')
                    panels.append(p)
            if run.get('elecfld') is not None and here:
                e = run.get('elecfld')[:, lr+1]
                if some(e):
                    p = Panel('Electric field', 'time (s)', 'E (V/cm)', zero=True)
                    panels.append(p.add(t, e))
            if run.cqlp:
                for name, title, unit in (('curr_t', 'Parallel current density', 'A/cm$^2$'),
                                          ('dens_t', 'Density', 'cm$^{-3}$'),
                                          ('energy_t', 'Energy', 'keV'),
                                          ('consn_t', 'Error of the particle balance', 'relative')):
                    a = run.get('plt_'+name)
                    if a is not None:
                        a = a[s, k] if a.ndim == 3 else a[s]
                        if some(a):
                            panels.append(Panel(title, 'time (s)', unit).add(t, a))
            elif some(run.gen('curr', k)[:, lr]):
                p = Panel('Current density', 'time (s)', 'current density (A/cm$^2$)', zero=True)
                panels.append(p.add(t, run.gen('curr', k)[:, lr]))
            if run.species[k].startswith('e') and here and some(run.get('elecfld')[:, lr+1]):
                a, b = run.get('restp'), run.get('sptzrp')
                if a is not None and some(a[1:, lr]):
                    p = Panel('Resistivity', 'time (s)', 'resistivity (s)', zero=True)
                    p.add(t[1:], a[1:, lr], 'from the distribution')
                    p.add(t[1:], b[1:, lr], 'Spitzer')
                    panels.append(p)
                a = run.get('plt_rovsp')
                if some(a) and some(a[s][1:]):
                    p = Panel('Resistivity/Spitzer', 'time (s)', 'ratio', zero=True)
                    panels.append(p.add(t[1:], a[s][1:]))
            yield from split('traces', run.title('Against time', s, k), panels, 8, surface=s, species=k)


# ------------------------------------------------------- each surface: velocity space

def each(run):
    for s in run.surfaces:
        for k in run.kgen:
            for n in run.steps:
                yield s, k, n


def angles(run, s, trapped=False):
    """(label, index) of the pitch angles for cuts"""
    m = len(run.pitch(s))
    half = m//2-1
    out = [('parallel', 0)]
    tp = run.tp_index(s)
    if 0 < tp[0] < half:
        out.append(('trapped-passing boundary', tp[0]))
        if trapped:
            y = run.pitch(s)
            i = (tp[0]+1+half+1)//2-1
            out.append(('middle of the trapped region', int(np.nonzero(y >= y[i])[0][0])))
    return out+[('perpendicular', half), ('antiparallel', m-1)]


def average(run, s, z):
    """Average over the solid angle"""
    w = run.get('cynt2')[s][:len(z)]
    return w @ np.nan_to_num(z)/w.sum()


def current_of(run, s, k, f):
    """j(u) at a position along the field, A/cm**2. For CQLP, where the file
    has it for the midplane only"""
    y, w = run.pitch(s), run.get('cynt2')[s][:len(f)]
    q = float(np.atleast_1d(run.get('bnumb'))[k])*CHARGE
    return q*run.vnorm*run.x**3/run.gamma()*((w*np.cos(y)) @ f)/3.e9


def cuts(run):
    for s, k, n in each(run):
        u, label, m = run.uaxis(k)
        panels, f = [], run.f(s, k, n)
        if f is not None:
            p = Panel('f at some pitch angles'+run.averaged(), label, 'f (cm$^{-3}$ vnorm$^{-3}$)', log=True,
                      decades=run.args.decades)
            for name, i in angles(run, s):
                p.add(u[:m], f[i][:m], name)
            p.add(u[:m], average(run, s, f)[:m], 'average', color=TEXT, linestyle='--', reference=True)
            panels.append(p)
        a = run.plt('fpar', s, k, n)
        if a is None and k == run.ngen-1:
            a = run.spectrum('fl', s, 0, n)
        if some(a):
            p = Panel('f(u$_\\parallel$), integrated over u$_\\perp$', 'u$_\\parallel$/vnorm', 'f (cm$^{-3}$)',
                      log=True, decades=run.args.decades)
            xl, h = run.upar(), (len(a)+1)//2-1
            panels.append(p.add(xl[:2*h], a[:2*h]))
            p = Panel('Asymmetric part of f(u$_\\parallel$)', 'u$_\\parallel$/vnorm', 'f(u) - f(-u) (cm$^{-3}$)')
            d = a[h:2*h]-a[h-1::-1]
            p.add(xl[h:2*h], d, 'f(u) - f(-u)')
            panels.append(p.add(xl[h:2*h], d*xl[h:2*h], 'the same, times u$_\\parallel$/vnorm'))
        a = run.plt('source', s, k, n)
        if some(a):
            p = Panel('Source, average over pitch angle', label, 'source (f/s)', zero=True)
            panels.append(p.add(u[:m], average(run, s, a)[:m]))
        a = run.plt('vflux', s, k, n)
        if some(a):
            p = Panel('Net flux in u', label, '(tau$_{ei}$/n) dn/dt', zero=True)
            panels.append(p.add(.5*(u[:m-1]+u[1:m]), a[:m-1]))
        dx = run.get('dx')
        for name, title, unit in (('currv', 'Current density', 'A/cm$^2$'), ('pwrrf', 'RF power density', 'W/cm$^3$')):
            a = run.spectrum(name, s, k, n)
            if a is None and name == 'currv' and run.cqlp and f is not None:
                a = current_of(run, s, k, f)
            if not some(a):
                continue
            p = Panel(f'{title} per unit of u/vnorm', label, unit, zero=True)
            panels.append(p.add(u[:m], a[:m]))
            p = Panel(f'{title} below u', label, unit, zero=True)
            panels.append(p.add(u[:m], np.cumsum(np.nan_to_num(a)*dx)[:m]))
        yield from split('cuts', run.title('Against momentum', s, k, n), panels, 8, surface=s, species=k, step=n)


def spectrum(run, name, s, k, n):
    """currv, pwrrf (u) or fl (u_par) at step n, None if the file does not have it"""
    d = run.dims(name)
    if not d or (run.cqlp and s > 0 and 'zdim' not in d):
        return None
    if d[0] == 'tdim':
        it = n
    elif n == run.nlast:
        it = None
    else:
        return None
    a = run.vars[name]
    ix = [{'tdim': it, 'gen_species_dim': k}.get(x, s) for x in d[:-1]]
    if 'gen_species_dim' not in d and k > 0:      # fl: only for the last species
        return None
    z = np.array(a[tuple(ix)], float)
    z[np.abs(z) > 9.e36] = np.nan
    return z


def averaged(run):
    return ', time average' if run.flag('tavg') not in ('', 'disabled') else ''


Run.spectrum, Run.averaged = spectrum, averaged


def plane(run, s, k, n, title, z=None, kind='log'):
    """Panel in the plane of u_par and u_perp, with contours of z(pitch, u)"""
    r, unit, umax = run.uplane(k)
    p = Panel(title, f'u$_\\parallel$ ({unit})', f'u$_\\perp$ ({unit})', equal=True)
    p.xlim, p.ylim = (-umax, umax), (0., umax)
    if z is not None:
        m = np.searchsorted(r, umax, 'right')
        p.field = dict(th=run.pitch(s), r=r[:m], z=z[:, :m], kind=kind, decades=run.args.decades)
    a = run.tp_angle(s)
    if a is not None and a < 1.57:
        c = min(1./np.cos(a), 1./np.sin(a))*umax
        style = dict(color=TEXT2, linestyle='--', linewidth=.9, reference=True)
        p.add([-c*np.cos(a), 0., c*np.cos(a)], [c*np.sin(a), 0., c*np.sin(a)], 'trapped-passing boundary', **style)
    th = np.linspace(0., np.pi, 91)
    v = run.vth(s, k, n)
    if np.isfinite(v) and v < umax:
        p.add(v*np.cos(th), v*np.sin(th), 'thermal velocity', color=TEXT2, linestyle=':', linewidth=.9,
              reference=True)
    return p


def loss_rate(run, s, k, f):
    """Rate at which f is lost in the loss region, f/s"""
    g = run.plt('gone', s, k, None)
    if f is None or not some(g):
        return None
    tau = run.get('tau')[run.lr(s)][:len(f)]
    return run.vnorm*run.x*f*np.where(g < 0., np.minimum(1., -g), 0.)/tau[:, None]


def diffusion(run, s, k, n):
    """(title, array) of the RF diffusion coefficients that there are"""
    # each file _krfNNN has the first harmonic of a wave type, plt_urfb all other modes
    other = [int(m) for m in run.get('plt_urfb_mode')] if 'plt_urfb_mode' in run.vars else []
    first = [m for m in range(1, len(other)+100) if m not in other]
    modes = {}
    of = run.get('plt_mode_species')
    for pattern, var in (('_krf[0-9]*.nc', 'urfb'), ('_rdc*.nc', 'rdcb')):
        for i, (name, d) in enumerate(run.beside(pattern)):
            v = d.variables
            if var not in v or run.cqlp:
                continue
            dims = v[var].dimensions
            if len(dims) == 4:                      # all time steps
                a = v[var][min(n, v[var].shape[0]-1), s]
            elif n == run.nlast:
                a = v[var][s]
            else:
                continue
            a = np.array(a, float)
            a = (a if a.shape[0] == len(run.x) else a.T).T[:len(run.pitch(s))]
            if var == 'rdcb':
                yield f'RF diffusion coefficient, {name[len(run.base)+1:-3]}', a
                continue
            m, species = first[i], run.get('nrfspecies')
            if of is not None:
                species = of[m-1]
            elif species is not None:                 # by number of the wave type
                species = np.atleast_1d(species)[int(name[-6:-3])-1]
            if species is None or int(species)-1 == k:
                modes[m] = a
    a = run.get('plt_urfb')
    if a is not None and s in run.psurf and (n in run.plot_n if a.ndim == 5 else n == run.nlast):
        a = a[run.plot_n[n]] if a.ndim == 5 else a
        for i, m in enumerate(other):
            if int(of[m-1])-1 == k:
                modes[m] = a[i, run.psurf.index(s)].T[:len(run.pitch(s))]
    modes = {m: a for m, a in sorted(modes.items()) if some(a)}
    if len(modes) > 1:
        yield 'RF diffusion coefficient, sum of all modes', sum(np.nan_to_num(a) for a in modes.values())
    for m, a in modes.items():
        yield f'RF diffusion coefficient, mode {m}', a
    a = run.get('plt_vlfb')
    if a is not None and s in run.psurf:
        species = run.get('plt_mode_species')
        for m in range(len(a)):
            if int(species[m])-1 == k:
                yield f'RF diffusion coefficient, mode {m+1}', a[m, run.psurf.index(s)].T[:len(run.pitch(s))]


def contours(run):
    for s, k, n in each(run):
        f, panels = run.f(s, k, n), []
        if f is not None:
            panels.append(plane(run, s, k, n, 'f'+run.averaged(), f))
        for name, title, kind in (('df', 'Change of f in the time step', 'signed'), ('source', 'Source', 'log'),
                                  ('d_rr', 'Radial diffusion coefficient (cm$^2$/s)', 'log')):
            a = run.plt(name, s, k, n)
            if some(a):
                panels.append(plane(run, s, k, n, title, a, kind))
        a = loss_rate(run, s, k, f)
        if some(a):
            panels.append(plane(run, s, k, n, 'Losses (f/s)', a))
        for title, a in diffusion(run, s, k, n):
            if some(a):
                panels.append(plane(run, s, k, n, title, a))
        yield from split('contours', run.title('Velocity space', s, k, n), panels, 6, surface=s, species=k, step=n)


def flux_vector(run, s, k, n, kind):
    """Flux in velocity space, its components along u_par and u_perp, on the mesh.
    In the file: g=-x**2*Gamma_x at (i,j+1/2), h=-x*sin(y)*Gamma_theta at (i+1/2,j)"""
    g, h = run.plt('gflux_'+kind, s, k, n), run.plt('hflux_'+kind, s, k, n)
    if g is None or not (some(g) or some(h)):
        return None
    y, x = run.pitch(s)[:, None], run.x[None, :]
    a, b = np.zeros_like(g), np.zeros_like(g)
    a[:, 1:-1] = -.5*(g[:, 1:-1]+g[:, :-2])/x[:, 1:-1]**2
    b[1:-1, 1:-1] = -.5*(h[1:-1, 1:-1]+h[:-2, 1:-1])/x[:, 1:-1]
    par, perp = np.zeros_like(g), np.zeros_like(g)
    i = slice(1, -1)
    par[i] = a[i]*np.cos(y[i])-b[i]
    perp[i] = a[i]*np.sin(y[i])+b[i]/np.tan(y[i])
    tp = run.tp_index(s)
    if not run.cqlp:             # no value of its own at the boundary
        for q in (par, perp):
            q[tp[0]], q[tp[1]] = q[tp[0]-1], q[tp[1]+1]
    return par, perp


def interpolate(run, s, z, x, y):
    """z(pitch, u/vnorm) at the points with components x, y of u/vnorm"""
    u, th = np.hypot(x, y), np.arctan2(y, x)
    j = np.interp(u, run.x, np.arange(len(run.x)), right=np.nan)
    i = np.interp(th, run.pitch(s), np.arange(len(z)))
    v = map_coordinates(np.nan_to_num(z), [np.ravel(i), np.ravel(np.nan_to_num(j))], order=1)
    return np.where(np.isnan(j), 0., v.reshape(np.shape(x)))


def stream(run, s, k, n):
    """Stream function of the total flux, from 0 to 1 in each of the regions
    of passing (two) and trapped particles"""
    h = run.plt('hflux_total', s, k, n)
    if not some(h):
        return None
    x, m = run.x, len(h)
    dxp = np.append(np.diff(x), 0.)
    mid = np.nan_to_num(h)
    mid[1:] = .5*(mid[1:]+mid[:-1])
    mid[0] = .5*mid[0]
    a = np.cumsum(mid*dxp, axis=1)
    il, iu = run.tp_index(s)
    a[il], a[iu] = a[il-1], a[iu+1]
    a[:, -1] = a[:, -2]
    a[:, 0] = a[0, 0]
    half = m//2
    a[half:iu] = a[::-1][half:iu]
    for part, ref in ((slice(0, il+1), slice(0, il+1)), (slice(il+1, iu), slice(il+1, half)),
                      (slice(iu, m), slice(iu+1, m))):
        q = np.append(np.ravel(a[ref, 1:]), a[0, 0])
        lo, hi = q.min(), q.max()
        if hi > lo:
            a[part] = 1.-(a[part]-lo)/(hi-lo)
    return a


def flux(run):
    for s, k, n in each(run):
        panels = []
        r, _, umax = run.uplane(k)
        scale = r[-1]/run.x[-1]               # unit of the axis per vnorm
        gx, gy = np.meshgrid(np.linspace(-1., 1., 31)[1:-1], np.linspace(0., 1., 16)[1:-1])
        gx, gy = np.ravel(gx)*umax, np.ravel(gy)*umax
        for kind, name in FLUXES:
            v = flux_vector(run, s, k, n, kind)
            if v is None:
                continue
            vx, vy = (interpolate(run, s, q, gx/scale, gy/scale) for q in v)
            size = np.hypot(vx, vy)
            top = size.max()
            if top <= 0.:
                continue
            with np.errstate(divide='ignore'):
                ln = np.clip(1.+np.log10(size/top)/run.args.decades, 0., 1.)
            keep = ln > .02
            p = plane(run, s, k, n, f'Flux, {name}')
            size = np.where(size > 0., size, 1.)
            p.arrows = (gx[keep], gy[keep], (vx/size*ln)[keep], (vy/size*ln)[keep])
            panels.append(p)
        a = stream(run, s, k, n)
        if a is not None:
            p = plane(run, s, k, n, 'Stream lines of the total flux', a, 'lines')
            p.levels = stream_levels(run.args.decades)
            panels.append(p)
        yield from split('flux', run.title('Fluxes in velocity space', s, k, n), panels, 6, surface=s, species=k,
                         step=n)


def stream_levels(decades):
    a = np.exp(np.linspace(np.log(.15), -min(decades, 6)*np.log(10.), 30))
    return np.sort(np.append(1.-a, [.05, .2, .4, .6, .75]))


def fluxcuts(run):
    for s, k, n in each(run):
        u, label, m = run.uaxis(k)
        panels = []
        for kind, name in FLUXES:
            for part, text in (('gflux_', 'x$^2$ flux in u'), ('hflux_', 'x sin(theta) flux in theta')):
                a = run.plt(part+kind, s, k, n)
                if not some(a):
                    continue
                p = Panel(f'{name}: {text}', label, 'size', log=True, decades=run.args.decades)
                for text, i in angles(run, s, trapped=True):
                    p.add(u[:m], np.abs(a[i][:m]), text)
                p.add(u[:m], np.abs(average(run, s, a)[:m]), 'average', color=TEXT, linestyle='--', reference=True)
                panels.append(p)
        yield from split('fluxcuts', run.title('Fluxes against momentum', s, k, n), panels, 8, surface=s,
                         species=k, step=n)


def orbit(run):
    pol = run.get('pol')
    for k in run.kgen:
        for n in run.steps:
            panels = []
            for s in run.surfaces:
                a = run.plt('densz', s, k, n)
                if a is None or run.cqlp:
                    continue
                e, j = run.plt('eegy', s, k, None), run.plt('jegy', s, k, None)
                p = Panel(run.place(s), 'poloidal angle (rad)', 'density/maximum')
                for i in range(len(a)):
                    if j[0, i] > 0 and e[1, i] > 1.e-15 and some(a[i]):
                        p.add(pol[run.lr(s)], a[i]/np.nanmax(a[i]), f'{e[0, i]:.4g} to {e[1, i]:.4g} keV',
                              color=min(i, 7))
                panels.append(p)
            yield from split('orbit', run.title('Density along the field line', k=k, n=n), panels, 6, species=k,
                             step=n)


def field_line(run):
    if not run.cqlp or run.get('plt_denpar') is None:
        return
    z = run.get('z')[run.lr(0)]
    zs = z[run.lsindx]
    for n in run.psteps:
        i, panels = run.prof_n.get(n), []
        if i is None:
            continue
        for k in range(run.ntotal):
            for name, unit in (('denpar', 'density (cm$^{-3}$)'), ('enrgypa', 'energy per particle (keV)')):
                a = run.get('plt_'+name)[i, :, k]
                if some(a):
                    panels.append(Panel(run.spec(k), 'distance along the field (cm)', unit).add(z, a))
            if k < run.ngen and some(run.get('plt_curr_t')):
                a = run.get('plt_curr_t')[:, k, n]
                panels.append(Panel(run.spec(k), 'distance along the field (cm)', 'current density (A/cm$^2$)',
                                    zero=True).add(zs, a))
        yield from split('field_line', run.title('Along the field line', n=n), panels, 8, step=n)


PAGES = dict(geometry=geometry, beam=beam, density=density, energy=energy, current=current, power=power,
             fusion=fusion, conservation=conservation, runaway=runaway, spectra=spectra, field_line=field_line,
             traces=traces, cuts=cuts, contours=contours, flux=flux, fluxcuts=fluxcuts, orbit=orbit, input=None)


def pages(run, names=None):
    """The pages with plots. (The page 'input' is only text: draw_input.)"""
    for name in names or PAGES:
        if name == 'input':
            continue
        for page in PAGES[name](run):
            if page.panels:
                yield page


# ------------------------------------------------------------------- drawing

def color_of(c):
    return CURVES[c % len(CURVES)] if isinstance(c, int) else c


def draw_field(ax, p, cmaps):
    f = p.field
    th, r, z = f['th'], f['r'], f['z']
    x, y = np.cos(th)[:, None]*r[None, :], np.sin(th)[:, None]*r[None, :]
    if f['kind'] == 'lines':
        ax.contour(x, y, z, levels=p.levels, colors=[CURVES[0]], linewidths=.7)
        return
    z = np.nan_to_num(z)
    top = np.abs(z).max()
    if top <= 0.:
        return
    # not more decades than there are
    small = np.abs(z[z != 0.]).min()
    d = min(f['decades'], max(1., np.ceil(np.log10(top)-np.log10(small))))
    signed = f['kind'] == 'signed' or z.min() < -10.**(-d)*top
    with np.errstate(divide='ignore'):
        s = np.clip(1.+np.log10(np.abs(z)/top)/d, 0., 1.)
    if signed:
        s, levels, cmap = s*np.sign(z), np.linspace(-1., 1., 25), cmaps[1]
    else:
        levels, cmap = np.linspace(0., 1., 25), cmaps[0]
        s = np.where(s > 0., s, -.1)
    c = ax.contourf(x, y, s, levels=levels, cmap=cmap, extend='neither')
    bar = ax.figure.colorbar(c, cax=ax.inset_axes([1.015, .05, .025, .9]))
    ticks = [0., .5, 1.] if not signed else [-1., 0., 1.]
    bar.set_ticks(ticks)
    names = [f'{np.sign(t) if signed else 1.:.0f}'.replace('1', '')
             + (f'{top*10.**(d*(abs(t)-1.)):.0e}' if t or not signed else '0') for t in ticks]
    bar.set_ticklabels([a.replace('00', '0') if a == '00' else a for a in names])
    bar.ax.tick_params(labelsize=6, colors=TEXT2, length=0)
    bar.outline.set_visible(False)


def limits(p):
    """Limits of the vertical axis: with 0, or some decades below the maximum"""
    y = np.concatenate([c[1][np.isfinite(c[1])] for c in p.curves]) if p.curves else np.array([])
    if p.ylim or not y.size:
        return p.ylim
    if p.log:
        top = y.max()
        if top <= 0.:
            return None
        low = max(top*10.**(-p.decades), y[y > 0.].min())
        return low/2., top*2.
    lo, hi = y.min(), y.max()
    if p.zero:
        lo, hi = min(lo, 0.), max(hi, 0.)
    d = hi-lo
    top = max(abs(lo), abs(hi))
    if d <= .02*top:                           # nearly constant: do not magnify
        lo, hi = .5*(lo+hi)-.01*top, .5*(lo+hi)+.01*top
        d = hi-lo
    return lo-(.04*d if lo < 0. or not p.zero else 0.), hi+.06*d


def draw_panel(ax, p, cmaps):
    if p.field:
        draw_field(ax, p, cmaps)
    for x, y, label, kw in p.curves:
        kw = {a: b for a, b in kw.items() if a != 'reference'}
        kw['color'] = color_of(kw['color'])
        kw.setdefault('linewidth', 1.5)
        if p.log:
            y = np.where(y > 0., y, np.nan)
        if np.isfinite(y).sum() == 1:
            kw['marker'] = 'o'
        ax.plot(x, y, label=label or None, **kw)
    for x, y, label, c in p.points:
        ax.plot(x, y, linestyle='none', marker='o', markersize=2.2, color=color_of(c), label=label)
    if p.arrows:
        x, y, vx, vy = p.arrows
        size = 2.4*(p.xlim[1]-p.xlim[0])/31.
        ax.quiver(x, y, vx*size, vy*size, angles='xy', scale_units='xy', scale=1., color=CURVES[0],
                  width=.0028, headwidth=3.6, headlength=4., headaxislength=3.6)
    if p.equal:
        ax.set_aspect('equal')
    elif p.log and p.curves:
        ax.set_yscale('log')
    lim = limits(p) if not p.equal else p.ylim
    if lim and lim[1] > lim[0]:
        ax.set_ylim(*lim)
    if p.xlim:
        ax.set_xlim(*p.xlim)
    elif p.curves and not p.equal:
        x = np.concatenate([c[0] for c in p.curves])
        lo, hi = np.nanmin(x), np.nanmax(x)
        if hi > lo:
            ax.set_xlim(lo, hi)
    ax.set_title(p.title, fontsize=8, color=TEXT, loc='left')
    ax.set_xlabel(p.xlabel, fontsize=7, color=TEXT2)
    ax.set_ylabel(p.ylabel, fontsize=7, color=TEXT2)
    ax.tick_params(labelsize=6.5, colors=TEXT2, length=2.5, width=.6)
    ax.tick_params(which='minor', labelsize=6.5, colors=TEXT2, length=1.5, width=.4)
    if not p.equal:
        ax.ticklabel_format(axis='x' if p.log else 'both', style='sci', scilimits=(-2, 4))
    ax.xaxis.get_offset_text().set(fontsize=6.5, color=TEXT2)
    ax.yaxis.get_offset_text().set(fontsize=6.5, color=TEXT2)
    for side, line in ax.spines.items():
        line.set_visible(side in ('left', 'bottom'))
        line.set(color='#b5b5b2', linewidth=.6)
    if not p.field and not p.arrows:
        ax.grid(color=GRID, linewidth=.5)
        ax.set_axisbelow(True)
    labels = [c for c in p.curves if c[2]]
    if len(labels)+len(p.points) > 1 and not (p.field or p.arrows):
        ax.legend(fontsize=6, frameon=False, labelcolor=TEXT, title=p.note or None, title_fontsize=6,
                  handlelength=1.8, loc='best')


def draw_page(page, plt, cmaps, footer=''):
    m, wide = len(page.panels), page.columns
    wide = min(wide, m)
    rows = -(-m//wide)
    plane_only = all(p.field or p.arrows for p in page.panels)
    # sizes in inches; matplotlib's own layouts take as long as the drawing
    w, h = (4.7, 2.75) if wide > 1 else (6.2, 3.4)
    if plane_only:
        h = .5*(w-1.1)+.75
    elif all(p.equal for p in page.panels):
        h = 4.6
    width, height = wide*w+.1, rows*h+.55
    fig, axes = plt.subplots(rows, wide, figsize=(width, height), squeeze=False, gridspec_kw=dict(
        left=.62/width, right=1.-.5/width, bottom=.62/height, top=1.-.68/height,
        wspace=1.12/(w-1.12), hspace=.75/(h-.75)))
    for ax in np.ravel(axes)[m:]:
        ax.remove()
    for ax, p in zip(np.ravel(axes), page.panels):
        draw_panel(ax, p, cmaps)
    fig.text(.1/width, 1.-.12/height, page.title, fontsize=9.5, color=TEXT, va='top')
    fig.text(.1/width, .1/height, footer, fontsize=6, color=TEXT2)
    if plane_only and any(c[2] for p in page.panels for c in p.curves):
        text = 'dashed: trapped-passing boundary, dotted: thermal velocity'
        if any(p.arrows for p in page.panels):
            text = 'length of the arrows: logarithm of the flux, '+text
        fig.text(1.-.1/width, .1/height, text, fontsize=6,
                 color=TEXT2, ha='right')
    return fig


def draw_input(run, plt, footer='', rows=122, wide=100):
    """The text of cqlinput, in two columns."""
    if 'plt_input' not in run.vars:
        return
    text = run.vars['plt_input'].data.tobytes().decode('latin-1').replace('\r', '').expandtabs(8)
    lines = [part for line in text.rstrip('\n').split('\n')
             for part in textwrap.wrap(line, wide, drop_whitespace=False, subsequent_indent='    ') or ['']]
    for i in range(0, len(lines), 2*rows):
        fig = plt.figure(figsize=(9.5, 12.))
        title = 'Input: cqlinput'+(', continued' if i else '')
        fig.text(.01, .99, title, fontsize=9.5, color=TEXT, va='top')
        fig.text(.01, .008, footer, fontsize=6, color=TEXT2)
        for c in range(2):
            part = '\n'.join(lines[i+c*rows:i+(c+1)*rows])
            fig.text(.01+.5*c, .965, part, fontsize=5.4, family='monospace', color=TEXT, va='top',
                     linespacing=1.45, parse_math=False)
        yield fig


def options(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('file', help='main netCDF file of the run')
    p.add_argument('-o', '--output', help='PDF file (default: the name of the run with .pdf)')
    p.add_argument('--pages', help='only these pages, for instance density,contours')
    p.add_argument('--surfaces', default='', help='surfaces for plots of one surface, for instance 1,5,10, '
                   'or all (default: those chosen in cqlinput with nrskip or irzplt)')
    p.add_argument('--species', default='', help='general species, for instance 1 (default: all)')
    p.add_argument('--steps', default='', help='time steps, for instance 0,10,20, or last, or all '
                   '(default: those for which the run wrote data)')
    p.add_argument('--axis', choices=['x', 'u/c', 'energy'], default='x',
                   help='horizontal axis for velocities (default x: u/vnorm)')
    p.add_argument('--xmax', type=float, help='upper limit of this axis')
    p.add_argument('--radius', choices=['rho', 'R', 'psi'], default='rho', help='axis for radial profiles')
    p.add_argument('--decades', type=float, default=12., help='range of logarithmic plots of f (default 12)')
    a = p.parse_args(argv)
    if a.pages:
        a.pages = a.pages.split(',')
        for name in a.pages:
            if name not in PAGES:
                p.error(f"no page {name}. There are: {', '.join(PAGES)}")
    return a


def main(argv=None):
    args = options(argv)
    run = Run(args.file, args)
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.colors import LinearSegmentedColormap
    cmaps = (LinearSegmentedColormap.from_list('ramp', RAMP), LinearSegmentedColormap.from_list('signed', SIGNED))
    out = args.output or run.base+'.pdf'
    footer = f"{os.path.basename(run.base)}   {run.flag('version')}"
    figures = (draw_page(page, plt, cmaps, footer) for page in pages(run, args.pages))
    if not args.pages or 'input' in args.pages:
        figures = itertools.chain(figures, draw_input(run, plt, footer))
    first = next(figures, None)
    if first is None:
        sys.exit('plot_cql3d.py: the file has no data for these pages')
    count = 0
    with PdfPages(out) as pdf:
        for fig in itertools.chain([first], figures):
            pdf.savefig(fig, dpi=160)
            plt.close(fig)
            count += 1
    if not run.fstep:
        print('No plots of f: the run did not save it (netcdfshort="enabled")')
    print(f'{out}: {count} pages')


if __name__ == '__main__':
    main()
