"""Input of CQL3D: reads cqlinput and builds equilibrium, meshes and profiles from it, like the code does
at the first time step. Used by cql3d_pre.py.

Names, sizes and defaults of the variables are taken from the source (src/*.f90), so they are not repeated
here. The parts that follow a routine of the code name it. What they do not cover raises NotCovered.
"""
import os
import re

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.optimize import brentq

import update_cqlinput as old

SRC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'src')
KEV, CLIGHT, PROTON = 1.6022e-9, 2.99792458e10, 1.67262158e-24       # ainsetpa
CHARGE = 4.8032e-10


class NotCovered(ValueError):
    """An option that is not rebuilt here"""


class Array:
    """Array with the lower bounds of Fortran. Slices include the last index"""

    def __init__(self, bounds, fill, dtype):
        self.low = [a for a, _ in bounds]
        self.data = np.full([b - a + 1 for a, b in bounds], fill, dtype=dtype, order='F')

    def _index(self, idx):
        idx = idx if isinstance(idx, tuple) else (idx,)
        if len(idx) != len(self.low):
            raise ValueError('wrong number of indices')
        out = []
        for i, a, n in zip(idx, self.low, self.data.shape):
            if isinstance(i, slice):
                start, stop = 0 if i.start is None else i.start - a, n if i.stop is None else i.stop - a + 1
                if start < 0 or stop > n:
                    raise ValueError('index out of bounds')
                out.append(slice(start, stop))
            else:
                if not 0 <= i - a < n:
                    raise ValueError('index out of bounds')
                out.append(i - a)
        return tuple(out)

    def __getitem__(self, idx):
        return self.data[self._index(idx)]

    def __setitem__(self, idx, value):
        self.data[self._index(idx)] = value

    def fill_from(self, idx, values):
        """Values of a namelist: in the order of the memory from the element idx, or into a section"""
        idx = idx or tuple(slice(None) for _ in self.low)
        if any(isinstance(i, slice) for i in idx):
            part = self.data[self._index(idx)]
            flat, first = part.ravel(order='F'), 0
        else:
            flat, first = self.data.ravel(order='F'), np.ravel_multi_index(self._index(idx), self.data.shape, order='F')
        if first + len(values) > flat.size:
            raise ValueError('too many values')
        flat[first:first + len(values)] = values
        if any(isinstance(i, slice) for i in idx):
            self.data[self._index(idx)] = flat.reshape(part.shape, order='F')


# --------------------------------------------------------------------------- the source

def statements(file):
    """Statements of a Fortran file: without comments, continued lines joined"""
    out, line = [], ''
    with open(os.path.join(SRC, file), encoding='latin-1') as f:
        for s in f:
            s = re.sub(r"""^((?:[^'"!]|'[^']*'|"[^"]*")*)!.*""", r'\1', s.rstrip('\n')).strip()
            if s:
                line += s.rstrip('&')
                if not s.endswith('&'):
                    out.append(line)
                    line = ''
    return out


def split(text):
    """Split at the commas outside of parentheses"""
    out, depth = [''], 0
    for c in text:
        depth += (c == '(') - (c == ')')
        if c == ',' and depth == 0:
            out.append('')
        else:
            out[-1] += c
    return [s.strip() for s in out if s.strip()]


def constant(text, names):
    """Value of a constant, or of an expression of names, else None"""
    text = text.strip()
    m = re.fullmatch(r"""(['"])(.*)\1""", text)
    if m:
        return m[2]
    if re.fullmatch(r'\.(true|false)\.', text.lower()):
        return text.lower() == '.true.'
    s = re.sub(r'(\d\.?\d*|\.\d+)[dD]([+-]?\d+)', r'\1e\2', text).replace('/', '//' if '.' not in text else '/')
    try:
        return eval(s.lower(), {'__builtins__': {}, 'max': max, 'min': min}, names)
    except Exception:
        return None


class Source:
    """Names, types, sizes and defaults of the namelist variables"""

    def __init__(self):
        self.par = {}
        for s in statements('param_m.f90'):
            m = re.match(r'integer, parameter\s*::\s*(.*)', s)
            for part in split(m[1]) if m else []:
                name, _, value = part.partition('=')
                value = constant(value, self.par)
                if value is not None:
                    self.par[name.strip().lower()] = value
        self.decl, self.groups = {}, {}
        for file in ('input_m.f90', 'fr_input_m.f90'):
            for s in statements(file):
                m = re.match(r'(character|integer|real|logical|complex)\s*(?:\([^)]*\))?\s*::\s*(.*)', s)
                for part in split(m[2]) if m else []:
                    name, _, dims = part.partition('(')
                    bounds = []
                    for d in split(dims[:-1]):
                        low, _, high = d.rpartition(':')
                        bounds.append((int(low or 1), constant(high, self.par)))
                    self.decl[name.strip().lower()] = (m[1], bounds)
                m = re.match(r'namelist\s*/\s*(\w+)\s*/(.*)', s)
                if m:
                    self.groups[m[1]] = [n.lower() for n in split(m[2])]
        # NBI variables are read by themselves, and in names of the main module are not
        self.names = {n for g in self.groups.values() for n in g}
        self.defaults = self._defaults()

    def _defaults(self):
        """The assignments of constants in the routines that set defaults, with their loops"""
        v = {}
        for name in self.names:
            kind, bounds = self.decl[name]
            if kind != 'complex':
                fill, dtype = {'character': (' ', object), 'integer': (0, int), 'real': (0., float),
                               'logical': (False, bool)}[kind]
                v[name] = Array(bounds, fill, dtype) if bounds else fill
        env = dict(self.par, zero=0., one=1., pi=np.pi, ep100=1e100)
        for file in ('aindfpa.f90', 'aindflt.f90', 'eqindflt.f90', 'urfindfl.f90', 'frinitl.f90'):
            loops = []
            for s in statements(file):
                s = s.lower() if not re.search(r"""['"]""", s) else s
                if re.match(r'do\b', s, re.I):
                    m = re.match(r'do\s+(\w+)\s*=\s*([^,]+),\s*(.+)', s, re.I) or ['', '', '', '']
                    scalars = {n: x for n, x in v.items() if not isinstance(x, Array)}
                    a, b = (constant(m[i], {**env, **scalars}) for i in (2, 3))
                    loops.append((m[1], a, b))
                    continue
                if re.match(r'end\s*do', s, re.I):
                    loops.pop()
                    continue
                m = re.match(r'(?:if\s*\(.*?\)\s*)?(\w+)\s*(?:\(([^)]*)\))?\s*=\s*(.+)', s, re.I)
                name = m[1].lower() if m else ''
                if name not in v or s.lower().startswith('if'):
                    continue
                value = constant(m[3], {**env, **{n: x for n, x in v.items() if not isinstance(x, Array)}})
                if value is None:
                    continue
                if not isinstance(v[name], Array):
                    if m[2] is None:
                        v[name] = value
                elif m[2] is None:
                    v[name].data[...] = value
                else:
                    ranges = {n: slice(a, b) for n, a, b in loops}
                    idx = tuple(ranges[i] if i in ranges else constant(i, {**env, **v}) for i in split(m[2].lower()))
                    try:
                        v[name][idx] = value
                    except (TypeError, ValueError):
                        continue
        return v


# --------------------------------------------------------------------------- cqlinput

class Input:
    """The variables of a cqlinput as attributes, with the defaults of the code"""

    def __init__(self, file):
        self.file, self.folder = file, os.path.dirname(os.path.abspath(file))
        with open(file, encoding='latin-1') as f:
            text = f.read()
        self.source = Source()
        self.__dict__.update(self.source.defaults)
        self.given, self.unknown, self.removed, self.errors = set(), [], [], []
        found = old.items(text)
        if not found:
            raise ValueError('no namelist with values: this is not a cqlinput')
        for it in found:
            name = it.name
            if name not in self.source.names:
                (self.removed if name in old.UNUSED or name in old.REPLACED else self.unknown).append(name)
                continue
            self.given.add(name)
            kind, bounds = self.source.decl[name]
            if kind == 'complex' or not it.words():
                continue
            try:
                values = [self._value(w, kind) for w in it.words()]
                if not bounds:
                    setattr(self, name, values[0])
                    continue
                idx = []
                for i in split(it.index.strip('()')):
                    if ':' in i:
                        a, b = i.split(':')
                        idx.append(slice(int(a) if a.strip() else None, int(b) if b.strip() else None))
                    else:
                        idx.append(int(i))
                getattr(self, name).fill_from(tuple(idx), values)
            except ValueError as error:
                self.errors.append(f'{name}{it.index}: {error}')

    @staticmethod
    def _value(word, kind):
        if kind == 'character':
            return word
        if kind == 'logical':
            return word.strip('.').lower().startswith('t')
        word = re.sub('[dD]', 'e', word)
        return int(word) if kind == 'integer' else float(word)

    def path(self, name):
        return os.path.join(self.folder, name.strip())

    def dtr_steps(self):
        """Time at the end of each step, from 0 (tdchief)"""
        dt, t = self.dtr, [0.]
        change = {n: d for n, d in zip(self.nondtr1.data, self.dtr1.data)}
        for n in range(self.nstop):
            dt = change.get(n + 1, dt)
            t.append(t[-1] + dt)
        return np.array(t)


# --------------------------------------------------------------------------- meshes

def ratio(n, xmax, h):
    """Ratio of successive steps, for n steps from the first step h to the length xmax (micgetr)"""
    def f(r):
        with np.errstate(over='ignore'):
            return h * np.sum(r ** np.arange(n)) - xmax
    if abs(f(1.)) < 1e-12 * xmax:
        return 1.
    if h <= 0. or h >= xmax or f(.1) > 0. or f(10.) < 0.:
        raise ValueError('no mesh with this first step')
    return brentq(f, .1, 10., xtol=1e-14)


def geometric(n, xmax, factor):
    """n steps from 0 to xmax. The first is factor times the mean"""
    h = factor * xmax / n
    x = np.append(0., np.cumsum(h * ratio(n, xmax, h) ** np.arange(n)))
    x[-1] = xmax
    return x


def spline(x, y, xnew):
    """tdinterp('zero','linear',...)"""
    slope = (y[-1] - y[-2]) / (x[-1] - x[-2])
    return CubicSpline(x, y, bc_type=((1, 0.), (1, slope)))(xnew)


class Plasma:
    """Species, radial mesh and profiles at a time t. Radial arrays start at the magnetic axis: index 0
    is rho=0, index l is the surface l."""

    def __init__(self, inp, t=0.):
        self.inp, self.t = inp, t
        self.notes = []
        self.nr = 1 if inp.cqlpmod == 'enabled' and inp.lrzmax <= inp.lrz else max(
            inp.lrz or inp.source.par['lrza'], inp.lrzmax)
        self.lrz = 1 if inp.cqlpmod == 'enabled' else inp.lrz or inp.source.par['lrza']
        self.iy = inp.iy + inp.iy % 2                                # ainsetva
        self._species()
        self._radius()
        self._profiles()

    # ---------------- species (ainspec, ainsetva)

    def _species(self):
        v = self.inp
        self.ngen, n = v.ngen, v.ngen + v.nmax
        self.k = list(range(1, n + 1))                               # index in the arrays of cqlinput
        self.kt = list(self.k)                                       # and for the shape of the temperature
        self.z = [float(v.bnumb[k]) for k in self.k]
        self.mass = [float(v.fmass[k]) for k in self.k]
        self.names = [str(v.kspeci[1, k]).strip() or '?' for k in self.k]
        self.added = []
        electron = [m < 1e-27 for m in self.mass]
        if v.colmodl == 3:                                           # ainspec_addmaxw
            for g in range(self.ngen):
                same = [j for j in range(self.ngen, len(self.k)) if self.z[j] == self.z[g] and
                        abs(self.mass[j] - self.mass[g]) < 1e-3 * (self.mass[g] + self.mass[j])]
                if not same:
                    where = len(self.k) if electron[g] else self.ngen + sum(not e for e in electron[:g])
                    self._insert(where, self.k[g], self.z[g], self.mass[g], self.names[g])
                    electron.insert(where, electron[g])
                    self.added.append(where)
        ions = [j for j in range(self.ngen, len(self.k)) if self.mass[j] > 1e-27]
        self.zeff_used = v.iprozeff != 'disabled' and v.imp_depos_method == 'disabled'
        if self.zeff_used and ions and all(abs(self.z[j] / self.z[ions[0]] - 1.) < .01 for j in ions):
            # the code leaves temp, npwr and mpwr of the electrons, which were at this place
            self._insert(ions[-1] + 1, self.k[ions[-1]], 100., 2 * 100 * 1.676e-24, 'impurity', ions[-1] + 2)
            self.added.append(ions[-1] + 1)
        self.n = len(self.k)
        self.electron = [m < 1e-27 for m in self.mass]
        self.ions = [j for j in range(self.ngen, self.n) if not self.electron[j]]
        e = [j for j in range(self.n) if self.electron[j]]
        self.e = e[0] if e else None                                 # kelec

    def _insert(self, where, k, z, mass, name, kt=None):
        for a, x in ((self.k, k), (self.kt, kt or k), (self.z, z), (self.mass, mass), (self.names, name)):
            a.insert(where, x)
        self.added = [j + (j >= where) for j in self.added]

    # ---------------- radial mesh (tdxinitl)

    def _radius(self):
        v, n = self.inp, self.nr
        rya = v.rya[1:n]
        given = np.any(v.rya[1:v.source.par['lrza']] != 0.)
        if n == 1:                                                   # ainsetva
            self.mesh = 'one surface, rovera(1)'
            if given:
                self.notes.append('rya is not used with one surface (lrzmax=1): the radius is rovera(1)')
            rya = np.array([max(v.rovera[1], 1e-8)])
            if v.rovera[1] < 0.:
                raise NotCovered('rovera(1) < 0')
        elif given:
            self.mesh = 'rya of cqlinput'
            if np.any(np.diff(np.append(0., rya)) <= 0.):
                raise ValueError(f'rya(1:{n}) must increase')
        else:
            if v.roveram > 1e-5:
                self.mesh = f'from roveram={v.roveram:g} with rfacz={v.rfacz:g}'
                h = (1. - v.roveram) / (n - 1) * v.rfacz
                r = ratio(n - 1, 1. - v.roveram, h)
                rrz = np.append(v.roveram, v.roveram + np.cumsum(h * r ** np.arange(n - 1)))
            else:
                self.mesh = f'from rfacz={v.rfacz:g}'
                h = v.rfacz / n
                rrz = np.cumsum(h * ratio(n, 1., h) ** np.arange(n))
            rrz = np.append(0., rrz)
            rya = .5 * (rrz[1:] + rrz[:-1])
            if v.roveram > 1e-5:
                rya[0] = v.roveram
        self.rya = np.append(0., rya)

    # ---------------- profiles (tdxinitl, profiles)

    def at_time(self, y):
        """The time-dependent input y, with the times in the last index, at self.t"""
        v, t = self.inp, self.t
        times = (v.bctime[1:v.nbctime] - v.bctshift) * v.bctimescal
        if v.tmdmeth == 'method2' and y.ndim == 1:                   # tdprof
            if t <= times[0]:
                return y[0]
            if t > times[1]:
                return y[1]
            return y[1] + .5 * (y[0] - y[1]) * (1. + np.cos((t - times[0]) / (times[1] - times[0]) * np.pi))
        return np.apply_along_axis(lambda a: np.interp(t, times, a), -1, y[..., :v.nbctime])

    def parabola(self, y0, y1, inner, outer):
        y = np.full(self.nr + 1, float(y0))
        y[1:] = y1 + (y0 - y1) * (1. - self.rya[1:] ** inner) ** outer
        return y

    def spline(self, y):
        x = self.inp.ryain[1:self.inp.njene]
        return np.append(y[0], spline(x, y, self.rya[1:]))

    def _profiles(self):
        v, n = self.inp, self.n
        if v.read_data != 'disabled':
            raise NotCovered(f'profiles from data files (read_data="{v.read_data}")')
        timed = v.nbctime > 0
        kind = {q: 'prbola-t' if timed and getattr(v, q) == 'parabola' and q != 'iprone' else getattr(v, q)
                for q in ('iprone', 'iprote', 'iproti', 'iprozeff')}
        for q in ('iprone', 'iprote', 'iproti'):
            if kind[q] not in ('parabola', 'spline', 'prbola-t', 'spline-t', 'prb-expt', 'spl-expt') or (
                    kind[q].endswith('-t') and not timed):
                raise NotCovered(f'{q}="{kind[q]}"' + (' without nbctime' if kind[q].endswith('-t') else ''))
        if v.nlrestrt != 'disabled':
            self.notes.append('nlrestrt: the run starts from the f of distrfunc.nc, not from these profiles')
        if v.imp_depos_method != 'disabled':
            self.notes.append(f'imp_depos_method="{v.imp_depos_method}": densities change when the impurity arrives')
        if v.profpsi == 'enabled':
            raise NotCovered('profpsi="enabled"')

        if n == 0 or self.nr == 1:
            self.density = [np.full(2, float(v.reden[k, 0])) for k in self.k]
            self.temp = [np.full(2, float(v.temp[k, 0])) for k in self.k]
            self.zeff = None
            self.elecfld = np.full(2, v.elecscal * v.elecfld[1])
            return

        # density
        self.density = [None] * n
        last = None
        for j, k in enumerate(self.k):
            if self.zeff_used and not self.electron[j] and j not in self.ions:
                continue                                             # set from the Maxwellian ions
            if kind['iprone'] == 'parabola':
                y = v.redenc[1, k], v.redenb[1, k]
                if not timed:
                    y = v.reden[k, 0], v.reden[k, 1]
                y = self.parabola(*y, v.npwr[0], v.mpwr[0])
            elif kind['iprone'] == 'prbola-t':
                y = self.parabola(self.at_time(v.redenc[1:v.nbctime, k]), self.at_time(v.redenb[1:v.nbctime, k]),
                                  v.npwr[0], v.mpwr[0])
            else:
                a = v.enein[1:v.njene, k] if kind['iprone'] == 'spline' else self.at_time(
                    v.enein_t[1:v.njene, k, 1:v.nbctime])
                if a[0] != 0.:
                    y = last = self.spline(a)
                elif last is not None:
                    y = last / abs(self.z[j])
                elif self.zeff_used:                                 # replaced below
                    y = np.ones(self.nr + 1)
                else:
                    raise ValueError(f'no density for species {j + 1}: enein(1,{k})=0')
            self.density[j] = v.enescal * y

        # Zeff, and the densities of the ions from it
        self.zeff = None
        if self.zeff_used:
            self._zeff(kind['iprozeff'])
        else:
            main = [j for j in range(self.n) if not self.electron[j] and (j >= self.ngen or not self._copy(j))]
            ne = self.density[self.e] if self.e is not None else None
            if ne is not None and main:
                z = np.array([self.z[j] for j in main])[:, None]
                d = np.array([self.density[j] for j in main])
                self.zeff = (d * z ** 2).sum(0) / (d * z).sum(0)
                off = np.abs((d * z).sum(0) / ne - 1.)[1:].max()
                if off > .01:
                    self.notes.append(f'electrons and ions differ in charge by up to {100 * off:.3g}%')

        # temperature
        self.temp = []
        for j, (k, kt) in enumerate(zip(self.k, self.kt)):
            name, spl, spl_t, scale = ('iprote', v.tein, v.tein_t, v.tescal) if self.z[j] == -1. else (
                'iproti', v.tiin, v.tiin_t, v.tiscal)
            if kind[name] in ('parabola', 'prb-expt'):
                y = self.parabola(v.temp[kt, 0], v.temp[kt, 1], v.npwr[kt], v.mpwr[kt])
            elif kind[name] == 'prbola-t':
                y = self.parabola(self.at_time(v.tempc[1:v.nbctime, k]), self.at_time(v.tempb[1:v.nbctime, k]),
                                  v.npwr[kt], v.mpwr[kt])
            else:
                y = self.spline(spl[1:v.njene] if kind[name] == 'spline' else self.at_time(spl_t[1:v.njene, 1:v.nbctime]))
            if kind[name].endswith('expt'):
                self.notes.append(f'{name}="{kind[name]}": the temperature drops later (temp_expt_*), not shown')
            self.temp.append(scale * y)
        self.notes = list(dict.fromkeys(self.notes))
        self._efield()

    def _copy(self, j):
        """Is there a Maxwellian species like the general species j?"""
        return any(self.z[i] == self.z[j] and abs(self.mass[i] / self.mass[j] - 1.) < 2e-3
                   for i in range(self.ngen, self.n))

    def _zeff(self, kind):
        v = self.inp
        if kind == 'parabola':
            zeff = self.parabola(v.zeffin[0], v.zeffin[1], v.npwrzeff, v.mpwrzeff)
        elif kind == 'spline':
            zeff = v.zeffscal * self.spline(v.zeffin[1:v.njene])
        elif kind in ('prbola-t', 'curr_fit'):
            zeff = v.zeffscal * self.parabola(self.at_time(v.zeffc[1:v.nbctime]), self.at_time(v.zeffb[1:v.nbctime]),
                                              v.npwrzeff, v.mpwrzeff)
            if kind == 'curr_fit':
                self.notes.append('iprozeff="curr_fit": Zeff changes later, to get the current totcrt')
        elif kind == 'spline-t':
            zeff = v.zeffscal * self.spline(self.at_time(v.zeffin_t[1:v.njene, 1:v.nbctime]))
        else:
            raise NotCovered(f'iprozeff="{kind}"')
        ions, z = self.ions, self.z
        low, high = min(z[j] for j in ions), max(z[j] for j in ions)
        if zeff[1:].min() < low or zeff[1:].max() > high:
            self.notes.append(f'Zeff = {zeff[1:].min():.3g} to {zeff[1:].max():.3g} is not between the charges of the '
                              f'Maxwellian ions, {low:g} and {high:g}')
        zeff = np.clip(zeff, low, high)
        ne = self.density[self.e]
        light = [j for j in ions if abs(z[j] / z[ions[-1]] - 1.) > .01]      # same charge, at the head of the list
        total = sum(self.density[j] for j in light)
        zl, zh = z[light[0]], z[ions[-1]]
        for j in light:
            part = self.density[j] / total if len(light) > 1 else 1.
            self.density[j] = np.maximum(ne * part * (zeff - zh) / (zl - zh) / z[j], 0.)
        for j in ions:
            if j not in light:
                self.density[j] = np.maximum(ne * (zeff - zl) / (zh - zl) / z[j], 0.)
        self.zeff = zeff
        general = [j for j in range(self.ngen) if not self.electron[j]]
        for j, i in zip(general, ions if len(ions) >= len(general) else []):
            self.density[j] = self.density[i]
        if any(d is None for d in self.density):
            raise ValueError('iprozeff needs as many Maxwellian as general ions')

    def _efield(self):
        v = self.inp
        if v.iproelec == 'parabola':
            y = self.parabola(v.elecfld[0], v.elecfld[1], v.npwrelec, v.mpwrelec)
        elif v.iproelec == 'spline':
            y = self.spline(v.elecin[1:v.njene])
        elif v.iproelec == 'prbola-t' and v.nbctime > 0:
            y = self.parabola(self.at_time(v.elecc[1:v.nbctime]), self.at_time(v.elecb[1:v.nbctime]), v.npwrelec, v.mpwrelec)
        elif v.iproelec == 'spline-t' and v.nbctime > 0:
            y = self.spline(self.at_time(v.elecin_t[1:v.njene, 1:v.nbctime]))
        else:
            y = np.zeros(self.nr + 1)
        self.elecfld = v.elecscal * y

    # ---------------- momentum mesh (ainvnorm, micxinit)

    def momentum(self):
        """Normalized mesh x, vnorm (cm/s), and the energy of each species at x (keV)"""
        v, classic = self.inp, self.inp.relativ == 'disabled'
        enorm, k = v.enorm, v.kenorm
        if v.tandem == 'enabled':
            raise NotCovered('the momentum mesh with tandem="enabled"')
        if 1 <= k <= self.ngen and enorm > 0.:
            m = self.mass[k - 1]
            vnorm = np.sqrt(2 * enorm * KEV / m) if classic else CLIGHT * np.sqrt(
                (enorm * KEV / (m * CLIGHT ** 2) + 1.) ** 2 - 1.)
        else:
            vnorm = v.vnorm
        if v.xfac >= 0.:
            x = geometric(v.jx - 1, 1., v.xfac)
        else:
            low = max(int(v.xpctlwr * v.jx), 3)
            mid = int(v.xpctmdl * v.jx)
            x = np.concatenate([np.linspace(0., v.xlwr, low), v.xlwr + (v.xmdl - v.xlwr) * np.arange(1, mid + 1) / mid,
                                v.xmdl + (1. - v.xmdl) * np.arange(1, v.jx - low - mid + 1) / (v.jx - low - mid)])
        u2 = (x * vnorm) ** 2
        energy = [.5 * m * u2 / KEV if classic else m * CLIGHT ** 2 * (u2 / CLIGHT ** 2) /
                  (1. + np.sqrt(1. + u2 / CLIGHT ** 2)) / KEV for m in self.mass]
        return x, vnorm, energy

    def pitch(self, eq):
        """Pitch angle of the trapped-passing boundary on each surface, and the pitch angles of a surface l
        in the passing region (tdtry, micxinit). The points next to the boundary are left out."""
        v, half = self.inp, self.iy // 2
        bound = np.arcsin(np.sqrt(np.minimum(eq.bmin / eq.bmax, 1.)))
        if v.meshy == 'free':
            itl = ((.85 * 2. * bound / np.pi + .15) * half).astype(int)
            itl = np.clip(itl - ((half + itl - 1) % 2 == 0), 4, half - 3)
            return bound, itl, np.full(len(bound), half)
        tfac = -1. if v.transp == 'enabled' and v.soln_method != 'direct' and v.tfac >= 0. else v.tfac  # ainsetva
        n = half - 3 if v.cqlpmod != 'enabled' and tfac >= 0. else half
        mun = geometric(n, np.pi / 2, abs(tfac))[:-1]
        if v.meshy == 'fixed_y':
            return bound, np.array([np.sum(mun <= b) for b in bound]) + (half - n > 0) * 2, np.full(len(bound), half)
        s2 = np.sin(mun)[None, :] ** 2 * (eq.bmin / eq.bmin[-1])[:, None]
        inside = np.sum(s2 < 1., axis=1)
        return bound, np.sum(s2 < (eq.bmin / eq.bmax)[:, None], axis=1) + (half - n > 0) * 2, inside + (half - n)


# --------------------------------------------------------------------------- equilibrium

class _Numbers:
    """Numbers one after the other from a formatted file"""

    def __init__(self, file):
        with open(file, encoding='latin-1') as f:
            self.lines = f.read().split('\n')
        self.file, self.i = file, 0

    def line(self):
        self.i += 1
        if self.i > len(self.lines):
            raise ValueError(f'{self.file} ends too early')
        return self.lines[self.i - 1]

    def array(self, n, width=16):
        v = []
        while len(v) < n:
            s = self.line().rstrip()
            v += [float(s[k:k + width]) for k in range(0, len(s), width) if s[k:k + width].strip()]
        return np.array(v[:n])


def read_eqdsk(file):
    """eqdsk file (g-file) in m, T, Wb/rad"""
    f, g = _Numbers(file), {}
    head = f.line()
    try:
        nr, nz = int(head[52:56]), int(head[56:60])
    except ValueError:
        try:
            nr, nz = [int(x) for x in head[48:].split()[1:3]]
        except ValueError:
            raise ValueError(f'{file} is not an eqdsk file') from None
    g.update(zip(('rdim', 'zdim', 'rcentr', 'rleft', 'zmid', 'raxis', 'zaxis', 'psimag', 'psilim', 'btor', 'current'), f.array(20)))
    g['fpol'] = f.array(nr)
    f.array(3 * nr)
    g['psi'] = f.array(nr * nz).reshape(nz, nr)
    g['q'] = f.array(nr)
    g['r'] = g['rleft'] + np.linspace(0, g['rdim'], nr)
    g['z'] = np.linspace(-.5, .5, nz) * g['zdim']
    g['edge'] = g['limiter'] = None
    if any(s.strip() for s in f.lines[f.i:]):
        for n, name in zip([int(x) for x in f.line().split()[:2]], ('edge', 'limiter')):
            if n > 0:
                g[name] = f.array(2 * n).reshape(n, 2).T
    return g


class Equilibrium:
    """Flux surfaces at the radii rya, like eqrhopsi and eqfndpsi. Units: cm and gauss.

    r, z, b, bp: major radius, height, |B| and poloidal field on the surfaces, dimensions (surface, angle)
    q, bmin, bmax, rout, rin: on the surfaces; qfile: q of the eqdsk file, which the code uses; edge: R and Z of the last closed surface
    rho_max: the edge in the units of radcoord; rz: radius of the surfaces in cm, from the toroidal flux (tdrz)"""

    N = 720                                                          # angles

    def __init__(self, inp, rya):
        self.inp, self.rya = inp, np.asarray(rya, float)
        self.chi = 2 * np.pi * np.arange(self.N) / self.N
        self.limiter = self.qfile = None
        self.zshift = 0.                                             # height of Z=0 in the file
        if inp.eqmod != 'enabled':
            self._circular()
        elif inp.eqsource == 'eqdsk':
            self._eqdsk()
        elif inp.eqsource == 'miller':
            self._miller()
        else:
            raise NotCovered(f'the equilibrium with eqsource="{inp.eqsource}"')
        if inp.eqmod == 'enabled':
            self._surfaces()
        self.bmin, self.bmax = self.b.min(axis=1), self.b.max(axis=1)
        self.rout, self.rin = self.r[:, 0], self.r[:, self.N // 2]

    def _circular(self):
        """aingeom with eqmod="disabled", and flxfn"""
        v = self.inp
        self.kind = 'circular surfaces (eqmod="disabled")'
        self.raxis, self.zaxis, self.rho_max = v.radmaj, 0., v.radmin

        def field(a):
            prf = (1. - np.exp(-(a / .5) ** 2)) / (1. - np.exp(-4.))
            return np.sqrt((v.radmaj ** 2 - (a * v.radmin) ** 2) / (v.radmaj ** 2 - v.radmin ** 2)) * v.bth * prf / a
        a = np.maximum(self.rya, 1e-8)
        bth, r = field(a), a * v.radmin
        self.rz = r
        self.r = v.radmaj + r[:, None] * np.cos(self.chi)
        self.z = r[:, None] * np.sin(self.chi)
        self.b = np.sqrt(v.btor ** 2 + bth ** 2)[:, None] * v.radmaj / self.r
        self.bp = bth[:, None] * v.radmaj / self.r
        self.q = r * v.btor / (v.radmaj * bth)
        self.edge = v.radmaj + v.radmin * np.cos(self.chi), v.radmin * np.sin(self.chi)
        self.baxis = v.btor

    def _eqdsk(self):
        """equilib"""
        v = self.inp
        g = read_eqdsk(v.path(v.eqdskin))
        self.kind = f'eqdsk file {v.eqdskin}, eqsym="{v.eqsym}"'
        r, z, psi = 100 * g['r'], 100 * g['z'], g['psi'] * 1e8                       # gauss cm^2/rad
        if v.eqsym == 'average':
            psi = .5 * (psi + psi[::-1])
        elif v.eqsym == 'avg_zmag':
            shift = 100. * (g['zaxis'] - g['zmid'])
            length = z[-1] - z[0] + 2 * abs(shift)
            zn = (z[0] if shift >= 0. else z[0] - 2 * abs(shift)) + np.linspace(0, length, len(z))
            i = np.clip(np.searchsorted(z, zn) - 1, 0, len(z) - 2)
            h = ((zn - z[i]) / (z[i + 1] - z[i]))[:, None]
            psi = (1. - h) * psi[i] + h * psi[i + 1]
            psi, z = .5 * (psi + psi[::-1]), np.linspace(-.5, .5, len(z)) * length
            self.zshift = shift
        elif v.eqsym != 'none':
            raise NotCovered(f'eqsym="{v.eqsym}"')
        self.psi = RectBivariateSpline(z, r, psi, kx=3, ky=3, s=0)
        r0, z0 = 100 * g['raxis'], 100 * g['zaxis'] if v.eqsym == 'none' else 0.
        for _ in range(30):                                          # the extremum of psi
            a = np.array([[self.psi.ev(z0, r0, dy=2), self.psi.ev(z0, r0, dx=1, dy=1)],
                          [self.psi.ev(z0, r0, dx=1, dy=1), self.psi.ev(z0, r0, dx=2)]])
            d = np.linalg.solve(a, [-self.psi.ev(z0, r0, dy=1), -self.psi.ev(z0, r0, dx=1)])
            r0, z0 = r0 + d[0], z0 + d[1]
            if np.abs(d).sum() < 1e-10:
                break
        if abs(r0 - 100 * g['raxis']) > 5 * (r[1] - r[0]):
            raise ValueError(f'no magnetic axis near R = {100 * g["raxis"]:.1f} cm in {v.eqdskin}')
        self.raxis, self.zaxis = float(r0), float(z0)
        self.psimag, self.psilim = float(self.psi.ev(z0, r0)), g['psilim'] * 1e8
        f = g['fpol'] * (1. if g['btor'] > 0. else -1.)              # equilib: the sign of btor for both
        self.f = CubicSpline(np.linspace(0, 1, len(f)), (-f if (f < 0.).all() else f) * 1e6)
        self.btor, self.qfile = abs(g['btor']) * 1e4, g['q']
        self.box = (r[0], r[-1], z[0], z[-1])
        self.trace = self._trace_mesh
        if g['limiter'] is not None:
            self.limiter = 100 * g['limiter'][0], 100 * g['limiter'][1] - self.zshift

    def _miller(self):
        """eq_miller_set"""
        v = self.inp
        self.kind = 'Miller surfaces (eq_miller_*)'
        self.raxis, self.zaxis = v.eq_miller_rmag, 0.
        self.psimag, self.psilim = v.eq_miller_psimag, v.eq_miller_psilim
        self.btor = abs(v.eq_miller_btor)
        f = self.btor * (v.eq_miller_rmag + v.eq_miller_drr0 * v.eq_miller_radmin)
        self.f = lambda x: np.full(np.shape(x), f)
        self.trace = self._trace_miller

    def _trace_mesh(self, x):
        """R, Z, dl/dchi and grad(psi) on the surfaces with the normalized flux x, on rays from the axis"""
        ct, st, r0, z0 = np.cos(self.chi), np.sin(self.chi), self.raxis, self.zaxis
        dpsi, psi = self.psilim - self.psimag, self.psi
        left, right, low, high = self.box
        small = 1e-12
        far = np.minimum(np.where(ct > 0, right - r0, r0 - left) / (np.abs(ct) + small),
                         np.where(st > 0, high - z0, z0 - low) / (np.abs(st) + small))
        d = np.linspace(0, 1, 401)[:, None] * far
        val = (psi.ev(z0 + d * st, r0 + d * ct) - self.psimag) / dpsi
        root = np.sqrt(np.maximum.accumulate(np.maximum(val, 0.), axis=0))
        dist = np.array([np.interp(np.sqrt(x), root[:, k] + 1e-14 * np.arange(401), d[:, k])
                         for k in range(self.N)]).T
        for _ in range(12):
            r, z = r0 + dist * ct, z0 + dist * st
            slope = (psi.ev(z, r, dy=1) * ct + psi.ev(z, r, dx=1) * st) / dpsi
            step = ((psi.ev(z, r) - self.psimag) / dpsi - x[:, None]) / slope
            dist = dist - np.clip(step, -.1 * dist, .1 * dist)
        r, z = r0 + dist * ct, z0 + dist * st
        bad = np.abs((psi.ev(z, r) - self.psimag) / dpsi - x[:, None]).max(axis=1) > 1e-6
        if bad.any():
            raise ValueError(f'the surface with the normalized flux {x[bad][0]:.3f} is not closed')
        pr, pz = psi.ev(z, r, dy=1), psi.ev(z, r, dx=1)
        grad = np.hypot(pr, pz)
        return r, z, dist * grad / np.abs(pr * ct + pz * st), grad

    def _trace_miller(self, x):
        v = self.inp
        a, s = v.eq_miller_radmin, np.sin(self.chi)
        c = np.cos(self.chi)
        r = a * (1. - (1. - x) ** (1. / v.eq_miller_psi_m)) ** (1. / v.eq_miller_psi_n)
        ra = np.maximum(r / a, 1e-9)[:, None]
        n, m = v.eq_miller_psi_n, v.eq_miller_psi_m
        slope = np.abs(n * m * (self.psimag - self.psilim) * (1. - ra ** n) ** (m - 1.) * ra ** (n - 1.) / a)
        beta = np.arcsin(v.eq_miller_deltaedge * ra)
        t, sd = self.chi + beta * s, v.eq_miller_deltaedge * ra / np.sqrt(1. - (v.eq_miller_deltaedge * ra) ** 2)
        k, r = v.eq_miller_kappa, ra * a
        rr, zz = v.eq_miller_rmag + v.eq_miller_drr0 * r + r * np.cos(t), k * r * s
        den = np.cos(beta * s) + v.eq_miller_drr0 * c + (-sd * c + beta * c) * s * np.sin(t)
        grad = slope * np.hypot(c / den, np.sin(t) * (1. + beta * c) / (k * den))
        dl = np.hypot(r * np.sin(t) * (1. + beta * c), k * r * c)
        return rr, zz, dl, grad

    def _surfaces(self):
        v = self.inp
        if v.nconteq == 'psigrid' and v.eqsource == 'eqdsk':
            raise NotCovered('nconteq="psigrid"')
        n = v.nconteqn
        x = np.linspace(0, 1, n)                                     # eqrhopsi: the last one is pulled back
        x[-1] = x[-2] + .9 * (x[-1] - x[-2])
        r, z, dl, grad = self.trace(x[1:])
        h = 2 * np.pi / self.N
        dz = np.real(np.fft.ifft(1j * np.fft.fftfreq(self.N, 1. / self.N) * np.fft.fft(z)))
        volume = np.append(0., np.pi * (r ** 2 * dz).sum(1) * h)
        area = np.append(0., (r * dz).sum(1) * h)
        flux = r * dl / grad                                         # dl/Bp
        over = np.append(self.raxis ** -2, (flux / r ** 2).sum(1) / flux.sum(1))
        f, coord = self.f(x), v.radcoord
        tor = np.cumsum(np.diff(volume) * .5 * (over[1:] + over[:-1]) * .5 * (f[1:] + f[:-1])) / (2 * np.pi)
        if coord == 'sqtorflx':
            if (tor < 0.).any():
                raise ValueError('the toroidal flux and Btor have different signs, so radcoord="sqtorflx" '
                                 'is not possible')
            rho = np.sqrt(np.append(0., tor) / np.pi / self.btor)
        elif coord == 'sqarea':
            rho = np.sqrt(area / np.pi)
        elif coord == 'sqvol':
            rho = np.sqrt(volume / (2 * np.pi ** 2 * self.raxis))
        elif coord == 'rminmax':
            rho = np.append(0., .5 * (r[:, 0] - r[:, self.N // 2]))
        elif coord in ('polflx', 'sqpolflx'):
            rho = x if coord == 'polflx' else np.sqrt(x)
        else:
            raise ValueError(f'radcoord="{coord}" is not an option')
        self.rho_max = rho[-1] + (rho[-1] - rho[-2]) / (x[-1] - x[-2]) * (1. - x[-1])
        curve = CubicSpline(x, rho ** 2)                             # smooth at the axis
        want = (self.rya * self.rho_max) ** 2
        self.x = np.array([brentq(lambda s: curve(s) - w, 0., 1.05) for w in want])
        if self.x.max() >= 1.:
            raise ValueError('the last surface is outside of the plasma edge')
        if (np.diff(np.append(0., tor)) > 0.).all():
            square = np.append(0., tor) / np.pi / self.btor
        else:                                                        # reversed field pinch
            square = volume / (2 * np.pi ** 2 * self.raxis)
        self.rz = np.sqrt(CubicSpline(x, square)(self.x))
        self.r, self.z, dl, grad = self.trace(self.x)
        f = self.f(self.x)[:, None]
        self.bp = grad / self.r
        self.b = np.hypot(f / self.r, self.bp)
        self.q = (f * dl / (self.r * grad)).sum(1) / self.N
        if self.qfile is not None:
            self.qfile = CubicSpline(np.linspace(0, 1, len(self.qfile)), self.qfile)(self.x)
        e = self.trace(np.array([.998]))
        self.edge = e[0][0], e[1][0]
        self.baxis = float(self.f(0.)) / self.raxis

    def mesh(self):
        """R, Z and |B| on surfaces from the axis to the edge, for resonances"""
        if self.inp.eqmod != 'enabled':
            r = np.linspace(.01, 1., 60)
            full = Equilibrium(self.inp, r)
            return full.r, full.z, full.b
        x = np.linspace(.05, .999, 60) ** 2
        r, z, _, grad = self.trace(x)
        return r, z, np.hypot(self.f(x)[:, None], grad) / r


def crossings(r, z, b, value):
    """Points where b(r,z), given on a mesh, has the value"""
    out = []
    for a, c, f in ((r, z, b), (r.T, z.T, b.T)):
        u, v = f[:-1] - value, f[1:] - value
        i, j = np.nonzero(u * v < 0)
        h = u[i, j] / (u[i, j] - v[i, j])
        out.append(np.stack([a[i, j] + h * (a[i + 1, j] - a[i, j]), c[i, j] + h * (c[i + 1, j] - c[i, j])]))
    return np.concatenate(out, axis=1)
