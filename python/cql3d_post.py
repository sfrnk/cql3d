#!/usr/bin/env python3
"""Results of a CQL3D run in the terminal.

  cql3d_post.py RUN.nc                              summary, profiles, power and current
  cql3d_post.py contours RUN.nc --rho 0.3           contour lines of f
  cql3d_post.py contours RUN.nc --species 2 --surface 5 --axis energy --max 300
  cql3d_post.py profiles RUN.nc --species 1 --time 0,0.05
  cql3d_post.py history RUN.nc --rho 0.1,0.5
  cql3d_post.py power RUN.nc --integrated

summary   species, mesh, density, energy, current and power balance
profiles  density and energy of all species against radius, or of one at some times
history   density and energy against time, on some surfaces
power     absorbed power of beams and RF for each species, with the totals
current   current density of each species and bootstrap current, electric field
contours  distribution function of a species on a surface, in the plane of u_par, u_perp
cuts      the distribution function against u at some pitch angles

RUN.nc is the main output file, <mnemonic>.nc. Without --surface, --rho, --species, --step and
--time: the surface in the middle, the first species, the last step. Radius: rya of the code.
plot_cql3d.py makes a PDF with all plots, from the same functions.

Needs numpy, scipy, contourpy (comes with matplotlib) and plotext 5.3
(python3 -m pip install --user 'plotext>=5.3,<6').
"""
import argparse
import os
import re
import sys
import textwrap

import numpy as np

import plot_cql3d as pc
from termplot import E_COLOR, GRAY, ION_COLORS, Curve, Screen, beside

PLOTS = ('summary', 'profiles', 'history', 'power', 'current', 'contours', 'cuts')
DEFAULT = ('summary', 'profiles', 'power', 'current')
COLORS = [E_COLOR] + ION_COLORS
JET = [21, 27, 33, 39, 44, 43, 40, 112, 148, 178, 208, 202, 196]        # low to high


def plain(text):
    """Text without TeX"""
    for a, b in (('\\parallel', 'par'), ('\\perp', 'perp'), ('$', ''), ('{', ''), ('}', ''), ('\\', '')):
        text = text.replace(a, b)
    return text


def show(screen, plots):
    """Plots (functions of width and height) next to each other, if there is room"""
    pairs = screen.width >= 100
    for i in range(0, len(plots), 2 if pairs else 1):
        row = plots[i:i + (2 if pairs else 1)]
        w = (screen.width - 2) // 2 if pairs and len(plots) > 1 else screen.width
        h = min(screen.height, w // 3 + 7)
        screen.show(beside(*[p(w, h) for p in row]) + [''])


def draw(screen, panel, log=False):
    """The function of width and height that draws a Panel of plot_cql3d.py"""
    curves, n = [], 0
    for x, y, label, style in panel.curves:
        reference = style.get('reference')
        color = style.get('color', 0)
        if isinstance(color, int):
            color = COLORS[color % len(COLORS)]
        else:                                    # sum, average: the color of the text
            color = None if color == pc.TEXT else GRAY
        curves.append(Curve(x, y, plain(label), color, 'dashed' if reference else 'line'))
        n += 1
    log = log or panel.log
    lim, xlim = None, panel.xlim
    if log:
        top = max((np.nanmax(c.y) for c in curves), default=0.)
        if top > 0.:
            low = min((c.y[c.y > 0.].min() for c in curves if (c.y > 0.).any()), default=top)
            low = max(low, top * 10. ** -panel.decades)
            lim = np.log10(low) - .1, np.log10(top) + .1
            if xlim is None:                     # leave out what is below the plot
                xlim = min(np.nanmin(c.x) for c in curves), max(c.x[c.y >= low].max(initial=0.) for c in curves)
    elif panel.zero:
        lim = pc.limits(panel)
    first, dot, rest = plain(panel.title).partition('. ')
    title = first + (f' ({unit(panel.ylabel)})' if unit(panel.ylabel) else '') + dot + rest

    def plot(w, h):
        return titled(screen, title, w, h, curves, xlabel=plain(panel.xlabel), ylim=lim, log=log,
                      xlim=xlim)
    return plot


def titled(screen, title, w, h, curves, **kw):
    """Plot below its title, which may be longer than plotext allows"""
    head = textwrap.wrap(title, w)
    return [screen.paint(s.ljust(w), None, bold=True) for s in head] + screen.plot(curves, w, h - len(head), **kw)


def unit(label):
    """The unit in the parentheses at the end of a label"""
    m = re.search(r'\((.*)\)$', plain(label))
    return m[1] if m else ''


# --------------------------------------------------------------------------- what to show

class Selection:
    """Surfaces, species and steps of the options. Indices from 0"""

    def __init__(self, run, args):
        self.run = run
        rho = run.rho[[run.lr(s) for s in range(run.nsurf)]]
        if args.rho:
            self.surfaces = [int(np.argmin(np.abs(rho - r))) for r in args.rho]
        elif args.surface:
            self.surfaces = self.check(args.surface, run.nsurf, '--surface', 'surfaces')
        else:
            self.surfaces = [run.nsurf // 2]
        self.given = bool(args.rho or args.surface)
        self.species = self.check(args.species, run.ntotal, '--species', 'species') if args.species else None
        if args.time:
            self.steps = [int(np.nanargmin(np.abs(run.time - t))) for t in args.time]
        elif args.step:
            self.steps = [n if n >= 0 else run.nlast + 1 + n for n in args.step]
            if min(self.steps) < 0 or max(self.steps) > run.nlast:
                raise ValueError(f'--step: the run has the steps 0 to {run.nlast}')
        else:
            self.steps = None

    @staticmethod
    def check(numbers, n, option, name):
        if min(numbers) < 1 or max(numbers) > n:
            raise ValueError(f'{option}: the run has the {name} 1 to {n}')
        return [i - 1 for i in numbers]

    def general(self):
        """The species with a distribution function"""
        if self.species is None:
            return [0]
        k = [k for k in self.species if k < self.run.ngen]
        if len(k) < len(self.species):
            raise ValueError(f'only the general species 1 to {self.run.ngen} have a distribution function')
        return k

    def last(self):
        return self.steps[-1] if self.steps else self.run.nlast

    def with_f(self):
        """Steps for which the file has f"""
        run, steps = self.run, self.steps or [max(self.run.fstep, default=0)]
        for n in steps:
            if n not in run.fstep:
                have = ', '.join(str(i) for i in sorted(run.fstep)[:20])
                raise ValueError(f'the file has f for the steps {have}, not for {n} (netcdfshort and nsave in '
                                 'cqlinput)' if have else 'the file does not have f (netcdfshort in cqlinput)')
        return steps


def head(screen, text):
    screen.show([screen.paint(s, None, bold=True) for s in textwrap.wrap(text, screen.width)])


def summary(run, sel, screen, args):
    n, vol, area = sel.last(), run.get('dvol'), run.get('darea')
    head(screen, f"{run.name}: {run.flag('version')}")
    out = []
    f = 'positions along the field' if run.cqlp else 'surfaces'
    out.append(f"  mesh: {run.nsurf} {f}, {len(run.x)} momenta, {int(np.nanmax(run.get('iy_')))} pitch angles,"
               f" up to {float(run.get('enorm')):.5g} keV")
    if len(run.rho) > 1:
        out.append(f'  rho = {run.rho[0]:.3g} to {run.rho[-1]:.3g},  R = {run.R[0]:.1f} to {run.R[-1]:.1f} cm'
                   ' (outer midplane)')
    dt = f', the last of {run.time[-1] - run.time[-2]:.3g} s' if len(run.time) > 1 else ''
    out.append(f'  time: {run.nlast} step{"s" * (run.nlast != 1)}, {run.time[run.nlast]:.5g} s{dt}')
    out += ['', f'  {run.when(n):22s} density (cm^-3)     energy per particle (keV) particles',
            '                         axis      edge      axis     edge  average']
    den, en = run.get('density'), run.get('energy')
    for k in range(run.ntotal):
        d, e = den[n, :, k], en[n, :, k]
        if k >= run.ngen and n > 0:
            e = 1.5 * run.get('temp')[n, :, k]
        num = np.nansum(d * vol)
        kind = 'general' if k < run.ngen else 'Maxw.'
        out.append(f'  {k + 1} {run.species[k]:9s} {kind:7s} {d[0]:9.2e} {d[-1]:9.2e} {e[0]:8.4g} {e[-1]:8.4g} '
                   f'{np.nansum(d * e * vol) / num if num else 0.:8.4g} {num:9.2e}')
    if not run.cqlp:
        cur = [(name, np.nansum(c * area)) for name, c in pc.currents(run, n)]
        cur = [(name, c) for name, c in cur if c]
        if cur:
            out += [''] + textwrap.wrap('Current: ' + ',  '.join(f'{plain(name)} {amps(c)}' for name, c in cur),
                                        screen.width, initial_indent='  ', subsequent_indent='    ')
        out += balance(run, n)
    screen.show(out + [''])


def amps(c):
    for size, name in ((1.e6, 'MA'), (1.e3, 'kA')):
        if abs(c) >= size:
            return f'{c / size:.4g} {name}'
    return f'{c:.4g} A'


def balance(run, n):
    """Lines with the power that each general species gets from each process"""
    p = run.get('powers')
    if p is None:
        return []
    vol = run.get('dvol')[run.lrindx]
    w = np.nansum(p[n] * vol, axis=-1)                   # species, component
    rows = [m for m in range(w.shape[1]) if np.any(np.abs(w[:, m]) > 1.e-6 * np.abs(w).max())]
    if not rows:
        return []
    out = ['', '  Power to the species     ' + ''.join(f'{f"{k + 1} {run.species[k]}":>14s}' for k in range(len(w)))]
    for m in sorted(rows, key=lambda m: m == 12):
        out.append(f'  {pc.POWERS[m]:27s}' + ''.join(f'{pc.watts(v):>14s}' for v in w[:, m]))
    return out


def profiles(run, sel, screen, args):
    r, label = run.radius()
    if len(r) < 3:
        raise ValueError('profiles need a run with more than one surface')
    den, en, temp = run.get('density'), run.get('energy'), run.get('temp')

    def energy(n, k):
        return en[n, :, k] if k < run.ngen or n == 0 else 1.5 * temp[n, :, k]
    if sel.species is None and (not sel.steps or len(sel.steps) == 1):
        n = sel.last()
        head(screen, f'All species, {run.when(n)}')
        what = [(f'{k + 1} {run.species[k]}' + ('' if k < run.ngen else ', Maxwellian'), n, k, i)
                for i, k in enumerate(range(run.ntotal))]
    else:
        steps = sel.steps or [0, run.nlast]
        what = [(', '.join(([run.spec(k)] if sel.species and len(sel.species) > 1 else []) + [run.when(n)]), n, k, i)
                for i, (k, n) in enumerate((k, n) for k in sel.species or [0] for n in steps)]
        head(screen, '; '.join(run.spec_kind(k) for k in sel.species or [0]))
    low = None if args.log else 0.
    plots = []
    for title, value in (('Density (cm^-3)', lambda n, k: den[n, :, k]),
                         ('Energy per particle (keV)', energy)):
        curves = [Curve(r, value(n, k), name, COLORS[i % len(COLORS)]) for name, n, k, i in what]
        plots.append(lambda w, h, t=title, c=curves: titled(screen, t, w, h, c, xlabel=label, ylim=(low, None),
                                                          log=args.log))
    show(screen, plots)


def history(run, sel, screen, args):
    t, m = run.time[:run.nlast + 1], run.nlast + 1
    if m < 2:
        raise ValueError('the run has only one time')
    surfaces = sel.surfaces if sel.given or run.nsurf < 3 else sorted({1, run.nsurf // 2, run.nsurf - 2})
    for k in sel.species or range(run.ngen):
        head(screen, run.spec_kind(k))
        den, en = run.get('density'), run.get('energy')
        if k >= run.ngen:
            en = np.concatenate([en[:1], 1.5 * run.get('temp')[1:]])
        plots = []
        for title, a in (('Density (cm^-3)', den), ('Energy per particle (keV)', en)):
            curves = [Curve(t, a[:m, run.lr(s), k], f'rho = {run.rho[run.lr(s)]:.3f}', COLORS[i % len(COLORS)])
                      for i, s in enumerate(surfaces)]
            plots.append(lambda w, h, t=title, c=curves: titled(screen, t, w, h, c, xlabel='time (s)', log=args.log))
        show(screen, plots)


def power(run, sel, screen, args):
    n = sel.last()
    panels = [p for page in pc.power(run, n) for p in page.panels]
    if not panels:
        print(f'No power from beams or RF at the step {n}.', file=sys.stderr)
        return
    head(screen, f'Absorbed power, {run.when(n)}')
    if panels[0].title.startswith('Absorbed'):         # density, and inside of each surface
        panels.pop(0 if args.integrated else 1)
    show(screen, [draw(screen, p, args.log) for p in panels])


def current(run, sel, screen, args):
    n = sel.last()
    panels = [p for page in pc.current(run, n) for p in page.panels]
    if not panels:
        print(f'No current or electric field at the step {n}.', file=sys.stderr)
        return
    head(screen, f'Current, {run.when(n)}')
    drop = 'Current density' if args.integrated else 'Current inside'
    show(screen, [draw(screen, p) for p in panels if p.title != drop])


def contours(run, sel, screen, args):
    from contourpy import contour_generator
    for n in sel.with_f():
        for s in sel.surfaces:
            for k in sel.general():
                f = np.nan_to_num(run.f(s, k, n))
                th, top = run.pitch(s), f.max()
                if top <= 0.:
                    raise ValueError(f'f is zero on the surface {s + 1}')
                r, name = {'x': (run.x, 'u/vnorm'), 'u/c': (run.uoc, 'u/c'), 'energy': (run.energy(k), 'keV')}[args.axis]
                # one line for each decade or two; the plot ends where the last one does
                least = f[f > 0.].min()
                d = min(args.decades, np.log10(top / least))
                step = next(i for i in (.25, .5, 1., 2., 3., 5.) if d / i <= 13. or i == 5.)
                level = np.arange(step, d + 1.e-6, step)
                last = np.nonzero((f > top * 10. ** -level[-1]).any(axis=0))[0][-1]
                rmax = args.max or min(1.05 * r[last], r[-1])
                m = min(np.searchsorted(r, rmax) + 2, len(r))
                x, y = np.cos(th)[:, None] * r[None, :m], np.sin(th)[:, None] * r[None, :m]
                with np.errstate(divide='ignore', invalid='ignore'):
                    z = np.where(f[:, :m] > 0., np.log10(f[:, :m] / top), -99.)
                lines = contour_generator(x, y, z)
                curves = []
                for i, v in enumerate(level):
                    parts = [np.vstack([p, [np.nan, np.nan]]) for p in lines.lines(-v)]
                    if parts:
                        p = np.concatenate(parts)
                        color = JET[int(round((1. - i / max(len(level) - 1, 1)) * (len(JET) - 1)))]
                        curves.append(Curve(p[:, 0], p[:, 1], f'1e-{v:g}' if v % 1. == 0. else f'{10. ** -v:.1e}', color))
                a = run.tp_angle(s)
                if a is not None and a < 1.57:
                    c = 2. * rmax
                    curves.append(Curve([-c * np.cos(a), 0., c * np.cos(a)], [c * np.sin(a), 0., c * np.sin(a)],
                                        'trapped-passing boundary', GRAY, 'dashed'))
                title = f'f{run.averaged()}: {run.spec(k)}, {run.place(s)}, {run.when(n)}'
                axis = 'u_par: right, u_perp: up, in ' + name
                if args.axis == 'energy':
                    axis = 'energy (keV) times cos(pitch): right, sin(pitch): up'
                # half a circle: twice as wide as high, like a character is high
                w = min(screen.width, 4 * (screen.height - 8) + 12)
                screen.show(titled(screen, title, w, w // 4 + 8, curves, xlabel=axis, xlim=(-rmax, rmax),
                                   ylim=(0., rmax), equal=True))
                screen.show([f'  Lines: f relative to its maximum of {top:.3e} /(cm^3 vnorm^3)', ''])


def cuts(run, sel, screen, args):
    run.kgen = sel.general()
    for n in sel.with_f():
        for s in sel.surfaces:
            for page in pc.cuts(run, s, n):
                head(screen, plain(page.title))
                show(screen, [draw(screen, p) for p in page.panels])


# --------------------------------------------------------------------------- options

def numbers(kind):
    def convert(text):
        try:
            return [kind(v) for v in text.split(',')]
        except ValueError:
            raise argparse.ArgumentTypeError('must be numbers separated by commas') from None
    return convert


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('what', nargs='+', metavar='what|RUN.nc', help=f"any of {', '.join(PLOTS)}, and files "
                   f"(default: {', '.join(DEFAULT)})")
    p.add_argument('--species', type=numbers(int), metavar='K', help='species, from 1, in the order of the summary')
    p.add_argument('--surface', type=numbers(int), metavar='L', help='flux surfaces, from 1')
    p.add_argument('--rho', type=numbers(float), help='the flux surfaces closest to these radii')
    p.add_argument('--step', type=numbers(int), metavar='N', help='time steps, from 0. -1 is the last one')
    p.add_argument('--time', type=numbers(float), metavar='T', help='the time steps closest to these times (s)')
    p.add_argument('--axis', choices=('x', 'u/c', 'energy'), default='x', help='for contours and cuts (default x: u/vnorm)')
    p.add_argument('--max', type=float, help='upper limit of this axis')
    p.add_argument('--decades', type=float, default=12., help='range of f (default 12)')
    p.add_argument('--radius', choices=('rho', 'R', 'psi'), default='rho', help='axis for radial profiles')
    p.add_argument('--integrated', action='store_true', help='power and current inside of each surface')
    p.add_argument('--log', action='store_true', help='logarithmic scale for profiles, history and power')
    Screen.options(p)
    args = p.parse_intermixed_args()
    plots = [w for w in args.what if w in PLOTS] or list(DEFAULT)
    files = [w for w in args.what if w not in PLOTS]
    if not files:
        p.error('which file? The main output file of the run is <mnemonic>.nc')
    screen = Screen.from_args(args)
    for file in files:
        a = argparse.Namespace(surfaces='', species='', steps='last', axis=args.axis, xmax=args.max,
                               radius=args.radius, decades=args.decades)
        if not os.path.exists(file):
            sys.exit(f'cql3d_post.py: there is no file {file}, and no plot with this name')
        try:
            run = pc.Run(file, a)
            sel = Selection(run, args)
            for name in plots:
                globals()[name](run, sel, screen, args)
        except BrokenPipeError:                          # output to head or less
            sys.stderr.close()
            sys.exit(0)
        except (OSError, ValueError, TypeError) as error:
            sys.exit(f'cql3d_post.py: {file}: {error}')


if __name__ == '__main__':
    main()
