"""Plots in the terminal with plotext, used by cql3d_post.py and cql3d_pre.py. From TORIC.

    screen = termplot.Screen()
    lines = screen.plot([Curve(x, y, 'e', E_COLOR)], xlabel='rho', title='Power')
    screen.show(lines)

A plot is a list of text lines, all with the same width, so plots can be put next to each other
with beside(). Without colors, curves are drawn with letters instead of lines. nan in a curve
is a gap.
"""
import os
import re
import shutil
import sys
from collections import namedtuple

import numpy as np

INSTALL = "python3 -m pip install --user 'plotext>=5.3,<6'"


def _load():
    try:
        import plotext
    except ImportError:
        sys.exit('This program needs plotext 5.3:\n   ' + INSTALL)
    if str(getattr(plotext, '__version__', '')).split('.')[0] != '5':
        sys.exit('This program needs plotext 5.3, version 6 has different functions:\n   ' + INSTALL)
    return plotext


plt = None                      # plotext, loaded by Screen

# terminal colors (0-255), readable on dark and light backgrounds. Same order as in toric_tools
E_COLOR = 33
ION_COLORS = [208, 43, 178, 211, 34, 99, 203]
RED, GREEN, GRAY = 203, 34, 245
ANSI = re.compile(r'\x1b\[[0-9;]*m')

Curve = namedtuple('Curve', 'x y label color style', defaults=('', None, 'line'))
Curve.__doc__ += '; style is line, dashed, dots or thin (a line without entry in the legend)'


def ion_color(i):
    return ION_COLORS[i % len(ION_COLORS)]


def visible(text):
    """Length of a line without the color codes"""
    return len(ANSI.sub('', text))


def beside(*plots, gap=2):
    """Joins plots horizontally"""
    height = max(len(p) for p in plots)
    out = [''] * height
    for p in plots:
        width = max(visible(s) for s in p)
        for i in range(height):
            s = p[i] if i < len(p) else ''
            out[i] += (' ' * gap if p is not plots[0] else '') + s + ' ' * (width - visible(s))
    return out


def ticks(lo, hi, n):
    """About n round numbers between lo and hi, and their labels"""
    if not hi > lo:
        return [lo], ['%g' % lo]
    step = (hi - lo) / max(n, 1)
    power = 10. ** np.floor(np.log10(step))
    step = power * min((k for k in (1, 2, 2.5, 5, 10) if k * power >= step * 0.999), default=10)
    v = np.arange(np.ceil(lo / step - 1e-9), np.floor(hi / step + 1e-9) + 1) * step
    v = np.where(np.abs(v) < 1e-9 * step, 0., v)
    return list(v), ['%.6g' % x for x in v]


class Screen:
    """Size and colors of the output"""

    def __init__(self, width=None, height=None, color=None, letters=False, file=None):
        global plt
        plt = plt or _load()
        size = shutil.get_terminal_size(fallback=(100, 40))
        self.width = width or min(size.columns - 1, 150)
        self.height = height or min(max(size.lines - 2, 18), 50)
        self.file = open(file, 'w', encoding='utf-8') if file else None
        if color is None:
            color = not file and sys.stdout.isatty() and 'NO_COLOR' not in os.environ
        self.color = color
        encoding = 'utf-8' if file else (sys.stdout.encoding or 'ascii')
        self.unicode = encoding.lower().replace('-', '') == 'utf8'
        self.letters = letters or not self.unicode

    @staticmethod
    def options(parser):
        """Adds the options of the output to an argparse parser"""
        g = parser.add_argument_group('output')
        g.add_argument('--size', metavar='WxH', help='columns x lines, e.g. 120x40 (default: the terminal)')
        g.add_argument('--color', action='store_true', default=None, help='colors also in files and pipes')
        g.add_argument('--no-color', dest='color', action='store_false', help='letters instead of colors')
        g.add_argument('--letters', action='store_true', help='letters instead of lines, for simple fonts')
        g.add_argument('-o', '--output', metavar='FILE', help='write the plots to a text file')

    @classmethod
    def from_args(cls, args):
        """Screen for the options of options(). Opens the file of the option --output"""
        w = h = None
        if args.size:
            m = re.fullmatch(r'(\d+)[xX](\d+)', args.size)
            if not m:
                sys.exit('--size must be like 120x40')
            w, h = int(m[1]), int(m[2])
            if w < 40 or h < 12:
                sys.exit('--size must be at least 40x12')
        return cls(w, h, args.color, args.letters, args.output)

    def show(self, lines):
        text = '\n'.join(lines if not isinstance(lines, str) else [lines])
        if not self.color:
            text = ANSI.sub('', text)
        if self.file:
            print(text, file=self.file, flush=True)
        else:
            if not self.unicode:
                text = text.translate(str.maketrans('┌┐└┘─│┤┬┴├┼━╌', '++++-|++++++-'))
                text = text.encode('ascii', 'replace').decode()
            print(text, flush=True)

    def paint(self, text, color, bold=False):
        code = ('1;' if bold else '') + ('38;5;%d' % color if color is not None else '0')
        return '\x1b[%sm%s\x1b[0m' % (code, text) if self.color else text

    def _symbol(self, i, n):
        """Marker of curve i of n"""
        if self.letters or (not self.color and n > 1):
            return 'abcdefghijklmnopqrstuvwxyz'[i % 26]
        return 'braille'

    def legend(self, curves, width=None):
        """Lines with the names of the curves, in the order of plot()"""
        curves = [c for c in curves if c.style != 'thin']
        out, line = [], ''
        for i, c in enumerate(curves):
            s = self._symbol(i, len(curves))
            if s == 'braille':
                s = {'dashed': '╌╌╌', 'dots': '···'}.get(c.style, '━━━')
            if not c.label:
                continue
            item = self.paint(s, c.color, bold=True) + ' ' + c.label
            if line and visible(line) + visible(item) + 4 > (width or self.width):
                out.append(line)
                line = ''
            line += ('   ' if line else ' ') + item
        return out + [line] if line else out

    def plot(self, curves, width=None, height=None, title='', xlabel='', xlim=None, ylim=None, log=False,
             equal=False, vlines=(), texts=(), legend=True):
        """Lines of text with one plot.

        log: decades on the vertical axis. equal: same scale in both directions.
        vlines: list of (x, label). texts: list of (x, y, text, color)."""
        width, height = width or self.width, height or self.height
        data = []
        for c in curves:
            x, y = np.asarray(c.x, float).ravel(), np.asarray(c.y, float).ravel()
            if log:
                y = np.log10(np.where(y > 0, y, np.nan))
            data.append((x, y))
        finite = [np.isfinite(x) & np.isfinite(y) for x, y in data]

        def limits(values, lim):
            values = np.concatenate([v for v in values if len(v)] or [np.array([0., 1.])])
            lo, hi = values.min(), values.max()
            if hi - lo < 1e-12 * max(abs(hi), 1e-300) or hi == lo:
                lo, hi = lo - (abs(lo) * 0.1 or 1.), hi + (abs(hi) * 0.1 or 1.)
            if lim is not None:
                lo, hi = (a if b is None else b for a, b in zip((lo, hi), lim))
            return float(lo), float(hi)
        xlim = limits([x[f] for (x, y), f in zip(data, finite)], xlim)
        ylim = limits([y[f] for (x, y), f in zip(data, finite)], ylim)

        head = self.legend(curves, width) if legend else []
        height -= len(head)
        rows = max(height - 3 - bool(title) - bool(xlabel), 3)
        margin = 5
        for _ in range(3):                      # the width of the labels depends on the limits
            cols = max(width - 2 - margin, 8)
            if equal:                           # one character is about twice as high as wide
                scale = max((xlim[1] - xlim[0]) / cols, (ylim[1] - ylim[0]) / (2 * rows))
                xlim, ylim = (((a + b) / 2 - n * scale / 2, (a + b) / 2 + n * scale / 2)
                              for (a, b), n in ((xlim, cols), (ylim, 2 * rows)))
            yt, yl = ticks(*ylim, max(rows // 4, 2))
            if log:
                yt = [v for v in yt if abs(v - round(v)) < 1e-6]
                yl = ['1e%d' % round(v) for v in yt]
            margin = max([len(s) for s in yl] + [1])
        xt, xl = ticks(*xlim, max(cols // 11, 2))

        plt.clear_figure()
        plt.theme('clear')
        plt.limit_size(False, False)
        plt.plot_size(cols + 2 + margin, height)
        plt.xlim(*xlim)
        plt.ylim(*ylim)
        plt.xticks(xt, xl)
        plt.yticks(yt, [s.rjust(margin) for s in yl])
        if title:
            plt.title(title)
        if xlabel:
            plt.xlabel(xlabel)
        for x, label in vlines:
            if xlim[0] < x < xlim[1]:
                plt.vline(x, color=GRAY)
        n = sum(c.style != 'thin' for c in curves)
        i = 0
        for c, (x, y), f in zip(curves, data, finite):
            marker = '.' if c.style == 'thin' and self.letters else 'braille' if c.style == 'thin' else self._symbol(i, n)
            i += c.style != 'thin'
            if not f.any():
                continue
            kw = dict(marker=marker, color=c.color if c.color is not None else 'default')
            if c.style == 'dots':
                plt.scatter(x[f], y[f], **kw)
                continue
            parts = []                          # between gaps, only the visible part
            for k in np.split(np.arange(len(x)), np.nonzero(~f)[0]):
                k = k[f[k]]
                if len(k) > 1:                  # plotext draws beyond the limits
                    parts.append(self._resample(x[k], y[k], xlim, ylim, cols, rows, c.style == 'dashed'))
                elif len(k):
                    parts.append((x[k], y[k]))
            x, y = (np.concatenate(v) for v in zip(*parts))
            if len(x):
                plt.scatter(x, y, **kw)
        for x, label in vlines:
            if label and xlim[0] < x < xlim[1]:
                plt.text(label, x=x, y=ylim[1] - 0.5 * (ylim[1] - ylim[0]) / rows, color=GRAY,
                         alignment='center')
        for x, y, s, color in texts:
            if xlim[0] <= x <= xlim[1] and ylim[0] <= y <= ylim[1]:
                plt.text(s, x=x, y=y, color=color if color is not None else 'default', alignment='center')
        lines = plt.build().split('\n')
        lines = [s for s in lines if visible(s)]
        return [s + ' ' * (width - visible(s)) for s in head + lines]

    @staticmethod
    def _resample(x, y, xlim, ylim, cols, rows, dashed):
        """Points along a line, closer than the dots of the braille characters, inside the limits"""
        u = (x - xlim[0]) / (xlim[1] - xlim[0]) * cols
        v = (y - ylim[0]) / (ylim[1] - ylim[0]) * rows * 2
        # cut far away parts to limit the number of points
        far = 3 * max(cols, 2 * rows)
        u, v = np.clip(u, -far, far), np.clip(v, -far, far)
        s = np.append(0., np.cumsum(np.hypot(np.diff(u), np.diff(v))))
        t = np.arange(0., s[-1] + 0.2, 0.2)
        if dashed:
            t = t[t % 3.2 < 1.6]
        u, v = np.interp(t, s, u), np.interp(t, s, v)
        ok = (u >= 0) & (u <= cols) & (v >= 0) & (v <= 2 * rows)
        return (xlim[0] + u[ok] / cols * (xlim[1] - xlim[0]),
                ylim[0] + v[ok] / (2 * rows) * (ylim[1] - ylim[0]))
