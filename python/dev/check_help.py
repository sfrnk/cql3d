#!/usr/bin/env python3
"""Compare namelist variables in the source with cqlinput_help.

Reports variables that cqlinput_help never mentions, variables no compiled
routine uses outside of input handling, variables without a default, and
documented defaults that differ from the ones set in the code. Text matching,
so every line of the output needs a look at the source before acting on it.
Also checks the names of removed variables in error_m.f90 and update_cqlinput.py.
ACCEPT lists what was looked at and is fine, with the reason. Exit status 1 if
anything else is found.
"""
import os, re, sys
from shared_writes import REPO, SRC, STRING, statements

os.chdir(SRC)
sys.path.insert(0, os.path.join(REPO, 'python'))
from update_cqlinput import REPLACED, UNUSED
rd = lambda p: open(p, encoding='latin-1').read().replace('\r', '')


# (what, variable): why it is fine
UNUSED_, DEFAULT_, HELP_ = 'unused', 'no default', 'help'
ACCEPT = {
    (UNUSED_, 'irzplt'): 'ainsetva sets mplot with it', (UNUSED_, 'nrskip'): 'ainsetva sets mplot with it',
    (UNUSED_, 'read_data_filenames_prefix'): 'ainsetva reads these files', (UNUSED_, 'smooth'): 'frset gives it to frinitz',
    (UNUSED_, 'read_data_filenames_suffix'): 'ainsetva reads these files',
    (DEFAULT_, 'ennin_t'): 'open, see docs/handoff.md: must be given for ipronn="spline-t", else not used',
    (DEFAULT_, 'rdc_netcdf'): 'open, see docs/handoff.md: without a value it acts like "all", the documented default',
    (HELP_, 'asorz'): 'the text goes on: asorz(k,m,0)=asorz(k,m,1)=0.', (HELP_, 'rbox'): 'the text is rbox=zbox=100',
    (HELP_, 'ranseed'): 'the text is 7**7', (HELP_, 'lrindx'): 'the same: lrindx(l)=l',
    (HELP_, 'lrzmax'): 'ainsetpa sets it to lrz if it is 0',
}
found = 0


def report(title, what, names):
    """Print the names that are not in ACCEPT, and count them"""
    global found
    names = [v for v in names if (what, v) not in ACCEPT]
    found += len(names)
    print(f'\n{title}:\n ', ', '.join(names) or 'none')


groups = {}
for f in ('input_m.f90', 'fr_input_m.f90'):
    for _, s in statements(f):
        m = re.match(r'\s*namelist\s*/\s*(\w+)\s*/(.*)', s, re.I)
        if m:
            groups[m.group(1).lower()] = [v.strip().lower() for v in m.group(2).split(',') if v.strip()]
names = sorted({v for g in groups.values() for v in g})

mk = rd(os.path.join(REPO, 'make', 'common.mk'))
src = sorted(set(re.findall(r'\b(\w+\.f90)\b', mk[mk.index('SOURCES'):])))
src = [s for s in src if os.path.exists(s)]
code = {f: [s for _, s in statements(f, strings=True)] for f in src if not f.endswith('_m.f90')}
src = list(code)
INPUT = {'aindflt.f90', 'aindflt1.f90', 'eqindflt.f90', 'urfindfl.f90', 'frinitl.f90', 'ainsetva.f90', 'aindfpa.f90',
         'ainsetpa.f90', 'ainadjnl.f90', 'ainplt.f90', 'aclear.f90', 'frset.f90', 'frinitz.f90'}
words = {f: set(re.findall(r'[a-z_]\w*', STRING.sub('', '\n'.join(c))))
         for f, c in code.items()}
used = {v: [f for f in src if f not in INPUT and v in words[f]] for v in names}

deflt = {}
DEFAULTS = ('aindfpa.f90', 'aindflt.f90', 'aindflt1.f90', 'eqindflt.f90', 'urfindfl.f90', 'frinitl.f90', 'frinitz.f90', 'frset.f90')
for f in DEFAULTS:
    for s in code.get(f, []):
        m = re.match(r'\s*(?:\d+\s+)?(\w+)\s*(?:\([^=]*\))?\s*=\s*(.+?)\s*$', s)
        if m and m.group(1).lower() in names:
            deflt.setdefault(m.group(1).lower(), []).append((m.group(2), f))
        for m in re.finditer(r'call\s+i?bcast\(\s*(\w+)[^,]*,\s*([^,]+),', s, re.I):
            deflt.setdefault(m.group(1).lower(), []).append((m.group(2), f))

raw = rd(os.path.join(REPO, 'docs', 'cqlinput_help'))
helpw = set(re.findall(r'[a-z_]\w*', raw.lower()))


def norm(x):
    x = x.strip().strip(',.;').strip().strip('\'"').lower()
    try:
        return float(re.sub(r'd([+-]?\d)', r'e\1', x))
    except ValueError:
        return x


print(f'{len(names)} namelist variables in {len(groups)} groups:',
      ', '.join(f'{g} {len(v)}' for g, v in groups.items()))
dup = [v for v in names if sum(v in g for g in groups.values()) > 1]
report('In more than one group', 'group', dup)
report('Not mentioned in cqlinput_help', 'not in the help', [v for v in names if v not in helpw])
report('Read but not used by any compiled routine outside input handling', UNUSED_, [v for v in names if not used[v]])
report('No default found in ' + ', '.join(f[:-4] for f in DEFAULTS), DEFAULT_, [v for v in names if v not in deflt])
print('\nDocumented default differs from the code (help line: documented | code):')
for i, l in enumerate(raw.split('\n'), 1):
    for m in re.finditer(r'default\s*(?:value)?\s*(?:is)?\s*:?\s*(\w+)\s*(?:\([^)]*\))?\s*=\s*("[^"]*"|\'[^\']*\'|[-+\w.]+)', l, re.I):
        v, d = m.group(1).lower(), norm(m.group(2))
        if v in deflt:
            vals = [norm(x) for x, _ in deflt[v]]
            if d not in vals and (HELP_, v) not in ACCEPT:
                found += 1
                print(f'  {i}: {v} = {m.group(2)} | ' + '; '.join(f'{x} ({f})' for x, f in deflt[v][:3]))

err = rd('error_m.f90')
told = {m.lower() for m in re.findall(r"^    '(\w+)', '", err, re.M)}
t = err[err.index(':: tunused = '):]
tunused = set(re.findall(r'\w+', ' '.join(re.findall(r"'([^']*)'", t[:t.index('\n\n')])).lower()))
report('Removed variables that are only in one of error_m.f90 and update_cqlinput.py', 'removed',
       sorted((told ^ REPLACED) | (tunused ^ UNUSED)))
report('Removed, but still in a namelist', 'removed', sorted((REPLACED | UNUSED) & set(names)))
print(f'\n{found} items')
sys.exit(found > 0)
