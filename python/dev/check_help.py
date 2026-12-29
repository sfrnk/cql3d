#!/usr/bin/env python3
"""Compare namelist variables in the source with cqlinput_help.

Reports variables that cqlinput_help never mentions, variables no compiled
routine uses outside of input handling, variables without a default, and
documented defaults that differ from the ones set in the code. Text matching,
so every line of the output needs a look at the source before acting on it.
Also checks the names of removed variables in error_m.f90 and update_cqlinput.py.
"""
import os, re, sys
from shared_writes import REPO, SRC, STRING, statements

os.chdir(SRC)
sys.path.insert(0, os.path.join(REPO, 'python'))
from update_cqlinput import REPLACED, UNUSED
rd = lambda p: open(p, encoding='latin-1').read().replace('\r', '')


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
for f in ('aindflt.f90', 'aindflt1.f90', 'eqindflt.f90', 'urfindfl.f90', 'frinitl.f90', 'frinitz.f90'):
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
print('\nIn more than one group:', ', '.join(dup) or 'none')
print('\nNot mentioned in cqlinput_help:\n ', ', '.join(v for v in names if v not in helpw))
print('\nRead but not used by any compiled routine outside input handling:\n ',
      ', '.join(v for v in names if not used[v]))
print('\nNo default found in aindflt, aindflt1, eqindflt, urfindfl, frinitl, frinitz:\n ',
      ', '.join(v for v in names if v not in deflt))
print('\nDocumented default differs from the code (help line: documented | code):')
for i, l in enumerate(raw.split('\n'), 1):
    for m in re.finditer(r'default\s*(?:value)?\s*(?:is)?\s*:?\s*(\w+)\s*(?:\([^)]*\))?\s*=\s*("[^"]*"|\'[^\']*\'|[-+\w.]+)', l, re.I):
        v, d = m.group(1).lower(), norm(m.group(2))
        if v in deflt:
            vals = [norm(x) for x, _ in deflt[v]]
            if d not in vals:
                print(f'  {i}: {v} = {m.group(2)} | ' + '; '.join(f'{x} ({f})' for x, f in deflt[v][:3]))

err = rd('error_m.f90')
told = {m.lower() for m in re.findall(r"^    '(\w+)', '", err, re.M)}
t = err[err.index(':: tunused = '):]
tunused = set(re.findall(r'\w+', ' '.join(re.findall(r"'([^']*)'", t[:t.index('\n\n')])).lower()))
print('\nRemoved variables, error_m.f90 and update_cqlinput.py:',
      'the same' if (told, tunused) == (REPLACED, UNUSED) else f'DIFFERENT: {(told ^ REPLACED) | (tunused ^ UNUSED)}')
print('Removed, but still in a namelist:', ', '.join((REPLACED | UNUSED) & set(names)) or 'none')
