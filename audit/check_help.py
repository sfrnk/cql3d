#!/usr/bin/env python3
"""Compare namelist variables in the source with cqlinput_help.

Reports variables that cqlinput_help never mentions, variables no compiled
routine uses outside of input handling, variables without a default, and
documented defaults that differ from the ones set in the code. Text matching,
so every line of the output needs a look at the source before acting on it.
"""
import glob, os, re

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(REPO)
rd = lambda p: open(p, encoding='latin-1').read().replace('\r', '')


def statements(path):
    """Code lines with comments removed and continuation lines joined."""
    out = []
    for l in rd(path).split('\n'):
        if not l.strip() or l[0] in 'cC*!':
            continue
        q, s = None, ''
        for i, ch in enumerate(l):
            if i == 5 and not s.strip():   # column 6: a continuation mark, even '!'
                s += ch
                continue
            if q:
                q = None if ch == q else q
            elif ch in '\'"':
                q = ch
            elif ch == '!':
                break
            s += ch
        if len(s) > 5 and s[:5].strip() == '' and s[5] not in ' 0' and out:
            out[-1] += s[6:]
        elif s.strip():
            out.append(s)
    return out


groups = {}
for f in ('name.h', 'frname.h'):
    for s in statements(f):
        m = re.match(r'\s*namelist\s*/\s*(\w+)\s*/(.*)', s, re.I)
        if m:
            groups[m.group(1).lower()] = [v.strip().lower() for v in m.group(2).split(',') if v.strip()]
names = sorted({v for g in groups.values() for v in g})

mk = rd('makefile_common')
src = sorted(set(re.findall(r'\b(\w+\.f)\b', mk[mk.index('SOURCES'):])))
src = [s for s in src if os.path.exists(s)]
code = {f: statements(f) for f in src}
INPUT = {'aindflt.f', 'aindflt1.f', 'eqindflt.f', 'urfindfl.f', 'frinitl.f', 'ainsetva.f', 'aindfpa.f',
         'ainsetpa.f', 'ainadjnl.f', 'ainplt.f', 'aclear.f', 'frset.f', 'frinitz.f'}
words = {f: set(re.findall(r'[a-z_]\w*', '\n'.join(re.sub(r"'[^']*'|\"[^\"]*\"", '', s) for s in c).lower()))
         for f, c in code.items()}
used = {v: [f for f in src if f not in INPUT and v in words[f]] for v in names}

deflt = {}
for f in ('aindflt.f', 'aindflt1.f', 'eqindflt.f', 'urfindfl.f', 'frinitl.f', 'frinitz.f'):
    for s in code.get(f, []):
        m = re.match(r'\s*(?:\d+\s+)?(\w+)\s*(?:\([^=]*\))?\s*=\s*(.+?)\s*$', s)
        if m and m.group(1).lower() in names:
            deflt.setdefault(m.group(1).lower(), []).append((m.group(2), f))
        for m in re.finditer(r'call\s+i?bcast\(\s*(\w+)[^,]*,\s*([^,]+),', s, re.I):
            deflt.setdefault(m.group(1).lower(), []).append((m.group(2), f))

raw = rd('cqlinput_help')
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
