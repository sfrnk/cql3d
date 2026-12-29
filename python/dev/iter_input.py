#!/usr/bin/env python3
"""Turn the 2023 ITER namelist (sample_data/iter_sn2/cqlinput, written by the
IPS for version git_210125.1) into one that the current code reads correctly.

Two things need changing:
* The IPS wrote whole arrays in column order for the array sizes of that
  version (njenea=256, nbctimea=101).  Both sizes have grown since, so the
  current code would put the values in the wrong columns without a message.
  ENEIN is rewritten column by column; other arrays of this kind are dropped,
  after checking that they hold one constant value.
* With colmodl=3 the general species need Maxwellian copies, which supply the
  l=0 part of their field-particle terms.  The input has none for He3 and T
  (the 2021 code did not check).  --duplicates adds them, as species 3 and 4.

Then update_cqlinput.py takes out the variables that were removed since.

usage: iter_input.py [--duplicates] [--plots] IN OUT
"""
import argparse
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from update_cqlinput import convert

NJENEA = 256
RESIZED = re.compile(r'^(\w+_T|ENNIN|REDENC|REDENB|TEMPC|TEMPB|DIFUS_IO_\w+)$')

p = argparse.ArgumentParser()
p.add_argument('--duplicates', action='store_true')
p.add_argument('--plots', action='store_true')
p.add_argument('src')
p.add_argument('dst')
a = p.parse_args()


def expand(text):
    out = []
    for x in text.replace('\n', ' ').split(','):
        x = x.strip()
        if '*' in x:
            n, v = x.split('*', 1)
            out += [v.strip()] * int(n)
        elif x:
            out.append(x)
    return out


def lines(name, vals, per=4):
    rows = [', '.join(vals[i:i + per]) for i in range(0, len(vals), per)]
    return f'  {name}=' + ',\n    '.join(rows) + ',\n'


text = open(a.src, 'rb').read().decode('latin-1').replace('\0', ' ')
item = re.compile(r'(?<=\n)[ \t]*([A-Za-z]\w*)\s*=(.*?)(?=\n\s*[A-Za-z]\w*\s*=|\n\s*[&/])', re.S)
dropped = []


def change(m):
    name = m.group(1).upper()
    if name == 'NOPLOTS' and not a.plots:
        return "  NOPLOTS='enabled1',"
    if RESIZED.match(name):
        vals = set(expand(m.group(2)))
        if len(vals) != 1:
            raise SystemExit(f'{name} is not constant: {sorted(vals)[:5]}')
        dropped.append(f'{name}={vals.pop()}')
        return ''
    order = [0, 1, 0, 1, 2, 3] if a.duplicates else [0, 1, 2, 3]
    if name == 'NMAX':
        return f'  NMAX={len(order) - 2},'
    if name in ('FMASS', 'BNUMB'):
        v = expand(m.group(2))
        return lines(name, [v[k] for k in order]).rstrip('\n')
    if name == 'KSPECI':
        v = [x.strip() for x in m.group(2).replace('\n', ' ').split(',')]
        out = ''
        for i, k in enumerate(order):
            kind = "'general'" if i < 2 else "'maxwell'"
            out += f'  KSPECI(1,{i+1})={v[2*k]}, KSPECI(2,{i+1})={kind},\n'
        return out.rstrip('\n')
    if name == 'ENEIN':
        v = expand(m.group(2))
        assert len(v) % NJENEA == 0
        out = ''
        for i, k in enumerate(order):
            out += lines(f'ENEIN(1,{i+1})', v[k * NJENEA:k * NJENEA + 101])
        return out.rstrip('\n')
    return m.group(0)


text, _ = convert(item.sub(change, text))
open(a.dst, 'w', encoding='latin-1').write(text)
print('dropped constant arrays:', ', '.join(dropped))
