#!/usr/bin/env python3
"""Make the MPI version of a source file: doparallel.py in.f90 out.f90 mpi/mpins_par.f90

- A line !MPIINSERT_KEY is replaced by the block with this name in mpins_par.f90.
- Statements that contain one of the strings in patterns.mpi are commented out, so
  that ranks do not all write the same. The match is case-sensitive: write in
  uppercase what has to appear in MPI runs.
Line markers keep the line numbers of the original file in compiler messages."""
import os
import re
import sys


def code(line, quote):
    """The line without comment and without the text in strings; the open string, if any."""
    out = ''
    for ch in line:
        if quote:
            if ch == quote:
                out, quote = out + ch, None
        elif ch in '\'"':
            out, quote = out + ch, ch
        elif ch == '!':
            break
        else:
            out += ch
    out = out.rstrip()
    return out, quote if out.endswith('&') or quote and line.rstrip().endswith('&') else None


def main(src, dst, insertions):
    patterns = open(os.path.join(os.path.dirname(insertions), 'patterns.mpi')).read().split()
    blocks = {}
    for l in open(insertions):
        if l.startswith('!MPIINSERT_'):
            key = blocks[l.strip()] = []
        else:
            key.append(l.rstrip('\n'))
    lines = open(src, encoding='latin-1').read().split('\n')[:-1]
    out, i = [f'# 1 "{src}"'], 0
    while i < len(lines):
        if lines[i].strip() in blocks:
            for l in blocks[lines[i].strip()]:
                out += [f'# {i + 1} "{src}"', l]
            out.append(f'# {i + 2} "{src}"')
            i += 1
            continue
        first, text, quote = i, '', None
        while i < len(lines):               # to the end of the statement
            c, quote = code(lines[i], quote)
            text += c.rstrip('&') if c.strip() else ''
            i += 1
            blank = not c.strip() and not quote
            if not (c.endswith('&') or quote or blank and text):
                break
        if any(p in ''.join(text.split()) for p in patterns):
            label = re.match(r'\s*(\d+) ', lines[first])
            if label:
                out.append(f'{label.group(1)} continue ; ! {lines[first]}')
                first += 1
            out += ['! ' + l for l in lines[first:i]]
        else:
            out += lines[first:i]
    with open(dst, 'w', encoding='latin-1') as g:
        g.write('\n'.join(out) + '\n')


main(*sys.argv[1:])
