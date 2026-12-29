#!/usr/bin/env python3
"""Convert a text file of RF diffusion coefficients (rdcfile, rdcmod="format1")
to the binary format of docs/rdc_binary_format.md. CQL3D reads both, and gives
the same results with both.

usage: rdc_text2bin.py TEXTFILE BINARYFILE
"""
import argparse, os, re, sys, warnings
import numpy as np

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('src')
p.add_argument('dst')
a = p.parse_args()
if os.path.exists(a.dst):
    sys.exit(f'{a.dst} exists already')


NUMBER = re.compile(rb'[+-]?\d\.\d+(?:E[+-]\d+|[+-]\d{3})')


def read(f, n):
    """The next n numbers. Fortran writes 1.0-100 for exponents of 3 digits."""
    pos = f.tell()
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', DeprecationWarning)   # stops at such an exponent
        v = np.fromfile(f, '<f8', n, sep=' ')
    if len(v) < n or not np.isfinite(v).all():
        f.seek(pos)
        t, m = [], 0
        while m < n:
            line = f.readline()
            if not line:
                sys.exit('the text file is too short')
            t += [float(re.sub(rb'(\d)([+-]\d{3})$', rb'\1E\2', x)) for x in NUMBER.findall(line)]
            m = len(t)
        v = np.array(t, '<f8')
    if len(v) != n:
        sys.exit('unexpected number of values in a line')
    return v


with open(a.src, 'rb') as f, open(a.dst + '.part', 'wb') as g:
    n = [int(f.readline()) for _ in range(3)]          # n_uprp, n_upar, n_psi
    g.write(b'CQLRDC01')
    np.array(n + [0], '<i4').tofile(g)
    for m in (1, 2, n[2], n[0], n[1]):                 # vc_cgs; upar_min, upar_max; rho_a, uprp, upar
        read(f, m).tofile(g)
    left = 4*n[0]*n[1]*n[2]                            # cqlb, cqlc, cqle, cqlf
    while left:                                        # whole lines of 6 numbers
        m = min(left, 6*1000000)
        read(f, m).tofile(g)
        left -= m
    if len(f.read().split()) > 1:                      # AORSA adds the mass of the species
        sys.exit('the text file is longer than its header says')
size = 48 + 8*sum(n) + 32*n[0]*n[1]*n[2]
if os.path.getsize(a.dst + '.part') != size:
    sys.exit('wrong size of the binary file')
os.rename(a.dst + '.part', a.dst)
print(f'{a.dst}: n_uprp, n_upar, n_psi = {n[0]}, {n[1]}, {n[2]}, {size/1e9:.2f} GB')
