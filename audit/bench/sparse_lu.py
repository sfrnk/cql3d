#!/usr/bin/env python3
"""How many operations does the velocity-space matrix need with a better
elimination order? Compares orderings on a matrix written by a CQL3D run.

usage: sparse_lu.py mat_lNN_kK.bin sol_lNN_kK.bin [MORE PAIRS]

The files hold the matrix of impavnc0 just before dgbtrf (n, ml, mu, inew,
jx, nnz as integer*4, the right-hand side, then i, j, value for every nonzero)
and the solution after dgbtrs. All orderings solve the same equations; the
last column is the largest difference from the CQL3D solution relative to the
largest element.
"""
import sys, time
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu


def read(fm, fs):
    b = open(fm, 'rb').read()
    n, ml, mu, inew, jx, nnz = np.frombuffer(b, 'i4', 6)
    rhs = np.frombuffer(b, 'f8', n, 24)
    t = np.frombuffer(b, np.dtype([('i', 'i4'), ('j', 'i4'), ('v', 'f8')]), nnz, 24 + 8*n)
    return sp.csc_matrix((t['v'], (t['i'] - 1, t['j'] - 1)), (n, n)), rhs, np.fromfile(fs), ml, mu, inew, jx


def flops(lu):
    l = np.diff(lu.L.indptr) - 1                        # below the diagonal, by column
    u = np.bincount(lu.U.indices, minlength=lu.shape[0]) - 1   # right of it, by row
    return float(np.sum(l*(1.0 + 2.0*u))), lu.L.nnz + lu.U.nnz


def dissect(A, inew, jx, leaf=8):
    """Nested dissection on the (theta, momentum) mesh: split the longer side."""
    G = (abs(A) + abs(A.T)).tocsr()
    m = 5*inew                                         # theta graph, away from j=1
    g = sp.csr_matrix((inew, inew))
    c = G[m:m + inew, m:m + inew]
    adj = [set(c.indices[c.indptr[k]:c.indptr[k + 1]]) - {k} for k in range(inew)]

    def parts(nodes):                                  # connected pieces
        nodes, out = set(nodes), []
        while nodes:
            st, seen = [nodes.pop()], []
            while st:
                k = st.pop(); seen.append(k)
                nb = adj[k] & nodes; nodes -= nb; st += nb
            out.append(seen)
        return out

    def split(nodes):                                  # single-node separator that balances best
        best = None
        s = set(nodes)
        for k in nodes:
            p = parts(s - {k})
            if len(p) > 1:
                w = max(map(len, p))
                if best is None or w < best[0]:
                    best = (w, k, p)
        return best

    order = []

    def rec(th, j0, j1):
        nj = j1 - j0
        if len(th)*nj <= leaf*leaf:
            order.extend(j*inew + k for j in range(j0, j1) for k in th); return
        b = split(th) if len(th) > 2 and len(th) >= nj/1.0 or nj < 3 else None
        if b:
            for p in b[2]:
                rec(p, j0, j1)
            order.extend(j*inew + b[1] for j in range(j0, j1)); return
        if nj < 3:
            order.extend(j*inew + k for j in range(j0, j1) for k in th); return
        jm = (j0 + j1)//2
        rec(th, j0, jm); rec(th, jm + 1, j1)
        order.extend(jm*inew + k for k in th)
    rec(list(range(inew)), 0, jx)
    return np.array(order)


for fm, fs in zip(sys.argv[1::2], sys.argv[2::2]):
    A, rhs, sol, ml, mu, inew, jx = read(fm, fs)
    n = A.shape[0]
    print(f'{fm}: n {n} = {inew} x {jx}, bandwidth {ml}, {A.nnz} nonzeros ({A.nnz/n:.1f} per row)')
    print(f'  {"ordering":22s} {"Gflop":>9s} {"ratio":>7s} {"nnz(L+U)":>11s} {"MB":>7s} {"LU s":>7s} {"solve s":>8s} {"max diff":>9s}')
    band = 2.0*n*ml*mu
    r = np.abs(A @ sol - rhs).max()/np.abs(rhs).max()
    print(f'  {"band (as in CQL3D)":22s} {band/1e9:9.3f} {1.0:7.1f} {n*(ml + mu + 1 + ml):11d} {n*(2*ml + mu + 1)*8/1e6:7.0f}   residual of the CQL3D solution {r:.1e}')
    runs = [('minimum degree', A, None, 'MMD_AT_PLUS_A'), ('COLAMD', A, None, 'COLAMD')]
    p = dissect(A, inew, jx)
    assert len(set(p)) == n
    runs.append(('nested dissection', A[p][:, p].tocsc(), p, 'NATURAL'))
    for name, M, perm, spec in runs:
        t0 = time.time()
        lu = splu(M, permc_spec=spec, diag_pivot_thresh=0.01, options=dict(SymmetricMode=spec != 'COLAMD', Equil=False))
        t1 = time.time()
        x = lu.solve(rhs if perm is None else rhs[perm])
        t2 = time.time()
        if perm is not None:
            y = np.empty(n); y[perm] = x; x = y
        f, nz = flops(lu)
        print(f'  {name:22s} {f/1e9:9.3f} {band/f:7.1f} {nz:11d} {nz*12/1e6:7.0f} {t1 - t0:7.3f} {t2 - t1:8.4f} {np.abs(x - sol).max()/np.abs(sol).max():9.1e}')
