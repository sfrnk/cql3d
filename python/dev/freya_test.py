#!/usr/bin/env python3
"""Test of the NBI routines (NFREYA). Takes about half a minute.

  freya_test.py --exe exec/xcql3d_mpi --obj obj/mpi [--out DIR] [--only unit,plain,...]

unit      random numbers against published values, cross sections against those of
          centrifugal-mirror-0d, and the ions born along a thin beam against an integral
          (python/dev/bench/freya_unit.f90, built with the objects in --obj)
plain, gyro, multiply, rotate
          test 5 (two beams) with several ranks and threads: the birth points must be
          the same in every bit. With one rank everything else too, with more ranks to
          roundoff. No particle may be there twice.
noise     two runs with other random numbers on several ranks: they must differ as much as
          two independent samples do. Ranks that follow copies of the same particles
          (the mistake in cql3d-m) differ more.

Exit status 1 if a test fails.
"""
import argparse, concurrent.futures, os, re, shutil, subprocess, sys, tempfile, threading

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.join(HERE, '..', '..')
sys.path[:0] = [HERE, os.path.join(REPO, '00_Cql3d_Regression_Tests')]
from check_results import variables

NPART = 30000
OUTPUT = '116MHZ_ngen2_multiURF_H0.short_adjust.4.nc'
CASES = {'plain': '', 'gyro': ',fr_gyro="enabled"', 'multiply': ',multiply="enabled",multiplyn=3,bmsprd=0.02',
         'rotate': 'setup:iprovphi="parabola",vphiplin(0)=6.e7,vphiplin(1)=2.e7,nonvphi=0'}
LAYOUTS = [(1, 1), (1, 10), (1, 10), (2, 5), (3, 3), (5, 2)]     # twice the same: races
CORES = threading.BoundedSemaphore(max(10, os.cpu_count() or 10))
LOCK = threading.Lock()


def run(name, settings, ranks, threads, a):
    """Test 5, one step. Returns the variables of the output, or raises RuntimeError"""
    d = os.path.join(a.out, name)
    with LOCK:                                      # wait for this many cores
        for _ in range(ranks*threads):
            CORES.acquire()
    try:
        r = subprocess.run(
            [sys.executable, os.path.join(HERE, 'run_cases.py'), '--exe', a.exe, '--np', str(ranks),
             '--threads', str(threads), '--out', d, '--cases', '5', '--set', "noplots='disabled'", '--set', 'nstop=1',
             '--set', f'npart={NPART}', '--set', f'nfrplt={2*NPART}',
             '--add', settings if settings.startswith('setup:') else 'frsetup:' + settings.lstrip(',')],
            capture_output=True, text=True)
    finally:
        for _ in range(ranks*threads):
            CORES.release()
    log = os.path.join(d, 'test5', 'log')
    text = open(log, errors='replace').read() if os.path.exists(log) else r.stdout + r.stderr
    if r.returncode or 'END OF CQL3D PROGRAM' not in text:
        err = re.findall(r'>>> ERROR.*', text)
        raise RuntimeError(f'{name}: the run failed. ' + (err[0] if err else log))
    return variables(os.path.join(d, 'test5', OUTPUT))


def births(v):
    """x, y, z, R, vx, vy, vz of the birth points at the first time step"""
    b = next(np.array(x, float) for k, x in v.items() if k.endswith('birth'))
    b = b.reshape(-1, *b.shape[-2:])                 # (time and species, 7, points)
    b = max((x[:, np.abs(x[0]) < 1e30] for x in b[:len(b)//2]), key=np.size)
    if b.shape[1] < NPART//2:
        raise RuntimeError(f'only {b.shape[1]} birth points in the output')
    return b


def compare(case, a, pool):
    runs = [pool.submit(run, f'{case}_{i}_{r}x{t}', CASES[case] or 'nsourc=1', r, t, a) for i, (r, t) in enumerate(LAYOUTS)]
    first, bad = runs[0].result(), []
    b0 = births(first)
    twice = b0.shape[1] - np.unique(b0, axis=1).shape[1]
    if twice > b0.shape[1]//1000:                    # a few are equal in single precision
        bad.append(f'{twice} particles are there twice')
    worst = 0.
    for (r, t), f in list(zip(LAYOUTS, runs))[1:]:
        v = f.result()
        if not np.array_equal(births(v), b0):
            bad.append(f'{r}x{t}: other birth points')
        for k, x in first.items():
            x, y = np.asarray(x), np.asarray(v[k])
            if x.dtype.kind not in 'fd' or 'time' in k:
                continue
            top = np.max(np.abs(x), initial=0.)
            d = np.max(np.abs(x - y), initial=0.)/top if top > 0 else np.max(np.abs(y), initial=0.)
            if r > 1:
                worst = max(worst, d)
            if d > (1e-9 if r > 1 else 0.):
                bad.append(f'{r}x{t}: {k} differs by {d:.1e}')
    return bad, f'{b0.shape[1]} points, largest difference with other ranks {worst:.0e}'


def noise(a, pool):
    f = [pool.submit(run, f'noise_{s}', f'ranseed={s}.d0', 4, 1, a) for s in (101, 202)]
    b = [births(x.result()) for x in f]
    chi = []
    for i in (0, 1, 2, 3, 6):                        # x, y, z, R, vz
        edges = np.unique(np.quantile(np.concatenate([x[i] for x in b]), np.linspace(0, 1, 61)))
        n = [np.histogram(x[i], edges)[0] for x in b]
        chi.append(np.sum((n[0] - n[1])**2/(n[0] + n[1]))/len(n[0]))
    chi = np.array(chi)                              # 1 +- 0.18 each; copies on 4 ranks: 4
    same = np.array_equal(b[0][:, :1000], b[1][:, :1000])
    bad = ['chi**2/bins should be 1'] if chi.max() > 1.75 or chi.mean() < 0.6 else []
    return bad + (['ranseed has no effect'] if same else []), 'chi**2/bins ' + ' '.join(f'{c:.2f}' for c in chi)


def unit(a):
    obj, exe = os.path.abspath(a.obj), os.path.join(a.out, 'freya_unit')
    parts = [os.path.join(obj, m + '.o') for m in
             'error_m surf_m param_m threads_m timers_m frpart nbstop zfreya'.split()]
    mpi = [os.path.join(obj, m) for m in os.listdir(obj) if re.fullmatch(r'mpi_\w+\.o', m)]
    subprocess.run([a.fc, '-O2', '-fopenmp', '-fdefault-real-8', '-fdefault-double-8', '-I' + obj, '-J' + a.out, '-o', exe,
                    os.path.join(HERE, 'bench', 'freya_unit.f90'), *parts, *mpi, '-lnetcdff'], check=True)
    r = subprocess.run([exe], capture_output=True, text=True)
    print('\n'.join('  ' + line for line in r.stdout.splitlines() if line.endswith(('ok', 'ok  ', 'FAIL'))))
    n = len(re.findall(r'  ok', r.stdout))
    return ([] if r.returncode == 0 and n == 15 else [f'exit status {r.returncode}, {n} of 15 ok']), ''


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--exe', required=True)
    p.add_argument('--obj', help='directory with the objects of the same build, for unit')
    p.add_argument('--fc', default='mpifort.openmpi')
    p.add_argument('--out', help='keep the runs here')
    p.add_argument('--only')
    a = p.parse_args()
    a.exe = os.path.abspath(a.exe)
    names = a.only.split(',') if a.only else (['unit'] if a.obj else []) + list(CASES) + ['noise']
    if 'unit' in names and not a.obj:
        p.error('unit needs --obj')
    keep = a.out
    a.out = os.path.abspath(keep or tempfile.mkdtemp(prefix='freya_test'))
    os.makedirs(a.out, exist_ok=True)
    failed = 0
    with concurrent.futures.ThreadPoolExecutor(32) as pool, concurrent.futures.ThreadPoolExecutor(8) as tests:
        todo = {n: tests.submit(unit, a) if n == 'unit' else tests.submit(noise, a, pool) if n == 'noise'
                else tests.submit(compare, n, a, pool) for n in names}
        for n, f in todo.items():
            try:
                bad, note = f.result()
            except (RuntimeError, subprocess.CalledProcessError) as e:
                bad, note = [str(e)], ''
            failed += bool(bad)
            print(f'{n:9s} {"FAILED" if bad else "ok"}  {note}', *bad[:8], sep='\n    ' if bad else '  ')
    if not keep:
        shutil.rmtree(a.out)
    print('FAILED' if failed else 'PASSED')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
