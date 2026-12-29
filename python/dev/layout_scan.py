#!/usr/bin/env python3
"""Which number of MPI ranks and threads is the fastest on this machine?

  python3 python/dev/layout_scan.py --exe exec/xcql3d_mpi [--grid 300x600x32]
                               [--solver it3drv|direct] [--layouts 1x10,2x5] [--bind]

Runs regression test 3 on a larger grid with radial diffusion (D = 1 m2/s, 2 steps of
5 ms) with several layouts, ranks x threads, one after the other, and repeats the best
ones. Use the grid (iy x jx x lrz) and the solver of the runs you plan: the best layout
depends on both. On one node only. Nothing else should run at the same time.

Perlmutter: in an interactive job on a CPU node (salloc -N 1 -C cpu ...),
  python3 python/dev/layout_scan.py --exe exec/xcql3d_perlmutter-gnu --grid 300x600x60 --out $SCRATCH/scan
There srun is used, with the threads of a rank kept on its own cores. With Open MPI this
needs --bind, which is the default if the machine has more than one NUMA domain.
Another launcher: --mpirun "mpirun ...". {ranks}, {threads} and {cpus} (logical CPUs for
each rank) are filled in, and -n RANKS is added.

What to expect: ranks and threads beyond the number of surfaces have nothing to do. it3drv
solves with the LU for every other surface at a time, so there half as many are enough.
Many threads are limited by the speed of memory. A rank should not reach over NUMA domains.

Output, for each layout: "steps", the time of the time steps without output, by which the
layouts are ranked (best of all runs); its spread; GMRES, a part of it; the whole run; and
the memory of all ranks. About a minute with the default grid on 10 cores.
"""
import argparse, csv, glob, os, re, shutil, sys, tempfile
import run_cases

CLOSE = 1.05    # layouts within 5% of the best one count as equally good
RETRY = 1.15    # those within 15% after the first round are run again


def machine():
    """Physical cores and logical CPUs this process may use, and NUMA domains."""
    cpus = os.sched_getaffinity(0)
    cores = set()
    for c in cpus:
        try:
            top = f'/sys/devices/system/cpu/cpu{c}/topology/'
            cores.add(tuple(open(top + f).read() for f in ('physical_package_id', 'core_id')))
        except OSError:
            cores.add(c)
    numa = len(glob.glob('/sys/devices/system/node/node[0-9]*'))
    return len(cores), len(cpus), max(numa, 1)


def auto_layouts(cores, numa, lrz):
    """All cores in use, as far as there are surfaces; and half the threads once."""
    found = []
    for ranks in range(1, min(cores, lrz) + 1):
        if cores % ranks == 0:
            found.append((ranks, min(cores//ranks, -(-lrz//ranks))))
    for ranks, threads in found[:]:
        if ranks == numa and threads > 1:
            found.append((ranks, (threads + 1)//2))
    return sorted(set(found), key=lambda x: (x[0], -x[1]))


def available_gb():
    kb = re.search(r'MemAvailable:\s*(\d+)', open('/proc/meminfo').read())
    return int(kb.group(1))/1024**2


def memory_needed(ranks, results, first_guess):
    """Estimate for all ranks: a line through the runs so far. One run: an upper limit."""
    known = sorted({r: max(x['gb'] for x in runs) for (r, _), runs in results.items() if runs}.items())
    if not known:
        return first_guess
    r2, m2 = known[-1]
    if len(known) == 1 or ranks <= r2:
        return m2*max(ranks/r2, 1)
    r1, m1 = known[-2]
    return m2 + max(m2 - m1, 0)/(r2 - r1)*(ranks - r2)


def read_run(d):
    """Times and memory from the timer file, iterations from the log."""
    timer, gb = {}, {}
    with open(glob.glob(d + '/*_timing.csv')[0]) as f:
        for r in csv.DictReader(f):
            rank = int(r['rank'])
            gb[rank] = float(r['peak_gb'])
            if int(r['thread']) == 0:
                timer.setdefault(r['timer'], {})[rank] = float(r['inclusive_s'])
    output = sum(timer.get(t, {}).get(0, 0) for t in ('netcdf', 'plots', 'output'))
    log = open(d + '/log', encoding='latin-1').read()
    return {'total': max(timer['total'].values()),
            'steps': max(timer['step'].values()) - output,
            'gmres': max(timer['gmres'].values()) if 'gmres' in timer else None,
            'gb': sum(gb.values()),
            'iter': re.findall(r'it3dslv: n,iter.*?=\s*\d+\s+(\d+)', log)}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--exe', required=True)
    p.add_argument('--grid', default='300x600x32', metavar='IYxJXxLRZ')
    p.add_argument('--solver', default='it3drv', choices=['it3drv', 'direct'],
                   help='direct: with split radial transport')
    p.add_argument('--layouts', help='e.g. 1x10,2x5 (default: chosen from the cores and surfaces)')
    p.add_argument('--repeat', type=int, default=2, help='runs of the best layouts (default 2)')
    p.add_argument('--mpirun', help='default: srun in a Slurm job, else mpirun.openmpi')
    p.add_argument('--bind', action='store_true', help='Open MPI: keep each rank on its own cores')
    p.add_argument('--set', action='append', default=[], metavar='KEY=VALUE', help='as in run_cases.py')
    p.add_argument('--add', action='append', default=[], metavar='GROUP:ASSIGNMENTS', help='as in run_cases.py')
    p.add_argument('--timeout', type=float, default=900, help='seconds for each run')
    p.add_argument('--out', help='directory for the runs, which are then kept, about 0.1 GB each '
                                 '(default: a temporary one)')
    a = p.parse_args()

    iy, jx, lrz = (int(x) for x in a.grid.split('x'))
    cores, cpus, numa = machine()
    print(f'{cores} cores, {cpus} logical CPUs, {numa} NUMA domain(s), {available_gb():.0f} GB available')
    if a.layouts:
        layouts = [tuple(int(x) for x in s.split('x')) for s in a.layouts.split(',')]
    else:
        layouts = auto_layouts(cores, numa, lrz)
    slurm = 'SLURM_JOB_ID' in os.environ and shutil.which('srun')
    bind = a.bind or numa > 1
    if a.mpirun:
        mpirun, bind = a.mpirun, 'bind' in a.mpirun
    elif slurm:
        mpirun, bind = 'srun -N 1 -c {cpus} --cpu-bind=cores', True
    elif bind:
        mpirun = 'mpirun.openmpi --map-by slot:PE={threads} --bind-to core'
    else:
        mpirun = 'mpirun.openmpi --bind-to none'
    for v in ('OMP_PLACES', 'OMP_PROC_BIND'):
        os.environ.pop(v, None)
    if bind:
        os.environ.update(OMP_PLACES='cores', OMP_PROC_BIND='spread')
    if os.getloadavg()[0] > 1.5:
        print(f'WARNING: load average {os.getloadavg()[0]:.1f}. If other programs run, the times are not reliable.')
    print(f'Test 3, {iy} x {jx} x {lrz} surfaces, {a.solver}, {"with" if bind else "no"} binding to cores: '
          + ', '.join(f'{r}x{t}' for r, t in layouts) + '\n', flush=True)

    tmp = None if a.out else tempfile.TemporaryDirectory()
    base = os.path.abspath(a.out or tmp.name)
    settings = {'iy': str(iy), 'jx': str(jx), 'nstop': '2', 'dtr': '5.e-3', 'difusr': '1.e4',
                'transp': "'enabled'", 'chang': "'enabled'", **dict(s.split('=', 1) for s in a.set)}
    adds = [f'setup:soln_method="{a.solver}"'] + a.add
    guess = lrz*iy*jx/180000*(0.27 if a.solver == 'it3drv' else 0.1)
    results, skipped = {x: [] for x in layouts}, {}

    def run(layout, number):
        ranks, threads = layout
        need, have = memory_needed(ranks, results, guess), 0.8*available_gb()
        if need > have:
            skipped[layout] = f'not run: may need {need:.0f} GB'
            print(f'{ranks:4d} x {threads:<4d} {skipped[layout]}', flush=True)
            return
        os.environ['OMP_NUM_THREADS'] = str(threads)
        out = os.path.join(base, f'{ranks}x{threads}_{number}')
        opt = argparse.Namespace(
            exe=a.exe, out=out, np=ranks, threads=threads, lrz=lrz, first=False, add=adds, timeout=a.timeout,
            mpirun=mpirun.format(ranks=ranks, threads=threads, cpus=max(cpus//ranks, 1)))
        _, ok, _ = run_cases.run_case('3', opt, settings)
        if not ok:
            skipped[layout] = 'FAILED'
            log = open(out + '/test3/log', encoding='latin-1').read().strip().splitlines()
            print(f'{ranks:4d} x {threads:<4d} FAILED. End of its output:\n    ' + '\n    '.join(log[-5:]), flush=True)
            return
        r = read_run(out + '/test3')
        results[layout].append(r)
        print(f'{ranks:4d} x {threads:<4d} steps {r["steps"]:7.2f} s', flush=True)
        if tmp:
            shutil.rmtree(out)

    for x in sorted(layouts):        # few ranks first: they need the least memory
        run(x, 1)
    for number in range(2, a.repeat + 1):
        done = [x for x in layouts if results[x] and x not in skipped]
        if len(done) < 2:
            break
        best = min(r['steps'] for x in done for r in results[x])
        for x in reversed(done):     # the other way round, against slow changes of the machine
            if min(r['steps'] for r in results[x]) <= RETRY*best:
                run(x, number)

    done = sorted((x for x in layouts if results[x]), key=lambda x: min(r['steps'] for r in results[x]))
    if not done:
        sys.exit('No layout could be run.')
    print(f'\n{"ranks x threads":>15s} {"steps s":>8s} {"spread":>7s} {"GMRES s":>8s} {"run s":>7s} {"GB":>6s} {"runs":>5s}')
    best = min(r['steps'] for r in results[done[0]])
    for x in done:
        rs = results[x]
        steps = [r['steps'] for r in rs]
        spread = f'{max(steps) - min(steps):7.2f}' if len(rs) > 1 else '      -'
        gm = f'{min(r["gmres"] for r in rs):8.2f}' if rs[0]['gmres'] is not None else '       -'
        print(f'{x[0]:7d} x {x[1]:<5d} {min(steps):8.2f} {spread} {gm} {min(r["total"] for r in rs):7.2f} '
              f'{max(r["gb"] for r in rs):6.1f} {len(rs):5d}' + ('  *' if min(steps) <= CLOSE*best else ''))
    for x, why in skipped.items():
        print(f'{x[0]:7d} x {x[1]:<5d} {why}')
    print('* within 5% of the best one')

    good = [x for x in done if min(r['steps'] for r in results[x]) <= CLOSE*best]
    ranks, threads = min(good, key=lambda x: max(r['gb'] for r in results[x]))
    print(f'\nUse {ranks} x {threads}' + (', which needs the least memory of these:' if len(good) > 1 else ':'))
    env = f'OMP_NUM_THREADS={threads}' + (' OMP_PLACES=cores OMP_PROC_BIND=spread' if bind else '')
    print(f'  export {env}\n  ' + mpirun.format(ranks=ranks, threads=threads, cpus=max(cpus//ranks, 1))
          + f' -n {ranks} {a.exe}')
    if len({tuple(r['iter']) for x in done for r in results[x]}) > 1:
        print('\nWARNING: the number of GMRES iterations depends on the layout. It should not:')
        for x in done:
            print(f'  {x[0]} x {x[1]}: ' + '; '.join(' '.join(r['iter']) for r in results[x]))
        sys.exit(1)


if __name__ == '__main__':
    main()
