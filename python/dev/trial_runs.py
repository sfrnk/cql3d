#!/usr/bin/env python3
"""Run the regression tests and trial runs of options that no test covers, several at
the same time, check those with a known result, and compare the .nc files with those of
an earlier run.

  python3 python/dev/trial_runs.py --exe exec/xcql3d_serial --out DIR
  python3 python/dev/trial_runs.py --exe exec/xcql3d_mpi --np 4 --jobs 4 --out DIR2 --against DIR
  python3 python/dev/trial_runs.py --compare DIR2 --against DIR

Checked are the regression tests, with their references, and the runs in SAME, which solve
the same equations as a regression test in another way. The others have no known result:
they only show whether a change alters results or stops a run. See coverage.md for what is
known about each. --only selects runs. A run is skipped if its input is not on this
computer (beam, iters). The last line is PASSED or FAILED. Differences from --against are
listed, but are no failure.
"""
import argparse, concurrent.futures as cf, json, os, shutil, subprocess, sys, time, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(HERE, '..', '..', '00_Cql3d_Regression_Tests')]
from check_results import REF, check, difference, files, variables
from run_cases import CASES, VARIANTS, default_mpirun, launcher

RUN = os.path.join(HERE, 'run_cases.py')
PLOT = os.path.join(HERE, '..', 'plot_cql3d.py')
CQLP = ['--add', 'setup0:cqlpmod="enabled",lrz=1,lrzmax=1,ls=20,lsmax=20',
        '--add', 'setup:taunew="disabled",rya(1)=0.4,netcdfshort="disabled",symtrap="disabled",'
        'nummods=14,sbdry="periodic",meshy="fixed_mu",tfac=-0.5,iy=80,jx=80,'
        + ','.join(f'denpar({k},{i})=2.e13,temppar({k},{i})=1.' for k in (1, 2, 3) for i in (0, 1))
        + ',softxry="disabled"',
        '--add', 'trsetup:transp="enabled",adimeth="enabled",nonadi=0,nontran=0,relaxtsp="enabled"']
# All data for plots. For these runs (plot*) plot_cql3d.py must also work.
PLOTS = ['--set', "noplots='disabled'", '--add',
         'setup:pltd="df",pltvecal="enabled",pltvecc="enabled",pltvece="enabled",pltvecrf="enabled",'
         'pltstrm="enabled",pltflux="enabled",pltfvs="enabled",pltprpp="enabled",pltlos="enabled",'
         'pltdn="enabled",pltra="enabled",nplot(1)=1,nplt3d(1)=1',
         '--add', 'sousetup:pltso="enabled"', '--add', 'trsetup:pltdrr="enabled"']
# name: (case of run_cases.py, settings)
RUNS = {                                     # the longest ones first
    'beam': ('beam', []), 't5': ('5', []), 'npa': ('5', ['--add', 'setup:npa_diag="enabled"']),
    # two species: also distributions in u_par, and densities along the orbit
    'plot5': ('5', PLOTS + ['--add', 'sousetup:flemodel="fsa"', '--add', 'setup:negyrg=2,eegy(1,1,1,1)=0.,'
                            'eegy(1,2,1,1)=20.,eegy(1,1,2,1)=0.,eegy(1,2,2,1)=20.']),
    'plot7': ('7', PLOTS), 't7': ('7', []),
    '7i': ('7i', []), '5i': ('5i', []), '3i': ('3i', []),
    't4': ('4', []), 't3': ('3', []), 't2': ('2', []), 't6': ('6', []), 't1.0': ('1.0', []),
    'plot2': ('2', PLOTS), 'plot3': ('3', PLOTS),
    'noplot': ('3', ['--set', "noplots='enabled1'"]),
    'ampf': ('2', ['--add', 'setup:ampfmod="enabled"']),
    'efit': ('2', ['--add', 'setup:efswtch="method3",efiter="enabled",noncntrl=1,nstop=4,currerr=1.e-3,gamaset=0.']),
    'itsol': ('2', ['--add', 'setup:soln_method="itsol"']),
    'it3dv': ('2', ['--add', 'setup:soln_method="it3dv"']),
    'otherlu': ('3', ['--add', 'setup:lu_method="OTHER"']),     # the one that is not the default, see run
    'notrap': ('3', ['--add', 'setup:symtrap="disabled"']),
    'ncoef': ('1.0', ['--set', 'ncoef=3']),
    'split': ('2', ['--set', "implct='disabled'"]),
    'trans3': ('3', ['--set', "transp='enabled'"]),
    'vlh': ('2', ['--add', 'rfsetup:vlhmod="enabled",nrf=1,vlhmodes=1,vparmin(1)=0.2,'
                  'vparmax(1)=0.4,vdalp=.03,dlndau(1)=1.']),
    'vlf': ('2', ['--add', 'rfsetup:vlfmod="enabled",nrf=1']),
    'cqlp': ('2', CQLP),
    'fully': ('1.0', ['--set', "relativ='fully'"]),
    'knock': ('1.0', ['--set', 'nonko=0']),
    'boot': ('2', ['--add', 'setup:bootcalc="method1"']),
    'iters': ('iter', ['--set', 'iy=60', '--set', 'jx=80']),
    'one': ('2', ['--add', 'setup0:lrz=1,lrzmax=1', '--add', 'setup:rya(1)=0.4']),    # one surface
    # f on 4 of 8 surfaces: the same as on these surfaces in a run that solves all 8
    'part': ('1.0', ['--add', 'setup0:lrz=4,lrzmax=8,lrindx(1)=1,3,5,8',
                     '--add', 'setup:rya(1)=.1,.2,.3,.4,.5,.6,.75,.9']),
    'restart': ('1.0', []),
    'miller': ('4', ['--add', 'eqsetup:eqsource="miller",eq_miller_rmag=90.,eq_miller_zmag=0.,'
                     'eq_miller_btor=5.e3,eq_miller_radmin=55.,eq_miller_cursign=1.,eq_miller_psimag=1.e7,'
                     'eq_miller_psilim=0.,eq_miller_psi_n=2.,eq_miller_psi_m=1.,eq_miller_deltaedge=0.3,'
                     'eq_miller_kappa=1.6,eq_miller_drr0=-0.1', '--add', 'rfsetup:urfmod="disabled"']),
}
# Runs with the same equations as a regression test, and how much more than the tolerances of its
# reference they may differ from it (0: not at all). On 2026-12-29 the largest differences were 2.9
# times the tolerance for it3dv (runaway_rate), 0.3 for otherlu, and 0.1 for itsol.
SAME = {'itsol': ('t2', 10), 'it3dv': ('t2', 10), 'otherlu': ('t3', 1), 'noplot': ('t3', 0)}


def run(name, a):
    case, extra = RUNS[name]
    extra = [x.replace('OTHER', 'lapack' if a.np else 'grid') for x in extra]       # see ainsetva
    t, d = time.time(), os.path.join(a.out, name)
    par = ['--exe', a.exe, '--np', str(a.np), '--timeout', str(a.timeout),
           '--mpirun', a.mpirun, '--threads', str(a.threads)]
    r = subprocess.run([sys.executable, RUN, *par, '--out', d, '--cases', case, *extra],
                       capture_output=True, text=True)
    ok = r.returncode == 0
    if name.startswith('plot') and ok:
        nc = [f for f in outputs(d) if not any(s in f for s in ('_krf', '_flux_', '_rdc.', 'drrdrout'))]
        r = subprocess.run([sys.executable, PLOT, os.path.join(d, nc[-1]), '-o', os.path.join(d, 'plots.pdf'),
                            '--steps', 'last', '--surfaces', '1'], capture_output=True, text=True)
        ok = r.returncode == 0
        if not ok:
            print(r.stderr[-1000:])
    if name == 'restart' and ok:            # second run starts from the .nc file of the first
        one, two = os.path.join(d, 'test1.0'), os.path.join(d, 'second')
        nc, = [f for f in os.listdir(one) if f.endswith('.nc')]
        os.makedirs(two, exist_ok=True)
        shutil.copy(os.path.join(one, nc), os.path.join(two, 'distrfunc.nc'))
        s = open(os.path.join(one, 'cqlinput'), encoding='latin-1').read()
        i = s.lower().index('&setup0') + 7
        with open(os.path.join(two, 'cqlinput'), 'w', encoding='latin-1') as f:
            f.write(s[:i] + '\n nlrestrt="ncdfdist",' + s[i:])
        cmd = (launcher(a) if a.np else []) + [a.exe]
        with open(os.path.join(two, 'log'), 'w') as f:
            r = subprocess.run(cmd, cwd=two, stdout=f, stderr=subprocess.STDOUT,
                               stdin=subprocess.DEVNULL, timeout=a.timeout)
        ok = r.returncode == 0 and 'END OF CQL3D' in open(os.path.join(two, 'log'), encoding='latin-1').read()
        os.remove(os.path.join(two, 'distrfunc.nc'))
    return name, ok, time.time() - t


def outputs(d):
    return sorted(os.path.relpath(os.path.join(p, f), d) for p, _, fs in os.walk(d) for f in fs
                  if f.endswith('.nc') and not os.path.islink(os.path.join(p, f)) and 'genray' not in f)


def known(d, names, top):
    """Check the runs in d that have a known result. Returns the number of runs that are wrong"""
    bad = done = 0
    for name in names:
        case, extra = RUNS[name]
        if not extra and name not in ('beam', 'restart') and os.path.isdir(os.path.join(d, name)):
            done += 1
            if check(os.path.join(d, name), REF, top, quiet=True):
                print(f'WRONG {name}: not the reference results')
                bad += 1
    with zipfile.ZipFile(REF) as z:
        limits = json.loads(z.read('tolerances.json'))
    for name, (other, factor) in SAME.items():
        one, two = os.path.join(d, name), os.path.join(d, other)
        if name not in names or not os.path.isdir(one):
            continue
        if not os.path.isdir(two):
            print(f'{name} is not checked, this needs the run {other}')
            continue
        done += 1
        off = []
        for f in files(two):
            a = variables(os.path.join(two, f))
            b = variables(os.path.join(one, f)) if os.path.exists(os.path.join(one, f)) else {}
            off += [(difference(a[k], b[k]) if k in b else float('inf'), k)
                    for k, t in limits[f].items() if t is not None and k in a
                    and not (k in b and difference(a[k], b[k]) <= factor*t)]
        if off:
            print(f'WRONG {name}: not the results of {other}: '
                  + ', '.join(f'{k} {e:.1e}' for e, k in sorted(off, reverse=True)[:top]))
            bad += 1
    print(f'{done} runs with a known result, {bad} wrong')
    return bad


def compare(new, old, top):
    """One line for each .nc file that is not identical; returns False if one is missing."""
    fine, same = True, 0
    for f in outputs(old):
        if not os.path.isdir(os.path.join(new, f.split(os.sep)[0])):
            continue
        if not os.path.exists(os.path.join(new, f)):
            print(f'MISSING {f}')
            fine = False
            continue
        a, b = variables(os.path.join(old, f)), variables(os.path.join(new, f))
        d = sorted(((difference(a[k], b[k]) if k in b else float('inf'), k) for k in a), reverse=True)
        d = [x for x in d if x[0] > 0]
        same += not d
        if d:
            print(f'{f.split(os.sep)[0]:8s} {os.path.basename(f)[-40:]:40s} {len(d):4d} differ: '
                  + ', '.join(f'{k} {e:.1e}' for e, k in d[:top]))
    print(f'{same} files identical')
    return fine


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--exe')
    p.add_argument('--out')
    p.add_argument('--np', type=int, default=0)
    p.add_argument('--threads', type=int, default=1, help='for each MPI rank')
    p.add_argument('--mpirun', default=default_mpirun(), help='for Intel MPI: mpirun, after setvars.sh')
    p.add_argument('--jobs', type=int, default=10, help='runs at the same time (times --np processes, times --threads)')
    p.add_argument('--timeout', type=float, default=150, help='seconds for each run')
    p.add_argument('--only', help='comma-separated names, default all: ' + ' '.join(RUNS))
    p.add_argument('--against', metavar='DIR')
    p.add_argument('--compare', metavar='DIR', help='only compare, do not run')
    p.add_argument('--top', type=int, default=3, help='variables to list per file')
    a = p.parse_args()
    ok, names = True, a.only.split(',') if a.only else list(RUNS)
    if not a.compare:
        a.exe, a.out = os.path.abspath(a.exe), os.path.abspath(a.out)
        os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
        os.environ['OMP_NUM_THREADS'] = str(a.threads)
        os.environ.setdefault('OMP_WAIT_POLICY', 'passive')   # several runs share the cores
        t = time.time()
        skip = [n for n in names if VARIANTS.get(RUNS[n][0], RUNS[n])[0] not in CASES]
        if skip:
            print('skipped, without input files: ' + ', '.join(skip))
        with cf.ThreadPoolExecutor(a.jobs) as ex:
            for name, good, wall in ex.map(lambda n: run(n, a), [n for n in names if n not in skip]):
                ok = ok and good
                if not good:
                    print(f'FAIL {name} ({wall:.0f} s)', flush=True)
        print(f'runs done in {time.time() - t:.0f} s, {"all ended" if ok else "SOME FAILED"}')
    ok = not known(a.compare or a.out, names, a.top) and ok
    if a.against:
        ok = compare(a.compare or a.out, a.against, a.top) and ok
    print('PASSED' if ok else 'FAILED')
    sys.exit(not ok)


if __name__ == '__main__':
    main()
