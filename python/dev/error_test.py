#!/usr/bin/env python3
"""Runs that must stop with an error: checks that each one ends with a nonzero exit
status, prints its message once, and leaves no rank behind (about 20 s).

  error_test.py --exe exec/xcql3d_mpi --np 2 --threads 2 [--out DIR]
  error_test.py --exe exec/xcql3d_serial [--obj obj/serial]
  options: --only a,b   --obj DIR: also build and run python/dev/bench/error_ranks.f90 with
           these objects (an error on one rank and thread, on all, and warnings)

Each run is a regression case with a mistake put in. A new check of input files or
of the results can get a line in RUNS. Exit status 1 if a test fails.
"""
import argparse, concurrent.futures, glob, os, re, shutil, subprocess, sys, tempfile, time, warnings

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_cases as rc
from scipy.io import netcdf_file


def remove(name):
    def change(d):
        os.remove(os.path.join(d, name))
    return change


def cut(group):
    """Take a namelist group out of cqlinput"""
    def change(d):
        p = os.path.join(d, 'cqlinput')
        s = open(p, encoding='latin-1').read()
        s, n = re.subn(rf'^\s*&{group}\b.*?^\s*(&end|/)', '', s, flags=re.S | re.M | re.I)
        assert n == 1, group
        open(p, 'w', encoding='latin-1').write(s)
    return change


def reversed_field(d):
    """F of the eqdsk file negative, but for the last value: the toroidal flux is negative, and Btor is not"""
    p = os.path.join(d, 'eqdsk_freidberg_full_eps')
    lines = open(p).read().split('\n')
    os.remove(p)                                                      # a link to the repository
    i, left = 5, int(lines[0][52:56])
    while left > 0:
        v = [lines[i][16*m:16*m + 16] for m in range(min(5, left))]
        left -= len(v)
        lines[i] = ''.join(x if left == 0 and m == len(v) - 1 else f'{-float(x):16.9e}' for m, x in enumerate(v))
        i += 1
    open(p, 'w').write('\n'.join(lines))


def restart(without_f=False):
    """distrfunc.nc from the run 'first'; its variable f can get another name"""
    def change(d):
        nc, = [f for f in glob.glob(os.path.join(os.path.dirname(d), 'first', '*.nc'))]
        s = open(nc, 'rb').read()
        if without_f:
            f = b'\0\0\0\1f\0\0\0'      # length and name in the header
            assert f in s
            s = s.replace(f, f.replace(b'f', b'q'), 1)
        open(os.path.join(d, 'distrfunc.nc'), 'wb').write(s)
    return change


def steps_kept(d):
    """After an error in step 2 the .nc file must have the steps before it, and fill values for the others"""
    nc, = glob.glob(os.path.join(d, '*.nc'))
    warnings.simplefilter('ignore')
    v = netcdf_file(nc, 'r', mmap=False).variables
    t = v['time'].data
    return '' if 0 == t[0] < t[1] < 1e10 < t[2] and v['curr'].data[1].max() < 1e30 else f'the .nc file has times {t}'


NONE = lambda d: None
RESTART = 'setup0:nlrestrt="ncdfdist"'
# name: (regression case, settings as for --add, change in the directory, texts in the output, check afterwards)
RUNS = {
    'no_input': ('1.0', [], remove('cqlinput'), ['cannot open the file "cqlinput"']),
    'no_group': ('1.0', [], cut('setup0'), ['no &setup0 namelist']),
    'no_group2': ('1.0', [], cut('trsetup'), ['no namelist &trsetup']),
    'misspelled': ('1.0', ['setup:gmres_tl=1.d-3'], NONE, ['namelist &setup', 'gmres_tl']),
    # A file for an older version: all variables that were removed, in all groups
    'old_input': ('1.0', ['setup:rzset="enabled",machine="toroidal"', 'rfsetup:ech="enabled"',
                          'frsetup:beamon=1.'], NONE,
                  ['rzset was removed', 'ech was removed: use rftype(k)="ec"', 'removed: machine, beamon',
                   'update_cqlinput.py']),
    'old_beam': ('5', ['frsetup:iexcit=5,read_birth_pts="disabled",npskip=1'], NONE,
                 ['iexcit was removed', 'read_birth_pts was removed', 'removed: npskip', 'update_cqlinput.py']),
    'old_values': ('1.0', ['setup:lossmode(1)="frm_file",iprone="asdex"', 'eqsetup:eqsource="topeol"'], NONE,
                   ['lossmode="frm_file" (losses from a file) was removed', 'eqsource="topeol" should be "eqdsk"',
                    'iproti="asdex" was removed', '3 input error(s)']),
    'old_eq': ('5', ['setup:partner="bramb",kpress(1)="enabled"', 'eqsetup:bsign=-1.,eqdskalt="disabled"'], NONE,
               ['bsign was removed', 'eqdskalt was removed', 'removed: partner, kpress', 'update_cqlinput.py']),
    'old_lossfile': ('1.0', ['setup:lossfile(1)="./prompt_loss.txt"'], NONE,
                     ['removed: lossfile', 'update_cqlinput.py']),
    # F=R*B_phi negative and Btor positive is corrected, but not an F of both signs with this radius
    'reversed_field': ('2', ['setup:radcoord="sqtorflx"'], reversed_field,
                       ['the toroidal flux and Btor have different signs', 'sqpolflx']),
    'aperture': ('5', ['frsetup:ashape(2,1)="s-oval",multiply="enabled",multiplyn=0'], NONE,
                 ['ashape(2,1)="s-oval" is not known', 'multiply needs multiplyn', '2 input error(s)']),
    'three': ('1.0', ['setup:lbdry(1)="wrong",negyrg=9999', 'sousetup:nso=99'], NONE,
              ['lbdry(1)="wrong"', 'negyrg=9999', 'nso=99', '3 input error(s)']),
    'limit': ('1.0', ['setup:nmax=99'], NONE, ['nmax=99 must be from 0 to']),
    'no_eqdsk': ('2', [], remove('eqdsk_freidberg_full_eps'), ['cannot open', 'eqdsk_freidberg_full_eps']),
    'no_rays': ('5', [], remove('genrayfw_18rays.nc'), ['cannot open the ray data file "genrayfw_18rays.nc"']),
    'no_restart': ('1.0', [RESTART], NONE, ['cannot open distrfunc.nc']),
    'restart_mesh': ('1.0', [RESTART, 'setup:jx=150'], restart(), ['the restart file has another mesh']),
    'restart_no_f': ('1.0', [RESTART], restart(True), ['has no variable "f"']),
    'nan': ('1.0', ['setup:dtr1(1)=nan,nondtr1(1)=2,nstop=5', 'setup0:noplots="enabled1"'], NONE,
            ['step n=2'], steps_kept),
    'nan_density': ('1.0', ['setup:reden(1,0)=nan'], NONE, ['is not positive: NaN']),
}
MARK = '>>> CQL3D STOPPED WITH AN ERROR <<<'


def execute(cmd, d, a):
    t = time.time()
    try:
        r = subprocess.run(cmd, cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
                           timeout=a.timeout)
        code, out = r.returncode, r.stdout.decode('latin-1')
    except subprocess.TimeoutExpired as e:
        code, out = 'timeout', (e.stdout or b'').decode('latin-1')
    open(os.path.join(d, 'log'), 'w', encoding='latin-1').write(out)
    return code, out, time.time() - t


def stage(name, case, adds, change, a):
    """The files of a regression case, with a mistake"""
    d = os.path.join(a.out, name)
    os.makedirs(d)
    inputs, links = rc.CASES[case]
    rc.stage(links, d)
    os.symlink(os.path.join(rc.REPO, 'ADPAK_data'), os.path.join(d, 'ADPAK_data'))
    text = open(os.path.join(rc.TESTS, inputs[0]), encoding='latin-1').read()
    open(os.path.join(d, 'cqlinput'), 'w', encoding='latin-1').write(rc.add_settings(text, adds))
    change(d)
    return d


def judge(code, out, texts, marks=1):
    bad = [f'no "{t}"' for t in texts if t not in out]
    if code in (0, 'timeout'):
        bad.append(f'exit status {code}')
    if out.count(MARK) != marks:
        bad.append(f'{out.count(MARK)} error messages, not {marks}')
    if 'END OF CQL3D PROGRAM' in out or 'normal end' in out:
        bad.append('normal end')
    return bad


def one(name, a):
    case, adds, change, texts, *after = RUNS[name]
    d = stage(name, case, adds, change, a)
    code, out, wall = execute((rc.launcher(a) if a.np else []) + [a.exe], d, a)
    bad = judge(code, out, texts)
    for check in after:
        why = check(d)
        bad += [why] if why else []
    return name, bad, wall


def ranks(what, a):
    """python/dev/bench/error_ranks.f90"""
    d = os.path.join(a.out, 'ranks_' + what)
    os.makedirs(d)
    code, out, wall = execute((rc.launcher(a) if a.np else []) + [os.path.join(a.out, 'error_ranks'), what], d, a)
    if what == 'warn':
        bad = [] if code == 0 and 'normal end' in out else [f'exit status {code}']
        bad += [] if out.count('on the last rank') == (2 if a.np < 2 else 1) else ['warning of the last rank']
        bad += [] if out.count('i=') == 5 else ['a warning must be printed 5 times']
    else:
        bad = judge(code, out, {'one': ['only here'], 'all': ['everywhere'],
                                'input': ['first', 'second', '2 input error(s)']}[what])
    return 'ranks_' + what, bad, wall


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--exe', required=True)
    p.add_argument('--np', type=int, default=0)
    p.add_argument('--threads', type=int, default=1)
    p.add_argument('--mpirun', default='mpirun.openmpi')
    p.add_argument('--jobs', type=int, default=4)
    p.add_argument('--timeout', type=float, default=60, help='seconds for each run')
    p.add_argument('--only', help='comma-separated names')
    p.add_argument('--out', help='directory for the runs, which is kept (default: a temporary one)')
    p.add_argument('--obj', help='directory with the objects of the same build')
    p.add_argument('--fc', help='compiler for --obj (default: mpifort.openmpi, or gfortran without --np)')
    a = p.parse_args()
    os.environ['OMP_NUM_THREADS'] = str(a.threads)
    a.exe = os.path.abspath(a.exe)
    keep = a.out
    a.out = os.path.abspath(a.out) if a.out else tempfile.mkdtemp()
    if keep and os.path.exists(a.out):
        sys.exit(f'{a.out} exists already')
    names = a.only.split(',') if a.only else list(RUNS)
    failed = 0

    def report(name, bad, wall):
        print(f'{name:14s} {"FAILED: " + "; ".join(bad) if bad else "ok"} ({wall:.1f} s)', flush=True)
        return bool(bad)

    if any(n.startswith('restart') for n in names):       # a run that works, for the restart file
        d = stage('first', '1.0', [], NONE, a)
        code, out, wall = execute((rc.launcher(a) if a.np else []) + [a.exe], d, a)
        failed += report('first', [] if code == 0 and 'END OF CQL3D PROGRAM' in out else [f'exit status {code}'], wall)
    todo = [(one, n) for n in names]
    if a.obj:
        obj = os.path.abspath(a.obj)
        fc = a.fc or ('mpifort.openmpi' if a.np else 'gfortran')
        parts = [os.path.join(obj, m + '.o') for m in ('error_m', 'surf_m', 'param_m', 'threads_m', 'timers_m')]
        subprocess.run([fc, '-fdefault-real-8', '-fdefault-double-8', *(['-fopenmp'] if a.np else []), '-I' + obj,
                        '-J' + a.out, '-o', os.path.join(a.out, 'error_ranks'),
                        os.path.join(HERE, 'bench', 'error_ranks.f90'), *parts,
                        *glob.glob(os.path.join(obj, 'mpi_*.o')), '-lnetcdff'], check=True)
        todo += [(ranks, w) for w in ('one', 'all', 'input', 'warn')]
    with concurrent.futures.ThreadPoolExecutor(a.jobs) as ex:
        for r in ex.map(lambda t: t[0](t[1], a), todo):
            failed += report(*r)
    if not keep:
        shutil.rmtree(a.out)
    print('FAILED' if failed else 'PASSED')
    return 1 if failed else 0


if __name__ == '__main__':
    sys.exit(main())
