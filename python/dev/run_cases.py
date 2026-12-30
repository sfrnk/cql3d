#!/usr/bin/env python3
"""Run CQL3D regression cases in scratch directories.

Puts the input files of each case into a directory of its own, runs it, and
reports wall time and whether the run reached the normal end of the program.

  run_cases.py --exe PATH --out DIR [--np N] [--threads N] [--cases 1.0,2,3] [--jobs J]
               [--first] [--set iy=200 --set jx=300] [--mpirun "mpirun.openmpi"]

--np 0 (default) runs a serial executable. --jobs runs that many cases at once;
use --jobs 1 whenever the timing matters. --set edits namelist scalars.
For the Intel build, source setvars.sh first and pass --mpirun mpirun. In a Slurm job
without Open MPI (Perlmutter) srun is used, and each run gets cores of its own.
"""
import argparse, concurrent.futures, os, re, shutil, subprocess, sys, time, zipfile

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
MEM_GB = 12        # with srun: memory of a run, at least; the runs at the same time share the node
TESTS = os.path.join(REPO, '00_Cql3d_Regression_Tests')
EOVED = 'cqlinput_eoved_.16_multi-flux-surface'
TRANSP = 'cqlinput_w_transp_short_'

# case: (namelists run in sequence in one directory, {link name: file in TESTS})
CASES = {
    '1.0': ([EOVED + '_test1.0'], {}),
    '1.1': ([EOVED + '_test1.1'], {}),
    '2': (['cqlinput_freidberg_full_eps.3_short_w_sxr_201024'],
          {'eqdsk_freidberg_full_eps': 'eqdsk_freidberg_full_eps'}),
    '3': (['cqlinput_96143_one_ray.1_short_201024'],
          {'g096143.01440': 'g096143.01440', 'rayech': 'rayech_test3'}),
    '4': (['cqlinput_MAST-like_test.0'],
          {'eqdsk_MAST-like': 'eqdsk_MAST-like'}),     # ray file: see TEST4_RAYS
    '5': (['cqlinput_H0.short_mmsv8_adjust.4'],
          {'genrayfw_18rays.nc': 'genrayfw_18rays.nc', 'g122080.03100': 'g122080.03100'}),
    '6': ([EOVED + '0.2.11'], {}),
    '7': ([TRANSP + 'drrdrout', TRANSP + 'drrdrin', TRANSP + 'drrdrin_2X'],
          {'eqdsk_MST': 'eqdsk_MST', 'eqdsk': 'eqdsk_MST'}),
}
ITER = os.path.join(REPO, 'sample_data', 'iter_sn2')      # not in git
if os.path.isdir(ITER):
    # 300 x 600 x 60, two general species, RF diffusion from full-wave codes.
    # Needs about 4 GB with one rank, 9 GB with 10 ranks. The input of 2023 is converted by
    # iter_input.py. If only the large files are there, examples/iter/cqlinput, made from it, is used.
    ITER_INPUT = os.path.join(ITER, 'cqlinput')
    if not os.path.exists(ITER_INPUT):
        ITER_INPUT = os.path.join(REPO, 'examples', 'iter', 'cqlinput')
    CASES['iter'] = ([ITER_INPUT],
                     {f: os.path.join(ITER, f) for f in ('eqdsk', 'du0u0_input_1', 'du0u0_input_2')})
# NBI case. Its equilibrium g128742.00335 is not in the repo; another NSTX
# equilibrium can stand in to exercise the code (results are then not physical).
NSTX_EQDSK = [os.path.join(REPO, 'g128742.00335'),
              os.path.expanduser('~/codes/plasma_state/geq2ps/g104403.nstx')]
for eq in filter(os.path.exists, NSTX_EQDSK):
    CASES['beam'] = ([os.path.join(TESTS, 'cqlinput_nstx_freya')], {'g128742.00335': eq})
    break
# Iterative solver: a case above with other settings. The references were
# made with another solver (ilut, until c[422]), so gmres_tol is small.
# case: (case above, settings as for --set, settings as for --add)
VARIANTS = {
    # Radial diffusion and pinch, all surfaces solved at once
    '7i': ('7', {}, ['setup:soln_method="it3drv",gmres_tol=1.d-10']),
    # The same solver with RF, colmodl=3, soft X-rays, and electric field
    '3i': ('3', {'transp': "'enabled'"}, ['setup:soln_method="it3drv",gmres_tol=1.d-10']),
    # Beam, RF and two species
    '5i': ('5', {}, ['setup:soln_method="itsol",gmres_tol=1.d-10']),
    # The same with radial diffusion. No reference, so only run if asked for
    '5t': ('5', {'transp': "'enabled'", 'pinch': "'disabled'", 'difusr': '1.e4', 'dtr': '0.1'},
           ['setup:soln_method="it3drv",gmres_tol=1.d-7']),
}
# 1.1 is 1.0 with other time steps, and only run if asked for: test 6 reaches the steady state too
DEFAULT = ['1.0', '2', '3', '4', '5', '6', '7'] + sorted(set(VARIANTS) - {'5t'})
# Test 4 needs genray.nc from GENRAY's test10, which is not in this repo. The
# CQL3D output of test 4 of 2020 holds every ray variable CQL3D reads, so it is
# used instead (delpwr in it has already been damped by that run).
TEST4_RAYS = ('rays_test4.zip', 'MAST_test.0_krf001.nc')


def set_scalars(text, settings):
    for key, val in settings.items():
        pat = re.compile(r'^([^!\n]*?\b%s\s*=\s*)([^,!\n]+)' % re.escape(key), re.I | re.M)
        text, n = pat.subn(lambda m: m.group(1) + val + ' ', text)
        if n == 0:
            raise SystemExit(f'--set {key}: not in the namelist file')
    return text


def set_surfaces(text, n):
    """Use n equally spaced flux surfaces from rho = 0.01 to 0.975."""
    text = set_scalars(text, {'lrz': str(n)})
    rya = [0.01 + i*(0.975 - 0.01)/(n - 1) for i in range(n)]
    lines = [' rya(1)='] + ['  ' + ' '.join(f'{r:.8f}' for r in rya[i:i + 5])
                            for i in range(0, n, 5)]
    setup = re.search(r'^\s*&setup\s*$', text, re.I | re.M).end()
    end = setup + re.search(r'^\s*(&end|/)', text[setup:], re.I | re.M).start()
    return text[:end] + '\n' + '\n'.join(lines) + '\n' + text[end:]   # last value wins


def add_settings(text, extra):
    """Append GROUP:ASSIGNMENTS strings at the end of the namelist groups."""
    for item in extra:
        group, values = item.split(':', 1)
        start = re.search(r'^\s*&%s\s*$' % group, text, re.I | re.M).end()
        end = start + re.search(r'^\s*(&end|/)', text[start:], re.I | re.M).start()
        text = text[:end] + '\n ' + values + '\n' + text[end:]
    return text


def default_mpirun():
    """srun in a Slurm job without Open MPI, else Open MPI"""
    slurm = 'SLURM_JOB_ID' in os.environ and shutil.which('srun') and not shutil.which('mpirun.openmpi')
    return 'srun' if slurm else 'mpirun.openmpi'


def logical_cpus():
    """Logical CPUs of each core, which is what Slurm counts"""
    try:
        text = open('/sys/devices/system/cpu/cpu0/topology/thread_siblings_list').read()
    except OSError:
        return 1
    ends = [[int(x) for x in part.split('-')] for part in text.split(',')]
    return sum(e[-1] - e[0] + 1 for e in ends)


def launcher(a):
    """mpirun command. Open MPI ties one or two ranks to one core each, with all their threads.
    A plain "srun" gets the options that let several runs share a node, each on its own cores."""
    if a.mpirun == 'srun':
        cpus = a.threads*logical_cpus()
        return ['srun', '-N', '1', '-n', str(a.np), '-c', str(cpus), '--exact', '--cpu-bind=cores',
                f'--mem={max(MEM_GB, a.np*a.threads*2)}G']
    free = ['--bind-to', 'none'] if a.threads > 1 and 'openmpi' in a.mpirun and '--bind-to' not in a.mpirun else []
    return a.mpirun.split() + free + ['-n', str(a.np)]    # not -np, which srun does not know


def stage(links, d):
    """Put the input files into the run directory d. Copies, since urfwrray="enabled" writes to the
    ray file, and would change the original through a link. Only very large files are linked."""
    for link, target in links.items():
        source, path = os.path.join(TESTS, target), os.path.join(d, link)
        if os.path.exists(source) and os.path.getsize(source) < 2e7:
            shutil.copyfile(source, path)
        else:
            os.symlink(source, path)


def run_case(name, a, settings):
    base, sets, adds = VARIANTS.get(name, (name, {}, []))
    settings, adds = {**sets, **settings}, adds + a.add     # command line wins
    inputs, links = CASES[base]
    d = os.path.join(a.out, 'test' + name)
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(d)
    stage(links, d)
    os.symlink(os.path.join(REPO, 'ADPAK_data'), os.path.join(d, 'ADPAK_data'))
    if base == '7':
        zipfile.ZipFile(os.path.join(TESTS, 'fpld_dsk_MST.zip')).extractall(d)
        os.symlink('fpld_dsk_MST', os.path.join(d, 'fpld_dsk'))
    if base == '4':
        with zipfile.ZipFile(os.path.join(TESTS, TEST4_RAYS[0])) as z:
            with open(os.path.join(d, 'genray_test4.nc'), 'wb') as f:
                f.write(z.read(TEST4_RAYS[1]))
    cmd = [os.path.abspath(a.exe)]
    if a.np:
        cmd = launcher(a) + cmd
    ok, wall = True, 0.0
    for i, inp in enumerate(inputs[:1] if a.first else inputs):
        if base == 'iter':
            if inp.startswith(ITER):
                conv = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'iter_input.py')
                inp = os.path.join(d, 'cqlinput.converted')
                subprocess.run([sys.executable, '-I', conv, '--duplicates', CASES[base][0][i], inp],
                               check=True, stdout=subprocess.DEVNULL)
            else:
                settings = {'noplots': "'enabled1'", **settings}     # as iter_input.py does
        text = open(os.path.join(TESTS, inp), encoding='latin-1').read()
        with open(os.path.join(d, 'cqlinput'), 'w', encoding='latin-1') as f:
            text = add_settings(set_scalars(text, settings), adds)
            f.write(set_surfaces(text, a.lrz) if a.lrz else text)
        log = os.path.join(d, 'log' if len(inputs) == 1 else f'log{i + 1}')
        t = time.time()
        with open(log, 'w') as f:
            try:
                rc = subprocess.run(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT,
                                    stdin=subprocess.DEVNULL, timeout=a.timeout).returncode
            except subprocess.TimeoutExpired:
                rc = 'timeout'
        wall += time.time() - t
        ended = 'END OF CQL3D PROGRAM' in open(log, encoding='latin-1').read()
        ok = ok and rc == 0 and ended
        if not ok:
            break
    return name, ok, wall


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--exe', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--np', type=int, default=0)
    p.add_argument('--threads', type=int, default=1, help='for each MPI rank (OMP_NUM_THREADS)')
    p.add_argument('--mpirun', default=default_mpirun(), help='default here: %(default)s')
    p.add_argument('--cases', default=','.join(DEFAULT))
    p.add_argument('--jobs', type=int, default=1)
    p.add_argument('--timeout', type=float, default=900, help='seconds for each run')
    p.add_argument('--lrz', type=int, default=0,
                   help='number of flux surfaces, equally spaced (default: as in the test)')
    p.add_argument('--first', action='store_true', help='only the first of the runs of a case (test 7 has three)')
    p.add_argument('--add', action='append', default=[], metavar='GROUP:ASSIGNMENTS',
                   help='append namelist settings, e.g. setup:soln_method="itsol"')
    p.add_argument('--set', action='append', default=[], metavar='KEY=VALUE')
    a = p.parse_args()
    os.environ['OMP_NUM_THREADS'] = str(a.threads)
    a.out = os.path.abspath(a.out)
    settings = dict(s.split('=', 1) for s in a.set)
    names = a.cases.split(',')
    bad = 0
    with concurrent.futures.ThreadPoolExecutor(a.jobs) as ex:
        for name, ok, wall in ex.map(lambda c: run_case(c, a, settings), names):
            print(f'test{name:5s} {"ok  " if ok else "FAIL"} {wall:8.2f} s', flush=True)
            bad += not ok
    sys.exit(bad != 0)


if __name__ == '__main__':
    main()
