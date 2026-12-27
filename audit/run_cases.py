#!/usr/bin/env python3
"""Run CQL3D regression cases in scratch directories.

Stages each case the way 00_Cql3d_Regression_Tests/tests.sh does, runs it, and
reports wall time and whether the run reached the normal end of the program.

  run_cases.py --exe PATH --out DIR [--np N] [--cases 1.0,2,3] [--jobs J]
               [--set iy=200 --set jx=300] [--mpirun "mpirun.openmpi"]

--np 0 (default) runs a serial executable. --jobs runs that many cases at once;
use --jobs 1 whenever the timing matters. --set edits namelist scalars.
For the Intel build, source setvars.sh first and pass --mpirun mpirun.
"""
import argparse, concurrent.futures, os, re, shutil, subprocess, sys, time, zipfile

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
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
DEFAULT = ['1.0', '1.1', '2', '3', '4', '5', '6', '7']
# Test 4 needs genray.nc from GENRAY's test10, which is not in this repo. The
# archived CQL3D output of test 4 holds every ray variable CQL3D reads, so it is
# used instead (delpwr in it has already been damped by that run).
TEST4_RAYS = 'test_results_201026/test4/MAST_test.0_krf001.nc'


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
    setup = text.lower().index('&setup\n')
    end = text.lower().index('&end', setup)     # the last value in a group wins
    return text[:end] + '\n'.join(lines).lstrip() + '\n ' + text[end:]


def run_case(name, a, settings):
    inputs, links = CASES[name]
    d = os.path.join(a.out, 'test' + name)
    if os.path.exists(d):
        shutil.rmtree(d)
    os.makedirs(d)
    for link, target in links.items():
        os.symlink(os.path.join(TESTS, target), os.path.join(d, link))
    for tables in ('adas_dir', 'ADPAK_data'):
        os.symlink(os.path.join(REPO, tables), os.path.join(d, tables))
    if name == '7':
        zipfile.ZipFile(os.path.join(TESTS, 'fpld_dsk_MST.zip')).extractall(d)
        os.symlink('fpld_dsk_MST', os.path.join(d, 'fpld_dsk'))
    if name == '4':
        with zipfile.ZipFile(os.path.join(TESTS, 'test_results_201026.zip')) as z:
            with open(os.path.join(d, 'genray_test4.nc'), 'wb') as f:
                f.write(z.read(TEST4_RAYS))
    cmd = [os.path.abspath(a.exe)]
    if a.np:
        cmd = a.mpirun.split() + ['-np', str(a.np)] + cmd
    ok, wall = True, 0.0
    for i, inp in enumerate(inputs):
        text = open(os.path.join(TESTS, inp), encoding='latin-1').read()
        with open(os.path.join(d, 'cqlinput'), 'w', encoding='latin-1') as f:
            text = set_scalars(text, settings)
            f.write(set_surfaces(text, a.lrz) if a.lrz else text)
        log = os.path.join(d, 'log' if len(inputs) == 1 else f'log{i + 1}')
        t = time.time()
        with open(log, 'w') as f:
            rc = subprocess.run(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT,
                                stdin=subprocess.DEVNULL).returncode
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
    p.add_argument('--mpirun', default='mpirun.openmpi')
    p.add_argument('--cases', default=','.join(DEFAULT))
    p.add_argument('--jobs', type=int, default=1)
    p.add_argument('--lrz', type=int, default=0,
                   help='number of flux surfaces, equally spaced (default: as in the test)')
    p.add_argument('--set', action='append', default=[], metavar='KEY=VALUE')
    a = p.parse_args()
    a.out = os.path.abspath(a.out)
    settings = dict(s.split('=', 1) for s in a.set)
    names = a.cases.split(',')
    bad = 0
    with concurrent.futures.ThreadPoolExecutor(a.jobs) as ex:
        for name, ok, wall in ex.map(lambda c: run_case(c, a, settings), names):
            print(f'test{name:4s} {"ok  " if ok else "FAIL"} {wall:8.2f} s', flush=True)
            bad += not ok
    sys.exit(bad != 0)


if __name__ == '__main__':
    main()
