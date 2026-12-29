#!/usr/bin/env python3
"""Summarize gcov coverage of the serial code, per routine and per test.

  coverage.py GCNO_DIR GCDA_ROOT [--out FILE.json] [--list N]

GCNO_DIR is a serial build, best in a directory of its own (absolute paths):
  make -j8 -f makefile_gfortran64.Ubuntu OBJDIR=GCNO_DIR NAME=EXE \\
       OPTIMIZE="-O0 -g --coverage" LDSPECIAL=--coverage
GCDA_ROOT has one directory per test, filled by running each test with
GCOV_PREFIX=GCDA_ROOT/<test>, for example (one run after the other, or several at once)
  GCOV_PREFIX=GCDA_ROOT/t2 python3 audit/trial_runs.py --exe EXE --only t2 --out DIR
Only executable lines are counted.
"""
import argparse, collections, concurrent.futures, json, os, shutil, subprocess, tempfile

p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('gcno'); p.add_argument('root')
p.add_argument('--out'); p.add_argument('--list', type=int, default=60)
a = p.parse_args()
gcno = os.path.abspath(a.gcno)
tests = sorted(d for d in os.listdir(a.root) if os.path.isdir(os.path.join(a.root, d)))


def read(test):
    """{(file, routine): {line: count}} for one test"""
    src = os.path.join(a.root, test) + gcno
    res = collections.defaultdict(dict)
    with tempfile.TemporaryDirectory() as tmp:
        for f in os.listdir(src):
            shutil.copy(os.path.join(src, f), tmp)
        for f in os.listdir(gcno):
            if f.endswith('.gcno'):
                os.symlink(os.path.join(gcno, f), os.path.join(tmp, f))
        names = [f for f in os.listdir(tmp) if f.endswith('.gcda')]
        out = subprocess.run(['gcov', '--json-format', '--stdout'] + names, cwd=tmp,
                             capture_output=True, text=True).stdout
    for doc in filter(None, out.split('\n')):
        for fl in json.loads(doc)['files']:
            for ln in fl['lines']:
                fn = ln.get('function_name')
                if not fn:
                    continue
                key = (os.path.basename(fl['file']), fn.split('_MOD_')[-1].rstrip('_'))
                n = (fl['file'], ln['line_number'])
                res[key][n] = max(res[key].get(n, 0), ln['count'])
    return test, res


with concurrent.futures.ProcessPoolExecutor(min(len(tests), 8)) as ex:
    data = dict(ex.map(read, tests))
routines = {}
for t, res in data.items():
    for key, lines in res.items():
        r = routines.setdefault(key, {'lines': len(lines), 'hit': {}, 'union': set()})
        hit = {n for n, c in lines.items() if c}
        r['hit'][t] = len(hit); r['union'] |= hit
tot = sum(r['lines'] for r in routines.values()); cov = sum(len(r['union']) for r in routines.values())
print(f'{len(routines)} routines, {tot} executable lines, {cov} ({100*cov/tot:.0f}%) run by at least one of: {" ".join(tests)}')
never = [(k, r) for k, r in routines.items() if not r['union']]
print(f'{len(never)} routines ({sum(r["lines"] for _, r in never)} lines) never entered')
print('\nper test: lines run, and lines no other test runs')
for t in tests:
    own = sum(len({n for n, c in data[t][k].items() if c} -
                  {n for u in tests if u != t for n, c in data[u].get(k, {}).items() if c}) for k in data[t])
    print(f'  {t:6s} {sum(r["hit"].get(t, 0) for r in routines.values()):6d} {own:6d}')
print(f'\nroutines entered, most lines not run (first {a.list})')
part = sorted(((r['lines'] - len(r['union']), k, r) for k, r in routines.items() if r['union']), key=lambda x: -x[0])
for miss, k, r in part[:a.list]:
    print(f'  {k[0]:14s} {k[1]:24s} {miss:5d} of {r["lines"]:5d} lines not run')
if a.out:
    json.dump({f'{k[0]}:{k[1]}': {'lines': r['lines'], 'run': len(r['union']), 'hit': r['hit'],
                                  'notrun': sorted(f'{f}:{n}' for f, n in
                                                   {x for t in tests for x in data[t].get(k, {})} - r['union'])}
               for k, r in routines.items()}, open(a.out, 'w'))
