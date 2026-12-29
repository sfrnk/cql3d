#!/usr/bin/env python3
"""Places that do not handle errors and warnings through error_m.f90.

  error_sites.py [FILE ...]        default: all .f90 files

Lists, with what to use instead:
  - stop, pause, call exit, and the number-code routines that were removed
    (diagwrng and others): their messages were lost, or the exit status was 0
  - netCDF calls whose status is not looked at in the next statements
  - open of an existing file, and read of a namelist, without iostat
  - allocate with stat=, which hides an error and a second allocate
  - warnings and errors that are printed by write or print

It works on text. ACCEPT lists what was looked at and is fine, with the reason.
Use it on files of the original authors too, after to_f90.py: it shows what to
convert. Exit status 1 if anything is listed.
"""
import glob, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from shared_writes import SRC, STRING, statements

# (file, text in the statement): why it is fine
PLOT = 'a failed write of plot data is a warning, and attributes are not needed'
ACCEPT = {
    ('a_cqlp.f90', 'exit(0)'): 'normal end', ('a_cqlp.f90', 'stop'): 'normal end',
    ('mpi_m.f90', 'exit(1)'): 'mpi_stop', ('mpi_none.f90', 'exit(1)'): 'mpi_stop',
    ('timers_m.f90', 'error stop'): 'error_m uses this module',
    ('lu_grid.f90', 'error stop'): 'also built alone, in python/dev/bench',
    ('pltfile.f90', 'nf_'): PLOT, ('it3dlu.f90', 'resid*amp'): 'numbers of the iteration',
}
OLD = 'diagwrng|eqwrng|frwrong|tdwrng|urfwrong|wpwrng'
STOP = re.compile(r'(?:^|\)\s*)((?:error\s+)?stop\b(?!\s*=)|pause\b|call\s+(?:exit|abort|giveupus)\b|call\s+(?:' + OLD + r')\b)')
STATUS = re.compile(r'^(?:if\s*\(.*\)\s*)?(\w+)\s*=\s*nf_\w+\s*\(')
PRINTED = re.compile(r'\b(warn(ing)?|error|stopped|problem|cannot|failed)\b')
QUIET = re.compile(r'error *(=|\(accuracy\))|(relative|estimated|rms|max\w*) error')    # numbers, not messages


def groups():
    names = set()
    for p in glob.glob(os.path.join(SRC, '*_m.f90')):
        for _, s in statements(p):
            names |= set(re.findall(r'namelist\s*/\s*(\w+)', s))
    return names


def sites(path, lists):
    f = os.path.basename(path)
    if f == 'error_m.f90':
        return
    code = [(n, s) for n, s in statements(path, strings=True) if not s.startswith('!$omp')]
    for i, (num, text) in enumerate(code):
        s = STRING.sub("''", text)
        if any(f == g and part in s for g, part in ACCEPT):
            continue
        m = STOP.search(s)
        if m:
            yield num, 'run_error, or input_error for a mistake in cqlinput', text
        m = STATUS.match(s)
        if m:
            after = ' ; '.join(STRING.sub("''", t) for _, t in code[i+1:i+3])
            if not re.search(rf'\b(check_err|nc_check|nc_outcheck)\s*\(\s*{m[1]}\b|\bif\s*\(.*\b{m[1]}\b', after):
                yield num, 'check_err, nc_check, nc_var or nc_dim', text
        elif re.match(r'(call\s+)?nf_\w+\s*\(', s):
            yield num, 'a status and check_err', text
        if re.search(r'\bopen\s*\(', s) and 'iostat' not in s and not s.startswith('inquire'):
            st = re.search(r"\bstatus\s*=\s*['\"](\w+)", text)
            if not st or st[1] == 'old':
                yield num, 'open_old, or iostat= and run_error', text
        m = re.match(r'(?:if\s*\(.*\)\s*)?read\s*\(\s*[^,()]+,\s*(?:nml\s*=\s*)?(\w+)\s*[,)]', s)
        if m and m[1] in lists and 'iostat' not in s:
            yield num, 'iostat=, iomsg= and nml_check', text
        if re.search(r'\b(de)?allocate\s*\(.*\bstat\s*=', s):
            yield num, 'no stat=: the run then stops with file and line', text
        if re.match(r'(?:if\s*\(.*\)\s*)?(write|print)\b', s) or re.match(r'format\b', s):
            words = ' '.join(STRING.findall(text))
            if PRINTED.search(words) and not QUIET.search(words):
                yield num, 'warn, or run_error', text


def main():
    files = sys.argv[1:] or sorted(glob.glob(os.path.join(SRC, '*.f90')))
    lists, found = groups(), 0
    for path in files:
        for num, use, text in sites(path, lists):
            found += 1
            print(f'{os.path.basename(path)}:{num}: {text[:90]}\n    -> {use}')
    print(f'{len(files)} files, {found} items')
    return 1 if found else 0


if __name__ == '__main__':
    sys.exit(main())
