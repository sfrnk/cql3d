#!/usr/bin/env python3
"""Static dead-code scan of the compiled CQL3D sources.

  dead_code.py [--files]    --files adds the per-file commented-out line counts

Lists routines that cannot be reached from the main program, commented-out code
per file, source files that are not compiled, and variables of the data modules
that no routine refers to. It works on text. A routine reached only through a
branch that never runs still counts as reachable here (see coverage.md for those).
"""
import os, re, sys
from shared_writes import NAME, REPO, SRC, STRING, everything, parse, statements

os.chdir(SRC)
rd = lambda p: open(p, encoding='latin-1').read()
mk = rd(os.path.join(REPO, 'make', 'common.mk'))
used = set(re.findall(r'\b(\w+\.(?:f90|f))\b', mk))      # with the alternatives for BLAS, LU and MPI
src = sorted(f for f in used if os.path.exists(f))
f90 = [f for f in src if f.endswith('.f90')]

units = [u for f in f90 for u in everything(parse(f))]
for f in src:                                            # library files, not in modules
    if f.endswith('.f'):
        cur = None
        for num, line in enumerate(rd(f).split('\n'), 1):
            m = re.match(r'\s+(?:(?:real|integer|logical|double\s*precision|complex)\s*(?:\*\s*\d+)?\s+)?'
                         r'(subroutine|function|block\s*data)\s+(\w+)', line, re.I)
            if m:
                cur = type('Lib', (), dict(name=m[2].lower(), path=f, line=num, kind=m[1].lower(), body=[], uses=[]))
                units.append(cur)
            elif cur and line[:1] not in ('c', 'C', '*', '!'):
                cur.body.append((num, line.lower()))
code = [u for u in units if u.kind != 'module']
names = {u.name for u in code}
generic = {}                                             # interface txt: module procedure txt_i, ...
for f in f90:
    for m in re.finditer(r'^\s*interface\s+(\w+)\s*\n((?:\s*module procedure .*\n)+)', rd(f), re.I | re.M):
        generic[m[1].lower()] = set(NAME.findall(re.sub(r'module procedure', '', m[2].lower())))
refs = {}
for u in code:
    words = {w for _, s in u.body for w in NAME.findall(STRING.sub('', s))}
    words |= {p for w in words & set(generic) for p in generic[w]}
    refs.setdefault(u.name, set()).update((words & names) - {u.name})
seen, todo = set(), [u.name for u in code if u.kind == 'program' or u.kind.startswith('block')]
while todo:
    r = todo.pop()
    if r not in seen:
        seen.add(r)
        todo += refs[r]
dead = [u for u in code if u.name not in seen]
print(f'{len(src)} compiled files, {len(code)} routines; {len(dead)} unreachable')
for u in dead:
    callers = [q for q in refs if u.name in refs[q]]
    print(f'  {u.path}:{u.line} {u.name}' + (f'; called only by unreachable {", ".join(callers)}' if callers else ''))
print('BLOCK DATA, kept because it sets initial values: '
      + ', '.join(f'{u.name} ({u.path})' for u in code if u.kind.startswith('block')))

pat = re.compile(r"^\s*(call\s+\w+|do\s+(\d+\s+)?\w+\s*=|enddo|end\s*do\b|endif|end\s*if\b|else\b|if\s*\(.*\)|go\s*to\s+\d+|"
                 r"\d+\s+(continue|format)|continue\s*$|write\s*\(|read\s*\(|print\s*\*|open\s*\(|close\s*\(|return\s*$|stop\b|"
                 r"[\w%]+\s*(\([^=]*\))?\s*=\s*[^=]|allocate|deallocate|include\s+'|common\s*/|dimension\s|real\*|integer\s|character)", re.I)
prose = re.compile(r'\b(the|is|are|was|this|that|when|should|which|for the|of the|because|note)\b', re.I)
per = {}
for f in f90:
    lines = [l.strip().lstrip('!') for l in rd(f).split('\n') if l.strip().startswith('!') and not l.strip().startswith('!$')]
    per[f] = sum(1 for t in lines if pat.match(t) and not prose.search(t))
print(f'\nCommented-out code: about {sum(per.values())} lines in {sum(v > 0 for v in per.values())} files; largest:')
top = sorted(per.items(), key=lambda x: -x[1])
print('  ' + ', '.join(f'{f} {k}' for f, k in (top if '--files' in sys.argv else top[:25]) if k))

tracked = [f for f in os.popen('git ls-files').read().split('\n') if '/' not in f]
print('\nFortran files not compiled:', ', '.join(f for f in tracked if re.search(r'\.f(90)?$', f) and f not in used))
print('Dated or backup copies:', ', '.join(f for f in tracked if re.search(r'\.(f90|f|h)[_.]|\.bak|_before|^original', f)))
inc = {h for f in src for h in re.findall(r"include\s+['\"]([\w./]+)['\"]", rd(f), re.I)}
print('Header files no compiled file includes:', ', '.join(f for f in tracked if f.endswith('.h') and f not in inc))

words = {w for u in units for _, s in u.body for w in NAME.findall(s)}
for f in tracked:                                        # statement functions
    if f.endswith('.h') and f in inc:
        words |= {w for _, s in statements(f) for w in NAME.findall(s)}
for u in units:                                          # sizes in declarations
    if u.path.endswith('.f90'):
        for _, s in statements(u.path):
            if '::' in s:
                words |= set(NAME.findall(' '.join(re.findall(r'\(([^)]*)\)|=\s*(.*)', s) and
                                                   [x for t in re.findall(r'\(([^)]*)\)|=\s*(.*)', s) for x in t])))
print('\nVariables of data modules that no routine uses ("nml": in a namelist, kept so that old input files can be read):')
nml = {w for f in ('input_m.f90', 'fr_input_m.f90') for _, s in statements(f) if s.startswith('namelist') for w in NAME.findall(s)}
for u in units:
    if u.kind == 'module' and u.path.endswith('_m.f90'):
        un = sorted(v for v in u.vars if v not in words)
        if un:
            print(f'  {u.name}: ' + ', '.join(v + (' (nml)' if v in nml else '') for v in un))
