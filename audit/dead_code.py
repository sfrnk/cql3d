#!/usr/bin/env python3
"""Static dead-code scan of the compiled CQL3D sources.

  dead_code.py [--files]    --files adds the per-file commented-out line counts

Lists routines that cannot be reached from the main program, commented-out code
per file, source files no makefile in use compiles, and variables in the shared
include files that no compiled routine refers to. It works on text, for the
serial source plus the MPI blocks; a routine reached only through a branch that
never runs still counts as reachable here (see coverage.md for those).
"""
import glob, os, re, sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(REPO)
rd = lambda p: open(p, encoding='latin-1').read().replace('\r', '')
mk = rd('makefile_mpi.wsl_common')
src = [s for s in sorted(set(re.findall(r'\b([\w.]+\.f)\b', mk[mk.index('SOURCES'):]))) if os.path.exists(s)]


def strip(l):
    q, s = None, ''
    for ch in l:
        if q:
            q = None if ch == q else q
        elif ch in '\'"':
            q = ch
        elif ch == '!':
            break
        s += ch
    return s


def code(text):
    out = []
    for n, l in enumerate(text.split('\n'), 1):
        if not l.strip() or l[0] in 'cC*!dD' and not l[:6].strip().isdigit():
            continue
        s = strip(l)
        if len(s) > 5 and s[:5].strip() == '' and s[5] not in ' 0' and out:
            out[-1][1] += ' ' + s[6:]
        elif s.strip():
            out.append([n, s])
    return out


unit = re.compile(r'^\s*(?:(?:real|integer|logical|double\s*precision|complex|character)\s*(?:\*\s*\d+)?\s+)?'
                  r'(subroutine|function|program|entry|block\s*data)\s+(\w+)', re.I)
routines, body, owner = {}, {}, {}
blockdata = []       # never called, but they set initial values of common blocks
for f in src + ['mpi/mpins_par.f']:
    text = rd(f)
    cur = 'main_' if f == 'a_cqlp.f' else None
    if cur:
        routines[cur], body[cur], owner[cur] = (f, 1), [], cur
    for n, s in code(text):
        m = unit.match(s)
        if m and not re.match(r'\s*end\b', s, re.I):
            name = m.group(2).lower()
            if m.group(1).lower() == 'entry':
                routines[name], owner[name] = (f, n), cur
                body.setdefault(name, [])
                body[name].append((n, 'call ' + str(cur)))
                continue
            if m.group(1).lower() == 'program':
                name = 'main_'
            routines[name], owner[name] = (f, n), name
            body[name] = []
            cur = name
            if m.group(1).lower().startswith('block'):
                blockdata.append(name)
            continue
        if f == 'mpi/mpins_par.f' and cur is None:
            cur = 'mpi_blocks'
            routines[cur], owner[cur] = (f, 1), cur
            body.setdefault(cur, [])
        if cur and not re.match(r'\s*end\s*block', s, re.I):
            body[cur].append((n, s))
        if re.match(r'\s*end(\s*$|\s+(subroutine|function|block\s*data)\b)', s, re.I) and f != 'a_cqlp.f':
            cur = None

names = set(routines)
refs = {r: {w for _, s in b for w in re.findall(r'[a-z]\w*', re.sub(r"'[^']*'|\"[^\"]*\"", '', s).lower())
            if w in names and w != r} for r, b in body.items()}
seen, todo = set(), ['main_', 'mpi_blocks'] + blockdata
while todo:
    r = todo.pop()
    if r in seen or r not in refs:
        continue
    seen.add(r)
    todo += refs[r]
callers = {r: [q for q in refs if r in refs[q]] for r in names}
dead = sorted(names - seen, key=lambda r: routines[r])
size = {r: (body[r][-1][0] - routines[r][1] + 1 if body[r] else 0) for r in names}
print(f'{len(src)} compiled files, {len(names)} routines; {len(dead)} unreachable, {sum(size[r] for r in dead)} lines')
print('BLOCK DATA units, kept because they initialize common blocks: '
      + ', '.join(f'{r} ({routines[r][0]})' for r in blockdata))
for r in dead:
    print(f'  {routines[r][0]}:{routines[r][1]} {r} ({size[r]} lines)'
          + (f'; called only by unreachable {", ".join(callers[r])}' if callers[r] else ''))

pat = re.compile(r"^\s*(call\s+\w+|do\s+(\d+\s+)?\w+\s*=|enddo|end\s*do\b|endif|end\s*if\b|else\b|if\s*\(.*\)|go\s*to\s+\d+|"
                 r"\d+\s+(continue|format)|continue\s*$|write\s*\(|read\s*\(|print\s*\*|open\s*\(|close\s*\(|return\s*$|stop\b|"
                 r"[\w%]+\s*(\([^=]*\))?\s*=\s*[^=]|allocate|deallocate|include\s+'|common\s*/|dimension\s|real\*|integer\s|character)", re.I)
prose = re.compile(r'\b(the|is|are|was|this|that|when|should|which|for the|of the|because|note)\b', re.I)
tot, per = 0, {}
for f in src:
    k = 0
    for l in rd(f).split('\n'):
        if not l or l.startswith('CMPI'):
            continue
        if l[0] in 'cC*!':
            t = re.sub(r'^[cC*!]+(\w{2,4}\$\$|%OS|%os|\$\$\$|cc+|BH\d+:?|YuP(\[[^\]]*\])?:?|PTR\w*)?', '', l)
        elif l.strip().startswith('!'):
            t = l.strip()[1:]
        else:
            continue
        if pat.match(t) and not prose.search(t):
            k += 1
    per[f] = k
    tot += k
print(f'\nCommented-out code: about {tot} lines in {sum(v > 0 for v in per.values())} files; largest:')
top = sorted(per.items(), key=lambda x: -x[1])
print('  ' + ', '.join(f'{f} {k}' for f, k in (top if '--files' in sys.argv else top[:25]) if k))

allmk = [m for m in glob.glob('makefile*')]
used = {s for m in allmk for s in re.findall(r'\b([\w.]+\.f)\b', rd(m))}
tracked = os.popen('git ls-files').read().split('\n')
print('\nFortran files in no makefile:', ', '.join(f for f in tracked if f.endswith('.f') and '/' not in f and f not in used))
print('\nIn some makefile but not in the WSL ones:', ', '.join(sorted(s for s in used if s not in src)))
print('\nDated or backup copies:', ', '.join(f for f in tracked if '/' not in f and re.search(r'\.(f|h)[_.]|\.bak|_before|^original', f)))
inc = {h for f in src for h in re.findall(r"include\s+['\"]([\w./]+)['\"]", rd(f), re.I)}
inc |= {h for i in list(inc) if os.path.exists(i) for h in re.findall(r"include\s+['\"]([\w./]+)['\"]", rd(i), re.I)}
print('\nHeader files no compiled file includes:', ', '.join(f for f in tracked if f.endswith('.h') and '/' not in f and f not in inc))

words = set()
for f in src + ['mpi/mpins_par.f']:
    for _, s in code(rd(f)):
        words |= set(re.findall(r'[a-z]\w*', s.lower()))
for h in ('comm.h', 'name_decl.h', 'frcomm.h', 'frname_decl.h'):
    v = set()
    for _, s in code(rd(h)):
        m = re.match(r'\s*(common\s*/\s*\w*\s*/|real\*8|real\*4|real|integer\*?\d?|logical|character\*?\d*|complex\*16|dimension)(.*)', s, re.I)
        if m:
            t = re.sub(r'\([^()]*(\([^()]*\)[^()]*)*\)', '', m.group(2).replace('pointer', '').replace('::', ''))
            v |= {w.strip().lower() for w in re.split(r'[,/]', t) if re.match(r'^\s*[a-zA-Z]\w*\s*$', w)}
    un = sorted(w for w in v if w not in words and w not in ('pointer', 'dimension'))
    print(f'\n{h}: {len(un)} of {len(v)} declared names are used by no compiled routine:\n  ' + ', '.join(un))
