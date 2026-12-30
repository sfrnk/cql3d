#!/usr/bin/env python3
"""Data which threads would share by mistake: a check for the OpenMP loops.

  shared_writes.py [--roots a,b] [--all] [--where] [--saved]

Follows all calls from inside of parallel regions (or from the routines given
with --roots) and lists what these routines write that is not private to a
thread:
  - module variables that are not threadprivate, unless a subscript has the
    index of the surface (l_, lr_, ...; --all shows these too)
  - variables of the routine around an internal one, if the parallel region is there
  - saved local variables: "save", or a value given in the declaration
  - external routines for which it is not known which arguments they change

It works on text: a write through a pointer, or by an index such as ll that is
not the surface of the thread, is not judged. ACCEPT below lists the variables
that were looked at and are fine, with the reason.
Exit status 1 if anything is listed.
"""
import argparse, collections, glob, os, re, sys

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
SRC = os.path.join(REPO, 'src')
SURFACE = {'l_', 'lr_', 'indxlr_', 'ls_', 'indxls_', 'lspas_', 'lsl_', 'lcof_', 'ldj_', 'lfxsp_'}

# (routine or *, variable or module%*): why it is fine
FIRST = 'first call, in a critical section, or at n=0 before there are threads'
ADI = 'only for adimeth="enabled", for which tdchief uses one thread'
BATCH = 'a batch of rays belongs to one thread, and has its own arrays'
EACH = 'each thread has another surface or key'
BLOCK = 'each thread has another block'
ROWS = 'icsr and ieq_ give each surface its own range'
ACCEPT = {
    ('it3dslv', 'solver_m%*'): 'only for it3drv, outside of parallel regions; in its loop each surface has its own rows',
    ('impavnc0', 'f'): EACH, ('impvec', 'f'): EACH, ('bsl', 'bsl_s'): EACH, ('bsu', 'bsu_s'): EACH,
    ('luspfac', 'band'): EACH, ('setplane', 'urf_m%*'): EACH, ('sounorm', 'isounor'): FIRST,
    ('tmr_init', 'ktmr_rate'): 'constant', ('diagescl', 'vnorm2'): 'constant',
    ('tdtrvsou', 'velsou'): ADI, ('tdtrvtor3', 'f_vtor'): ADI,
    ('it3dput', 'it3dlu_m%*'): 'per surface; allocated in a critical section',
    ('it3dslv', 'it3dlu_m%*'): 'lunew, niter1 only for all surfaces together, lufresh per surface',
    ('it3dfac', 'it3dlu_m%*'): EACH,
    ('crsmesh', 'it3dcrs_mod%*'): 'once, by crsset outside of parallel regions',
    ('crsset', 'it3dcrs_mod%*'): 'in its loops per surface, else outside of parallel regions',
    ('crsmax', 'it3dcrs_mod%*'): EACH, ('crsblk', 'it3dcrs_mod%*'): EACH, ('crssol', 'it3dcrs_mod%*'): EACH,
    ('crsset', 'shp'): EACH, ('crssol', 'q'): EACH,
    ('tdtranspn', 'ar_csr'): ROWS, ('tdtranspn', 'jar_csr'): ROWS, ('tdtranspn', 'iar_csr'): ROWS,
    ('sourcee', 'nonso'): FIRST, ('sourceko', 'plot_m%*'): FIRST, ('sourceko', 'i0tran'): FIRST,
    ('sourceko', 'ifirst'): FIRST, ('fle', 'ifirst'): FIRST, ('fle', 'fle_mod%*'): FIRST, ('flealloc', 'plot_m%*'): FIRST,
    ('losstor', 'tauloss'): 'the default, the same from all threads',
    ('lossegy', 'gam1'): 'constant', ('lossegy', 'gam2'): 'constant', ('psif', 'itabl'): 'constant',
    ('soup', 'ifirst'): 'for each surface', ('soup', 'lrza'): 'parameter',
    ('it3dmat', 'q'): EACH, ('it3dpre', 'p'): EACH, ('it3dpre', 'q'): EACH, ('it3dvec', 'q'): BLOCK, ('it3dsum', 'p'): BLOCK, ('it3dsum', 'hb'): BLOCK,
    ('micxinil', 'fpcoef_m%*'): 'lss is the surface or scratch space of the thread',
    ('tdinlegw', 'dcofleg'): EACH,
    ('tdtrsweep', 'frn'): 'idx(i,l) is another pitch angle for each i',
    ('sigsetup', 'csv'): 'jsum depends on jv1, the index of the loop', ('tmr_report', 'buf'): 'index it is the thread',
    ('warn', 'error_m%*'): 'in a critical section',
    ('urfpass', 'pl'): BATCH, ('urfpass', 'pw'): BATCH, ('urfpass', 'nel'): BATCH, ('urfpass', 'lend'): BATCH,
    ('urfplans', 'pl'): BATCH, ('urfbatch', 'urf_m%*'): BATCH, ('urfbatch', 'urfel_m%*'): BATCH,
    ('urfelem', 'urfel_m%*'): 'each thread has another ray', ('coefsurf', 'urf_m%*'): EACH, ('coefsurf', 'urfpass_mod%*'): EACH,
    ('rawrows', 'urfpass_mod%*'): EACH, ('urfavg', 'urf_m%*'): EACH, ('wgtsurf', 'urfel_m%*'): EACH, ('wgtsecond', 'urfel_m%*'): EACH,
}
# (routine, called routine): why the call is not followed
IGNORE = {
    ('it3dslv', 'tdtranspn'): 'only for all surfaces together, outside of parallel regions',
}

# External routines: positions (from 1) of the arguments that they change
CHANGES = {
    'dcopy': [4], 'scopy': [4], 'ccopy': [4], 'daxpy': [5], 'dscal': [3], 'dswap': [2, 4],
    'dgemm': [12], 'dgemv': [10], 'dgbtrf': [5, 7, 8], 'dgbtrs': [8, 10], 'dgbmv': [12],
    'dgetrf': [3, 5, 6], 'dgetrs': [7, 9], 'dger': [8], 'dtrsm': [10],
    'cpu_time': [1], 'system_clock': [1, 2, 3], 'move_alloc': [1, 2], 'random_number': [1],
    'date_and_time': [1, 2, 3, 4], 'get_environment_variable': [2, 3, 4],
    'exit': [], 'pgend': [],
    'mpi_abort': [], 'txt': [], 'min': [], 'trim': [],      # in messages
    'zcunix': [], 'dvode': None, 'terp1': [], 'size': [], 'dble': [], 'sqrt': [], 'huge': [], 'merge': [], 'minval': [], 'maxval': [],
    'mpi_allgatherv': [], 'mpi_allreduce': [], 'mpi_irecv': [], 'mpi_isend': [], 'mpi_waitall': [],   # not from threads, see it3dlu
}
NAME = re.compile(r'[a-z_]\w*')
STRING = re.compile(r"'(?:[^']|'')*'|\"(?:[^\"]|\"\")*\"")
UNIT = re.compile(r'(?:(?:recursive|pure|elemental|integer|logical|real|complex|character)\s*(?:\([^)]*\))?\s*)*'
                  r'\b(subroutine|function|program|module)\s+(\w+)\s*(?:\(([^)]*)\))?')
TYPE = re.compile(r'(integer|real|logical|complex|character|double\s*precision|type\s*\(|class\s*\()')
KEYWORD = {'if', 'do', 'while', 'call', 'then', 'else', 'elseif', 'endif', 'end', 'enddo', 'write', 'read', 'print',
           'return', 'stop', 'go', 'goto', 'to', 'continue', 'cycle', 'exit', 'format', 'allocate', 'deallocate'}


def statements(path, strings=False):
    """(line number, statement in lower case without comments, and without strings if not wanted), and !$omp lines"""
    out, start, held = [], None, ''
    for num, line in enumerate(open(path, encoding='latin-1'), 1):
        line = line.rstrip('\n')
        omp = re.match(r'\s*!\$omp\b&?\s*(.*)', line, re.I)
        if omp:
            text = omp[1].split('!')[0].strip().lower()
            if out and out[-1][1].startswith('!$omp') and out[-1][1].endswith('&'):
                out[-1][1] = out[-1][1][:-1] + ' ' + text
            else:
                out.append([num, '!$omp ' + text])
            continue
        if strings:         # only cut the comment
            line = re.match(r"(?:'[^']*'|\"[^\"]*\"|[^!'\"]|['\"](?=[^'\"]*$))*", line)[0].strip()
        else:
            line = STRING.sub("''", line).split('!')[0].strip()
        if not line or line[0] == '#':
            continue
        if start is None:
            start = num
        if line[0] == '&':
            line = line[1:]
        if line.endswith('&'):
            held += line[:-1] + ' '
            continue
        for part in (held + line).lower().split(';'):
            if part.strip():
                out.append([start, re.sub(r'^\s*\d+\s+', '', part).strip()])
        start, held = None, ''
    return out


def split(text):
    """Split at commas outside of parentheses"""
    out, depth, cur = [], 0, ''
    for ch in text:
        depth += (ch in '([') - (ch in ')]')
        if ch == ',' and depth == 0:
            out.append(cur.strip())
            cur = ''
        else:
            cur += ch
    return out + [cur.strip()] if cur.strip() else out


def closing(text, pos):
    """Position of the parenthesis that closes the one at pos"""
    depth = 0
    for i in range(pos, len(text)):
        depth += (text[i] == '(') - (text[i] == ')')
        if depth == 0:
            return i
    return len(text) - 1


class Unit:
    def __init__(self, kind, name, args, path, line, parent):
        self.kind, self.name, self.args, self.path, self.line, self.parent = kind, name, args, path, line, parent
        self.vars, self.saved, self.private, self.uses = {}, {}, set(), []
        self.allsaved = False
        self.body, self.kids = [], []
        self.writes, self.calls, self.regions = [], [], []
        self.own = {}      # first line of a region: names which its threads have for themselves
        self.divided = {}  # first line of a region: indices of its loops that are divided over the threads


def declare(unit, num, text):
    """Read a declaration; False if the statement is none"""
    if re.match(r'(implicit|private|public|external|intrinsic|interface|contains|import)\b', text):
        return True
    m = re.match(r'use\s*(?:,\s*intrinsic\s*)?(?:::)?\s*(\w+)\s*(?:,\s*(only\s*:)?(.*))?$', text)
    if m:
        only = [re.sub(r'.*=>\s*', '', x).strip() for x in split(m[3] or '')] if m[2] else None
        unit.uses.append((m[1], only))
        return True
    m = re.match(r'!\$omp\s+threadprivate\s*\((.*)\)', text)
    if m:
        unit.private |= {x.strip() for x in m[1].split(',')}
        return True
    m = re.match(r'save\b\s*(?:::)?\s*(.*)', text)
    if m:
        if m[1]:
            unit.saved.update({x: num for x in NAME.findall(m[1])})
        else:
            unit.allsaved = True
        return True
    m = re.match(r'data\s+(.*)', text)
    if m and not re.match(r'data\s*(\(|=)', text):
        for x in re.findall(r'(?:^|,|/\s*,?)\s*\(*\s*([a-z_]\w*)(?=[^/]*/)', m[1]):
            unit.saved.setdefault(x, num)
        return True
    m = re.match(r'dimension\s+(.*)', text) or re.match(r'parameter\s*\((.*)\)', text)
    if m:
        return True
    if not TYPE.match(text) or re.match(r'type\s*(,.*)?(::)?\s*\w+$', text) or \
            re.match(r'\w+\s*(\([^=]*\))?\s*=[^>]', text) and '::' not in text:
        return False
    if '::' in text:
        attrs, items = text.split('::', 1)
    else:
        m = re.match(r'(?:double\s*precision|\w+)\s*(?:\*\s*\d+|\([^)]*\))?', text)
        attrs, items = text[:m.end()], text[m.end():]
    for item in split(items):
        m = re.match(r'([a-z_]\w*)\s*(\(.*?\))?', item)
        if not m:
            continue
        kind = 'parameter' if 'parameter' in attrs else 'external' if 'external' in attrs else \
            'array' if m[2] or 'dimension' in attrs else 'scalar'
        if 'allocatable' in attrs or 'pointer' in attrs:
            kind = 'allocatable'
        unit.vars[m[1]] = kind
        if kind != 'parameter' and (re.search(r'\bsave\b', attrs) or '=' in item[m.end():]):
            unit.saved[m[1]] = num
    return True


def parse(path):
    top, cur, interface, typedef = [], None, False, False
    for num, text in statements(path):
        if re.match(r'(abstract\s+)?interface\b', text):
            interface = True
        elif re.match(r'end\s*interface', text):
            interface = False
            continue
        if interface:
            continue
        if re.match(r'type\s*(,[^:]*)?(::)?\s*\w+$', text):
            typedef = True
            continue
        if re.match(r'end\s*type', text):
            typedef = False
            continue
        if typedef:
            continue
        m = UNIT.match(text)
        if m and not text.startswith('end') and '=' not in text[:m.end()]:
            new = Unit(m[1], m[2], [a.strip() for a in (m[3] or '').split(',') if a.strip()], path, num, cur)
            (cur.kids if cur else top).append(new)
            cur = new
            continue
        if re.match(r'end(\s*(subroutine|function|program|module)(\s+\w+)?)?$', text):
            cur = cur.parent if cur else None
            continue
        if cur is None:
            continue
        inc = re.match(r"include\s*''", text)
        if inc:
            continue
        if not declare(cur, num, text):
            cur.body.append((num, text))
    return top


def everything(units):
    for u in units:
        yield u
        yield from everything(u.kids)


def written(text):
    """Names which a statement gives a value, with their subscripts; and calls [(name, args)]"""
    out, calls = [], []
    m = re.match(r'(?:else\s*)?if\s*(?=\()', text)
    if m:
        end = closing(text, m.end())
        cond, text = text[m.end():end + 1], text[end + 1:].strip()
        calls += functions(cond)
        if text == 'then' or not text:
            return out, calls
    m = re.match(r'(?:\w+\s*:\s*)?do\s+(?:\d+\s*,?\s*)?([a-z_]\w*)\s*=(.*)', text)
    if m:
        return out + [(m[1], '')], calls + functions(m[2])
    if re.match(r'do\s+while', text):
        return out, calls + functions(text)
    m = re.match(r'call\s+(\w+)\s*(\(.*\))?$', text)
    if m:
        args = split(m[2][1:-1]) if m[2] else []
        return out, calls + [(m[1], args)] + [c for a in args for c in functions(a)]
    m = re.match(r'(allocate|deallocate|nullify)\s*\((.*)\)$', text)
    if m:
        for item in split(m[2]):
            if re.match(r'(source|mold)\s*=', item):
                continue
            k = re.match(r'(stat|errmsg)\s*=\s*(\w+)', item)
            out.append((k[2], '') if k else (NAME.match(item)[0], '(allocate)'))
        return out, calls
    m = re.match(r'read\s*(?=\()', text)
    if m:
        end = closing(text, m.end())
        for item in split(text[end + 1:]):
            k = re.match(r'\(*\s*([a-z_]\w*)\s*(\(.*)?', item)
            if k:
                out.append((k[1], k[2] or ''))
        return out + [(x, '') for x in re.findall(r'(?:iostat|nml)\s*=\s*(\w+)', text[:end])], calls
    m = re.match(r'([a-z_]\w*)\s*', text)
    if m and m[1] not in ('write', 'print', 'open', 'close', 'format', 'stop', 'go', 'goto', 'select', 'case'):
        pos, subs = m.end(), ''
        while pos < len(text) and text[pos] in '(%':
            if text[pos] == '(':
                end = closing(text, pos)
                subs += text[pos:end + 1]
                pos = end + 1
            else:
                k = re.match(r'%\s*\w+\s*', text[pos:])
                pos += k.end()
            while pos < len(text) and text[pos] == ' ':
                pos += 1
        if re.match(r'=>?[^=]', text[pos:] + ' '):
            out.append((m[1], subs))
            calls += functions(subs + text[pos + 1:])
    elif m:
        calls += functions(text)
    return out, calls


def functions(text):
    """name(arguments) in an expression: function calls, or arrays"""
    out = []
    for m in re.finditer(r'(?<![%\w])([a-z_]\w*)\s*\(', text):    # not a%b(c)
        if m[1] not in KEYWORD:
            out.append((m[1], split(text[m.end():closing(text, m.end() - 1)])))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--roots', help='comma-separated routines to start from, instead of the parallel regions')
    p.add_argument('--all', action='store_true', help='also variables written with a surface index')
    p.add_argument('--where', action='store_true', help='all places of each write')
    p.add_argument('--saved', action='store_true', help='only the saved local variables')
    p.add_argument('--tree', action='store_true', help='only the routines reached')
    a = p.parse_args()
    os.chdir(SRC)
    skip = {'mpi_none.f90', 'blas_system.f90'}
    tops = [u for f in sorted(glob.glob('*.f90')) if f not in skip for u in parse(f)]
    modules = {u.name: u for u in tops if u.kind == 'module'}
    routines = {}
    for u in everything(tops):
        if u.kind in ('subroutine', 'function'):
            routines.setdefault(u.name, u)

    def scope(u, name, seen=()):
        """module that has the variable, or None if local"""
        w = u
        while w:
            if w.kind != 'module' and (name in w.vars or name in w.args or name == w.name):
                return None
            for mod, only in w.uses:
                m = modules.get(mod)
                if m and name in m.vars and (only is None or name in only):
                    return m
            if w.kind == 'module' and name in w.vars:
                return w
            w = w.parent
        return None

    def host(u, name):
        """routine around u from which u takes the variable, or None"""
        w = u
        while w and w.kind != 'module':
            if name in w.vars or name in w.args or name == w.name:
                return w if w is not u else None
            if any(name in modules[m].vars and (only is None or name in only) for m, only in w.uses if m in modules):
                return None
            w = w.parent
        return None

    for u in everything(tops):
        waiting = 0
        for num, text in u.body:
            m = re.match(r'(?:\w+\s*:\s*)?do\s+([a-z_]\w*)\s*=', text)
            if m and waiting:
                u.divided[u.regions[-1][0]].add(m[1])
                waiting -= 1
            if text.startswith('!$omp'):
                if re.match(r'!\$omp\s+parallel\b', text):
                    u.regions.append([num, 10**9])
                    own = re.findall(r'(?:private|reduction|copyin)\s*\(([^)]*)\)', text)
                    u.own[num] = set(NAME.findall(' '.join(own).replace(':', ' ')))
                    u.divided[num] = set()
                elif re.match(r'!\$omp\s+end\s+parallel\b', text):
                    u.regions[-1][1] = num
                if re.match(r'!\$omp\s+(parallel\s+)?do\b', text) and u.regions:
                    m = re.search(r'collapse\s*\((\d)\)', text)
                    waiting = int(m[1]) if m else 1
                continue
            out, calls = written(text)
            u.writes += [(num, n, s) for n, s in out]
            local = lambda n: (n in u.vars and u.vars[n] != 'external') or scope(u, n) \
                or (host(u, n) and n not in routines)
            u.calls += [(num, n, x) for n, x in calls if (n in routines or n in CHANGES or text.startswith('call')
                                                         or 'call ' + n in text) and not local(n)]
    # Which dummy arguments does a routine change?
    changed = collections.defaultdict(set)
    for u in routines.values():
        changed[u.name] = {i for i, d in enumerate(u.args) if any(n == d for _, n, _ in u.writes)}
    while True:
        more = False
        for u in routines.values():
            for num, name, args in u.calls:
                hit = changed[name] if name in routines else {i - 1 for i in CHANGES.get(name) or []}
                for i in hit:
                    if i < len(args):
                        m = NAME.match(args[i])
                        if m and m[0] in u.args and u.args.index(m[0]) not in changed[u.name]:
                            changed[u.name].add(u.args.index(m[0]))
                            more = True
        if not more:
            break
    # Routines reached
    reached, todo = {}, []
    if a.roots:
        todo = [(r.strip(), 'given') for r in a.roots.lower().split(',')]
    else:
        for u in everything(tops):
            for first, last in u.regions:
                todo += [(n, f'{u.path}:{num}') for num, n, _ in u.calls if first <= num <= last]
    unknown = collections.defaultdict(set)
    while todo:
        name, by = todo.pop()
        if name in reached:
            continue
        u = routines.get(name)
        if u is None:
            if name not in CHANGES:
                unknown[name].add(by)
            continue
        reached[name] = by
        todo += [(n, u.name) for _, n, _ in u.calls if (name, n) not in IGNORE]
    if a.tree:
        print('\n'.join(f'{n:14s} {routines[n].path:18s} from {b}' for n, b in sorted(reached.items())))
        return 0

    def events(u):
        """Everything that a routine writes, itself or as argument of a call: line, name, subscripts, callee"""
        out = [(num, n, s, '') for num, n, s in u.writes]
        for num, callee, args in u.calls:
            hit = changed[callee] if callee in routines else {i - 1 for i in CHANGES.get(callee) or []}
            for i in hit:
                m = re.match(r'([a-z_]\w*)\s*(?:%\s*\w+)*\s*(\(.*\))?$', args[i]) if i < len(args) else None
                if m:
                    out.append((num, m[1], m[2] or '', f' by {callee}'))
        return out

    found = 0
    # Statements in the parallel regions themselves: an array element is not shared if a
    # subscript has the index of the divided loop.
    if not a.roots:
        for u in everything(tops):
            for first, last in u.regions:
                for num, n, s, by in events(u):
                    m = scope(u, n)
                    if first <= num <= last and n not in u.own[first] \
                            and not set(NAME.findall(s)) & (u.divided[first] | SURFACE) \
                            and not (m and n in m.private) and n not in u.private \
                            and not {(u.name, n), (u.name, m.name + '%*' if m else '')} & set(ACCEPT):
                        found += 1
                        print(f'{u.path}:{num}: {n}{s}{by} is shared by the threads')
    shared = collections.defaultdict(list)
    for name in sorted(reached):
        u = routines[name]
        for num, n, s, by in events(u):
            s += by
            m = scope(u, n)
            h = None if m else host(u, n)
            if h and h.name not in reached:         # else it is local to the thread, like h itself
                if (name, n) not in ACCEPT:
                    shared[(h.name, n)].append((name, num, s))
                continue
            if m is None or n in m.private or m.vars[n] in ('parameter', 'external'):
                continue
            if set(NAME.findall(s)) & SURFACE and not a.all:
                continue
            if {(name, n), ('*', n), (name, m.name + '%*')} & set(ACCEPT):
                continue
            shared[(m.name, n)].append((name, num, s))
    if not a.saved:
        for (mod, n), places in sorted(shared.items()):
            found += 1
            who = collections.OrderedDict((f'{r}:{num}{s if a.where else ""}', 1) for r, num, s in places)
            who = list(who)
            print(f'{mod + "%" + n:24s} {" ".join(who if a.where else who[:6])}{"" if a.where or len(who) < 7 else " ..."}')
    for name in sorted(reached):
        u = routines[name]
        names = set(u.saved)
        if u.allsaved:
            names |= {n for n, k in u.vars.items() if k not in ('parameter', 'external') and n not in u.args and n != name}
        names = {n for n in names if n not in u.private and u.vars.get(n) != 'parameter'
                 and (name, n) not in ACCEPT}
        if names:
            found += 1
            print(f'saved in {name} ({u.path}){" [all]" if u.allsaved else ""}: {" ".join(sorted(names))}')
    for n, by in sorted(unknown.items()):
        found += 1
        print(f'external {n}, called by {" ".join(sorted(by)[:5])}: add to CHANGES')
    print(f'{len(reached)} routines reached, {found} items')
    return 1 if found else 0


if __name__ == '__main__':
    sys.exit(main())
