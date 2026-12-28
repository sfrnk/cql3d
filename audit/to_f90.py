#!/usr/bin/env python3
"""Convert fixed-form CQL3D source to free form.

  to_f90.py --out DIR FILE.f ... HEADER.h ...

Used in December 2026 to convert the whole code. Keep it to convert a new version
of a file from the original developers, so that it can be compared with ours.

- Comments, continuations, labels, and text after column 72 (which the compiler
  ignored; it becomes a comment).
- .eq. etc. become == etc. DO loops with a label end with END DO, and GO TO the end
  of the innermost loop becomes CYCLE. Blocks are indented by 2.
- Every line keeps its position, except for added END DO lines. With --marks, line
  markers are written, so that the compiler sees the old line numbers: then the
  compiled code has to be the same as that of the fixed-form file.
"""
import argparse, os, re, sys


class Line:
    """One line of the file. kind: 'c' comment or blank, 's' first line of a
    statement, 'x' continuation line. code excludes the comment."""
    def __init__(self, no, kind, label='', code='', comment='', gap=0, mpi=False):
        self.no, self.kind, self.label, self.code = no, kind, label, code
        self.comment, self.gap, self.mpi = comment, gap, mpi
        self.after = []             # lines to add after this one


def split_code(s, quote):
    """Code and comment of the text in columns 7 on. quote: string open from the line before."""
    for i, ch in enumerate(s):
        if quote:
            if ch == quote:
                quote = None
        elif ch in '\'"':
            quote = ch
        elif ch == '!':
            return s[:i], s[i:], None
    return s, '', quote


def read_fixed(text):
    lines, quote = [], None
    for no, l in enumerate(text.replace('\r', '').split('\n'), 1):
        if '\t' in l[:6] and l[:1] not in tuple('cC*!'):
            i = l.index('\t')
            l = l[:i] + ' '*(6 - i) + l[i+1:]
        if not l.strip():
            lines.append(Line(no, 'c'))
            continue
        if l[0] in 'cC*!':
            t = l[1:].rstrip()
            if l.startswith('CMPI'):
                lines.append(Line(no, 'c', comment='!' + t, mpi=True))
                continue
            if t[:1] == '$':
                t = ' ' + t         # not an OpenMP sentinel
            lines.append(Line(no, 'c', comment='!' + t))
            continue
        if l[:5].strip().startswith('!') or (l[:6].strip() == '' and l[6:].lstrip().startswith('!')
                                             and not (len(l) > 5 and l[5] not in ' 0')):
            t = l.expandtabs(4)
            lead = len(t) - len(t.lstrip())
            lines.append(Line(no, 'c', comment=t.strip(), gap=max(lead, 1)))
            continue
        cont = len(l) > 5 and l[5] not in ' 0' and l[:5].strip() == ''
        if not cont:
            quote = None
        body, past = l[6:72], l[72:]
        code, comment, q = split_code(body, quote if cont else None)
        if comment:
            comment += past
        elif q:
            code = code.ljust(66)   # the string goes on: blanks up to column 72 count
        elif past.strip():
            comment = past.strip() if past.strip()[0] == '!' else '! ' + past.strip()
        gap = len(code) - len(code.rstrip())
        x = Line(no, 'x' if cont else 's', '' if cont else l[:5].strip(), code if q else code.rstrip(),
                 comment.rstrip(), gap)
        x.open = q                  # string that continues on the next line
        quote = q
        lines.append(x)
    return lines


STR = re.compile(r"'[^']*'|\"[^\"]*\"")


def edit(code, f, quote=None):
    """Apply f to the parts of code that are not in strings."""
    out, buf, q = '', '', quote
    for ch in code:
        if q:
            out += ch
            if ch == q:
                q = None
        elif ch in '\'"':
            out += f(buf) + ch
            buf, q = '', ch
        else:
            buf += ch
    return out + (buf if q else f(buf))


OPS = {'eq': '==', 'ne': '/=', 'lt': '<', 'le': '<=', 'gt': '>', 'ge': '>='}


def operators(s):
    """New relational operators; blanks inside a token, which fixed form allows, removed."""
    s = re.sub(r'\.[ \t]*(and|or|not|eqv|neqv|true|false)[ \t]*\.', r'.\1.', s, flags=re.I)
    s = re.sub(r'/[ \t]+\)', '/)', re.sub(r'\([ \t]+/(?!/)', '(/', s))
    s = re.sub(r'\b(stop|print|return)$', r'\1 ', s, flags=re.I)
    return re.sub(r'[ \t]*\.[ \t]*(eq|ne|lt|le|gt|ge)[ \t]*\.[ \t]*',
                  lambda m: ' ' + OPS[m.group(1).lower()] + ' ', s, flags=re.I)


class Stmt:
    def __init__(self, first):
        self.lines = [first]

    @property
    def label(self):
        return self.lines[0].label

    @property
    def text(self):
        t = ''.join(x.code for x in self.lines)
        return re.sub(r'\s+', ' ', STR.sub(lambda m: m.group(0)[0]*2, t)).strip().lower()


UNIT = re.compile(r'^(?:(?:recursive|pure|elemental)\s+)*'
                  r'(?:(?:real|integer|logical|double ?precision|complex|character)\s*(?:\*\s*\d+|\([^)]*\))?\s+)?'
                  r'(subroutine|function|program|block ?data|module)\s+(\w+)')


def after_if(t):
    """The statement after IF (...), or None."""
    if not re.match(r'if ?\(', t):
        return None
    d = 0
    for i, ch in enumerate(t):
        d += (ch == '(') - (ch == ')')
        if ch == ')' and d == 0:
            return t[i+1:].strip()
    return None


def statements(lines):
    out = []
    for x in lines:
        if x.kind == 's':
            out.append(Stmt(x))
        elif x.kind == 'x' and out:
            out[-1].lines.append(x)
    return out


def is_end(t):
    return re.match(r'end ?(subroutine|function|program|block ?data|module)?( \w+)?$', t) and not re.match(
        r'end ?(if|do|select|where|interface|type|forall|associate|block$)', t)


def units(stmts):
    """Split the statements at END of program units (internal procedures stay inside)."""
    u, depth, seen = [], 0, False
    for s in stmts:
        u.append(s)
        t = s.text
        if re.match(r'interface\b', t):
            depth += 100
        if re.match(r'end ?interface', t):
            depth -= 100
        if depth >= 100:
            continue
        if t == 'contains':
            depth += 1
        elif UNIT.match(t) and not t.startswith('end') and depth >= 1:
            depth += 1
        elif is_end(t):
            if depth > 1:
                depth -= 1
            else:
                yield u
                u, depth = [], 0
    if u:
        yield u


LDO = re.compile(r'^do ?(\d+) ?,? ?(\w+ ?=.*|while ?\(.*)$')


def loops(unit):
    """DO with label -> END DO; GO TO the end of the innermost loop -> CYCLE."""
    where = {s.label: i for i, s in enumerate(unit) if s.label}
    stack, inside, ends = [], {}, {}
    for i, s in enumerate(unit):
        t = s.text
        inside[i] = list(stack)
        m = LDO.match(t)
        if m and m.group(1) in where and where[m.group(1)] > i:
            stack.append((m.group(1), i))
            ends.setdefault(m.group(1), []).append(i)
        elif re.match(r'(\w+ ?: ?)?do( |$)', t) and not m:
            stack.append(('', i))
        if re.match(r'end ?do\b', t) and stack:
            stack.pop()
        while s.label and stack and stack[-1][0] == s.label:
            stack.pop()
    refs = {}
    for i, s in enumerate(unit):
        t = after_if(s.text) or s.text
        for n in ends:
            if i != where[n] and re.search(r'\b%s\b' % n, re.sub(r'^do ?%s\b' % n, 'do', s.text)) and (
                    re.search(r'go ?to ?%s$' % n, t) or re.search(r'go ?to ?\([^)]*\b%s\b' % n, s.text)
                    or re.search(r'\b(err|end) ?= ?%s\b' % n, s.text) or re.search(r'assign ?%s\b' % n, s.text)
                    or re.search(r'\) ?\d+ ?, ?\d+( ?, ?\d+)?$', s.text)):
                refs.setdefault(n, []).append(i)
    for n, dos in ends.items():
        term, keep = unit[where[n]], False
        good = [i for i in refs.get(n, []) if re.search(r'go ?to ?%s$' % n, unit[i].text)
                and inside[i] and inside[i][-1][1] == dos[-1]]
        rest = [i for i in refs.get(n, []) if i not in good]
        if rest and (len(dos) > 1 or term.text != 'continue'):
            continue                # leave this loop as it is
        if term.text != 'continue' and good:
            continue                # the last statement would be skipped by CYCLE
        if rest:
            keep = True
        for i in good:
            x = unit[i].lines[-1]
            new = re.sub(r'(?i)go\s*to\s*%s\s*$' % n, 'cycle', x.code)
            if new == x.code:
                keep = True         # split over two lines
            x.code = new
        for i in dos:
            x = unit[i].lines[0]
            x.code = re.sub(r'(?i)^(\s*do)\s*%s\s*,?\s*' % n, r'\1 ', x.code)
        x = term.lines[-1]
        if term.text == 'continue' and not keep:
            term.lines[0].code = re.sub(r'(?i)continue', 'end do', term.lines[0].code)
            term.lines[0].label = ''
            x.after += ['end do']*(len(dos) - 1)
        else:
            if not keep:
                term.lines[0].label = ''
            x.after += ['end do']*len(dos)


def indent(unit, base=0):
    """Set .ind, the indentation of each statement, and that of added lines."""
    depth, waiting = base, []
    for s in unit:
        t, now = s.text, None
        m = LDO.match(t)
        body = after_if(t)
        if re.match(r'(else|case\b|contains$|elsewhere)', t) and '=' not in t.split('(')[0]:
            now = depth - 1
        elif re.match(r'end ?(if|do|select|where|interface|type|forall|associate)?\b', t) and not re.match(r'end ?\w* ?[=(]', t) \
                and not re.match(r'endfile', t):
            depth -= 1
        elif is_end(t):
            depth -= 1
        s.ind = max(0, depth if now is None else now)
        n = 0
        if s.label:
            while waiting and waiting[-1] == s.label:
                waiting.pop()
                n += 1
        for x in s.lines:
            k = 0
            for j in range(len(x.after)):
                k += 1
                x.after[j] = '  '*max(0, s.ind - (k if t.startswith('end do') else k)) + x.after[j].strip()
            depth -= k
        depth -= n
        if m:
            depth += 1
            waiting.append(m.group(1))
        elif body == 'then' or re.match(r'(\w+ ?: ?)?do( |$)', t) and not re.match(r'do\w* ?(\(.*\))? ?=', t) \
                or re.match(r'(\w+ ?: ?)?select ?case', t) or re.match(r'(abstract )?interface\b', t) \
                or re.match(r'type( ?,.*::)? ?\w+$', t) or UNIT.match(t) and not t.startswith('end'):
            depth += 1
        elif re.match(r'where ?\(', t) and re.match(r'where ?(\(.*\))$', t) and after_if('if' + t[5:]) == '':
            depth += 1
    return depth


def write_free(lines, stmts, name, marks):
    first = {id(s.lines[0]): s for s in stmts}
    member = {id(x): s for s in stmts for x in s.lines}
    out, expect, shift, ind = [], None, -6, 0

    def put(text, no):
        nonlocal expect
        if marks and no != expect:
            out.append(f'# {no} "{name}"')
        out.append(text.rstrip())
        expect = no + 1

    for k, x in enumerate(lines):
        if x.kind == 'c':
            if x.gap and x.comment:
                lead = x.gap + shift if x.gap >= 6 else 0
                put(' '*max(0, lead) + x.comment, x.no)
            else:
                put(x.comment, x.no)
            continue
        s = member.get(id(x))
        if id(x) in first:
            old = len(x.code) - len(x.code.lstrip())
            ind = 2*s.ind
            shift = ind - old - 6
            head = (x.label + ' ') if x.label else ''
            text = head + ' '*max(0, ind - len(head)) + x.code.lstrip()
            carry = None
        else:
            if carry:
                text = ' '*ind + '&' + x.code       # inside a string
            elif not x.code.strip():
                text = ''
            else:
                old = len(x.code) - len(x.code.lstrip())
                text = ' '*max(ind + 2, old + shift + 6) + x.code.lstrip()
        later = [y for y in s.lines[s.lines.index(x) + 1:] if y.code.strip()]
        if marks and s.text.startswith('format') and len(s.lines) > 1:
            # the compiler stores the text with its blanks: keep them, to compare
            code = x.code + ' '*x.gap if x.comment else x.code.ljust(66)
            text = (x.label + ' ' + code.lstrip() if id(x) in first else '&' + code)
            put(text + ('&' if later else ''), x.no)
            continue
        if x.open:
            text += '&'
        elif later and x.code.strip():
            text = text.rstrip() + ' &'
        carry = x.open
        if x.comment:
            text = (text + ' '*max(1, x.gap)) + x.comment if text.strip() else ' '*(ind + 2) + x.comment
        put(text, x.no)
        for a in x.after:
            put(a, x.no)
    while out and not out[-1].strip():
        out.pop()
    return out


def convert(text, name, marks=False, more=None):
    lines = read_fixed(text)
    stmts = statements(lines)
    for s in stmts:
        q = None
        for x in s.lines:
            x.code = edit(x.code, operators, q)
            q = x.open
    for u in units(stmts):
        loops(u)
        indent(u, 0)
    if more:
        more(lines, stmts)
    return '\n'.join(write_free(lines, stmts, name, marks)) + '\n'


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('files', nargs='+')
    p.add_argument('--out', required=True, help='directory for the new files')
    p.add_argument('--marks', action='store_true', help='write line markers, to compare the compiled code')
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    for f in a.files:
        base = os.path.basename(f)
        new = base[:-2] + '.f90' if base.endswith('.f') else base
        text = convert(open(f, encoding='latin-1').read(), base, a.marks)
        with open(os.path.join(a.out, new), 'w', encoding='latin-1') as g:
            g.write(text)


if __name__ == '__main__':
    main()
