#!/usr/bin/env python3
"""Convert a cqlinput of an older version of CQL3D for CQL3D Turbo.

  python3 python/update_cqlinput.py OLD          show what would change
  python3 python/update_cqlinput.py OLD NEW      write the new file (NEW may be OLD)

145 namelist variables were removed on 2026-12-29: those that had no effect, those
with only one possible value, and those that another variable decides. This takes them
out, or sets what replaces them, and also takes out values that the old code ignored but
the new one uses (for example rya without rzset="enabled"). The results stay the same.
Comments and layout are kept. The first line of the new file is a mark that it is
converted; in a file with this mark, only variables that were removed later are taken out.
"""
import re
import sys

MARK = '! cqlinput for CQL3D Turbo (update_cqlinput.py)'
GROUPS = 'setup0 setup trsetup sousetup eqsetup rfsetup frsetup fsetup'.split()
LRZA = LSA = 128        # param_m.f90 (lrz=0 and ls=0 mean these)

# Removed without a replacement. nml_old in src/error_m.f90 has the same list.
UNUSED = set("""
    a1rf a2rf acoefne acoefte ampferr asor b00_mirror beamon betalm birth_pts_files btime call_ech
    call_fw call_lh constr contrmin droptol ds_tk epar eper eqmodel eseswtch esfac f3d_format fe_tk
    fionx fow fpsimodl gsla gslb hdepsmth i_orb_width ibcur ibcx iborb ibox ibslow ichkpnt ichmod
    ieqbrurf ilorent inubpat ioutime ishot itime itrapfi iuser iyoka izstrp kdene kdeni kdenz
    komodel kpress krad ksve ksvi ksvz lfil lmidpln lnwidth lossfile machine manymat mf
    model_dens_nd0 mstate nameb nbinject nbirth_pts nbirth_pts_files ncont ne_tk ngh ngl njte njti
    nkorfn nlotp2 nlotp3 nlotp4 nlwritf nmu nouthx npat npfi npskip nptsorb nrfstep1 nrfstep2 nrfzon
    nsteps_orb numby outorb partner plt3d pltend pltmag pltpowe pltrdc pltrst pltsig pltvflu pltview
    precond read_data_filenames relnub rfzone rmirror scm2 sellm1 sellm2 sem1 sem2 seppm1 seppm2
    special_calls src_nbi_e sthm1 szm1 szm2 timbplt veclnth vlfbes wrfe wrfi xdebug xprpmax ylower
    yreset yupper zmax
""".split())
REPLACED = set('lh ech fw lrzdiff lsdiff rzset scatmod pellet pellet_tstart iexcit read_birth_pts bsign eqdskalt'.split())
# The only value of a removed variable that worked: others stopped the run, or were reset
ONLY = {'machine': ('toroidal',), 'fow': ('disabled',), 'yreset': ('disabled',), 'eseswtch': ('disabled',),
        'precond': ('auto', 'lu'), 'lmidpln': ('1',), 'eqmodel': ('power',), 'fpsimodl': ('constant',),
        'model_dens_nd0': ('1',), 'f3d_format': ('ascii',), 'read_birth_pts': ('disabled',),
        'iborb': ('0',), 'ne_tk': ('0',), 'npskip': ('1',), 'eqdskalt': ('disabled',),
        'partner': ('disabled', 'bramb', 'lsc')}


def clean(text):
    """The text with comments, strings and all outside of the groups blanked, at the same positions.
    Contents of strings become 'q'. Also returns the groups: [(name, start, end)]."""
    out, groups = list(text), []
    i, name = 0, None
    while i < len(text):
        c = text[i]
        if c == '!':
            j = text.find('\n', i)
            j = len(text) if j < 0 else j
            out[i:j] = ' '*(j - i)
            i = j
            continue
        if c in '&$':
            word = re.match(r'\w*', text[i + 1:])[0].lower()
            if name is None and word in GROUPS:
                name, start = word, i + 1 + len(word)
                i = start
                continue
            if name is not None and word == 'end':
                groups.append((name, start, i))
                name = None
        elif name is None:
            if c != '\n':
                out[i] = ' '
        elif c in '\'"':
            j = text.find(c, i + 1)
            if j < 0:
                raise SystemExit(f'line {text.count(chr(10), 0, i) + 1}: a string without an end')
            out[i + 1:j] = [x if x == '\n' else 'q' for x in text[i + 1:j]]
            i = j
        elif c == '/':
            groups.append((name, start, i))
            name = None
        i += 1
    return ''.join(out), groups


class Item:
    """One assignment: name(index)=value, at text[start:end]"""
    def __init__(self, text, plain, name, index, start, value, end):
        end = value + len(plain[value:end].rstrip())
        self.name, self.index, self.start, self.end = name.lower(), index or '', start, end
        kept = ''.join(t for t, p in zip(text[value:end], plain[value:end]) if p != ' ' or t in ' \n')
        self.value = kept.strip().rstrip(',').strip()

    def words(self):
        """The values, without quotes; 3*'x' becomes three values"""
        out = []
        for n, q, s, w in re.findall(r'(?:(\d+)\*)?(?:([\'"])(.*?)\2|([^\s,\'"]+))', self.value, re.S):
            out += [(s if q else w).rstrip()]*int(n or 1)
        return out


def items(text):
    plain, groups = clean(text)
    found = []
    for _, start, end in groups:
        ms = list(re.finditer(r'([A-Za-z]\w*)\s*(\([^)]*\))?\s*=', plain[start:end]))
        for m, nxt in zip(ms, ms[1:] + [None]):
            stop = start + nxt.start() if nxt else end
            found.append(Item(text, plain, m[1], m[2], start + m.start(), start + m.end(), stop))
    return found


def last_value(its, name, default):
    """The last value of a scalar"""
    for it in reversed(its):
        if it.name == name and it.words():
            return it.words()[0]
    return default


def remove(its, change, log):
    """Take out what has no replacement"""
    given = {it.name for it in its}
    for name, good in ONLY.items():
        if name in given and last_value(its, name, good[0]) not in good:
            log.append(f'CHECK: {name}="{last_value(its, name, "")}" is not possible, the code uses "{good[0]}"')

    if 'iexcit' in given:
        log.append(f'iexcit={last_value(its, "iexcit", "0")} removed: the stopping of beams is now always from the '
                   'cross sections of Janev, with a factor for ionization in steps. Results change a little')

    if last_value(its, 'partner', '') == 'lsc':
        log.append('CHECK: partner="lsc" was removed. Rays from LSC have n_parallel with the other sign: do not use them')
    if last_value(its, 'eqsource', '') in ('tsc', 'topeol'):
        log.append(f'CHECK: eqsource="{last_value(its, "eqsource", "")}" was removed: the code stops')
    try:
        bsign = float(last_value(its, 'bsign', '1').lower().replace('d', 'e'))
    except ValueError:
        bsign = 1.
    if 'bsign' in given:
        log.append('bsign removed: the sign of Btor is now taken from the eqdsk file')
    if abs(bsign) != 1.:
        log.append(f'CHECK: bsign={bsign:g} multiplied a negative Btor of the eqdsk file by {abs(bsign):g}. Now the '
                   'field of the file is used as it is')
    for name in ('iprone', 'iprote', 'iproti'):
        if last_value(its, name, '') == 'asdex':
            log.append(f'CHECK: {name}="asdex" was removed: the code stops. Use "parabola" or "spline"')
    if any('frm_file' in it.words() for it in its if it.name == 'lossmode'):
        log.append('CHECK: lossmode="frm_file" (losses from a file) was removed, it never worked: the code stops')

    gone = [it for it in its if it.name in UNUSED | REPLACED and it not in change]
    change.update({it: '' for it in gone})
    rest = sorted({it.name for it in gone} - {'iexcit', 'bsign'})
    if rest:
        log.append('removed, no effect: ' + ', '.join(rest))


def apply(text, change):
    """Change or remove items. A line on which nothing is left goes, with its comment."""
    plain = clean(text)[0]
    keep, new = [True]*len(text), {}
    for it, t in change.items():
        keep[it.start:it.end] = [False]*(it.end - it.start)
        if t:
            new[it.start] = t + ','*text[it.start:it.end].endswith(',')
    out, pos = [], 0
    for line in text.splitlines(keepends=True):
        r = range(pos, pos + len(line))
        pos += len(line)
        if all(keep[i] for i in r):
            out.append(line)
            continue
        left = ''.join(plain[i] for i in r if keep[i]).strip()
        add = any(i in new for i in r)
        if not left and not add:
            # keep a comment line inside of a long value
            if not ''.join(plain[i] for i in r).strip():
                out.append(line)
            continue
        s, skip = '', False
        for i in r:
            if i in new:
                s, skip = s + new[i], False
            elif keep[i]:
                if not (skip and text[i] in ' \t'):
                    s, skip = s + text[i], False
            elif not add:
                skip = True
        out.append(s.rstrip() + '\n' if line.endswith('\n') else s)
    return ''.join(out)


def convert(text):
    """The new text, and a list of what was done"""
    log = []
    if MARK in text:    # only what was removed since then
        its, change = items(text), {}
        remove(its, change, log)
        return apply(text, change), ['converted before'] + (log or ['nothing to do'])

    # Very old files: two &setup groups, or &fsetup
    names = [(g, s) for g, s, _ in clean(text)[1]]
    if 'setup0' not in [g for g, _ in names]:
        first = [(g, s) for g, s in names if g in ('fsetup', 'setup')]
        if [g for g, _ in first] in (['fsetup', 'setup'], ['setup', 'setup']):
            g, s = first[0]
            text = text[:s - len(g)] + 'setup0' + text[s:]
            log.append(f'the first group &{g} is now &setup0')

    its = items(text)
    given = {it.name for it in its}
    change = {}             # item: new text, '' to remove it

    def value(name, default):
        return last_value(its, name, default)

    def number(name):
        try:
            return int(value(name, '0'))
        except ValueError:
            raise SystemExit(f'{name}={value(name, "")} is not an integer')

    def drop(*names, why=None):
        n = [it for it in its if it.name in names and change.get(it) is None]
        change.update({it: '' for it in n})
        gone = sorted({it.name for it in n}, key=names.index)
        if gone and why:
            log.append(f'{", ".join(gone)} removed: {why}')

    def replace(old, name, new, quote=True):
        """Set name=new where old was (its last assignment), and nowhere else"""
        drop(name)
        last = [it for it in its if it.name == old][-1]
        change[last] = f"{name}='{new}'" if quote else f'{name}={new}'
        log.append(f'{old} replaced by {change[last]}')

    # Surfaces, or points along the field line, without a solution
    for flag, some, all_, index, top in (('lrzdiff', 'lrz', 'lrzmax', 'lrindx', LRZA),
                                         ('lsdiff', 'ls', 'lsmax', 'lsindx', LSA)):
        on = value(flag, 'disabled') == 'enabled' and number(all_) > (number(some) or top)
        if on:
            log.append(f'{flag} removed: it is on, since {all_} > {some}')
        else:
            drop(all_, index, why=f'not used without {flag}="enabled"')
        if flag == 'lrzdiff':
            surfaces = number('lrzmax') if on else 1 if value('cqlpmod', '') == 'enabled' else number('lrz') or LRZA

    if value('rzset', 'disabled') != 'enabled':
        if surfaces > 1:
            drop('rya', why='it was ignored without rzset="enabled"')
    elif 'rya' not in given and surfaces > 1:
        log.append(f'CHECK: rzset="enabled" but rya is not given. The old mesh was rya(l)=(l-0.5)/{LRZA}, '
                   'the new one comes from rovera and rfacz')

    if value('scatmod', 'disabled') == 'disabled':
        drop('scatfrac', why='it was ignored without scatmod="enabled"')

    # Impurity pellet
    start = value('pellet_tstart', '0.d0')
    if value('pellet', 'disabled') == 'enabled':
        replace('pellet', 'imp_depos_method', 'pellet')
        drop('tstart_imp')
        if 'pellet_tstart' in given:
            replace('pellet_tstart', 'tstart_imp', start, quote=False)
    elif value('imp_depos_method', 'disabled') == 'pellet':
        drop('tstart_imp', why='a pellet used pellet_tstart')
        if 'pellet_tstart' in given:
            replace('pellet_tstart', 'tstart_imp', start, quote=False)

    # Wave types, in the order in which the old code read the ray files
    types = [(old, new) for old, new in (('ech', 'ec'), ('fw', 'fw'), ('lh', 'lh')) if value(old, 'disabled') == 'enabled']
    if types:
        drop('rftype')
        for k, (old, new) in enumerate(types, 1):
            replace(old, f'rftype({k})', new)
        if value('rfread', 'text') == 'text':
            drop('rffile', why='it was ignored for rfread="text"')
        if len(types) > 1:
            log.append('CHECK: more than one of ech, fw, lh. The wave types are now numbered in this order; see '
                       'that rffile, nharms, nharm1, nrfspecies and pwrscale have the same order')

    if value('nlwritf', 'disabled') != 'disabled' and value('netcdfshort', '') in ('longer_f', 'lngshrtf'):
        last = [it for it in its if it.name == 'netcdfshort'][-1]    # not in the group of nlwritf
        change[last] = "netcdfshort='disabled'"
        log.append('netcdfshort set to "disabled": nlwritf, for a restart, did this')

    remove(its, change, log)
    return MARK + '\n' + apply(text, change), log


def main():
    if len(sys.argv) not in (2, 3) or sys.argv[1].startswith('-'):
        raise SystemExit(__doc__)
    with open(sys.argv[1], encoding='latin-1', newline='') as f:
        text = f.read().replace('\r\n', '\n')
    new, log = convert(text)
    print(f'{sys.argv[1]}:')
    for line in log or ['no old variables']:
        print('  ' + line)
    if len(sys.argv) == 3:
        with open(sys.argv[2], 'w', encoding='latin-1', newline='') as f:
            f.write(new)


if __name__ == '__main__':
    main()
