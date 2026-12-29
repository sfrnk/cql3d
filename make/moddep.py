"""Dependencies between Fortran files, for make: moddep.py OBJDIR FILES... > OBJDIR/depend.mk

An object depends on the objects of the modules that it uses, and on the files
that it includes. Called by make/common.mk."""
import os
import re
import sys

USE = re.compile(r'\s*use\s*(?:,\s*\w+\s*)?(?:::)?\s*(\w+)', re.I)
MODULE = re.compile(r'\s*module\s+(\w+)\s*(?:!.*)?$', re.I)
INCLUDE = re.compile(r"\s*include\s*['\"]([^'\"]+)", re.I)

objdir, files = sys.argv[1], sys.argv[2:]
home, uses, includes = {}, {}, {}
for name in files:
    obj = f'{objdir}/{os.path.splitext(os.path.basename(name))[0]}.o'
    uses[obj], includes[obj] = set(), set()
    with open(name, encoding='latin-1') as source:
        for line in source:
            if m := USE.match(line):
                uses[obj].add(m[1].lower())
            elif (m := MODULE.match(line)) and m[1].lower() != 'procedure':
                home[m[1].lower()] = obj
            elif m := INCLUDE.match(line):
                header = os.path.join(os.path.dirname(name), m[1])
                if os.path.exists(header):
                    includes[obj].add(header)
for obj in uses:
    need = {home[m] for m in uses[obj] if m in home} - {obj} | includes[obj]
    if need:
        print(f'{obj}: {" ".join(sorted(need))}')
