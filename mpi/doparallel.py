#!/usr/bin/python3
###########################################################################
## script for converting CQL3D files into parallel form
## usage: doparallel.py in.f out.f insertions.f
## files: patterns.mpi - strings for cleaning (like "write(*,*)")
## To let only rank 0 run a subroutine, put CMPIINSERT_IF_RANK_NE_0_RETURN in it.
## SF[08-2023] updated to python3 syntax
###########################################################################


import sys

inf = []  ## input lines
out = []  ## output lines

###########################################################################
## clearing all terminal outputs (inf->out)
###########################################################################

pat = [] ## pattern for cleaning
buf = [] ## buffer for continuation lines
strng = '' ## joined line

## clean single line 
def cleans(s):
    if s=='':
        return ''
    if s[0] in 'cC!':
        return ''
    state = 0
    r = s[:6]
    for c in s[6:]:
        if state==0:
            if c=='"':
                state = 1
            elif c=="'":
                state = 2
            elif c=='!':
                break
            else:
                r += c
        elif state==1:
            if c=='"':
                state = 0
        elif state==2:
            if c=="'":
                state = 0
    if s.strip()=='':
        return ''
    if len(r)<6:
        r += ' '*6
    return r

## saving buffer data into out list (c - prefix)
def printbuf(c=''):
    global buf, out
    if c!='' and buf[0][:6].strip()!='':
        ## it is labeled line and it should be commented, so we use new line
        ## with given label and CONTINUE instruction
        out.append(buf[0][:6]+'CONTINUE !***')
    for b in buf:
        if len(b)>0 and b[0] in 'cC':
            out.append(b)
        else:
            out.append(c+b)

## processing buffer data 
def procbuf():
    if buf==[]:
        return
    blankstr = ''
    s = blankstr.join(strng.split())
    for p in pat:
        if p in s:
            printbuf('CMPI :::')
            return
    printbuf()

## main cleaning module
def clean():
    global buf, strng, pat
    ## reading patterns for cleaning
    P = open('mpi/patterns.mpi','r').readlines()
    for p in P:
        pat.append(p.strip())
    ## start processing
    buf = []
    for s in inf:
        ss = cleans(s)
        if ss=='': ## empty or comment line
            buf.append(s)
        elif ss[5]!=' ': ## continuation line
            buf.append(s)
            strng += ss[6:]
            continue
        else: ## normal line
            procbuf()
            buf = [s]
            strng = ss
    procbuf()

###########################################################################
## inserting mpi instructons (out->inf)
###########################################################################

## main inserting module
def dompi():
    global out, inf
    ins = {}
    inf = []
    ## reading insertions
    L = open(sys.argv[3],'r').readlines()
    for l in L:
        if l[0]=='C':
            key = l.strip()
            ins[key] = []
        else:
            ins[key].append(l[:-1])
    ## searching and inserting 
    mode = ''
    for l in out:
        if mode=='replace':
            inf.append('CMPI :::'+l)
            mode = ''
            continue
        ll = l.strip()
        if l[0:4]=='CMPI' and ins.__contains__(ll):
            inf.append('CMPI >>>')
            for i in ins[ll]:
                inf.append(i)
            inf.append('CMPI <<<')
            if l[0:11]=='CMPIREPLACE':
                mode = 'replace'
            continue
        inf.append(l)

###########################################################################
## chief function
###########################################################################

def main():
    global inf, out

    ## reading input file into inf buffer
    f = open(sys.argv[1],'r',encoding='ISO 8859-1')
    s = f.readline()
    while s!='':
        inf.append(s.rstrip())
        #print(s)
        s = f.readline()
    f.close()
    
    ## doing parallelizing    
    clean() ## clear all outputs on terminal (write(*,*) and so on)
    dompi() ## inserting mpi instructions into code

    ## writing result
    f = open(sys.argv[2],'w')
    for s in inf:
        f.write(s+'\n')
    f.close()

## do all
main()
