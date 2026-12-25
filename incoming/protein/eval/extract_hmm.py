#!/usr/bin/env python3
"""extract_hmm.py <Pfam-A.hmm> <names.txt> <out.hmm>: copy the named profiles."""
import sys
want=set(open(sys.argv[2]).read().split()); out=open(sys.argv[3],'w'); buf=[];n=None
for l in open(sys.argv[1]):
    buf.append(l)
    if l.startswith('NAME'): n=l.split()[1]
    elif l[:2]=='//':
        if n in want: out.writelines(buf)
        buf=[]
