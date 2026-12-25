#!/usr/bin/env python3
"""dfam_fasta.py <Dfam-curated_only.embl.gz> <out.fa> <out.tsv>: consensi with ">acc|name#class species" headers."""
import gzip,sys,re
from collections import Counter
o=open(sys.argv[2],'w'); c=Counter(); t=open(sys.argv[3],'w')
rec={}
seq=None
for l in gzip.open(sys.argv[1],'rt'):
    k=l[:2]
    if k=='ID': rec={'ac':l.split()[1].strip(';'),'os':'','oc':'','kw':'','nm':'','de':''}; seq=None
    elif k=='NM': rec['nm']=l[5:].strip()
    elif k=='DE': rec['de']+=l[5:].strip()+' '
    elif k=='KW': rec['kw']+=l[5:].strip()
    elif k=='OS': rec['os']+=l[5:].strip()+' '
    elif k=='OC': rec['oc']+=l[5:].strip()+' '
    elif k=='CC' and re.search(r'\b(Type|SubType):',l):
        m=re.search(r'\b(Type|SubType): *(\S*)',l); rec[m.group(1)]=m.group(2)
    elif k=='SQ': seq=[]
    elif k=='//':
        s=''.join(seq).upper(); kw=rec.get('Type','')+('/'+rec['SubType'] if rec.get('SubType') else '')
        o.write(f">{rec['ac']}|{rec['nm']}#{kw} {rec['os']}\n{s}\n")
        t.write('\t'.join([rec['ac'],rec['nm'],kw,str(len(s)),rec['os'],rec['oc'],rec['de']])+'\n')
        seq=None
    elif seq is not None: seq.append(re.sub(r'[^a-zA-Z]','',l))
