"""Enumerate the two-low-bit entry code restricted to one or two active rows."""
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
from short_word_codes import ones, packed_table, shortened

def run(parent, files, out):
    w=np.load(parent)['angle_words']
    rec=[r for f in files for r in json.loads(f.read_text())]
    results=[]
    for g in range(9):
        start=76+127*g
        columns=[]
        for ri,r in enumerate(rec):
            if r['group']!=g:continue
            rows=np.array(r['rows'])
            vec=sum(packed_table(d)<<(525*(int(addr)-start)) for addr,d in zip(rows,w[rows]^r['words']))
            columns.append((vec,1<<ri))
        low=shortened(columns,packed_table(np.full((127,75),3)))
        # Isolate connected components first. Each raw basis vector is entirely
        # inside one component, so shortening decomposes as a direct sum.
        sets=[];components=[]
        for v,c in low:
            s={i//525 for i in ones(v)}
            touching=[j for j,q in enumerate(sets) if s&q]
            block=[(v,c)]
            for j in reversed(touching):s|=sets.pop(j);block+=components.pop(j)
            sets.append(s);components.append(block)
        choices={}
        for support,block in zip(sets,components):
            for n in (1,2):
                for rows in itertools.combinations(sorted(support),n):
                    mask=sum(((1<<525)-1)<<(525*i) for i in rows)
                    bs=shortened(block,mask)
                    variants=[(0,0)]
                    if len(bs)>16:raise ValueError('row subcode is too large')
                    for x,b in bs:variants += [(y^x,a^b) for y,a in variants]
                    for x,b in variants:
                        if x and (x not in choices or b.bit_count()<choices[x].bit_count()):choices[x]=b
        count=len(choices)
        for x,b in choices.items():
            addrs=sorted({i//525 for i in ones(x)})
            delta=np.zeros((len(addrs),75),dtype=w.dtype)
            for pos in ones(x):
                row,i=divmod(pos,525);col,bit=divmod(i,7);delta[addrs.index(row),col]^=1<<bit
            rows=[start+j for j in addrs]
            results.append(dict(group=g,rows=rows,words=(w[rows]^delta).tolist(),recipes=list(ones(b))))
        print(g,count,[len(s) for s in sets],flush=True)
    for i,entry in enumerate(results):
        entry.update(id=i,bank=-1)
    out.write_text(json.dumps(results,separators=(',',':')))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('parent',type=Path);p.add_argument('out',type=Path);p.add_argument('files',nargs='+',type=Path)
    a=p.parse_args();run(a.parent,a.files,a.out)
