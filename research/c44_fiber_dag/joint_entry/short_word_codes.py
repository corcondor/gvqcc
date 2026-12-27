"""Search the full span of zero-paid rewrites for physically small word changes."""
import argparse, json
from pathlib import Path
import numpy as np


def ones(x):
    while x:
        bit=x&-x
        yield bit.bit_length()-1
        x^=bit


def packed_table(rows):
    v=0
    for idx,word in enumerate(np.asarray(rows).ravel()):
        v|=int(word)<<(7*idx)
    return v


def basis(columns):
    piv={}
    for x,certificate in columns:
        while x:
            k=x.bit_length()-1
            if k not in piv:
                piv[k]=x,certificate;break
            y,c=piv[k];x^=y;certificate^=c
    return piv


def shortened(cols,allowed):
    elim={};short=[]
    for v,c in cols:
        x=v&~allowed
        while x:
            k=x.bit_length()-1
            if k not in elim:
                elim[k]=x,v,c;break
            y,d,b=elim[k];x^=y;v^=d;c^=b
        if not x and v:short.append((v,c))
    return list(basis(short).values())


def search(z,records):
    w=z['angle_words'];edges=z['tree_edges'];a=np.arange(len(w))
    # Symbolic zeros follow from exact sine/cosine quadrants and the tree schedule.
    live=np.zeros((len(w),76),dtype=bool);live[:,0]=True
    dead=np.zeros(w.shape,dtype=bool)
    for i,(l,r) in enumerate(edges):
        if np.any(live[:,r]):raise ValueError('expected a fresh child')
        dead[:,i]=~live[:,l]
        live[:,r]=live[:,l] & ((w[:,i]%64)!=0)
        live[:,l]&=(w[:,i]%64)!=32
    results=[]
    for g in range(9):
        start=76+127*g;stop=start+127
        cols=[]
        for ri,rec in enumerate(records):
            if rec['group']!=g:continue
            rows=np.array(rec['rows']);dw=w[rows]^rec['words']
            vec=sum(packed_table(r)<<(525*(row.item()-start)) for row,r in zip(rows,dw))
            cols.append((vec,1<<ri))
        gr=[]
        for top in range(1,6):
            mask=np.full((127,75),(1<<top)-1,dtype=int)
            for allow_dead in (False,True):
                if allow_dead:mask[dead[start:stop]]=127
                bs=shortened(cols,packed_table(mask))
                ranks=[len(bs)]
                ws=[]
                for v,c in bs:
                    edits=list(ones(v))
                    ws.append(dict(ops=len(list(ones(c))),weight=len(edits),number_words=len(set(i//7 for i in edits)),recipes=list(ones(c))))
                ws.sort(key=lambda d:d['weight'])
                gr.append(dict(low=top,allow_dead=allow_dead,dimension=len(bs),lightest=ws[:6]))
        results.append(gr);print(g,[r['dimension'] for r in gr],flush=True)
    return results


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('out',type=Path);p.add_argument('sources',type=Path,nargs='+');args=p.parse_args()
    z=np.load(args.parent);r=sum([json.loads(src.read_text()) for src in args.sources],[])
    args.out.write_text(json.dumps(search(z,r),indent=2)+'\n')
