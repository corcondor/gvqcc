#!/usr/bin/env python3
"""Find simultaneous codimension-two relaxations by a syndrome incidence graph.

When every nonzero syndrome occurs on care, two changes cancel precisely
if the induced three-vertex syndrome sets are full isolated neighborhoods.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from care_syndrome import load_inputs,quot,drop,syndrome
def mutual(a,b):
    # Enumerate connected components of the bipartite incidence graph.
    # Changes cancel on care iff the activated sets form a union of entire components.
    pairs=np.unique((a.astype(np.uint64)<<32)|b)
    adj={}
    for z in map(int,pairs):
        i,j=z>>32,(z&0xffffffff)+2**32
        adj.setdefault(i,set()).add(j);adj.setdefault(j,set()).add(i)
    todo=set(adj)
    comps=[]
    while todo:
        work=[todo.pop()];A=[];B=[]
        while work:
            i=work.pop()
            (A if i<2**32 else B).append(i%(2**32))
            for v in adj[i]&todo:todo.remove(v);work.append(v)
        comps.append((set(A),set(B)))
    return pairs.size,comps
def match3(comps):
    # A nonzero 2D subspace has 3 nonzero elements and XOR equal to zero.
    poss=[(a,b) for a,b in comps if 0 not in a|b and 1<=len(a)<=3 and 1<=len(b)<=3]
    r=[]
    for s in range(1,4):
        for blocks in combinations(poss,s):
            a=set.union(*(x for x,_ in blocks));b=set.union(*(y for _,y in blocks))
            if len(a)==len(b)==3 and not np.bitwise_xor.reduce(list(a)) and not np.bitwise_xor.reduce(list(b)):
                r.append((sorted(a),sorted(b)))
    return len(poss),r
def main(args):
    p=json.loads(args.plan.read_text())
    q,*_=load_inputs(args.parent,args.ref,args.margin)
    B=list(map(quot,p['blocks']));S=[syndrome(q,b) for b in B];T=[]
    assert all(len(np.unique(z))==1<<len(b) for z,b in zip(S,B))
    for i,j in combinations(range(len(B)),2):
        e,c=mutual(S[i],S[j])
        small,m=match3(c)
        r=dict(pair=[i,j],edges=int(e),components=len(c),small_components=small,viable=m,max_left=max(len(a) for a,b in c),max_right=max(len(b) for a,b in c))
        T.append(r);print(r,flush=True)
    args.out.write_text(json.dumps(dict(margin=args.margin,care=len(q),pairs=T),indent=2)+'\n')
if __name__=='__main__':
    p=ArgumentParser()
    for n in ('parent','ref','plan','out'):p.add_argument('--'+n,type=Path,required=True)
    p.add_argument('--margin',type=int,default=1318992)
    main(p.parse_args())
