"""Try single-row pulses after a same-group row change of basis via a transposition.

Whole row exchanges can be undone by exchanging the group's coefficient rows.
The unchanged partner is an inexpensive necessary quotient check; only its
survivors need target-dependent gauges on both rows.
"""
from argparse import ArgumentParser
from collections import Counter,defaultdict
import json
from pathlib import Path
import numpy as np
from givens_gauge import gauge,graph,pack,reduce_basis
from orbit_span import BITS,FULL,elimination_add,solve,localized

def run(path,recipes,points,out):
    z=np.load(path)
    words=z['angle_words'];edges=z['tree_edges'];nodes=graph(edges)
    raw=[pack(w) for w in words]
    orbit=[gauge(w,edges,nodes) for w in words]
    indices=defaultdict(list)
    for c in json.loads(recipes.read_text()):indices[c['group']].append(c)
    by=defaultdict(list)
    for p in json.loads(points.read_text()):
        i=p['address'];w=words[i].copy()
        w[5*p['bank']+p['lane']:5*p['end']:5]^=1<<p['bit']
        by[i].append((p,pack(w),gauge(w,edges,nodes)))
    checkcounts=Counter();wins=[];groups=[]
    for g in range(9):
        start=76+127*g;stop=start+127;basis={};data=[];source=[]
        for rec in indices[g]:
            f=q=0
            for i,w in zip(rec['rows'],rec['words']):
                d=raw[i]^pack(w);s=BITS*(i-start)
                f|=d<<s;q|=reduce_basis(d,orbit[i])<<s
            if elimination_add(basis,f,0) is None:
                data.append((f,q));source.append(rec['id'])
        counts=Counter()
        for a in range(start,stop):
            for b in range(a+1,min(stop,16*(a//16+1))):
                if not by[a] and not by[b]:continue
                # First restrict to this 16-address block. An unchanged row
                # outside the block may still move anywhere in its sign orbit.
                block=a//16
                if a==start or 'last_block' not in locals() or last_block!=(g,block):
                    block_start=max(start,block*16);block_stop=min(stop,(block+1)*16)
                    blockrows=list(range(block_start,block_stop));blockbasis=localized(data,blockrows,start)
                    short=[];provenance=[]
                    for x,cert in blockbasis:
                        q=sum(reduce_basis((x>>(BITS*j))&FULL,orbit[i])<<(BITS*j) for j,i in enumerate(blockrows))
                        short.append((x,q));provenance.append(cert)
                    last_block=(g,block)
                local=localized(short,[a,b],block_start)
                seg=[[(x&FULL,x>>BITS,cert) for x,cert in local],
                     [(x>>BITS,x&FULL,cert) for x,cert in local]]
                for i,j,li in ((a,b,seg[0]),(b,a,seg[1])):
                    if not by[i]:continue
                    if not li:
                        # A zero raw local vector can still realize a target
                        # when its entire swapped pair is gauge-equivalent.
                        counts['zero_local_candidates']+=len(by[i])
                    p0=reduce_basis(raw[i]^raw[j],orbit[j]);basis1={}
                    reduced=[(reduce_basis(x,orbit[j]),y,c) for x,y,c in li]
                    for x,y,c in reduced:elimination_add(basis1,x,c)
                    if solve(basis1,p0) is None:
                        counts['partner_excluded']+=len(by[i]);continue
                    for p,w,gb in by[i]:
                        rhs=p0|(reduce_basis(raw[j]^w,gb)<<BITS);piv={}
                        for x,y,c in reduced:elimination_add(piv,x|(reduce_basis(y,gb)<<BITS),c)
                        witness=solve(piv,rhs)
                        if witness is None:counts['two_row_excluded']+=1;continue
                        cert=0
                        while witness:
                            zbit=witness&-witness;witness^=zbit;cert^=provenance[zbit.bit_length()-1]
                        ids=[v for k,v in enumerate(source) if cert>>k&1]
                        counts['matches']+=1;wins.append(dict(point=p,partner=j,recipes=ids))
        groups.append(dict(group=g,raw_rank=len(data),counts=dict(counts)))
        checkcounts.update(counts)
        out.write_text(json.dumps(dict(groups=groups,counts=dict(checkcounts),matches=wins),indent=2))
        print(g,dict(counts),flush=True)
if __name__=='__main__':
    p=ArgumentParser()
    for name in ['source','recipes','points','out']:p.add_argument(name,type=Path)
    a=p.parse_args();run(a.source,a.recipes,a.points,a.out)
