"""Synthesize three correlated, cost-neutral control shifts on a C44 ANGLE bank.

The original targets' transported directions U,V,W satisfy U xor V xor W=0.
Search a common affine function available at all three sites. Its three
derivatives can be nonlocal individually, while the emitted output patch is
group-supported and agrees on the original forward and reverse endpoints.
"""
import argparse
import itertools
import json
import sys
from pathlib import Path

import numpy as np


def canon(rows):
    piv = {}
    for val, tag in rows:
        while val:
            h = val.bit_length() - 1
            if h not in piv:
                piv[h] = val, tag
                break
            x, t = piv[h]
            val ^= x
            tag ^= t
    return list(piv.values())


def shared(a, b, shift):
    piv = {}
    for val, tag in a:
        while val:
            h = val.bit_length()-1
            if h not in piv:
                piv[h] = (val, tag)
                break
            v, t = piv[h]
            val ^= v
            tag ^= t
    result = []
    for val, rawtag in b:
        r, tag = val, rawtag << shift
        while r:
            h = r.bit_length()-1
            if h not in piv:
                piv[h] = (r, tag)
                break
            v, t = piv[h]
            r ^= v
            tag ^= t
        else:
            at = tag & ((1 << shift)-1)
            # b rows carry physical-wire mask tags, not basis indices.
            if at:
                result.append(tag)
    return result


def restricted(forms, forbidden):
    piv, kernel = {}, []
    for full, tag in forms:
        rem = full & forbidden
        while rem:
            h = rem.bit_length()-1
            if h not in piv:
                piv[h] = (rem,full,tag)
                break
            r,v,t = piv[h]
            rem ^= r
            full ^= v
            tag ^= t
        else:
            if full:
                kernel.append((full,tag))
    return kernel


def decode(tag, state):
    acc=0
    while tag:
        bit=tag&-tag
        acc ^= state[bit.bit_length()-1]
        tag ^= bit
    return acc


def sites_for(c, word_start, word_end, n, initial, directions):
    m=(1<<n)-1
    dirs=directions(c)
    sites={i:u for u,indices in dirs.items() for i in indices}
    s=initial(c,word_start,n); t=initial(c,word_end,n); infos={}
    for i,(op,q,_,_) in enumerate(c["ops"]):
        if i in sites:
            p1,p2,_=q
            st=s+[m]
            # Same scalar at both endpoints, independently of old data words.
            forms=canon([(st[j],1<<j) for j in [*range(11),*range(46,129)]
                         if j not in q and (j==128 or s[j]==t[j])])
            af=(s[p1],s[p2],m^s[p1]^s[p2])
            ar=(t[p1],t[p2],m^t[p1]^t[p2])
            infos[sites[i]]=(i,q,st,forms,af,ar)
        for st in (s,t):
            if op==17: st[q[0]]^=m
            elif op==33: st[q[1]]^=st[q[0]]
            elif op==34: st[q[0]],st[q[1]]=st[q[1]],st[q[0]]
            elif op==49: st[q[2]]^=st[q[0]]&st[q[1]]
            elif op==80: st[q[0]]=0
    return infos


def scan(args):
    sys.path[:0]=[str(args.verifier),str(args.directions)]
    from verify_native_extended import parse,targets,initial
    from directions import products
    w=np.load(args.family/'submission.npz')['angle_words']
    n=len(w); mask=(1<<n)-1; target=targets(w); stats=[];records=[];seen=set()
    groups=[((1<<76)-1)]+[((1<<127)-1)<<(76+j*127) for j in range(9)]
    for k in args.banks:
        c=parse(args.family/f'angle_k_{k}.kmb')
        info=sites_for(c,target[k],target[k+1],n,initial,products)
        triples=[(a,b,a^b) for a,b in itertools.combinations(sorted(info),2) if a^b>b and a^b in info]
        counts=[0,0,0,0]
        for a,b,d in triples:
            x,y,z=[info[h] for h in (a,b,d)]
            pair=shared(x[3],y[3],129)
            pair=[(decode(tag&((1<<129)-1),x[2]),tag)for tag in pair]
            basis=shared(pair,z[3],258)
            forms=[(decode(tag&((1<<129)-1),x[2]),tag)for tag in basis]
            for typ in itertools.product(range(3),repeat=3):
                f,g,h=(site[4][u]for site,u in zip((x,y,z),typ))
                F,G,H=(site[5][u]for site,u in zip((x,y,z),typ))
                d1,d2=f^h,g^h
                diff=(d1^(F^H))|(d2^(G^H))
                outside_test=d1|d2
                for group,inside in enumerate(groups,-1):
                    bad=diff|(outside_test&(mask^inside))
                    kernel=restricted(forms,bad); counts[0]+=1
                    if not kernel:continue
                    candidates=kernel.copy()
                    if len(kernel)<=6:
                        candidates=[(0,0)]
                        for v,tag in kernel: candidates += [(u^v,t^tag)for u,t in candidates]
                    for v,tag in candidates:
                        row1=(d1&v);row2=(d2&v);active=row1|row2
                        if not active or active.bit_count()>args.weight: continue
                        counts[1]+=1
                        if not (v&f&~inside):continue
                        counts[2]+=1
                        # A genuinely nonlocal common contribution cancels among all three directions.
                        assert not active&~inside
                        key=(k,a,b,row1,row2)
                        if key in seen:continue
                        seen.add(key);changes=[]
                        for j,(site,tpe) in enumerate(zip((x,y,z),typ)):
                            control=(tag>>(129*j))&((1<<129)-1)
                            changes.append(dict(bank=k,index=site[0],wires=list(site[1]),da=control if tpe!=0 else 0,db=control if tpe!=1 else 0))
                        records.append(dict(bank=k,group=group,sites=changes,
                                            directions=[a,b,d],rows=[j for j in range(n)if active>>j&1],
                                            deltas=[(a if row1>>j&1 else 0)^(b if row2>>j&1 else 0)for j in range(n)if active>>j&1],
                                            canceled_outside=(v&f&~inside).bit_count()))
                        counts[3]+=1
        stats.append(dict(bank=k,sites=len(info),triples=len(triples),systems=counts[0],small=counts[1],nonlocal_small=counts[2],distinct=counts[3]))
        print(stats[-1],flush=True)
        args.output.write_text(json.dumps(dict(stats=stats,records=records),separators=(',',':')))
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for arg in ('family','verifier','directions','output'):ap.add_argument('--'+arg,type=Path,required=True)
    ap.add_argument('--weight',type=int,default=8);ap.add_argument('--banks',nargs='+',type=int,default=[14])
    scan(ap.parse_args())
