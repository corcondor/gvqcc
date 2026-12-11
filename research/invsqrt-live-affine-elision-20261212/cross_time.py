#!/usr/bin/env python3
"""Test 0/1/2/3 signal XORs across arbitrary times for fixed remaining angles."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np
from elide import PIN
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'invsqrt-early-carry-phase-20261212'))
from trace_kmb import km,replay,target,rotations,N

def main(parent,out):
    assert hashlib.sha256(parent.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(parent));ls=str(c).splitlines()
    sites={v[1] for v in rotations(ls)[:2]}
    a,*_=replay(c,ls,N,-1,sites)
    t,tol=target(N); r=(t-a).view(np.int64)
    receipt=dict(parent=PIN,inputs=N,raw_rotation_lines=sorted(sites),screens=[])
    for m in (18872157,0):
        l=r-tol+m;h=r+tol-m
        one=(l>0)|(h<0); alo=int(l[one].max());ahi=int(h[one].min())
        assert alo<=ahi
        zero=(l>ahi)|(h<alo); assert not (one&zero).any()
        rng=np.random.default_rng(713)
        forced=np.flatnonzero(zero|one)
        # Independent uniformly sampled forced examples, with both labels represented.
        ix=np.sort(np.r_[rng.choice(np.flatnonzero(one),192,replace=False),rng.choice(np.flatnonzero(zero),576,replace=False)])
        label=int.from_bytes(np.packbits(one[ix],bitorder='little'),'little')
        ones=(1<<len(ix))-1
        seen={0:None};matches=set(); origins={};cuts=0
        def cb(i,q,stack):
            nonlocal cuts
            if len(stack)!=1:return
            cuts+=1
            for j,b in enumerate(q):
                k=int.from_bytes(b,'little')
                k=min(k,k^ones)
                # Work modulo the constant column. This covers both polarities.
                if k in seen:continue
                seen[k]=(i,j)
                v=label^k;v=min(v,v^ones)
                if v in seen:matches.add(tuple(sorted((k,v))))
        replay(c,ls,len(ix),-1,[],set(),xs=ix+1,callback=cb)
        # Only the sample's functional classes are reported: if a class pair
        # exists there can be many physical representatives; do not infer a
        # full-space impossibility in that case.
        # Exact pair search for triples, using the same quotient by constants.
        keys=list(seen)
        triple_count=0; triple_examples=[]
        for j,a in enumerate(keys):
            v=label^a
            if v>(v^ones): v^=ones
            for k in range(j+1,len(keys)):
                b=keys[k];z=v^b
                if z>(z^ones): z^=ones
                if z in seen and z!=a and z!=b:
                    triple_count+=1
                    if len(triple_examples)<12:triple_examples.append([seen[a],seen[b],seen[z]])
        assert triple_count%3==0
        d=dict(xor_triple_signature_matches=triple_count//3,triple_examples=triple_examples,margin_ticks=m,eligible_cuts=cuts,total_forced_inputs=len(forced),sample_inputs=(ix+1).tolist(),
          distinct_signatures_mod_constant=len(seen),xor_pair_signature_matches=len(matches),
          examples=[[seen[a],seen[b]] for a,b in sorted(matches)[:32]],sample_has_no_solution=not matches and triple_count==0)
        print({k:v for k,v in d.items() if k!='sample_inputs'},flush=True);receipt['screens'].append(d)
    out.write_text(json.dumps(receipt,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True)
    args=p.parse_args();main(args.parent,args.out)
