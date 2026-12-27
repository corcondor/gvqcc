"""Exact GF(2) membership of group-local five-word row transpositions.

A vector holds all 75 seven-bit words on each of 127 two-body addresses.
The groups have disjoint coordinates. Building the direct-sum basis group by
group therefore gives exactly the same answers as eliminating the entire table.
"""
import argparse
import hashlib
import itertools
import json
from pathlib import Path
import numpy as np
def pack(words):
    return sum(int(w) << (7*j) for j,w in enumerate(words))
def reduce(vec, proof, basis):
    while vec:
        pivot=vec.bit_length()-1
        if pivot not in basis:break
        x,y=basis[pivot];vec^=x;proof^=y
    return vec,proof
def run(parent,source_paths,output):
    z=np.load(parent);words=z['angle_words'];groups,rows,_=z['W'].shape;assert words.shape==(1219,75) and rows==127
    sources=[json.loads(p.read_text()) for p in source_paths]
    vectors=[];source_hashes=[]
    for j,(src,path) in enumerate(zip(sources,source_paths)):
        vs=[[]for _ in range(groups)];source_hashes.append(dict(name=path.as_posix(),sha256=hashlib.sha256(path.read_bytes()).hexdigest(),records=len(src)))
        for rec in src:
            g=rec['group'];start=76+rows*g;idx=np.asarray(rec['rows']);new=np.asarray(rec['words'])
            assert (idx>=start).all() and (idx<start+rows).all() and (new>=0).all() and (new<128).all()
            assert new.shape==(len(idx),75) and len(set(idx))==len(idx)
            dif=words[idx]^new
            assert np.count_nonzero(dif)==rec['changed_words'] and not np.any(dif[:,:5*rec['bank']])
            vs[g].append((sum(pack(line)<<(525*(int(i)-start))for i,line in zip(idx,dif)),(j,rec['id'])))
        vectors.append(vs)
    reports=[]
    selections=[[j]for j in range(len(sources))]+[list(range(len(sources)))]
    for sel in selections:
        counts=[];witnesses=[];boundary_rows=[]
        for g in range(groups):
            basis={};refs=[];orig=[];start=76+rows*g;stop=start+rows
            for j in sel:
                for vec,recipe in vectors[j][g]:
                    i=len(refs);refs.append(recipe);orig.append(vec)
                    x,y=reduce(vec,1<<i,basis)
                    if x:basis[x.bit_length()-1]=x,y
            assert all(reduce(x,0,basis)[0]==0 for x in orig)
            # Screen the necessary entry/exit transitions independently. Membership
            # here is weaker than matching the entire 75-word tape.
            transitions=[{} for _ in range(15)]
            for j in sel:
                for r in sources[j]:
                    if r['group']!=g:continue
                    loc=np.asarray(r['rows'])
                    tape=(np.asarray(r['words'])^words[loc]).reshape(len(loc),15,5)
                    diff=tape.copy();diff[:,1:]^=tape[:,:-1]
                    for k in range(15):
                        if not np.any(diff[:,k]):continue
                        val=sum(pack(line)<<(35*(int(i)-start)) for i,line in zip(loc,diff[:,k]))
                        rem,_=reduce(val,0,transitions[k])
                        if rem: transitions[k][rem.bit_length()-1]=rem,0
            entry_ok=exit_ok=both_ok=0
            tested=identity=matches=0
            for a in range(start,stop):
                for b in range(a+1,min(stop,16*(1+a//16))):
                    for k in range(15):
                        tested+=1
                        delta=pack(words[a,5*k:5*k+5]^words[b,5*k:5*k+5])<<(35*k)
                        if not delta:identity+=1;continue
                        pulse=(delta>>(35*k))
                        pulse=(pulse<<(35*(a-start)))^(pulse<<(35*(b-start)))
                        en=reduce(pulse,0,transitions[k])[0]==0
                        ex=k==14 or reduce(pulse,0,transitions[k+1])[0]==0
                        entry_ok+=en;exit_ok+=ex;both_ok+=en and ex
                        target=(delta<<(525*(a-start)))^(delta<<(525*(b-start)))
                        rem,mask=reduce(target,0,basis)
                        if rem:continue
                        ii=[t for t in range(len(refs)) if mask>>t&1]
                        check=0
                        for t in ii:check^=orig[t]
                        assert check==target
                        matches+=1;witnesses.append(dict(group=g,a=a,b=b,k=k,recipes=[refs[t] for t in ii]))
            boundary_rows.append(dict(group=g,entry_possible=entry_ok,exit_possible_or_terminal=exit_ok,both_independently_possible=both_ok))
            counts.append(dict(group=g,inputs=len(refs),rank=len(basis),tested=tested,identical=identity,nonidentity=tested-identity,matches=matches))
        reports.append(dict(sources=sel,groups=counts,totals={key:sum(c[key]for c in counts) for key in ['inputs','rank','tested','identical','nonidentity','matches']},witnesses=witnesses,boundary_projection=boundary_rows))
        print(sel,reports[-1]['totals'],flush=True)
    output.write_text(json.dumps(dict(parent_sha256=hashlib.sha256(parent.read_bytes()).hexdigest(),sources=source_hashes,results=reports),indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('output',type=Path);p.add_argument('sources',type=Path,nargs='+');a=p.parse_args();run(a.parent,a.sources,a.output)
