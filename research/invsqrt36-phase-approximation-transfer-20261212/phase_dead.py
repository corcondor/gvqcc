#!/usr/bin/env python3
"""Iterative elimination of scratch-only measured cones with phase-only consumers."""
import argparse,collections,hashlib,json,inspect
from pathlib import Path
import numpy as np
import trace_kmb as eng
from trace_kmb import km,replay,N,rotations

def plan(ls):
    use=collections.defaultdict(list); guards=[]; dep=0
    for i,l in enumerate(ls):
        op,*a=l.split()
        if op=='PUSH_CONDITION':dep+=1
        guards.append(dep)
        if op=='POP_CONDITION':dep-=1
        for b in a:
            if b.startswith('b') and b[1:].isdigit():use[int(b[1:])].append(i)
    seq=collections.defaultdict(list); live=[True]*22+[False]*14; D=[]
    for i,l in enumerate(ls):
        op,*a=l.split();q=[int(s[1:]) for s in a if s.startswith('q')]
        if op=='HMR':
            t=q[0];b=int(a[1][1:])
            if t>=22 and not guards[i] and 'if' not in a and not live[t]:
                uses=[j for j in use[b] if j!=i]
                ok=all(not guards[j] and ls[j].split(' if ')[-1]==f'b{b}' and ls[j].split()[0] in ('Z','CZ','CCZ','NEG') for j in uses)
                if ok and any(ls[j].startswith('CCX') for j in seq[t]):
                    D.append(dict(at=i,t=t,coin=b,gates=seq[t].copy(),corrections=uses))
            # When reset is conditional, the pre-reset state can survive.
            if not guards[i] and 'if' not in a:
                seq[t].clear();live[t]=(t<22)
            else:live[t]=True
        elif op in ('X','CX','CCX'):
            seq[q[-1]].append(i)
            for t in q[:-1]:live[t]=True
        else:
            for t in q:live[t]=True
    return D
def main(a):
    c=km.Circuit.from_file(str(a.parent));ls=str(c).splitlines();out=a.out;out.mkdir(exist_ok=True,parents=True)
    old=ls.copy(); steps=[]; physical=0
    for turn in range(10):
        D=plan(ls);c0=km.Circuit('\n'.join(ls)+'\n')
        # Evaluate each coin coefficient on every legal input under several trajectories.
        Q={}; snap=collections.defaultdict(list)
        for j,p in enumerate(D):
            snap[p['at']].append((j,None))
            for k in p['corrections']:snap[k].append((j,[int(s[1:]) for s in ls[k].split() if s.startswith('q')]))
        if not D:break
        candidates=set(range(len(D)))
        for seed in (-1,17,31,111):
            d={}
            def cb(i,q,st):
                for j,w in snap[i]:
                    if j not in candidates:continue
                    if w is None:v=q[D[j]['t']]
                    else:
                        v=st[0].copy()
                        for x in w:v &= q[x]
                    d[j]=d[j]^v if j in d else v.copy()
            replay(c0,ls,N,seed,[],set(),callback=cb)
            candidates={j for j in candidates if j in d and not d[j].any()}
        S=[];gone=set()
        for j in sorted(candidates):
            z=D[j];r=set(z['gates']+z['corrections']+[z['at']])
            if gone&r:continue
            gone|=r;S.append(z)
        paid=sum(ls[j].startswith(('CCX ','CCZ ','CSWAP ')) for j in gone)
        steps.append(dict(structural=len(D),accepted=S,removed_ops=len(gone),removed_static_paid=paid))
        if not gone:break
        ls=[l for j,l in enumerate(ls) if j not in gone];physical+=paid
    R=dict(parent=hashlib.sha256(a.parent.read_bytes()).hexdigest(),inputs=N,steps=steps)
    if ls!=old:
        k=km.Circuit('\n'.join(ls)+'\n'); f=out/'phase_dead.kmb';k.to_file(f,format='kmb')
        R.update(sha256=hashlib.sha256(f.read_bytes()).hexdigest(),width=k.num_qubits,rotations=len(rotations(str(k).splitlines())),removed_paid_static=physical,checks={})
        for seed in (19,503,601):
            u,*_,p=replay(c,old,N,seed,[],set());v,*_,q=replay(k,str(k).splitlines(),N,seed,[],set())
            R['checks'][seed]=dict(phase_mismatches=int(np.count_nonzero(u!=v)),parent=p,optimized=q)
    (out/'phase_dead.json').write_text(json.dumps(R,indent=2)+'\n')
    print(R,flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
