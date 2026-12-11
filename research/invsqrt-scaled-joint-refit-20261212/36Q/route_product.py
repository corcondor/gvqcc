#!/usr/bin/env python3
"""Share a product computed at different cuts by loaning an idle live-range."""
from argparse import ArgumentParser
from pathlib import Path
import collections,hashlib,itertools,json
import numpy as np
from trace_kmb import km,replay,N,rotations
from elide import PIN
def main(a):
    assert hashlib.sha256(a.parent.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(a.parent));ls=str(c).splitlines()
    last=[[] for _ in range(c.num_qubits)]; cc={}; depth=0
    for i,l in enumerate(ls):
        op,*args=l.split()
        if op=='PUSH_CONDITION':depth+=1
        if op=='POP_CONDITION':depth-=1
        qs=[int(s[1:]) for s in args if s.startswith('q')]
        for q in qs:last[q].append(i)
        if op not in ('CCX','CCZ') or depth or 'if' in args:continue
        cc[i]=(op,qs)
    xs=np.unique(np.r_[np.arange(1,5218),np.random.default_rng(461).integers(1,N+1,32768),np.arange(N-1025,N+1)])
    groups=collections.defaultdict(list)
    possible_cuts=set(range(1,len(ls),8))
    import bisect
    zero_at={}
    def screen(i,q,st):
        if i in possible_cuts or i in cc:
            zero_at[i]=tuple(j for j,g in enumerate(q) if not g.any())

        if i in cc:
            op,(x,y,z)=cc[i]
            v=q[x]&q[y]
            if v.any():groups[v.tobytes()].append((i,tuple(j for j,g in enumerate(q) if not g.any())))
    replay(c,ls,len(xs),31,[],set(),xs=xs,callback=screen)
    allpairs=[];matches=[];pair_count=0
    def next_ref(z,i):
        L=last[z]; k=bisect.bisect_left(L,i)
        return L[k] if k<len(L) else len(ls)
    def route(i,j,zero_map):
        # Candidate slot must survive both insertion and any official gate at start.
        free=sorted(((next_ref(z,i),z) for z in zero_map[i] if next_ref(z,i)>i),reverse=True)
        if not free:return None
        b,q=free[0]; trail=[(i,q)]
        while b<=j:
            at=max((x for x in zero_map if trail[-1][0]<x<=b),default=-1)
            if at<0:return None
            free=sorted(((next_ref(z,at),z) for z in zero_map[at] if z!=q and next_ref(z,at)>b),reverse=True)
            if not free:return None
            b,q=free[0];trail.append((at,q))
        return trail

    for g in groups.values():
        for (i,S),(j,_) in itertools.combinations(g,2):
            if cc[i][0]!='CCX':continue
            pair_count+=1
            allpairs.append((i,j))
            rt=route(i,j,zero_at)
            if rt:matches.append((i,j,rt))
    print("pairs",pair_count,"eligible",len(matches),flush=True)
    def confirm(m,s):
        expect={}; old={}; fin={}; checks={}
        for i,j,r in m:
            old[i]=None;fin[j]=None
            for k,g in r:checks.setdefault(k,[]).append(g)
        zero={}
        def watch(i,q,st):
            if i in checks:
                for j in checks[i]:zero[i,j]=not q[j].any()
            if i in old:
                x,y,_=cc[i][1];expect[i]=(q[x]&q[y]).tobytes()
            if i in fin:
                x,y,_=cc[i][1];fin[i]=(q[x]&q[y]).tobytes()
        replay(c,ls,N,s,[],set(),callback=watch)
        return [(i,j,r) for i,j,r in m if all(zero[k,g] for k,g in r) and expect[i]==fin[j]]
    full=matches
    for seed in (-1,19,31,503):
        if full:full=confirm(full,seed);print(seed,len(full),flush=True)
    used=set();selected=[]
    for i,j,q in sorted(full,key=lambda x:(x[1]-x[0],x[0],x[1])):
        if used.intersection(range(i,j+1)):continue
        used.update(range(i,j+1));selected.append((i,j,q))
    out=a.out;out.mkdir(exist_ok=True,parents=True)
    J=dict(parent=PIN,panel_inputs=len(xs),unconditional_sites=len(cc),sample_matching_pairs=pair_count,
           sample_pairs_with_loan=matches,full_matches=full,emitted=selected)
    if selected:
        BB=c.num_bits
        fronts={};backs={};moves={}
        for k,(i,j,trail) in enumerate(selected):
            _,t1=cc[i];op,t2=cc[j];x,y,z=t2
            r=trail[0][1]
            fronts[i]=[f'CX q{t1[2]} q{r}',ls[i],f'CX q{t1[2]} q{r}']
            for at,R in trail[1:]:
                moves[at]=[f'SWAP q{r} q{R}'];r=R
            backs[j]=[f'{"CX" if op=="CCX" else "CZ"} q{r} q{z}',f'HMR q{r} b{BB+k}',f'CZ q{x} q{y} if b{BB+k}']
        lines=[v for i,l in enumerate(ls) for v in moves.get(i,[])+fronts.get(i,backs.get(i,[l]))]
        dst=out/'product_loan.kmb';q=km.Circuit('\n'.join(lines)+'\n');q.to_file(dst,format='kmb')
        J.update(sha256=hashlib.sha256(dst.read_bytes()).hexdigest(),width=q.num_qubits,rotations=len(rotations(str(q).splitlines())),checks={})
        for seed in (61,173,197):
            x,*_,p=replay(c,ls,N,seed,[],set());y,*_,v=replay(q,str(q).splitlines(),N,seed,[],set())
            dif=int(np.count_nonzero(x!=y))
            J['checks'][seed]=dict(phase_mismatch=dif,parent=p,new=v)
            if dif or not (v['input_restored'] and v['ancilla_clean']):
                print('non-equivalence!',J['checks'][seed],flush=True)
                break
    (out/'loan.json').write_text(json.dumps(J,indent=2)+'\n')
if __name__=='__main__':
 p=ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);main(p.parse_args())
