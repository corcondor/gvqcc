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
    import bisect
    def screen(i,q,st):
        if i in cc:
            op,(x,y,z)=cc[i]
            v=q[x]&q[y]
            if v.any():groups[v.tobytes()].append((i,tuple(j for j,g in enumerate(q) if not g.any())))
    replay(c,ls,len(xs),31,[],set(),xs=xs,callback=screen)
    matches=[];pair_count=0
    for g in groups.values():
        for (i,S),(j,_) in itertools.combinations(g,2):
            if cc[i][0]!='CCX':continue
            pair_count+=1
            free=[z for z in S if bisect.bisect_right(last[z],j)==bisect.bisect_left(last[z],i)]
            if free:matches.append((i,j,free[0]))
    print("pairs",pair_count,"eligible",len(matches),flush=True)
    def confirm(m,s):
        expect={}; old={}; fin={};
        for i,j,r in m:old.setdefault(i,[]).append(r);fin.setdefault(j,[])
        def watch(i,q,st):
            if i in old:
                x,y,_=cc[i][1];expect[i]=((q[x]&q[y]).tobytes(),{j:bool(q[j].any()) for j in old[i]})
            if i in fin:
                x,y,_=cc[i][1];fin[i]=(q[x]&q[y]).tobytes()
        replay(c,ls,N,s,[],set(),callback=watch)
        return [(i,j,r) for i,j,r in m if not expect[i][1][r] and expect[i][0]==fin[j]]
    full=matches
    for seed in (-1,19,31,503):
        if full:full=confirm(full,seed);print(seed,len(full),flush=True)
    # Do not overlap inserted transformations or implicitly borrow each
    # other's temporary flags; safe schedule is a simple interval cover.
    used=set();selected=[]
    for i,j,q in sorted(full,key=lambda x:(x[1]-x[0],x[0],x[1])):
        if used.intersection(range(i,j+1)):continue
        used.update(range(i,j+1));selected.append((i,j,q))
    out=a.out;out.mkdir(exist_ok=True,parents=True)
    J=dict(parent=PIN,panel_inputs=len(xs),unconditional_sites=len(cc),sample_matching_pairs=pair_count,
           sample_pairs_with_loan=matches,full_matches=full,emitted=selected)
    if selected:
        BB=c.num_bits
        fronts={};backs={}
        for k,(i,j,r) in enumerate(selected):
            _,t1=cc[i];op,t2=cc[j];x,y,z=t2
            fronts[i]=[f'CX q{t1[2]} q{r}',ls[i],f'CX q{t1[2]} q{r}']
            backs[j]=[f'{"CX" if op=="CCX" else "CZ"} q{r} q{z}',f'HMR q{r} b{BB+k}',f'CZ q{x} q{y} if b{BB+k}']
        lines=[v for i,l in enumerate(ls) for v in fronts.get(i,backs.get(i,[l]))]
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
