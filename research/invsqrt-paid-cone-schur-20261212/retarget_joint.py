"""Retarget a rotation's Boolean predicate to a cheaper affine state slice."""
from argparse import ArgumentParser
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
import collections,json,itertools
import numpy as np
from elide import fit
from cones import paid,fixed_drop,PIN
import kickmix as km
N=3133452
def gather(lines,C,x,cb):
    n=len(x); pack=lambda v:int.from_bytes(np.packbits(v,bitorder='little'),'little')
    q=[pack((x>>j)&1) for j in range(22)]+[0]*12
    one=(1<<n)-1
    for i,l in enumerate(lines):
        if i in C:cb(i,q,one)
        op,*a=l.split();v=[int(t[1:]) for t in a if t.startswith('q')]
        if op=='CCX':q[v[2]]^=q[v[0]]&q[v[1]]
        elif op=='CX':q[v[1]]^=q[v[0]]
        elif op=='X':q[v[0]]^=one
        elif op=='HMR':q[v[0]]=0
        elif op=='CSWAP':
            z=q[v[0]]&(q[v[1]]^q[v[2]]);q[v[1]]^=z;q[v[2]]^=z
        elif op=='SWAP':q[v[0]],q[v[1]]=q[v[1]],q[v[0]]
        else:assert op in ('APPEND_TO_REGISTER','REGISTER','Z_POW','CZ','Z','NEG'),op
    assert q[:22]==[pack((x>>j)&1) for j in range(22)] and not any(q[22:])
def prep(lines,maxgap):
    rr={}; P={}; users=collections.defaultdict(list); hist=[[] for _ in range(34)]
    for i,l in enumerate(lines):
        op,*a=l.split();v=[int(t[1:]) for t in a if t.startswith('q')]
        if op=='Z_POW' and (Fraction(a[1])*4).denominator!=1:
            r=v[0]; rr[i]=(r,a[1]); hist0=hist[r][-10:]
            candidates={i}
            for t in hist0:
                if i-t<=maxgap:candidates.update((t,max(23,t-1)))
            for t in sorted(candidates):
                users[t].append(i)
            P[i]=candidates
        if op in ('X','CX','CCX','HMR','CSWAP','SWAP'):
            for j in (v[-2:] if op in ('CSWAP','SWAP') else [v[0]] if op=='HMR' else [v[-1]]):
                hist[j].append(i)
    return rr,users
def transform(L,rr,choose,cleanup=True):
    src={i for i,t,k in choose}; at=collections.defaultdict(list)
    for i,t,k in choose:
        q=[j for j in range(34) if k>>j&1]
        assert q
        # q among the selected variables can be the temporary parity target.
        p=min(q); pre=[f'CX q{j} q{p}' for j in q if j!=p]
        if k>>34:pre.append(f'X q{p}')
        at[t].extend(pre+[f'Z_POW q{p} {rr[i][1]}']+pre[::-1])
    tmp=[x for i,l in enumerate(L) for x in at[i]+([l] if i not in src else [])]
    return fixed_drop(tmp) if cleanup else tmp
def main(a):
    assert sha256(a.parent.read_bytes()).hexdigest()==PIN
    c=km.Circuit.from_file(str(a.parent));L=str(c).splitlines()
    rr,users=prep(L,a.maxgap)
    x=np.unique(np.r_[np.arange(1,1530),np.arange(N-127,N+1),np.random.default_rng(109).integers(1,N+1,8192)])
    Si={}; nbytes=(len(x)+7)//8
    def trace(i,q,one):
        if i in users:Si[i]=q.copy()+[one]
    gather(L,set(users),x,trace)
    # Avoid original computed wire, not just a trivial relocation of that wire.
    candidates=[]
    for cut,row in sorted(Si.items()):
        for i in users[cut]:
            y=Si[i][rr[i][0]]; only={j:m.to_bytes(nbytes,'little') for j,m in enumerate(row) if j!=rr[i][0]}
            v=fit(only,y.to_bytes(nbytes,'little'))
            if v is not None and v&((1<<34)-1):candidates.append((i,cut,v))
    n0=len(candidates)
    C=collections.defaultdict(list)
    for i,t,k in candidates:C[i].append((1,i,t,k));C[t].append((0,i,t,k))
    sol={};bad=set()
    def verify(i,q,one):
        for d,I,t,k in C[i]:
            key=(I,t,k)
            if d:v=q[rr[I][0]]
            else:
                v=one if k>>34 else 0
                for j in range(34):
                    if k>>j&1:v^=q[j]
            if key in sol:
                if sol.pop(key)!=v:bad.add(key)
            else:sol[key]=v
    gather(L,set(C),np.arange(1,N+1,dtype=np.uint32),verify)
    assert not sol
    good=[x for x in candidates if x not in bad]
    base=paid(fixed_drop(L));R=[]
    for z in good:
        X=transform(L,rr,[z]);fg=base-paid(X)
        if fg>0:R.append((fg,*z))
    rank=sorted(R,key=lambda x:(-x[0],x[3].bit_count(),abs(x[1]-x[2])))
    out=a.out;out.mkdir(exist_ok=True,parents=True)
    d=dict(parent=PIN,cuts=len(users),phase_readouts=len(rr),tested=sum(map(len,users.values())),fractional_phase_present=len(rr),
           panel_size=len(x),sample_matches=n0,full_matches=len(good),positive_independent_moves=rank)
    # Coordinated moves: two individually neutral moves may disconnect a
    # scratch cone if they move its last two readers. Use structural paid counts,
    # not phase magnitude or one-move screening.
    d['verified_moves']=good
    def cst(c):return paid(transform(L,rr,c))
    groups={}
    for z in good:groups.setdefault(z[0],[]).append(z)
    grouped=[min(z,key=lambda v:(v[2].bit_count(),abs(v[0]-v[1]))) for z in groups.values()]
    trial=[tuple(grouped)]
    for x in (2,3):
        trial.extend(q for q in itertools.combinations(good,x) if len({z[0] for z in q})==len(q))
    best=base;using=[];checked=0;hist=collections.Counter()
    for q in trial:
        p=cst(q);checked+=1;hist[base-p]+=1
        if p<best:best=p;using=list(q)
    d.update(joint_trials=checked,joint_gain_histogram=dict(hist))
    if using:
        dst=out/'retarget.kmb';Z=transform(L,rr,using)
        k=km.Circuit('\n'.join(Z)+'\n');k.to_file(dst,format='kmb')
        d.update(moves=using,output_paid=paid(Z),sha256=sha256(dst.read_bytes()).hexdigest())
    (out/'retarget.json').write_text(json.dumps(d,indent=2)+'\n')
    print({k:v for k,v in d.items() if k!='positive_independent_moves'},flush=True)
if __name__=='__main__':
 p=ArgumentParser(description=__doc__);p.add_argument('parent',type=Path);p.add_argument('--out',type=Path,required=True);p.add_argument('--maxgap',type=int,default=88);main(p.parse_args())
