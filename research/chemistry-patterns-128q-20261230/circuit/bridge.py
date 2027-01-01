"""Carry a common output coordinate across all subsequent groups of columns."""
from bands import add, bits, planes, sample, ker
from functools import reduce
from operator import xor
import random
import numpy as np
import sys

ACTIVE = [j for j in range(35) if j%7!=6]


def cover(cols, width, dim, force, gen, hit=0):
    # Find planes in the lifted row space whose pairs of generators form a basis.
    def lift(d, p):
        return sum(d << (width*j) for j in bits(p))
    deps = ker(cols)
    n = len(cols)-dim
    assert n%2==0 and dim<=len(deps)
    for attempt in range(25 if dim<len(deps) else 1):
        piv,K = {},[]
        while len(K)<dim:
            v=sample(gen,deps)
            if add(piv,v) is None:
                K.append(v)
        classes=[]
        for t in range(1,8):
            p,q,_=[i for i in range(1,8) if (i & t).bit_count()%2==0]
            eq=[reduce(xor,((v >> (width*j)) & ((1<<width)-1) for j in bits(r)))
                for v in K for r in (p,q)]
            V=ker([sum(((s>>j)&1)<<b for b,s in enumerate(eq)) for j in range(width)])
            if not force or any(d&1 for d in V):
                classes.append((p,q,V))
        if len(classes)<6:
            continue
        for rep in range(6):
            tree,chosen={},[]
            for _ in range(190):
                p,q,V=gen.choice(classes)
                d=sample(gen,V)
                if force and not (d & 1):
                    d ^= next(z for z in V if z&1)
                if hit and not d&hit:
                    continue
                trial=tree.copy()
                i=len(tree)
                if add(trial,lift(d,p),1<<i) is None and add(trial,lift(d,q),2<<i) is None:
                    tree=trial
                    chosen.append((p,q,d))
                    if len(tree)==n:
                        coeff=[0]*n
                        for y in range(76):
                            a=sum(((v>>y)&1)<<j for j,v in enumerate(cols))
                            m=add(tree,a)
                            assert m is not None
                            for j in bits(m):
                                coeff[j] |= 1<<y
                        return [(coeff[2*j],p,coeff[2*j+1],q,d) for j,(p,q,d) in enumerate(chosen)],attempt+1
    raise RuntimeError('unresolved cover')


def remove(rows,terms,drop,h,gen,deep=False):
    rem=[j for j in range(30) if j not in drop]
    if not terms:
        return rows,terms,rem
    # Projection onto every high coordinate at the selected outputs, then
    # the first h high coordinates at all remaining outputs.
    width=len(drop)*76
    mask=(1<<h)-1
    def restriction(row):
        return sum((row[r] << (76*j)) for j,r in enumerate(drop)) | (
            sum((row[r]&mask) << (width+h*j) for j,r in enumerate(rem)) if h else 0)
    tab,dep={},[]
    for i,(a,p,b,q,d) in enumerate(terms):
        for j,v in enumerate([a,b]):
            e=add(tab,restriction([v if d>>r&1 else 0 for r in range(30)]),1<<(2*i+j))
            if e is not None:
                dep.append(e)
    if len(tab)<width+h*len(rem):
        return None
    changes=[list(t) for t in terms]
    result=[]
    for k,old in enumerate(rows):
        r=old[:]
        choice=add(tab,restriction(r))^sample(gen,dep)
        for j in bits(choice):
            t=changes[j//2]
            f=2*(j%2)
            t[f+1] ^= 1<<k
            for b in bits(t[-1]):
                r[b]^=t[f]
        assert restriction(r)==0
        result.append([r[j] for j in rem])
    if deep:
        return result,changes,rem,dep
    return result,changes,rem


def trial(M,i,terms,gen,advanced):
    deep=advanced and i==12
    required=(3,5,7)
    for att in range(100):
        h=(0,0,0,2,2)[i//3]
        drop=([],[0],[0,1],gen.sample(range(2,30),2),gen.sample(range(2,30),2))[i//3]
        if att>=75:
            h=max(0,h-2)
        if deep:
            if att: return None
            drop=list(required)
            h=2
        target,current=M[i:i+3],terms
        res=remove(target,current,drop,h,gen,deep)
        if res is None:
            continue
        proof={}
        if deep:
            from reduce_rank import seek
            res=seek(res,current,drop)
            if res is None:
                continue
            rows,updated,rem,proof=res
        else:
            rows,updated,rem=res
        cols=sum(rows,[])
        dim=len(cols)-(78 if not i else 76-h-2*deep)
        if len(ker(cols))<dim:
            continue
        try:
            hit=sum(1<<rem.index(j) for j in required if j in rem) if advanced and not deep else 0
            new,attempts=cover(cols,len(rem),dim,i<6,gen,hit)
        except RuntimeError:
            continue
        out=[(a,p<<i,b,q<<i,sum(1<<rem[z] for z in bits(d))) for a,p,b,q,d in new]
        if i==0 and len(ker([v for a,p,b,q,d in out for v in (a,b)]))>len(out)*2-76:
            continue
        return out,drop,h,attempts,att,updated,proof
    raise RuntimeError(f'failed band {i}')


def plan(w,k,deep=False):
    for seed in range(100):
        result=attempt(w,k,deep,seed)
        if result is not None:
            return result
    raise RuntimeError("No complete plan")

def attempt(w,k,deep,seed):
    pl,_,_=planes(w,k)
    gen=random.Random(24501+k+100*seed)
    M=[[x[j] for j in ACTIVE] for x in pl]
    assert all(x[7*i+5]==x[7*i+6] for x in pl for i in range(5))
    seq=list(range(2,15))
    gen.shuffle(seq)
    seq=[0]+seq[:2]+[1]+seq[2:]
    M=[M[i] for i in seq]
    terms,records=[],[]
    for i in range(0,15,3):
        res=trial(M,i,terms,gen,deep)
        if not res:
            return None
        new,drop,h,attempts,att,updated,proof=res
        if deep:
            proof['seed_index']=seed
        if i:
            for t,z in zip(terms,updated):
                t[1] ^= (t[1]^z[1])<<i
                t[3] ^= (t[3]^z[3])<<i
        terms.extend(list(t) for t in new)
        records.append(dict(band=seq[i:i+3],drop=drop,h=h,pairs=len(new),attempts=attempts,trial=att,**proof))
    results=[]
    for a,p,b,q,d in terms:
        for t in bits(d):
            for v,l in ((a,p),(b,q)):
                for j in bits(l):
                    M[j][t]^=v
        X=[(v,sum(1<<seq[j] for j in bits(u))) for v,u in ((a,p),(b,q))]
        target=sum((3 if t%6==5 else 1)<<ACTIVE[t] for t in bits(d))
        results.append((X,target))
    assert not any(map(any,M))
    return results,dict(k=k,bands=records,paid=80+len(results))


if __name__=='__main__':
    w=np.load(sys.argv[1])['angle_words']
    for k in range(15):
        a,b=plan(w,k)
        print(k,b['paid'],[j['trial'] for j in b['bands']],flush=True)
