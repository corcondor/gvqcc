"""Seek paid phase branches whose source may be measured earlier for free."""
from overwrite import *
from itertools import combinations
from collections import defaultdict
from collections import Counter

r0=read(FILE.read_bytes())[2]
bits=Counter(k for o,w,k,c in vals if k is not None)
def windows():
    active={};cuts=defaultdict(set)
    for i, g in C.items():
        o,w,b,j=vals[i];q=w[0]
        if o!=80 or depth[i] or j is not None or bits[b]!=1:continue
        lo=max(0,i-512)
        for p in range(i-1,lo-1,-1):
            if q in vals[p][1]:
                lo=p+1
                break
        active[i]=(lo,i)
        for t in range(lo,i+1):
            if depth[t]==0:cuts[t].add(i)
    return active,cuts

def make_candidates(q,ONE,z,option=0):
    terms=[()]+[(a,) for a in range(36) if a!=z and q[a]]+[(a,b) for a,b in combinations(range(36),2) if z not in (a,b) and q[a]&q[b]]
    tt=lambda w: ONE if not w else q[w[0]] if len(w)==1 else q[w[0]]&q[w[1]]
    l=basis((1<<i,tt(w)) for i,w in enumerate(terms))
    rem,c=reduce(q[z],l)
    if rem:return None
    return [w for i,w in enumerate(terms) if c>>i&1]

def track(xs,mode,cuts):
    # Reuse the exact same data simulator; tell it which sites to provide.
    from overwrite import vals as vv
    global vals
    # Only its yield selector changes in a dynamically built copy.
    import inspect,overwrite
    body=inspect.getsource(overwrite.replay).replace('if o==49:yield i,q[:],ONE','if i in CUTS:yield i,q[:],ONE').replace('def replay(xs,mode):','def custom(xs,mode):')
    ns=vars(overwrite).copy()|{'CUTS':cuts}
    exec(body,ns)
    yield from ns['custom'](xs,mode)

if __name__=='__main__':
    rr=random.Random(190744);xs=list(range(1,4097))+rr.sample(range(4097,MOD+1),4096)
    active,cuts=windows();all0=[]
    for t,q,ONE in track(xs,0,cuts):
        for i in cuts[t]:
            z=C[i]['wire']; terms=make_candidates(q,ONE,z)
            if terms is not None:all0.append((i,t,terms))
    valid={(i,t):terms for i,t,terms in all0}; by=defaultdict(list)
    for i,t in valid:by[t].append(i)
    for mode in range(1,18):
        for t,q,ONE in track(xs,mode,by):
            for i in by[t]:
                if (i,t) not in valid:continue
                v=q[C[i]['wire']]
                for w in valid[(i,t)]:
                    v^=ONE if not w else q[w[0]] if len(w)==1 else q[w[0]]&q[w[1]]
                if v:del valid[(i,t)]
    print(json.dumps(dict(windows=len(active),total_pairs=sum(map(len,cuts.values())),first_pass=len(all0),survivors=[C[i]|dict(earlier=t,repair=terms) for (i,t),terms in sorted(valid.items())]),indent=2))
