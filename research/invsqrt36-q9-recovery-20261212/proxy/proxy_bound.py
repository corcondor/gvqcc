"""Restricted optimum of the two quadratic stages used by proxy36.kmb."""
from itertools import combinations
from pathlib import Path
import sys, subprocess, tempfile, json
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'space'))
from transport import X, s, sym, n, SHA, insert, reduce, positions, span

G=(1<<5)|(1<<11)|(1<<12)|(1<<20)
def collect(cut):
    X.apply(s[X.clock:cut])
    assert not any(any(t) for t in X.q)
    q=[v.get(frozenset(),0) for v in X.q]
    f=q[10]
    q[10]=0
    return q,f

def solve(q,target,mask):
    basis={}
    insert(mask,basis,1<<36)
    ids=[i for i,v in enumerate(q) if insert(v&mask,basis,1<<i) is None]
    pairs=list(combinations(ids,2))
    null=[]
    for k,(i,j) in enumerate(pairs):
        z=insert(q[i]&q[j]&mask,basis,1<<(37+k))
        if z is not None:null.append(z)
    rem,w=reduce(target&mask,basis)
    assert not rem
    def decode(a):
        return [(i,i) for i in positions(a % (1<<37))]+[pairs[i] for i in positions(a>>37)]
    def form(t):
        r=w
        for i in positions(t):r^=null[i]
        return decode(r)
    return ids, len(basis), [decode(z) for z in [w]+null],form

def polar(terms,substitute=True):
    rows=[0]*36
    def coord(i):
        return G if i==20 and substitute else (1<<i)
    for a,b in terms:
        if a==b:continue
        x=coord(a);y=coord(b)
        for k in positions(x):rows[k]^=y
        for k in positions(y):rows[k]^=x
    return rows

def rank(terms):
    b={}
    for row in polar(terms,False):insert(row,b)
    return len(b)//2

def optimize(groups):
    data=''.join(' '.join(map(str,polar(f)))+'\n'for group in groups for f in group)
    with tempfile.TemporaryDirectory() as tmp:
        exe=Path(tmp)/'solve'
        subprocess.run(['g++','-O3','-march=native','-std=c++17',str(HERE/'proxy_rank.cpp'),'-o',str(exe)],check=True)
        txt=subprocess.check_output([str(exe)],input=data,text=True)
    return [list(map(int,t.split())) for t in txt.splitlines()]

def evaluate(T,q):
    v=0
    for i,j in T:
        v^=sym.ALL if i==j==36 else q[i]&q[j]
    return v

def run():
    q,f=collect(17270)
    y,h=collect(17389)
    assert h==f
    g=q[5]^q[11]^q[12]^q[20]
    assert [i for i in range(36) if q[i]!=y[i]]==[14,15,23]
    assert all(not q[i] for i in (14,15,23))
    k=sym.ALL^q[5]^q[6]^q[12]^q[26]^q[33]^q[8]^q[9]
    k^=g&(q[6]^q[8]^q[9]^q[11]^q[33])
    assert y[14]==k^(f&(g^sym.ALL))
    idsA,rA,ra,F=solve(q,f,sym.ALL^g)
    idsB,rB,rb,H=solve(y,f,sym.ALL)
    assert idsA==[i for i,v in enumerate(q) if v and i!=20]
    assert idsB==[i for i,v in enumerate(y) if v]
    assert (len(ra),len(rb))==(17,9)
    (best,i,j),*hist=optimize((ra,rb))
    assert sum(z[-1] for z in hist)==2**24 and min(sum(z[:3]) for z in hist)==best
    A=F(i)
    S=H(j)
    # The winning pair admits zero penalty. All shifts are an affine
    # subspace of the first restricted row space, which has dimension 4.
    def row_space(rows):
        space={}
        for k,v in enumerate(rows):
            if k!=20:insert(v&~(1<<20),space)
        return space
    B=row_space(polar(A))
    C=row_space(polar(A+S))
    shifts=[w for w in span([v for v,_ in B.values()]) if not reduce(w^polar(S)[20],C)[0]]
    assert shifts and len(B)+len(C)==2*best
    shifts.sort(key=lambda u:(u.bit_count(),u))
    shift=shifts[0]
    assert all(q[t] for t in positions(shift))
    R=A+[(a,t)for a in positions(G) for t in positions(shift)]
    T=R+S
    assert rank(R)+rank(T)==best
    assert not ((evaluate(R,q)^f)&(sym.ALL^g)) and evaluate(R,q)^evaluate(T,y)==f
    generated=json.dumps([R,T])
    if '--terms' in sys.argv:return generated
    assert generated==(HERE/'terms.json').read_text()
    P,Q=json.loads(generated)
    assert not ((evaluate(P,q)^f)&(sym.ALL^g)) and evaluate(P,q)^evaluate(Q,y)==f
    saved=[rank(P),rank(Q)]
    return dict(parent_sha256=SHA,sample=n,g_zero=(sym.ALL^g).bit_count(),
        dim_X_mod_constant=len(idsA)+1,dim_Y_mod_constant=len(idsB),
        rank_R_masked=rA,rank_S=rB,free_R=len(ra)-1,free_S=len(rb)-1,
        pairs=2**24,minimum=best,pairs_at_minimum=sum(z[-1]for z in hist if sum(z[:3])==best),
        saved=saved,witness=dict(mask_R=i,mask_S=j,shift=list(positions(shift)),
        prices=[rank(R),rank(T)],all_optimal_shifts=[list(positions(t))for t in shifts]),histogram=hist)
if __name__=='__main__':
    result=run()
    if isinstance(result,str):sys.stdout.write(result)
    else:print(json.dumps(result,indent=1))
