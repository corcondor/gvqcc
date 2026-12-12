"""Conditional linear lower bound for the merged final CSWAP groups.
Original circuit builder Syed Asad Ali. See NOTICE.
"""
from pathlib import Path
from itertools import combinations
import hashlib,kickmix,numpy as np
import sys,os
ROOT=Path(os.environ.get('TRIPLE_HOME',Path(__file__).resolve().parent.parent)).resolve()
if not (ROOT/'sym.py').exists() and (ROOT/'shared/sym.py').exists():ROOT=ROOT/'shared'
sys.path.insert(0,str(ROOT))
import sym
p=ROOT/'joined_merged36.kmb'
assert hashlib.sha256(p.read_bytes()).hexdigest()=='64a11e7c7a6a66aae1269f7c672072a0f3c2e1b596d9c76fbbfb90a9c90e7533'
T=str(kickmix.Circuit.from_file(str(p))).splitlines()[23:]
START,STOP=19338,19536
SELECT=[13,17,28,29,8,9,24,25,30,31,23]
GROUPS=dict(A=[4,6,2,10,19,5,11,33],B=[22,0,32,3],C=[12,26,16,21,20,35,34,18])
PAID=dict(A=8,B=6,C=14)
WIRES=sum(GROUPS.values(),[])
def basis(columns):
    out={}
    for v in columns:
        while v:
            n=v.bit_length()
            if n not in out:out[n]=v;break
            v^=out[n]
    return list(out.values())
def pack(s,ids):
    out=np.zeros(sym.N,dtype='u4')
    for j,i in enumerate(ids):
        column=s.q[i].get(frozenset(),0)
        z=np.unpackbits(np.frombuffer(column.to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little')[:sym.N]
        out|=z.astype('u4')<<j
    return out
def data_spans():
    s=sym.State();s.apply(T[:START])
    assert not s.q[15] and all(all(not key for key in s.q[i])for i in SELECT+WIRES)
    selectors=pack(s,SELECT)
    data=pack(s,WIRES)
    c,freq=np.unique(selectors,return_counts=True)
    print('reachable selector words',len(c),'inputs',sum(map(int,freq)))
    result={}
    for a,n in zip(c,freq):
        d=data[selectors==a]
        mat=np.packbits((d^d[0])[:,None]>>np.arange(len(WIRES),dtype='u4')&1,axis=0,bitorder='little')
        # Choose a spanning set of actual row differences by column elimination.
        r={}
        for u in mat.T:
            v=int.from_bytes(u.tobytes(),'little')
            while v:
                k=v.bit_length()-1
                if k not in r:r[k]=v;break
                v^=r[k]
        U=[int(d[i]^d[0])for i in r]
        assert len(basis(U))==len(U)
        result[int(a)]=U
        print('selector',a,'inputs',n,'affine rank',len(U))
    return result
def matrix(c):
    q=[0]*36
    for j,i in enumerate(SELECT):q[i]=(c>>j)&1
    for j,i in enumerate(WIRES):q[i]=1<<j
    counts={name:0 for name in GROUPS}
    for row in T[START:STOP]:
        op,*w=row.split()
        u,v=[int(x[1:])for x in w[-2:]]
        if op=='CX':
            assert len(w)==2 and ((u in SELECT and v==23)or (u in WIRES+[15] and v in WIRES+[15]))
            q[v]^=q[u]
        else:
            assert op=='CSWAP' and w[0]=='q23' and len(w)==3 and q[23]in(0,1)
            names=[g for g,wires in GROUPS.items()if {u,v}<=set(wires+[15])]
            assert len(names)==1
            counts[names[0]]+=1
            if q[23]:q[u],q[v]=q[v],q[u]
    assert counts==PAID and q[15]==0
    M=[q[i]for i in WIRES]
    assert len(basis(M))==len(M)
    for W in GROUPS.values():
        mask=sum(1<<WIRES.index(i)for i in W)
        assert all((q[i]&~mask)==0 for i in W)
    return M
def distance(Mi,Mj,Ui,Uj):
    # Compute rank((Mi+Mj)|Ui intersection Uj) as graph rank minus input rank.
    diff=[a^b for a,b in zip(Mi,Mj)]
    def evaldiff(u):return sum(((u&v).bit_count()&1)<<i for i,v in enumerate(diff))
    g=[(u<<len(diff))^evaldiff(u)for u in Ui]+[u<<len(diff)for u in Uj]
    return len(basis(g))-len(basis(Ui+Uj))
def certificate(g,U,M):
    labels=list(U)
    ix=[WIRES.index(w)for k in g for w in GROUPS[k]]
    def pr(v):return sum(((v>>i)&1)<<j for j,i in enumerate(ix))
    def project(c):return [pr(M[c][i])for i in ix]
    H={c:project(c)for c in labels}
    R={c:basis(map(pr,U[c]))for c in labels}
    dist={(i,j):distance(H[i],H[j],R[i],R[j])for i,j in combinations(labels,2)}
    best=(0,0,[],[])
    for r in range(2,len(labels)+1):
        b=r*r//4
        for S in combinations(labels,r):
            D=[dist[i,j]for i,j in combinations(S,2)]
            t=sum(D)
            if not best[1] or t*best[1]>b*best[0]:best=(t,b,S,D)
    t,b,w,d=best
    n=(t+b-1)//b
    print(g,'parent',sum(PAID[k] for k in g),'lower bound',n,'sum',t,'divisor',b,'selectors',w,'distances',d)
    return n
if __name__=='__main__':
    U=data_spans()
    M={c:matrix(c)for c in U}
    for g,n in [('A',8),('B',6),('C',14),('AB',14),('AC',22),('BC',19),('ABC',26)]:
        assert certificate(g,U,M)==n
