"""Adaptive 7-carry pebbling on arbitrary XOR subspaces.
The generic carry and quotient setup follows R7/tests/carries/generic.py and dp.py.
Uses Python 3.10+ and NumPy.
"""
import sys
from functools import cache, lru_cache, reduce
from itertools import combinations,product
import numpy as np



def makeq(x):
    def v(j):
        return int.from_bytes(
            np.packbits(((x >> j) & 1).astype(np.uint8), bitorder="little").tobytes(),
            "little",
        )

    return [(1 << len(x)) - 1] + [v(i) for i in range(22)] + [0] * 14


def loc(x):return [i for i in range(x.bit_length()) if x>>i&1]

def basis(lst):
 b={}
 for i,v in enumerate(lst):
  m=1<<i
  while v:
   k=v.bit_length()
   if k not in b:b[k]=v,m;break
   w,n=b[k];v^=w;m^=n
 return b
def red(b,v):
 m=r=0
 while v:
  k=v.bit_length()
  if k not in b:
   w=1<<(k-1);v^=w;r^=w
  else:w,n=b[k];v^=w;m^=n
 return r,m
def span(seq):
 vals=[0]
 for v in seq:vals+=[x^v for x in vals]
 return vals


x = np.arange(16384, dtype=np.uint32)
M, *w = makeq(x)
v = w[:14]
p = 0
for i in range(7):
    p ^= (p ^ w[2 * i]) & w[2 * i + 1]
    v.append(p)


def degree(A, k):
    return [M] + [
        reduce(int.__and__, u) for j in range(1, k + 1) for u in combinations(A, j)
    ]


def tables(k):
    # Reduce monomials by the data-only space and keep coordinates in the quotient.
    p = {i: (u, 0) for i, (u, l) in basis(degree(w[:14], k)).items()}
    rk = len(p)

    def encode(v):
        m = 0
        while v:
            i = v.bit_length()
            if i not in p:
                t = 1 << (len(p) - rk)
                p[i] = (v, t)
                return m ^ t
            a, l = p[i]
            m ^= l
            v ^= a
        return m

    tab = {}
    for j in range(1, k + 1):
        for h in combinations(range(7), j):
            t = reduce(int.__and__, [v[14 + i] for i in h])
            tab[h] = [encode(t & z) for z in degree(w[:14], k - j)]
    print("table", k, rk, len(p), flush=True)

    @lru_cache(None)
    def row(H):
        if len(H) == 1:
            return tuple(
                reduce(int.__xor__, a) for a in zip(*(tab[(i,)] for i in loc(H[0])))
            )
        z = [0] * len(tab[tuple(range(len(H)))])
        for mul in product(*(loc(i) for i in H)):
            a = tab[tuple(sorted(set(mul)))]
            for j in range(len(z)):
                z[j] ^= a[j]
        return z

    @lru_cache(64)
    def basisH(D):
        p = {}
        for i in range(1, min(k, len(D)) + 1):
            for h in combinations(D, i):
                for z in row(h):
                    while z:
                        n = z.bit_length()
                        if n not in p:
                            p[n] = z
                            break
                        z ^= p[n]
        return p

    @lru_cache(None)
    def closure(B):
        p=basisH(B)
        u={};U=[0]
        for i in range(7):
            m=1<<i;x=row((m,))[0]
            while x:
                n=x.bit_length()
                if n in p:x^=p[n]
                elif n in u:
                    a,b=u[n];x^=a;m^=b
                else:u[n]=x,m;break
            if not x:U.extend([z^m for z in U])
        return tuple(U)
    return closure


two = tables(2)
three = tables(3)


def canonical(vals):
    S = {0}
    for j in vals:
        S.update([k ^ j for k in S])
    B = []
    b = {0}
    for s in sorted(S):
        if s not in b:
            b.update([k ^ s for k in b])
            B.append(s)
    return tuple(B)


@lru_cache(None)
def sub(B):
    out = []
    for u in range(1, 1 << len(B)):
        i = loc(u)[0]
        D = canonical(
            [x ^ (B[i] if u >> j & 1 else 0) for j, x in enumerate(B) if i != j]
        )
        out.append((D, B[i]))
    return out



N=int(sys.argv[2]) if len(sys.argv)>2 else 7
wires=int(sys.argv[1]) if len(sys.argv)>1 else 4
INF=65536

@cache
def state(j,B):
 u=1<<j
 X=tuple(x for x in two(B)if x<u)
 T=tuple(x for x in three(B)if x<u)
 R=tuple(min(x^z for z in X) for x in range(u))
 P=tuple(sorted(set(R)))
 C=tuple(min(x^z for z in T) for x in P)
 return X,T,R,P,C

def advance(j,B):
 if j<N and len(B)<wires and (not j or 1<<(j-1) in B):return B+(1<<j,)
 return None
@cache
def extra(j,B):
 S=set(span(B));D=set()
 if len(B)<wires:
  for a in state(j,B)[0]:
   if a not in S:D.add(canonical(B+(a,)))
 for E,x in sub(B):
  for a in two(E):
   if a<(1<<j) and a not in S:D.add(canonical(E+(x^a,)))
 return tuple(sorted(D))
@cache
def erase(j,B):
 X=state(j,B)[0]
 out=[]
 for D,x in sub(B):
  rd=state(j,D)[2];t=rd[x]
  Ws={min(rd[w],rd[w^x]) for w in X}
  out.append((D,t,tuple(sorted(Ws))))
 return tuple(out)
todo=[(0,())];seen=set(todo)
for j,B in todo:
 A=advance(j,B)
 for s in ([(j+1,A)] if A else [])+[(j,D)for D,_,_ in erase(j,B)]+[(j,D)for D in extra(j,B)]:
  if s not in seen:
   todo.append(s)
   seen.add(s)
todo.sort(key=lambda s:(-s[0],len(s[1]),s[1]))
print('width',wires,'states',len(todo),'including phase cosets',sum(len(state(j,B)[3])for j,B in todo),flush=True)

def update(j,B,new,old):
 X,T,R,P,C=state(j,B)
 V=[INF]*len(P)
 if not B and j==N:V[0]=0
 D=advance(j,B)
 if D:
  z=new[j+1,D]
  for i,p in enumerate(P):V[i]=min(V[i],z[p])
 for D,t,W in erase(j,B):
  z=new[j,D]
  for i,p in enumerate(P):
   for w in W:V[i]=min(V[i],.5*(z[p^w]+z[p^w^t]))
 if old:
  for D in extra(j,B):
   z=old[j,D]
   for i,p in enumerate(P):V[i]=min(V[i],1+z[p])
 # One paid sign may supply any cubic combination of the carry masks.
 M={c:INF for c in C}
 for c,z in zip(C,V):M[c]=min(M[c],z+1)
 F={p:min(M[c],z) for p,c,z in zip(P,C,V)}
 return tuple(F[z] for z in R)
old={}
for h in range(15):
 new={}
 for j,B in todo:new[j,B]=update(j,B,new,old)
 changed=sum(A!=old.get(k)for k,A in new.items())
 print('round',h,'objective',new[0,()][0],'changed',changed,flush=True)
 if not changed:break
 old=new
assert not changed
