"""Restricted tensor rank for a CSWAP mux group: outputs = sum_v d_v * g_{v,o}(c).
Rank-1 term l(d)*f(c): l in data space incl const, f in function space on control patterns.
Free: l const & f affine; f const. Cost r (+1 if some f non-affine, for q=control product)."""
import sys,itertools,numpy as np
exec(open('tens.py').read().split("print('control patterns',P)")[0])
pidx=np.array([pats.index(tuple(r)) for r in C])
# data basis incl const
A=np.column_stack([np.ones(R,np.uint8),D])
def rnk(M):
    M=M.copy()%2;r=0
    for c in range(M.shape[1]):
        p=[i for i in range(r,M.shape[0]) if M[i,c]]
        if not p: continue
        M[[r,p[0]]]=M[[p[0],r]]
        for i in range(M.shape[0]):
            if i!=r and M[i,c]: M[i]^=M[r]
        r+=1
    return r
# choose independent data columns
cols=[0]
for j in range(1,A.shape[1]):
    if rnk(A[:,cols+[j]])>len(cols): cols.append(j)
A=A[:,cols]; nd2=len(cols)
maps=[]
for s in range(P):
    idx=np.where(pidx==s)[0]; maps.append(gsolve(A[idx],O[idx]))
maps=np.array(maps) # P x nd2 x no
# function space on P patterns: basis = indicators. affine control functions:
Cp=np.array(pats,np.uint8)
aff=set()
for m in range(1<<Cp.shape[1]):
    cs=[j for j in range(Cp.shape[1]) if m>>j&1]
    v=(Cp[:,cs].sum(1)%2) if cs else np.zeros(P,np.uint8)
    aff.add(tuple(v));aff.add(tuple(v^1))
def tobits(v): return sum(int(b)<<i for i,b in enumerate(v))
affb={tobits(a) for a in aff}
allf=list(range(1,1<<P))
# vector index: l (nd2) x f-pattern (P): bit l*P+s
def r1(lb,fb):
    x=0
    for l in range(nd2):
        if lb>>l&1: x|=fb<<(l*P)
    return x
S=[]
for o in range(no):
    x=0
    for s in range(P):
        for l in range(nd2):
            if maps[s][l][o]: x|=1<<(l*P+s)
    S.append(x)
free=[r1(1,f) for f in affb if f]+[r1(lb,(1<<P)-1) for lb in range(1,1<<nd2)]
def basis_add(B,x):
    for b in B:
        x=min(x,x^b)
    return x
def span(vecs):
    B=[]
    for v in vecs:
        x=basis_add(B,v)
        if x: B.append(x); B.sort(reverse=True)
    return B
Fb=span(free)
def red(x,B):
    for b in sorted(B,reverse=True): x=min(x,x^b)
    return x
Sr=span([red(s,Fb) for s in S]); print('nontrivial dim of target mod free:',len(Sr))
cands={}
for lb in range(2,1<<nd2):  # nonconst data part (bit0=const)
    for fb in allf:
        if fb==(1<<P)-1: continue
        v=red(r1(lb,fb),Fb)
        if v: cands.setdefault(v,(lb,fb,fb in affb))
cl=list(cands.items()); print('distinct candidate rank-1 terms mod free:',len(cl))
def dimsp(vs): return len(span(vs))
best=None
def search(r,affonly):
    c=[(v,t) for v,t in cl if (t[2] or not affonly)]
    n=len(c); target=Sr
    def dfs(start,chosen,B):
        # need: target subset of span(B)
        need=dimsp(B+target)-len(B)
        if need==0: return chosen
        if need>r-len(chosen): return None
        for i in range(start,n):
            x=basis_add(B,c[i][0])
            if not x: continue
            # require progress toward target? allow
            res=dfs(i+1,chosen+[c[i][1]],sorted(B+[x],reverse=True))
            if res: return res
        return None
    return dfs(0,[],[])
for r in range(1,8):
    a=search(r,True); b=None if a else search(r,False) if r<=5 else None
    print('r',r,'affine-only:',a is not None,' with q:',b is not None, a or b or '')
    if a: break
