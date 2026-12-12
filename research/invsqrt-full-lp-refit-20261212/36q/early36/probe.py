import os
import sys; sys.path.insert(0,'/home/claude/e36q')
from cubic import *
import itertools
bit=sys.argv[1]; N=int(sys.argv[2]); W=int(sys.argv[3])
xs=sim.sample(N); NS=len(xs); ONES=(1<<NS)-1
t0=[n for n,(op,idx,c,b) in enumerate(OPS) if op=="HMR" and b==bit][0]
k=OPS[t0][1][0]
S0,E0=simulate(xs,None,lo=t0-1,hi=t0+W,keep=True)
S1,E1=simulate(xs,11,force0={bit},lo=t0-1,hi=t0+W,keep=True)
e0=E0[(t0,bit)][0]; e1=E1[(t0,bit)][0]
print("bit",bit,"HMR",t0,"q%d"%k,"coin-indep e:",e0==e1, "e weight",bin(e0).count('1'),"/",NS)
win=[t for t in range(t0+1,t0+W+1) if t in S0 and S0[t]==S1.get(t)]
# contiguous
end=t0+1
while end in win: end+=1
print("coin-independent window",t0+1,"..",end-1)
# wires used in b-guarded gates
stack=[]; wires=set()
for n,(op,idx,c,b) in enumerate(OPS):
    if n<t0: 
        if op=="PUSH_CONDITION": stack.append(c)
        if op=="POP_CONDITION": stack.pop()
        continue
    if op=="PUSH_CONDITION": stack.append(c); continue
    if op=="POP_CONDITION": stack.pop(); continue
    if bit in stack or c==bit: wires|=set(idx)
    if n>t0+400: break
print("wires in block",sorted(wires))
# Q over window
basis={}; insert(basis,ONES); seen=set(); prev=None
for t in range(t0+1,end):
    s=S0[t]; ch=range(36) if prev is None else [i for i in range(36) if s[i]!=prev[i]]
    for i in ch:
        for j in range(36):
            v=s[i]&s[j]
            if v and v not in seen: seen.add(v); insert(basis,v)
    prev=s
    if len(basis)>NS//2: print("rank cap at",t); end=t+1; break
print("rank Q",len(basis))
r=reduce(basis,e0)
print("e in Q?",r==0)
import pickle; pickle.dump(dict(bit=bit,t0=t0,end=end,wires=sorted(wires),xs=xs),open(f"probe_{bit}.pkl","wb"))
# cubic search at a few times
def try_time(t,Sw):
    s=S0[t]; Sw=[i for i in Sw if s[i] and s[i]!=ONES]
    trip=list(itertools.combinations(Sw,3))
    # reduce monomials mod Q, solve r = sum c m
    B=dict(basis); tag={}
    vecs=[]
    for tr in trip:
        v=reduce(B,s[tr[0]]&s[tr[1]]&s[tr[2]]); vecs.append(v)
    # gaussian elimination tracking combos
    piv={}  # pivot-> (vec, combo)
    for i,v in enumerate(vecs):
        c=1<<i
        while v:
            p=v&-v
            if p in piv: v^=piv[p][0]; c^=piv[p][1]
            else: piv[p]=(v,c); break
    kern=[]
    # kernel: recompute
    piv2={}
    for i,v in enumerate(vecs):
        c=1<<i
        while v:
            p=v&-v
            if p in piv2: v^=piv2[p][0]; c^=piv2[p][1]
            else: piv2[p]=(v,c); break
        if not v: kern.append(c)
    v=r; c=0
    while v:
        p=v&-v
        if p in piv2: v^=piv2[p][0]; c^=piv2[p][1]
        else: return ("nosol",len(trip),len(kern))
    # search c + span(kern) for decomposable
    sols=[]
    K=kern[:18]
    for mask in range(1<<len(K)):
        cc=c
        for j in range(len(K)):
            if mask>>j&1: cc^=K[j]
        terms=[trip[i] for i in range(len(trip)) if cc>>i&1]
        dec=decomp(terms,Sw)
        if dec: return ("FOUND",dec,len(terms))
    return ("sol-not-decomposable",len(trip),len(kern))
def decomp(terms,Sw):
    if not terms: return "zero"
    # omega as set of triples; kernel of v -> v^omega
    idx={w:i for i,w in enumerate(Sw)}; n=len(Sw)
    om=set(frozenset(t) for t in terms)
    # build matrix: rows = 4-subsets, columns = basis vectors e_i; (e_i ^ omega) coefficient on 4-set T = [T-{i} in om] for i in T
    cols=[]
    for i in Sw:
        col=0; 
        for t in om:
            if i in t: continue
            T=frozenset(t|{i}); col|=1<<hash4(T,idx)
        cols.append(col)
    # kernel of linear map: find combos of columns summing to 0
    piv={}; kern=[]
    for j,v in enumerate(cols):
        c=1<<j
        while v:
            p=v&-v
            if p in piv: v^=piv[p][0]; c^=piv[p][1]
            else: piv[p]=(v,c); break
        if not v: kern.append(c)
    if len(kern)!=3: return None
    vec=[[Sw[j] for j in range(n) if kk>>j&1] for kk in kern]
    # verify wedge
    tri=set()
    import itertools as it
    a,b,cv=vec
    for i in a:
        for j in b:
            for l in cv:
                if len({i,j,l})==3: 
                    T=frozenset((i,j,l)); tri^={T}
    if tri==om: return vec
    return None
def hash4(T,idx):
    s=sorted(idx[w] for w in T); return s[0]+64*(s[1]+64*(s[2]+64*s[3]))
best=None
cand=sorted(set(range(t0+1,end,max(1,(end-t0)//25)))|{t0+1,end-1})
for t in cand:
    res=try_time(t,list(range(36)) if len(sys.argv)>4 else wires)
    print(t,res[0],res[1:] if res[0]!="FOUND" else res[1:],flush=True)
    if res[0]=="FOUND": best=(t,res); break
print("BEST",best)
