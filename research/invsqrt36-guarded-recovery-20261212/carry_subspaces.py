"""Exact adaptive carry model. Original InvSqrt circuit builder Syed Asad Ali.
Run with Python 3.12 and numpy. No KMB edits. See NOTICE.

Seven abstract carries e_i with e_i=maj(a_i,b_i,e_(i-1)), fixed entry
carry and available linear forms of data. p counts completed carry steps,
p=8 includes the last paid output update. At most three scratch qubits
span arbitrary binary combinations S of the first min(p,7) carries. R
is the phase debt reduced modulo S and every e_i with live predecessor.
A physical compiler must still realize each abstract move. Here we study
only this grammar, including in-place recomputation using a retained
predecessor, not arbitrary nonlinear partial sums or crossing row boundaries.
"""
from functools import lru_cache
import numpy as np,json
n=7
s=3
@lru_cache(None)
def add(S,w):return tuple(sorted(S+tuple(v^w for v in S)))
@lru_cache(None)
def basis(S):
 B=(0,);out=[]
 for v in S:
  if v not in B:out.append(v);B=add(B,v)
 return out
@lru_cache(None)
def sub(S):
 b=basis(S);d=len(b);subsets=[]
 for i in range(1,2**d):
  j=(i&-i).bit_length()-1;T=(0,)
  for k,x in enumerate(b):
   if k!=j:T=add(T,x^(b[j] if (i>>k)&1 else 0))
  subsets.append((T,b[j]))
 return subsets
@lru_cache(None)
def avail(S):
 T=S;mask=1
 for j in range(1,n):
  if 1<<(j-1) in S:mask|=1<<j
 for j in range(n):
  if (mask>>j)&1 and (1<<j) not in T:T=add(T,1<<j)
 return T,mask
@lru_cache(None)
def trans(s):
 p,S,R=s
 M=[];C=[]
 def canonical(p,S,r):return (p,S,min(x^r for x in avail(S)[0]))
 for T,e in sub(S):
  M.append((canonical(p,T,R),canonical(p,T,R^e)))
 for i in range(min(n,p+1)):
  u=1<<i
  if not avail(S)[1]&u or u in S:continue
  if len(S)<2**smax:C.append(canonical(max(i+1,p),add(S,u),R))
  for T,e in sub(S):
   if i==p:continue
   if i==0 or u>>1 in T:
    C.append(canonical(p,add(T,e^u),R))
 for i in range(1,min(n,p)):
  if not avail(S)[1]&(1<<(i-1)):continue
  rr=canonical(p,S,R^(1<<i))
  if rr!=s:C.append(rr)
 if p==n and (1<<(n-1)) in S:C.append((p+1,S,R))
 return M,C
smax=s;start=(0,(0,),0);goal=(n+1,(0,),0)
todo={start};seen=set()
while todo:
 z=todo.pop();seen.add(z);M,C=trans(z)
 for a in C+[y for ab in M for y in ab]:
  if a not in seen:todo.add(a)
states=sorted(seen,key=lambda z:len(z[1]));ids={z:k for k,z in enumerate(states)}
Mmeas=[[] for _ in range(smax+1)];Ccomp=[]
for i,z in enumerate(states):
 M,C=trans(z)
 for a,b in M:Mmeas[len(z[1]).bit_length()-1].append((i,ids[a],ids[b]))
 for a in C:Ccomp.append((i,ids[a]))
Ms=[np.array(l).T for l in Mmeas if len(l)]
i,a=np.array(Ccomp).T
# A horizon bounds paid operations only. HMR strictly decreases the
# dimension of S, so each layer closes free actions in increasing dimension.
V=np.full(len(states),np.inf)
first=None
for t in range(35):
 W=np.full(len(states),np.inf)
 W[ids[goal]]=0.
 np.minimum.at(W,i,V[a]+1)
 for j,k,l in Ms:
  np.minimum.at(W,j,(W[k]+W[l])/2)
 if first is None and W[ids[start]]==10.25:first=t
 if np.array_equal(W,V) and np.all(np.isfinite(W)):break
 V=W
else:raise AssertionError('fixed point not reached')
# Check a global potential using only integer arithmetic. These Bellman
# inequalities lower-bound every terminating strategy in the same grammar.
D=16
U=(V*D).astype(np.int64)
assert np.all(U==V*D)
assert U[ids[goal]]==0 and U[ids[start]]==164
assert np.all(U[i]<=D+U[a])
for j,k,l in Ms:assert np.all(2*U[j]<=U[k]+U[l])
print(json.dumps(dict(carries=n,scratch=smax,states=len(states),
      measurement_choices=sum(len(q)for q in Mmeas),paid_choices=len(Ccomp),
      fixed_point_horizon=t,first_horizon_for_optimum=first,
      potential_unit='1/16',lower_bound='41/4',horizon_solution='41/4'),indent=2))
