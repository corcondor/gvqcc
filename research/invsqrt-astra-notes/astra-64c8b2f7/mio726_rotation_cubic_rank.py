import numpy as np
from itertools import combinations
import markerReplay as M
X=list(map(int,np.unique(np.r_[np.arange(1,2049),np.linspace(1,3133452,8192,dtype=int)])))
M.K=['']+M.read('child726.kmb')
M.K=[('Z '+w.split()[1]) if w.startswith('Z_POW ') else w for w in M.K]
want={12207:15,12209:15,12218:15,12220:15,12230:15,12235:15,12238:15,12242:18}
obs={}
for k,g,p,h,q,b in M.replay(X,0,12242):
 if k==12205: Q=tuple(q)
 if k in want:obs[k]=q[want[k]]
one=(1<<len(X))-1
def elim(d,x):
 while x and x.bit_length() in d:x^=d[x.bit_length()]
 return x
def span(vals):
 d={}
 for x in vals:
  x=elim(d,x)
  if x:d[x.bit_length()]=x
 return d
def quad(v):return span([one]+v+[a&b for a,b in combinations(v,2)])
local=[Q[i]for i in (8,9,10,14,15,18,28)]
for name,base in [('local',span([one]+local)),('local_quad',quad(local)),('all',span([one,*Q])),('all_quad',quad(list(Q)))]:
 print(name,len(base),[(k,elim(base,q).bit_count()) for k,q in obs.items()])
print('inputs',len(X))
rot=[obs[k] for k in [12209,12220,12235]]
basis=quad(list(Q))
print("rot rank modulo 2",len(span([elim(basis,v) for v in rot])))
print("all output phase rank modulo 2",len(span([elim(basis,v) for v in obs.values()])))
# Instrument elimination so proof consists of explicit XOR subsets of inputs.
d={}
for v in [one,*Q]+[a&b for a,b in combinations(Q,2)]+rot:
 v=elim(d,v)
 if v:d[v.bit_length()]=v
print("residual frequencies",[(k,elim(basis,v).bit_count()) for k,v in obs.items()])
# Recover unique simple formula from local variables for q18 HMR input.
L=[8,9,10,14,18,28]
loc=[('1',one)]+[(f'q{i}',Q[i])for i in L]+[(f'q{i}*q{j}',Q[i]&Q[j])for i,j in combinations(L,2)]
D={}
def red(v,mask):
 while v and v.bit_length() in D:
  x,m=D[v.bit_length()];v^=x;mask^=m
 return v,mask
for j,(_,v) in enumerate(loc):
 v,m=red(v,1<<j)
 if v:D[v.bit_length()]=v,m
v,m=red(obs[12242],0);assert not v
print("q18 HMR:",[n for j,(n,_) in enumerate(loc)if (m>>j)&1])
