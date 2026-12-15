from chi63_replay import read
from itertools import product,combinations
from pathlib import Path
import json
L=read('child726.kmb'); C=1<<36; start,end=12205,12235
phase={12207:15,12209:15,12218:15,12220:15,12230:15,12235:15}
names=sorted(phase)
def rank(aa):
 d={}
 for a in aa:
  while a:
   n=a.bit_length()
   if n not in d:d[n]=a;break
   a^=d[n]
 return len(d)
def affine(labels):
 Q=[1<<i for i in range(36)];H={}
 for j,b in zip((14,28),labels):Q[j]=b*C
 for k in range(start,end+1):
  if k in phase:H[k]=Q[phase[k]]
  w=L[k-1].split();g=w[0]
  if g not in ('CCX','CX','X'):continue
  a=[int(i[1:])for i in w[1:]]
  if g=='X':Q[a[0]]^=C
  if g=='CX':Q[a[1]]^=Q[a[0]]
  if g=='CCX':
   u,v,t=a
   assert Q[u]in(0,C)
   if Q[u]:Q[t]^=Q[v]
 return Q,H
B={a:affine(a)for a in product(range(2),repeat=2)}
def res(w):
 A={a:[z&(C-1) for z in b]for a,b in w.items()}
 prs=[rank(x^y for x,y in zip(A[a],A[b]))for a,b in combinations(A,2)]
 ar=[rank(x^y for b in A if b!=a for x,y in zip(A[a],A[b]))for a in A]
 return dict(pairs=prs,stack=ar,lb=max(max(ar),(sum(prs)+3)//4))
out={};n=0
for use in ([],[12209],[12209,12220],[12209,12220,12235],names):
 w={a:D[0]+[D[1][i]for i in use]for a,D in B.items()}
 v=res(w);print(use,v,flush=True);out[n]=v;n+=1
def expr(x):return ' xor '.join('q'+str(i) if i<36 else '1' for i in range(37) if x>>i&1) or '0'
for a,(_,h)in B.items():print(a,[(k,expr(w))for k,w in h.items()])
Path('mio726_6CCX_live_observations.json').write_text(json.dumps(out))

