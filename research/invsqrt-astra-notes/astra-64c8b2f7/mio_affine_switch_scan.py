from chi63_replay import read
from pathlib import Path
from itertools import product,combinations
from collections import Counter
import json,sys,time,math
C=1<<36
def rank(vv):
 D={}
 for v in vv:
  while v:
   x=v.bit_length()
   if x in D:v^=D[x]
   else:D[x]=v;break
 return len(D)
def scans(fp):
 L=read(fp); P=[];depth=0
 for k,l in enumerate(L,1):
  w=l.split();op=w[0]
  if op=='PUSH_CONDITION':depth+=1;continue
  if op=='POP_CONDITION':depth-=1;continue
  if op=='HMR':P.append((k,'barrier',[]));continue
  if op not in ('CX','X','SWAP','CCX','CSWAP'):continue
  P.append((k,op,[int(x[1:])for x in w[1:]])if not depth and 'if'not in w else (k,'barrier',[]))
 def fit(seq,labels):
  mats=[]
  for bits in product(range(2),repeat=len(labels)):
   Q=[1<<j for j in range(36)]
   for i,b in zip(labels,bits):Q[i]=b*C
   for k,op,a in seq:
    if op=='X':Q[a[0]]^=C
    if op=='CX':Q[a[1]]^=Q[a[0]]
    if op=='SWAP':i,j=a;Q[i],Q[j]=Q[j],Q[i]
    if op=='CCX':
     i,j,t=a
     if Q[i] not in (0,C):i,j=j,i
     if Q[i] not in (0,C):return
     if Q[i]:Q[t]^=Q[j]
    if op=='CSWAP':
     c,i,j=a
     if Q[c] not in (0,C):return
     if Q[c]:Q[i],Q[j]=Q[j],Q[i]
   mats.append([v&(C-1) for v in Q])
  pair=[rank(x^y for x,y in zip(a,b))for a,b in combinations(mats,2)]
  anchor=[rank(x^y for j,b in enumerate(mats)if j!=i for x,y in zip(a,b))for i,a in enumerate(mats)]
  d=len(mats)//2
  return max(max(pair),max(anchor),(sum(pair)+d*d-1)//(d*d)),pair,anchor
 ret=[]
 for i,(k,g,a) in enumerate(P):
  if g not in ('CCX','CSWAP'):continue
  labels={frozenset()}; counts=0;cands=[]
  for j in range(i,min(i+150,len(P))):
   end,op,p=P[j]
   if op=='barrier' or end-k>140:break
   if op not in ('CCX','CSWAP'):continue
   choices=p[:(2 if op=='CCX' else 1)]
   labels={a|{b}for a in labels for b in choices if len(a|{b})<=2}
   if not labels:break
   counts+=1
   if counts>=5:cands.append((j,counts,list(labels)))
   if counts>=24:break
  for j,n,groups in cands[::-1]:
   M=[(x,tuple(sorted(a)))for a in groups if a for x in (fit(P[i:j+1],a),)if x is not None]
   if M:
    (b,rr,ar),a=max(M)
    assert b<=n,(fp,k,P[j][0],n,b,a,rr,ar)
    ret.append(dict(k=k,end=P[j][0],old=n,lb=b,labels=a,pair=rr,stack=ar))
    break
 # Ignore contained duplicates for ranking the relaxed candidates, not for the count of distinct start sites.
 openw=sorted([q for q in ret if q['lb']<q['old']],key=lambda q:(q['old']-q['lb'],q['old']),reverse=True)
 best=[]
 for z in openw:
  if not any(max(z['k'],p['k'])<=min(z['end'],p['end']) for p in best):best.append(z)
 print(fp,'tested windows',len(ret),'tight',sum(w['lb']==w['old']for w in ret),'slack',len(openw),flush=True)
 print('uncovered distinct',len(best),'best8',best[:8],flush=True)
 Path(f'mio_affine_switch_{Path(fp).stem}.json').write_text(json.dumps(dict(all=ret,best=best)))
for f in sys.argv[1:]:scans(f)

