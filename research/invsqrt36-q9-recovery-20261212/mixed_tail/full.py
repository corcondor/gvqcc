import os
from pathlib import Path
import sys, json, subprocess, itertools
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(next(d for p in HERE.parents for d in (p/'space',p/'paper/space') if (d/'transport.py').exists())))
from transport import *
SC=sym.N
T=[17110,17263,17270,17389,17418,17429,17526,17535,17555]
def collect(X):
 V={}
 for i in T:
  X.apply(s[X.clock:i]);assert not any(any(y) for y in X.q)
  V[i]=[y.get(frozenset(),0) for y in X.q]+[sym.ALL]
 m=V[17270]
 TAR={'q10':m[10],'p':V[17110][23],'q14':V[17389][14],'q8':m[8],'next':V[17555][8]}
 for name,l,h in [('b87',17270,17283),('b88',17283,17305),('b77',17305,17332),('b76',17332,17345)]:
  f=0
  for o in s[l:h]:
   op,*args=o.split()
   if op in ['Z','CZ','NEG']:
    v=sym.ALL
    for y in args:v&=m[int(y[1:])]
    f^=v
  TAR[name]=f
 return V,TAR
def mix(q):
 q=q.copy()
 q[33]^=q[10];q[10]=0
 return q
def probe(q,x):
 B={};insert(sym.ALL,B,1<<36)
 ids=[i for i,w in enumerate(q) if insert(w,B,1<<i) is None]
 terms=[];rels=[]
 for a,b in itertools.combinations(ids,2):
  w=insert(q[a]&q[b],B,1<<(40+len(terms)));terms.append((a,b))
  if w is not None:rels.append(w)
 u,sol=reduce(x,B)
 if u:return -1,None
 def rank(v):
  M=[0]*40
  for i in positions(v>>40):
   a,b=terms[i];M[a]^=1<<b;M[b]^=1<<a
  return ' '.join(map(str,M))
 data=str(len(rels))+'\n'+'\n'.join(map(rank,[sol]+rels))
 a,f=map(int,subprocess.check_output([os.environ['RANKS']],input=data,text=True).split())
 w=sol
 for i in positions(f):w^=rels[i]
 return a,[(i,i)for i in positions(w%(1<<40))]+[terms[i] for i in positions(w>>40)]
V,tar=collect(X)
cases=[(17389,[],['q10','b87','b88','b77','b76','p']),(17418,[],['q14']),(17429,[],['q8']),(17535,[],['q10']),(17535,['q8'],['q10','q14','p']),(17535,['q14'],['q10']),(17535,['q14','q8'],['q10','next'])]
res=[]
for t,extra,targets in cases:
 vs=mix(V[t])+[tar[k] for k in extra]
 for k in targets:
  c,L=probe(vs,tar[k])
  res.append(dict(cut=t,extra=extra,target=k,min_products=c,terms=L))
  print(t,extra,k,c,file=sys.stderr,flush=True)
sym.N=3133452;sym.ALL=(1<<sym.N)-1;sym.ONE=sym.scalar(sym.ALL)
V,tar=collect(sym.State())
for z in res:
 if not z['terms']:continue
 q=mix(V[z['cut']])+[tar[k] for k in z['extra']]
 h=tar[z['target']]
 for a,b in z['terms']:h^=q[a]&q[b]
 z['full_failed']=h.bit_count()
 print(z['cut'],z['extra'],z['target'],h.bit_count(),file=sys.stderr,flush=True)
 assert not h
print(json.dumps(res,indent=1))
