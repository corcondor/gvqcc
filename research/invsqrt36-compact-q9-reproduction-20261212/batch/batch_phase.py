"""Test all repeated-stage cubic debts against the actual suffix quadratic span."""
from itertools import combinations_with_replacement
import inspect,re,textwrap,json,sys
import sym,kickmix,numpy as np
S=str(kickmix.Circuit.from_file('early36.kmb')).splitlines()[23:]
records=[]
for i in range(9286,10810):
 if not S[i].startswith('CCZ '):continue
 g=i
 while not S[g].startswith('PUSH_CONDITION'):g-=1
 b=S[g].split()[-1]
 h=g-1
 while not (S[h].startswith('HMR ') and S[h].split()[-1]==b):h-=1
 records.append((i,g,b,h))
assert len(records)==39
N=int(sys.argv[1]) if len(sys.argv)>1 else 8192
sym.N=N;sym.ALL=(1<<N)-1;sym.ONE=sym.scalar(sym.ALL)
t=sym.State()
x=np.random.default_rng(548).integers(1,3133453,N,dtype='u4');x[:N//2]=np.arange(1,N//2+1)
t.q=[sym.scalar(int.from_bytes(np.packbits(x>>j&1,bitorder='little'),'little')) for j in range(22)]+[{} for j in range(14)]
t.apply(S[:records[0][3]])
src=textwrap.dedent(inspect.getsource(sym.State.apply)).replace("    check(self.stack == [ONE], 'unclosed condition')","    return")
exec(src,sym.__dict__);step=sym.apply
G={}
F={}
get=lambda q:q.get(frozenset(),0) if not any(q) else None
bits_by_ccz={i:b for i,g,b,h in records}
for k in range(t.clock,11015):
 if len(t.stack)==1:
  G[k]=tuple(get(q) for q in t.q)+(sym.ALL,)
 if k in bits_by_ccz:
  b=bits_by_ccz[k]
  v=sym.ONE
  # Reduce the quantum factors on the branch where the existing CCZ runs;
  # exclude if there are residual dependence on unrelated measurement histories.
  variable=next(iter(t.bits[b]))
  assert len(variable)==1 and t.bits[b][variable]==sym.ALL
  for q in S[k].split()[1:4]:
   A={}
   for m,y in t.q[int(q[1:])].items():
    j=m-variable; A[j]=A.get(j,0)^y
   v=sym.mul(v,{m:y for m,y in A.items() if y})
  F[k]=get(v)
  assert F[k] is not None
 step(t,[S[k]])
cols={};prev=None
for k,V in G.items():
 if V==prev:continue
 cols[k]=[(V[a]&V[b],a,b) for a,b in combinations_with_replacement(range(37),2)
           if V[a] and V[b] and (prev is None or V[a]!=prev[a] or V[b]!=prev[b])]
 prev=V
out=[]
for j,(i,g,b,h) in enumerate(records):
 B={};seen=set();L=[]
 def reduce(x,c=0):
  while x:
   v=B.get(x.bit_length())
   if v is None:break
   a,w=v;x^=a;c^=w
  return x,c
 last=next((k for k in range(i+1,11014) if S[k]=='POP_CONDITION'))
 spans={};cert=[]
 for k in range(h+1,min(11014,i+255)+1):
  V=G.get(k)
  if V is None:continue
  entries=cols.get(k,()) if k!=h+1 else [(V[a]&V[c],a,c) for a,c in combinations_with_replacement(range(37),2) if V[a] and V[c]]
  for v,a,c in entries:
   if v in seen or not v:continue
   seen.add(v)
   r,w=reduce(v,1<<len(L))
   if r:B[r.bit_length()]=r,w;L.append((k,a,c))
  r,w=reduce(F[i])
  if not r:cert=[p for n,p in enumerate(L) if w>>n&1];break
 out.append(dict(stage=j//3+1,kind=j%3,op=i,h=h,bit=b,rank=len(B),match=bool(cert),terms=cert))
 print(j//3+1,j%3,i,len(B),len(cert),flush=True)
json.dump(dict(samples=N,rows=out),open('batch_phase.json','w'),indent=2)
