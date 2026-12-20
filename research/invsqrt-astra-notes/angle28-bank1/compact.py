# python compact.py path/to/restored/basis
import os,sys
from pathlib import Path
D=Path(__file__).resolve().parent
os.chdir(sys.argv[1]);sys.path.insert(0,os.getcwd())
from core import *
import emit
from emit import Roll
emit.HOLD=14
d=14
u=int.from_bytes(bytes.fromhex((D/'reg.hex').read_text()),'little')
def getbits(n):
 global u
 v=u&((1<<n)-1);u>>=n;return v
sequence=[(getbits(i),getbits(i))for i in range(14,92)]
O=[getbits(7)for i in range(95)]
assert sorted(O)==list(range(95))
P=json.load(open("shearmatch1.json"))
A=160
low=[85,102,120,68,80,96,64]
def mixed(j):
 a,b,y=P[j]
 return [W[2*j+1]|(a<<A),W[2*j]|(b<<A)]
def l(j):return low[j]<<A
def inh(v):return md.mask([v>>((i%16)+16*(i//128))&1 for i in range(1219)])
def plan(d):
 order,seq=O,sequence
 high=R[:14]
 for a,b in seq:high.append(val(a,high)&val(b,high))
 pins=[l(0)^R[14],l(1)^R[15],l(2)]
 V=high+[l(i)for i in range(7)]
 ts=sum([mixed(j)for j in order],[])
 rng=random.Random(12877);S=[];M=(1<<160)-1
 fresh=high[:]
 for i,t in enumerate(ts):
  B=span(V);res,j=proj(B,t)
  if not res:
   S.append(None);continue
  fut=R[:14]+pins+ts[(i&~1):]
  for z in orth(fut,167):
   p=sum(((h&z).bit_count()%2)<<q for q,h in enumerate(V))
   if p&((1<<92)-1):break
  else:raise RuntimeError((i,len(span(fut)),len(span(V+fut))))
  j=next(ix(p));assert j>=14
  for h in ix(p^(1<<j)):V[h]^=V[j]
  Y=V[:j]+V[j+1:92]
  u=t^val(express(span(low),t>>160),V[92:])
  assert u<=M
  a,b,c=pairmake(Y,u,rng)
  def put(x):
   m=(1<<j)-1;return x&m|(x&~m)<<1
  V[j]=u
  assert len(span(V))==99
  S.append((p,j,*map(put,(a,b,c)),u));fresh.append(u)
 assert len(fresh)==len(span(fresh))==160-d
 C=[express(span(fresh),t)for t in T0]
 print('mix',len(fresh),sum(bool(v and v[0]>>92) for v in S),[i for i,v in enumerate(S) if v and v[0]>>92],flush=True)
 return order,seq,high,C,S,ts,V
class Flow(Roll):
 def emit28(s,order,seq,V,C,S,ts,final):
  s.tag()
  for i,(a,b)in enumerate(seq):s.prod(s.h(a),s.h(b),[s.W[14+i]],'initial')
  for i,g in enumerate(R[14:16]):s.aff(4+i,s.h(express(span(V),g)))
  LT=[(4,5),(4,6),(5,6),(4,126)]
  for j,(a,b)in enumerate(LT):s.prod([a],[b],[124+j],'low')
  L=trans([0]+[(U[0]>>(30*j))&((1<<30)-1)for j in range(7)],30)
  for a,b,y in P:
   for t in ix(y):L[t]^=(a&b)<<1
  for y,m in zip(s.P,L):s.aff(y,s.low(m))
  for y,m in zip(s.P,C):s.aff(y,s.h(m&((1<<92)-1)))
  V=V[:]+[l(i)for i in range(7)];s.W=s.W+s.L[1:]
  data=92
  for i,item in enumerate(S):
   if item:
    p,j,a,b,c,u=item
    for q in ix(p^(1<<j)):
     s.cx(s.W[j],s.W[q]);V[q]^=V[j]
    s.phase(j,[q for q in range(92)if q!=j],V)
    s.prod(s.h(a),s.h(b),[s.W[j]],'live')
    s.aff(s.W[j],s.h(c));V[j]=u
    for y,m in zip(s.P,C):
     if m>>data&1:s.cx(s.W[j],y)
    data+=1
   if i%2:
    B=span(V)
    a,b=[express(B,t)for t in ts[i-1:i+1]]
    s.prod(s.h(a),s.h(b),s.out(P[order[i//2]][2]),'mixed')
  assert V==final
  # Compute both directions of the high-data CZ map.

  def twice(a):return a|(a<<1219)
  H=[twice(inh(a))for a in V[:92]]
  D=[a|(b<<1219) for i,(a,b)in enumerate(zip(md.getwords(1),md.getwords(0)))if i%7!=6]
  pairs=[(q,h)for q in range(30)for h in range(92)]
  B=span([H[h]&D[q]for q,h in pairs])
  print("rank",len(B),flush=True)
  x,y,z=md.addr[4:7];x^=inh(R[14]);y^=inh(R[15])
  for j,a in enumerate([x&y,x&z,y&z,x&y&z]):
   u=twice(a^inh(V[95+j]^l(3+j)))
   t=express(B,u)
   print('phase',len(s.O),s.W[95+j],t.bit_count())
   s.erase(s.W[95+j])
   for i in ix(t):
    q,h=pairs[i]
    s.O.append(Op(144,(s.P[q],),None,0) if not h else Op(160,(s.P[q],s.W[h]),None,0))
  for i,g in enumerate(R[14:16]+[0]):s.aff(4+i,s.h(express(span(V[:92]),g^V[92+i]^l(i))))
  s.finish(V[:92]);s.tag()
s=Flow(92);s.emit28(*plan(d));save(1,s,D/'small')
