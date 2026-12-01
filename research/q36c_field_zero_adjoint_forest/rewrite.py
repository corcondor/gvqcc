# SPDX-License-Identifier: Apache-2.0
"""Exact field-factor zero predicate, temporal AND forest and transposed HMR debt.
The replacement is only admitted when the physical affine offset factorizes
on path-certified constants. No probabilistic predicate or sampled identity."""
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys, struct, json
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'q36c_temporal_field_projection'))
from build import Tape,sha,PARENT,inds,xor,basis,express,independent,mv,inv,trans,cx,linear,verify_phase

SITES=[
 (117278019,117282297,[5,15,30,44,48,67,98,103,121,123,131,146,156,162,163,190,210,255,261,276,307,328,379,837],[63,112,115,179,189,243]),
 (123187327,123191580,[1,9,26,30,54,72,81,85,97,146,151,162,179,188,189,219,232,243,277,280,287,347,359,379],[44,78,131,163,168,328])]
CONST=900
BASEBITS=691866
BIGKEY=1<<60
def gate(op,a=0,b=0,t=0,bit=0,c=0):return (op,a,b,t,bit,c)
def bitcopy(dst,src):return [gate(64,bit=dst),gate(194,bit=dst,c=src)]
def readconstants(path):
 out={}
 for l in open(path):
  if not l.startswith('CONSTANTS '):continue
  _,i,_,depth,v=l.split()
  assert len(v)==900 and all(c in '012' for c in v)
  out[int(i)]=(int(depth),list(map(int,v)))
 return out
def certify_field(T):
 def mul(x,y):return xor(T[i][j] for i in inds(x) for j in inds(y))
 AA=[T[i][0] for i in range(24)];BB=T[0]
 ia,ib=inv(AA),inv(BB)
 U=[[mul(ia[i],ib[j]) for j in range(24)] for i in range(24)]
 def m(x,y):return xor(U[i][j] for i in inds(x) for j in inds(y))
 e=T[0][0];N=(1<<24)-1
 assert e
 assert all(m(e,1<<i)==1<<i==m(1<<i,e) for i in range(24))
 assert all(U[i][j]==U[j][i] for i in range(24) for j in range(24))
 assert all(m(U[i][j],1<<k)==m(1<<i,U[j][k]) for i in range(24) for j in range(24) for k in range(24))
 def pow_(x,n):
  z=e
  while n:
   if n&1:z=m(z,x)
   x=m(x,x);n//=2
  return z
 g=next((g for g in range(2,257) if pow_(g,N)==e and all(pow_(g,N//p)!=e for p in [3,5,7,13,17,241])),None)
 assert g is not None
 print('FIELD_CERTIFICATE',g,'unit',e,'associativity',24**3,'all_nonzero_cyclic_order',N,flush=True)
 return mul

def extract(tape,site,constants):
 start,cut,W,C=site;end=cut+250
 assert verify_phase(tape.read(cut,end),W,C)==(Fraction(59,2),31)
 rows=tape.read(start,cut)
 q=[1<<(w+1) for w in range(900)];products=[]
 for op,a,b,t,bit,c in rows:
  assert op in (17,33,34,49)
  if op==17:q[a]^=1
  elif op==33:q[b]^=q[a]
  elif op==34:q[a],q[b]=q[b],q[a]
  else:
   assert q[a].bit_length()<=901 and q[b].bit_length()<=901
   products.append((q[a],q[b]));q[t]^=1<<(900+len(products))
 assert len(products)==99
 A=[x&((1<<901)-1) for x in q];bb=basis(A+[1]);assert len(bb)==901
 aa=[express(a,bb) for a,b in products];ab=[express(b,bb) for a,b in products]
 D=[sum(((q[w]>>(901+j))&1)<<i for i,w in enumerate(W)) for j in range(99)]
 assert all(q[w]>>901==0 for w in range(900) if w not in W)
 assert all(x is not None and x>>900==0 and not any(x>>w&1 for w in W) for x in aa+ab)
 LF=independent(aa);RF=independent(ab);assert len(LF)==len(RF)==24
 a=[express(x,basis(LF)) for x in aa];b=[express(x,basis(RF)) for x in ab]
 T=[[xor(z for x,y,z in zip(a,b,D) if x>>i&1 and y>>j&1) for j in range(24)] for i in range(24)]
 mul=certify_field(T)
 depth,cs=constants[start];cutdepth,cs2=constants[cut];assert depth==cutdepth and depth>0
 known=xor(1<<(w+1) for w in range(900) if cs[w]!=2)
 ones=xor(1<<(w+1) for w in range(900) if cs[w]==1)
 def restrict(x):return (x&~known)^((x&ones).bit_count()&1)
 affine=[restrict(x) for x in A]
 actual=[restrict(mv(A+[1],x)) for x in LF+RF]
 b0=basis(actual+[1])
 off=[express(affine[w],b0) for w in W]
 independent_offsets=sum(x is None for x in off)
 wrank=len(basis([affine[w] for w in W]))
 lrank=len(basis(actual[:24]+[1]))-1;rrank=len(basis(actual[24:]+[1]))-1
 print('SEAM',start,'known_zero',cs.count(0),'known_one',cs.count(1),'affine_output_rank',wrank,'offset_outside_factor_span',independent_offsets,'left_rank',lrank,'right_rank',rrank,flush=True)
 # Capture actual original 24 output measurements. They must not contain
 # intervening reads or branch effects.
 oldhm=tape.read(end,end+24)
 assert all(op==80 for op,a,b,t,bit,c in oldhm)
 ids={w:(bit,end+j) for j,(op,w,b,t,bit,c) in enumerate(oldhm)}
 assert set(ids)==set(W)
 if independent_offsets:
  return None
 P=[sum(((f>>i)&1)<<j for j,f in enumerate(off)) for i in range(24)]
 Q=[sum(((f>>(24+i))&1)<<j for j,f in enumerate(off)) for i in range(24)]
 c0=sum(((f>>48)&1)<<j for j,f in enumerate(off))
 r0=mv(inv(T[0]),P[0]);l0=mv(inv([T[i][0] for i in range(24)]),Q[0])
 fact=all(mul(1<<i,r0)==P[i] and mul(l0,1<<i)==Q[i] for i in range(24)) and mul(l0,r0)==c0
 print('FACTOR_TEST',start,'shifts',l0,r0,'constant',c0,'exact',int(fact),flush=True)
 if not fact:return None
 # The entire linear offset is cleared in the physical factor chart.
 assert all(affine[w]==0 for w in C), 'scratch C is not exactly zero'
 forms=[x&~xor(1<<w for w in C) for x in LF+RF]
 assert all(not any(x>>w&1 for w in W+C) for x in forms)
 cols=trans(forms,900);pv=[];cols_p=[];bb={}
 for w,c in enumerate(cols):
  if w in W or w in C:continue
  if express(c,bb) is None:pv.append(w);cols_p.append(c);bb=basis(cols_p)
  if len(pv)==48:break
 assert len(pv)==48
 chart=linear(cols_p,pv)
 for w,c in enumerate(cols):
  if w not in pv:
   for i in inds(c):chart.append(cx(w,pv[i]))
 # Independently check physical affine chart, not just matrix rank.
 z=[1<<w for w in range(900)]
 for op,a,b,t,bit,c in chart:
  assert op==33;z[b]^=z[a]
 assert [z[w] for w in pv]==forms
 L,R=pv[:24],pv[24:]
 clear=[]
 for j,w in enumerate(W):
  f=off[j]
  if f>>48&1:clear.append(gate(17,w))
  for i in inds(f&((1<<48)-1)):clear.append(cx(pv[i],w))
 shifts=[gate(17,L[i]) for i in inds(l0)]+[gate(17,R[i]) for i in inds(r0)]
 # Any other affine-known-zero non-pivot is a clean reusable work line.
 clean=sorted(set(W)|{w for w in range(900) if affine[w]==0 and w not in pv})
 assert set(C)<=set(clean) and not set(clean)&set(pv)
 print('CLEAN_FOREST_BANK',start,len(clean),flush=True)
 # Exact affine inconsistency screen: the shifted factor can never be zero.
 # This is a true constraint, not a sample-based claim.
 def impossible(fs,shift):
  b=basis([f^((shift>>i)&1) for i,f in enumerate(fs)])
  return express(1,b) is not None
 left_impossible=impossible(actual[:24],l0)
 right_impossible=impossible(actual[24:],r0)
 return dict(start=start,cut=cut,end=end,W=W,C=C,rows=rows,T=T,L=L,R=R,
             chart=chart,clear=clear,shifts=shifts,clean=clean,ids=ids,
             left_impossible=left_impossible,right_impossible=right_impossible)

# Exact symbolic phase polynomial. Inputs are zero-literals after the
# coordinate negation; no exponential expansion in signed input literals.
def add(a,b):return a^b
def prod(a,b):
 out=set()
 for x in a:
  for y in b:
   z=x|y
   if z in out:out.remove(z)
   else:out.add(z)
 return out
ZERO=set();ONE={frozenset()}
def atom(x):return {frozenset([x])}
def monom(xs):return {frozenset(xs)}
def cert_phase(rows,L,R,clean,skipL,skipR):
 q={w:(ZERO.copy() if w in clean else atom(w)) for w in range(900)}
 initial={w:v.copy() for w,v in q.items()}
 phase=set();coins={};guards=[];paid=Fraction(0);hm=Fraction(0)
 def addphase(x,guard=None):
  nonlocal phase
  for g,_ in guards:x=prod(x,g)
  if guard is not None:x=prod(x,coins[guard])
  phase^=x
 for o,a,b,t,bit,c in rows:
  op=o&127
  if op==1:
   if o&128:guards.append((coins[c],{w:q[w].copy() for w in clean}))
   else:
    _,before=guards.pop()
    assert all(q[w]==v for w,v in before.items())
   continue
  assert not (o&128 and op not in (16,32,48))
  if op in (48,49):paid+=Fraction(1,2**(len(guards)+bool(o&128)))
  if op==17:q[a]=add(q[a],ONE)
  elif op==49:
   assert not q[t];q[t]=prod(q[a],q[b])
  elif op==80:
   assert bit not in coins and a in clean
   hm+=Fraction(1,2**len(guards));coins[bit]=atom(1000+bit)
   addphase(prod(q[a],coins[bit]));q[a]=set()
  elif op==16:addphase(q[a],c if o&128 else None)
  elif op==32:addphase(prod(q[a],q[b]),c if o&128 else None)
  elif op==48:addphase(prod(prod(q[a],q[b]),q[t]),c if o&128 else None)
  else:raise ValueError(op)
 assert not guards and q==initial
 A=ZERO if skipL else monom(L)
 B=ZERO if skipR else monom(R)
 assert phase==(A^B^prod(A,B))
 return paid,hm

class Forest:
 def __init__(self,startbit,oldkeys):
  self.nextbit=startbit;self.oldkeys=list(oldkeys);self.rows=[];self.keys=[];self.harvest=[];self.depth=0;self.newkey=BIGKEY+startbit*100
 def emit(self,op,a=0,b=0,t=0,bit=0,c=0):self.rows.append(gate(op,a,b,t,bit,c))
 def measure(self,w):
  bit=self.nextbit;self.nextbit+=1
  if not self.depth and len(self.harvest)<len(self.oldkeys):
   self.keys.append(self.oldkeys[len(self.harvest)]);self.harvest.append(bit)
  else:self.keys.append(self.newkey);self.newkey+=1
  self.emit(80,w,bit=bit);return bit
 def begin(self,b):self.emit(129,c=b);self.depth+=1
 def end(self):assert self.depth;self.emit(1);self.depth-=1
 def phase(self,terms,free):
  # Exact conjunction phase: (n-3) live ANDs, CCZ and HMR cleanup.
  n=len(terms);assert n>=1
  if n==1:self.emit(16,terms[0]);return
  if n==2:self.emit(32,*terms);return
  if n==3:self.emit(48,*terms);return
  assert len(free)>=n-3
  cur=terms[0];nodes=[]
  for j in range(1,n-2):
   w=free[j-1];self.emit(49,cur,terms[j],w);nodes.append((w,cur,terms[j]));cur=w
  self.emit(48,cur,terms[-2],terms[-1])
  for w,a,b in reversed(nodes):
   m=self.measure(w);self.emit(160,a,b,c=m)
 def union(self,L,R,clean,skipL,skipR):
  if skipL and skipR:return
  if skipL or skipR:self.phase(R if skipL else L,clean);return
  n,m=len(L),len(R);assert n==m==24
  if len(clean)>=2*(n-1):
   # Fully cached two flags: one AND per internal node, all HMR debt free.
   nodes=[];roots=[]
   for i,terms in enumerate((L,R)):
    cur=terms[0]
    for j in range(1,n):
     w=clean[i*(n-1)+j-1];self.emit(49,cur,terms[j],w);nodes.append((w,cur,terms[j]));cur=w
    roots.append(cur)
   self.emit(16,roots[0]);self.emit(16,roots[1]);self.emit(32,*roots)
   for w,a,b in reversed(nodes):
    bcoin=self.measure(w);self.emit(160,a,b,c=bcoin)
   return
  # Keep a minimal-span forest of prefix anchors while evaluating R.
  # More retained anchors decrease expected HMR repayment paid and depth.
  keep=min(n-1,len(clean)-(m-2))
  if len(clean)<n-1 or keep<1:raise ValueError('not enough exact clean work for factor forest')
  lens=[(n-1)//keep+(i<(n-1)%keep) for i in range(keep)]
  ends=[];j=1
  for z in lens:j+=z;ends.append(j)
  assert ends[-1]==n
  live={1:L[0]};free=list(clean)
  for j in range(2,n+1):
   w=free.pop(0);self.emit(49,live[j-1],L[j-1],w);live[j]=w
  for j in reversed(range(2,n+1)):
   if j in ends:continue
   w=live.pop(j);bcoin=self.measure(w);self.emit(160,live[j-1],L[j-1],c=bcoin);free.append(w)
  assert len(free)>=m-2
  flag=live[n]
  self.emit(16,flag);self.emit(17,flag)
  self.phase([flag]+R,sorted(free))
  self.emit(17,flag)
  for j in reversed(ends):
   w=live.pop(j);bcoin=self.measure(w);free.append(w)
   k=max(live)
   self.begin(bcoin);self.phase([live[k]]+L[k:j],sorted(free));self.end()
  assert list(live)==[1]
  print('FOREST_ANCHORS',keep,'gaps',lens,'work',len(clean),flush=True)

def build(site,startbit):
 W,C,L,R=site['W'],site['C'],site['L'],site['R']
 oldkeys=[site['ids'][w][1] for w in W]
 fb=Forest(startbit,oldkeys)
 fb.union(L,R,site['clean'],site['left_impossible'],site['right_impossible'])
 phase_paid,phase_hmr=cert_phase(fb.rows,L,R,site['clean'],site['left_impossible'],site['right_impossible'])
 # Preserve all old external measurement outcomes even when the new forest
 # needs fewer unconditional measurements. Extra draws are on a clean line.
 while len(fb.harvest)<24:fb.measure(site['clean'][0])
 assert fb.depth==0
 paid_before=99+Fraction(59,2)
 print('FOREST_COST',site['start'],'conditional_paid',str(paid_before),'->',str(phase_paid),
       'static_HMR',55,'->',sum((g[0]&127)==80 for g in fb.rows),
       'conditional_HMR',str(phase_hmr),flush=True)
 # Phase forest uses negative coordinates. The linear chart and shifts
 # are restored after the classical dual contraction.
 negate=[gate(17,w) for w in L+R]
 prefix=[g for g in site['rows'] if g[0]!=49]+site['chart']+site['clear']+site['shifts']
 rows=prefix+negate+fb.rows+negate[::-1]
 # Copy external original coins in ORIGINAL op order, not W order.
 for k in sorted(range(24),key=lambda k:site['ids'][W[k]][1]):
  rows+=bitcopy(site['ids'][W[k]][0],fb.harvest[k])
 # λ_ij = <m,T_ij>, pulled back to the physical input tensor. A single
 # classical parity controls a CZ; no paid gates or live output product.
 scratch=fb.nextbit;fb.nextbit+=1
 for i in range(24):
  for j in range(24):
   mask=site['T'][i][j]
   if not mask:continue
   rows.append(gate(64,bit=scratch))
   for k in inds(mask):rows.append(gate(194,bit=scratch,c=fb.harvest[k]))
   rows.append(gate(160,L[i],R[j],c=scratch))
 rows+=site['shifts'][::-1]+site['chart'][::-1]
 assert all((r[0]&127)!=49 or r[3] in site['clean'] for r in fb.rows)
 # Independently count physical costs, including full prefix and dual map.
 old_static=99+37
 new_static=sum((g[0]&127) in (48,49,50) for g in rows)
 new_hmr=sum((g[0]&127)==80 for g in rows)
 print('EMIT_COST',site['start'],'static_paid',old_static,'->',new_static,'HMR',55,'->',new_hmr,'ops',site['end']+24-site['start'],'->',len(rows),flush=True)
 assert new_static<old_static and phase_paid<paid_before and len(fb.keys)==new_hmr
 return rows,fb.keys,fb.nextbit,paid_before-phase_paid,old_static-new_static,55-new_hmr

def main():
 src,dst,cp,ap,mapfile,summary=sys.argv[1:];assert sha(src)==PARENT
 constants=readconstants(cp);approved={int(x.split()[1]) for x in open(ap) if x.startswith('SAFE ')}
 t=Tape(src);patches=[];keypatch=[];nextbit=BASEBITS;receipts=[]
 for site in SITES:
  if site[1] not in approved:
   print('PHASE_COIN_LIVENESS_REJECT',site[1],flush=True);continue
  z=extract(t,site,constants)
  if z is None:continue
  try:rows,keys,newnext,es,ss,hs=build(z,nextbit)
  except ValueError as e:
   print('FOREST_REJECT',site[0],str(e),flush=True);continue
  nextbit=newnext
  patches.append((z['start'],z['end']+24,rows))
  keypatch.append((z['start'],z['end']+24,keys))
  receipts.append(dict(start=z['start'],end=z['end']+24,conditional_expected_paid_saved=str(es),static_paid_saved=ss,static_hmr_saved=hs,clean_work=len(z['clean'])))
 if not patches:
  print('NO_EXACT_FACTOR_REWRITE',flush=True)
  Path(summary).write_text(json.dumps({'parent':PARENT,'rewrites':[]},indent=2));return
 t.write(dst,patches)
 with open(dst,'r+b') as f:f.seek(24);f.write(struct.pack('<I',nextbit))
 orig=np.flatnonzero((t.ops&127)==80).astype('<u8');keys=[];cur=0
 for lo,hi,newkeys in sorted(keypatch):
  a=np.searchsorted(orig,lo);b=np.searchsorted(orig,hi);assert b-a==55
  keys.extend(orig[cur:a].tolist());keys.extend(newkeys);cur=b
 keys.extend(orig[cur:].tolist())
 assert len(set(keys))==len(keys)
 np.array(keys,dtype='<u8').tofile(mapfile)
 h=sha(dst);print('EXACT_FIELD_FOREST_CANDIDATE',h,'HMR',len(orig),'->',len(keys),flush=True)
 Path(summary).write_text(json.dumps({'parent':PARENT,'candidate':h,'width':900,'rewrites':receipts},indent=2))
if __name__=='__main__':main()
