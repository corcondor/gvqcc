#!/usr/bin/env python3
"""Mixed-degree PIT: 2 nonbase GF24 samples + 2 GF12 samples, Toeplitz55.
Four deg<=16 GF4096 polynomials; local phase-only contract, no full DQI splice.
Rank42 from #360, rank99 from #373; no new tensor rank claim.
"""
from primitives import *
from collections import Counter
import argparse
rank99=[tuple(map(int,x.split())) for x in Path(__file__).with_name('rank99.txt').read_text().splitlines()]
assert len(rank99)==99
DEL=3169
assert tr(DEL)==1

def m24(a,b):
 u,v=a&4095,a>>12;x,y=b&4095,b>>12
 p=mul(u,x);q=mul(v,y);t=mul(u^v,x^y)
 return (p^mul(DEL,q))|((t^p)<<12)
for i in range(24):
 for j in range(24):assert xor(z for l,z in rank99 if l>>i&1 and l>>j&1)==m24(1<<i,1<<j)

def make(diag=False):
 c=Circuit();T=c.random(R+W-1);shown=[T];debt=c.alloc(1)[0];phase=c.alloc(1)[0];zero=c.alloc(1)[0]
 rout=list(range(816,816+R));tempA,tempB,prod=871,872,873;evals=[]
 def const(v):a=c.alloc(12);c.const(a,v);return a
 def nonzero():
  h=c.random(12);h2=c.random(12)
  c.one(zero)
  for x in h:c.clearif(x,zero)
  c.push(zero);c.copy(h2,h);c.pop()
  c.one(zero)
  for x in h:c.clearif(x,zero)
  c.setif(zero,h[0]);return h
 def power_ext(h,l):
  sa,sb,ab,q=[c.alloc(12) for _ in range(4)]
  for t in sa+sb:c.zero(t)
  for i in range(12):
   for j in bits(mul(DEL,mul(1<<i,1<<i))):c.cx(h[i],sa[j])
   for j in bits(mul(1<<i,1<<i)):c.cx(l[i],sb[j])
  c.clmul(h,l,ab);c.copy(sa,q)
  for a,b,d in zip(sb,ab,q):c.cx(a,d);c.cx(b,d)
  ps=[(const(1),const(0)),(const(0),const(1))]
  for j in range(2,D):
   u,v=ps[-1];a,b=c.alloc(12),c.alloc(12);c.clmul(q,v,a);c.clmul(h,v,b)
   for x,y in zip(u,b):c.cx(x,y)
   ps.append((a,b))
  return ps
 for i in range(4):
  ext=i<2;w=24 if ext else 12;offset=24*i if ext else 48+12*(i-2)
  if ext:
   h=nonzero();l=c.random(12);shown.extend([h,l]);ps=power_ext(h,l);terms=rank99;first=2
  else:
   a=c.random(12);shown.append(a);ps=[(const(1),), (a,)];terms=TERMS;first=1
   for j in range(2,D):v=c.alloc(12);c.clmul(ps[-1][0],a,v);ps.append((v,))
  mats=[]
  for j in range(first,D):
   mat=[]
   for k in range(12):
    col=[]
    for src in ps[j]:u=c.alloc(12);c.lin(src,u,1<<k);col+=u
    mat.append(col)
   mats.append(mat)
  coeff=[];rows=[]
  if ext:
   columns=[]
   for k in range(12):
    u,v=c.alloc(12),c.alloc(12);c.lin(l,u,1<<k);c.lin(h,v,1<<k);columns.append(u+v)
  for mask,z in terms:
   if ext:
    cm=c.alloc(12)
    for k,b in enumerate(cm):
     c.zero(b)
     for j in bits(mask):c.cx(columns[k][j],b)
   else:cm=[]
   coeff.append((mask&4095,cm));row=c.alloc(R)
   for k,dst in enumerate(row):
    c.zero(dst)
    for j in bits(z):c.cx(T[k+W-1-(offset+j)],dst)
   rows.append(row)
  evals.append((first,mats,coeff,rows))
 def shear(first,mats):
  for bank in range(4):
   s=bank*D*12
   for j,mat in enumerate(mats,first):
    for i,col in enumerate(mat):
     for k,b in enumerate(col):c.qc(s+12*j+i,s+k,b)
 def form(bank,mask,dyn,t):
  for i in bits(mask):c.qc(bank+i,t)
  for i,k in enumerate(dyn):c.qc(bank+12+i,t,k)
 def products(coeff,rows,erase=False,ms=None):
  for k in (0,2):
   a,b=k*D*12,(k+1)*D*12
   for (mask,dyn),row in zip(coeff,rows):
    form(a,mask,dyn,tempA);form(b,mask,dyn,tempB)
    if not erase:
     c.ccx(tempA,tempB,prod)
     for t,x in zip(rout,row):c.qc(prod,t,x)
     c.hmr(prod,debt);c.cz(tempA,tempB,debt)
    else:
     c.zero(phase)
     for x,y in zip(row,ms):c.andxor(x,y,phase)
     c.cz(tempA,tempB,phase)
    form(b,mask,dyn,tempB);form(a,mask,dyn,tempA)
 for first,mats,coeff,rows in evals:shear(first,mats);products(coeff,rows);shear(first,mats)
 # 55-input exact phase AND: 25-control cached root + 30 other controls.
 # 29 clean scratch incl. former multiplication temps; use CCZ as final phase.
 for q in rout:c.qx(q)
 scratch=list(range(871,900));root=scratch[0];pool=scratch[1:]
 def build(v,o):
  assert len(v)==len(o)+1
  c.ccx(v[0],v[1],o[0])
  for i in range(1,len(o)):c.ccx(o[i-1],v[i+1],o[i])
 def clean(v,o):
  for i in range(len(o)-1,-1,-1):c.hmr(o[i],debt);c.cz(o[i-1] if i else v[0],v[i+1],debt)
 first=rout[:25];p=pool[:23];build(first,p+[root]);clean(first[:-1],p)
 rest=[root]+rout[25:];build(rest[:-2],pool);c.emit(48,pool[-1],rest[-2],rest[-1]);clean(rest[:-2],pool)
 build(first[:-1],p);c.hmr(root,debt);c.cz(p[-1],first[-1],debt);clean(first[:-1],p)
 for q in rout:c.qx(q)
 ms=c.alloc(R)
 for q,b in zip(rout,ms):c.hmr(q,b)
 for first,mats,coeff,rows in reversed(evals):shear(first,mats);products(coeff,rows,True,ms);shear(first,mats)
 # Keep only debug seed words; ordinary component clears all private classical bits.
 keep=set(x for a in shown for x in a) if diag else set()
 for b in range(c.B):
  if b not in keep:c.zero(b)
 return c,shown

def polymul(a,b):
 r=[0]*(len(a)+len(b)-1)
 for i,x in enumerate(a):
  for j,y in enumerate(b):r[i+j]^=mul(x,y)
 return r

def ev(poly,a,m):
 z=0
 for x in reversed(poly):z=m(z,a)^x
 return z

def fixtures(n=128,seed=20261129):
 rng=random.Random(seed);rows=[];res=[]
 for i in range(n):
  A=[rng.randrange(F) for _ in range(D)];B=[rng.randrange(F) for _ in range(D)]
  if i%4==0:C=A[:];E=B[:]
  elif i%4==1:C=B[:];E=A[:]
  elif i%4==2:C=[rng.randrange(F) for _ in range(D)];E=[rng.randrange(F) for _ in range(D)]
  else:
   # exactly 32 distinct base-field roots, split degree 16+16.
   roots=rng.sample(range(F),32);A=[1];B=[1]
   for a in roots[:16]:A=polymul(A,[a,1])
   for a in roots[16:]:B=polymul(B,[a,1])
   C=E=[0]*D
  r=[x^y for x,y in zip(polymul(A,B),polymul(C,E))];rows.append(A+B+C+E);res.append(r)
 return rows,res

def expected(res,cl,shown,lane):
 def val(g):return sum(((cl[b]>>lane)&1)<<i for i,b in enumerate(g))
 T=val(shown[0]);h1,l1,h2,l2,a1,a2=map(val,shown[1:]);assert h1 and h2
 v=ev(res,l1|(h1<<12),m24)|(ev(res,l2|(h2<<12),m24)<<24)|(ev(res,a1,mul)<<48)|(ev(res,a2,mul)<<60)
 return int(all(xor((T>>(j+W-1-k))&1 for k in bits(v))==0 for j in range(R)))

def audit(c,shown,rows,res,seed):
 n=len(rows);rng=random.Random(seed);allbits=(1<<n)-1;q=[0]*Q;b=[0]*c.B;st=[allbits];ph=0
 for lane,row in enumerate(rows):
  for j,x in enumerate(row):
   for k in bits(x):q[12*j+k]|=1<<lane
 old=q[:]
 for t,a,d,z,m,k in c.g:
  if t==129:st.append(st[-1]&b[k]);continue
  if t==1:st.pop();continue
  act=st[-1]&(b[k] if t&128 else allbits);op=t&127
  if op==64:b[m]&=~act
  elif op==65:b[m]|=act
  elif op==66:b[m]^=act
  elif op==17:q[a]^=act
  elif op==33:q[d]^=q[a]&act
  elif op==49:q[z]^=q[a]&q[d]&act
  elif op==48:ph^=q[a]&q[d]&q[z]&act
  elif op==32:ph^=q[a]&q[d]&act
  elif op==80:
   v=rng.getrandbits(n);ph^=q[a]&v&act;q[a]&=~act;b[m]=(b[m]&~act)|(v&act)
  else:raise ValueError(op)
 assert q==old and len(st)==1
 want=sum(expected(r,b,shown,i)<<i for i,r in enumerate(res));assert ph==want
 assert all(any(r) or bool((ph>>i)&1) for i,r in enumerate(res))
 return sum(bool((ph>>i)&1) and any(r) for i,r in enumerate(res))

def native(c,shown,path,rows,res,seed):
 import numpy as np,kickmix as km
 circ=km.Circuit.from_file(str(path));assert circ.num_qubits==900 and int(circ.operation_statistics().num_toffoli_like)==640
 n=len(rows);X=np.zeros((Q,n),bool)
 for i,row in enumerate(rows):
  for j,x in enumerate(row):
   for k in bits(x):X[12*j+k,i]=True
 sim=km.Simulator(batch_size=n,seed=seed,debug_print=False,counting_operations=True);sim.use_same_registers_as(circ);q=km.array([km.q(i) for i in range(Q)]);sim.write_across_shots(q,X);sim.do(circ);assert np.array_equal(sim.read_across_shots(q),X)
 cl=[0]*c.B;keep=[x for g in shown for x in g];data=sim.read_across_shots(km.array([km.b(i) for i in keep]));
 for j,b in enumerate(keep):cl[b]=sum(int(x)<<i for i,x in enumerate(data[j]))
 want=[bool(expected(r,cl,shown,i)) for i,r in enumerate(res)];ph=sim.read_phase_flipped_across_shots();assert np.array_equal(ph,want)
 assert all(any(r) or ph[i] for i,r in enumerate(res));return sum(bool(ph[i]) and any(r) for i,r in enumerate(res))

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',default='mixed.kmb');p.add_argument('--native',action='store_true');a=p.parse_args();c,shown=make(True);ct=Counter(x[0] for x in c.g);assert ct[49]==639 and ct[48]==1;sha=c.write(a.out);print('Q',Q,'paid',ct[49]+ct[48],'ops',len(c.g),'HMR',ct[80],'sha',sha,flush=True)
 rows,res=fixtures();coll=0
 for seed in [17,391,20261129,1243]:coll+=audit(c,shown,rows,res,seed)
 print('independent gate replay',4*len(rows),'passed; collisions',coll,flush=True)
 if a.native:
  cc=sum(native(c,shown,Path(a.out),rows,res,s) for s in [17,391,20261129,1243]);print('native',4*len(rows),'passed; collisions',cc,flush=True)
 clean,unused=make(False);print('clean artifact',clean.write(str(Path(a.out).with_suffix('.clean.kmb'))), 'ops',len(clean.g),flush=True)
