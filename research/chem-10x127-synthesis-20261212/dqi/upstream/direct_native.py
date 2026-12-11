"""Independent finite-field and Native KickMix replay for complete P,N phase stage."""
import sys,json,random,hashlib
from pathlib import Path
from field_reference import *
from schur import derivative_weights
import numpy as np,kickmix as km
D=Path(__file__).parent;Q=897;PUB=4095*12;nodes=list(range(1,18))
def xor(xs):
 z=0
 for x in xs:z^=x
 return z
def trim(a):
 a=list(a)
 while a and not a[-1]:a.pop()
 return a
def div(a,b):
 a=trim(a);b=trim(b);assert b
 q=[0]*max(0,len(a)-len(b)+1);s=inv(b[-1])
 while len(a)>=len(b):
  j=len(a)-len(b);v=mul(a[-1],s);q[j]=v
  for i,w in enumerate(b):a[i+j]^=mul(v,w)
  a=trim(a)
 return trim(q),a
def modinv(a,b):
 r,s=b,div(a,b)[1];u,v=[],[1]
 while s:
  q,t=div(r,s);r,s=s,t;u,v=v,trim(lin(u,prod(q,v))) if v else u
 assert len(r)==1
 return div([mul(x,inv(r[0])) for x in u],b)[1]
def coeffV(P,N):
 der=[v if j%2 else 0 for j,v in enumerate(P)][1:]
 v=div(prod(N,modinv(der,P)),P)[1] if any(N) else []
 return v+[0]*(35-len(v))
def chart(P):
 A=[power(z,2048) for z in P[::2]];B=[power(z,2048) for z in P[1::2]];a=[ev(A,x) for x in nodes]+[A[-1]];b=[ev(B,x) for x in nodes]
 for k,p in enumerate(nodes):
  if not b[k]:return False,k,'B'
  t=mul(a[k],inv(b[k]));a[-1]^=t
  for i in range(k+1,17):a[i]^=mul(t,b[i])
  dw=derivative_weights(tuple(nodes[k:]),p);r=1
  for x in nodes[k+1:]:r=mul(r,x^p)
  d=xor(mul(a[i],w) for i,w in enumerate(dw[1:],k+1))^mul(a[-1],r)
  if not d:return False,k,'D'
  for i in range(k+1,17):
   h=inv(nodes[i]^p);b[i]=mul(b[i]^mul(mul(b[k],inv(d)),mul(a[i],h)),h);a[i]=mul(a[i],h)
 return True,17,''
def fixtures(n):
 rng=random.Random(20261207);data=[]
 while len(data)<n:
  k=len(data);roots=rng.sample(EX[:4095],35) if k else [x for x in EX[:4095] if power(x,35)==1]
  w=[0,1,2,15,17,26,30,34,35][k%9];amps=[rng.randrange(1,4096) if j<w else 0 for j in range(35)]
  if k==0:amps=[1]*35;w=35
  p=poly(roots);num=[0]*35
  for i,(x,a) in enumerate(zip(roots,amps)):
   if a:
    h=poly(roots[:i]+roots[i+1:]);num=[v^mul(a,u) for v,u in zip(num,h)]
  v=coeffV(p,num)
  assert all(ev(v,x)==a for x,a in zip(roots,amps))
  mask=[rng.randrange(4096) for _ in range(4095)];phase=xor((a&mask[LG[x]]).bit_count()&1 for x,a in zip(roots,amps));ch=chart(p)
  data.append((p[:-1]+num,p[:-1]+v,mask,phase,ch,w))
 return data

def stress_fixtures(n):
 rng=random.Random(20261207661);data=[];base=fixtures(64)
 # Same exact P as #661 and the previous B=0 case; arbitrary nonzero amplitudes, not N=P' or N=0.
 badpolys=[x[0][:35]+[1] for x in base if not x[4][0]]
 assert len(badpolys)>=2
 def trace(x):
  z=0
  for _ in range(12):z^=x;x=mul(x,x)
  return z
 ghosts=[x for x in range(1,F) if trace(x)==1]
 for k in range(n):
  if k<32:
   p=badpolys[k%len(badpolys)];roots=[x for x in EX[:4095] if ev(p,x)==0];w=len(roots)
  else:
   w=(k-32)%36;roots=rng.sample(EX[:4095],w);p=poly(roots)
   for a in rng.sample(ghosts,(35-w)//2):p=prod(p,[a,1,1])
   if (35-w)%2:p=prod(p,[0,1])
  assert len(p)==36 and p[-1]==1
  amps=[rng.randrange(1,4096) for _ in roots];num=[0]*35
  for x,a in zip(roots,amps):
   h,rr=div(p,[x,1]);assert not rr;num=[u^mul(a,v) for u,v in zip(num,h)]
  v=coeffV(p,num);assert all(ev(v,x)==a for x,a in zip(roots,amps));mask=[rng.randrange(4096) for _ in range(4095)];phase=xor((a&mask[LG[x]]).bit_count()&1 for x,a in zip(roots,amps));data.append((p[:-1]+num,p[:-1]+v,mask,phase,chart(p),w))
 return data

def pack_words(words):
 a=np.array(words,dtype=np.uint16).T;return ((a[:,None,:]>>np.arange(12,dtype=np.uint16)[None,:,None])&1).reshape(a.shape[0]*12,a.shape[1]).astype(bool)
def main():
 mode=sys.argv[1];prefix='direct';n=int(sys.argv[2]) if len(sys.argv)>2 else 128;stress='stress' in sys.argv[3:];data=stress_fixtures(n) if stress else fixtures(n)
 qin=np.zeros((Q,n),bool);qin[:840]=pack_words([x[0] for x in data]);expected=pack_words([x[1] if mode=='forward' else x[0] for x in data]);mask=pack_words([x[2] for x in data]);ph=np.array([x[3] if mode=='full' else 0 for x in data],bool);reg=np.array([x[4][0] for x in data],bool)
 c=km.Circuit.from_file(str(D/f'{prefix}_{mode}.kmb'),format='kmb');qs=km.array([km.q(i) for i in range(Q)]);bs=km.array([km.b(i) for i in range(c.num_bits)]);pub=km.array([km.b(i) for i in range(PUB)])
 print('regular',int(reg.sum()),'special',data[0][4],'irregular',[(i,x[4]) for i,x in enumerate(data) if not x[4][0]],flush=True)
 rows=[]
 for seed in (37,217):
  s=km.Simulator(batch_size=n,seed=seed,debug_print=False,counting_operations=True);s.use_same_registers_as(c);s.write_across_shots(qs,qin);s.write_across_shots(pub,mask);s.do(c);out=s.read_across_shots(qs);bits=s.read_across_shots(bs);p=s.read_phase_flipped_across_shots();stats=s.operation_statistics();ve=np.any(out[:840]!=expected,axis=0);se=np.any(out[840:],axis=0);ce=np.any(bits[:PUB]!=mask,axis=0)|np.any(bits[PUB:],axis=0);pe=p!=ph
  r=dict(seed=seed,shots=n,regular=int(reg.sum()),value_errors=int(ve.sum()),regular_value_errors=int((ve&reg).sum()),scratch_errors=int(se.sum()),classical_errors=int(ce.sum()),phase_errors=int(pe.sum()),regular_phase_errors=int((pe&reg).sum()),special_value_error=bool(ve[0]),special_phase_error=bool(pe[0]),total_paid=int(stats.num_toffoli_like),mean_paid=int(stats.num_toffoli_like)/n);print(json.dumps(r),flush=True);rows.append(r)
 (D/(f'{prefix}_{mode}_native'+('_stress' if stress else '')+'.json')).write_text(json.dumps({'scope':'P,N input, degree35 squarefree monic; not raw-S DQI','runtime_sha256':hashlib.file_digest(open(km.__file__,'rb'),'sha256').hexdigest(),'results':rows},indent=2)+'\n')
if __name__=='__main__':main()
