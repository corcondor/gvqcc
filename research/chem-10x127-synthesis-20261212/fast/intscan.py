from pathlib import Path
import numpy as np, kickmix as km,collections
D=Path('chemistry/base_3185')
def vec(b):return int.from_bytes(np.packbits(b,bitorder='little').tobytes(),'little')
def table(rows):
 return [[vec((rows[:,5*k+j]>>x)&1) for j in range(5) for x in range(7)] for k in range(15)]
def circ(k):return str(km.Circuit.from_file(D/f'angle_k_{k}.kmb',format='kmb')).splitlines()
def run(lines,inp,n,record=False):
 full=(1<<n)-1
 qs=[vec((np.arange(n)>>i)&1) for i in range(11)]+inp+[0]*82
 phases=[];count=0;records=[]
 for ln,v in enumerate(lines):
  if v[0] in 'AR':continue
  s=v.split();op=s[0];g=[int(t[1:]) for t in s[1:] if t[0]=='q']
  if op=='CX':qs[g[1]]^=qs[g[0]]
  elif op=='X':qs[g[0]]^=full
  elif op=='CCX':qs[g[2]]^=qs[g[0]]&qs[g[1]]
  elif op=='HMR':
   if record:records.append((ln,qs.copy()))
   phases.append(qs[g[0]]);qs[g[0]]=0;count+=1
  elif op=='Z':phases[-1]^=qs[g[0]]
  elif op=='NEG':phases[-1]^=full
  elif op=='CZ':phases[-1]^=qs[g[0]]&qs[g[1]]
  else:raise ValueError(v)
 assert qs[:11]==[vec((np.arange(n)>>i)&1) for i in range(11)] and not any(qs[46:])
 return qs[11:46],phases,records
def comb(t):
 import functools,operator
 return functools.reduce(operator.or_,t,0)
def diff(x,y):return [a^b for a,b in zip(x,y)]
def count(x):return sum(map(bool,x)),comb(x).bit_count()
if __name__=='__main__':
 w=np.load('chemistry/freeze9_C41_gap.npz')['angle_words']
 n=len(w);T=table(w);T.append([0]*35)
 x0=[0]*35
 for k in range(15):
  l=circ(k)
  u=T[k-1];v=T[k]
  a,p,_=run(l,u,n);b,q,_=run(l,v,n);b2,q2,_=run(l,a,n)
  assert not (comb(p+q+diff(a,v)+diff(b,u))&((1<<1219)-1))
  a3,p3,_=run(l,x0,n);b3,q3,_=run(l,a3,n)
  print(k,'phases forward+reverse',count(p),count(q),'XOR residual mismatch',count(diff(diff(a,v),diff(b,u))),'involution',count(diff(b2,u)),count(q2),'native chain',count(p3),count(q3),count(diff(b3,x0)),flush=True)
  x0=a3
