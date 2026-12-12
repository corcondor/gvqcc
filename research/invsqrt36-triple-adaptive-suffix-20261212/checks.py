from expected import count
from inv_guard import audit,NativeKMB
import json,math,hashlib
from pathlib import Path
from core import *
P='joined_merged36.kmb';z=count(P)
assert z['mean_paid']==1426.5625 and z['qubits']==36 and z['mean_rot']==33
k=NativeKMB.read(P);b,g,*_=audit(k)
w={a:sum(b.prob(g[t])for t in range(18961,19206) if k.ops[t].raw&127==code)for a,code in [('CCX',49),('CCZ',48),('CSWAP',50),('HMR',80)]}
assert w['CCX']+w['CCZ']+w['CSWAP']==13.25
for salt in ['default','notebook']:
 r=json.load(open('base/parent_'+salt+'64.json'))
 assert r['status']=='PASS' and r['verified_shots']==64*3133452 and r['circuit_sha256']==z['sha256']
 z[salt+'_parent_measured']=r['score']
z['expected_cost']=36*(z['paid_plus_T_over_4']+(0.56*math.log2(1/r['rotation_eps'])+5.3)*33/4)
z['parent_window']=w
z['trial_full_kmb']=None
z['local_only']={}
for f in sorted(Path('.').glob('*.ops')):
 k=0;current=[1];bits={};cost=0
 for s in f.read_text().splitlines():
  front,sep,c=s.partition(' if ');a=front.split();gate=a[0]
  p=current[-1]
  if sep:p*=bits[c]
  if gate=='PUSH_CONDITION':current.append(p)
  elif gate=='POP_CONDITION':current.pop()
  elif gate=='HMR':bits[a[-1]]=0.5
  elif gate=='BIT_INVERT':bits[a[-1]]=1-bits[a[-1]]
  elif gate in ('CCX','CCZ','CSWAP'):cost+=p
 assert len(current)==1 and cost==(11.75 if f.stem=='donor' else 11)
 z['local_only'][f.name]=dict(paid_until_stop=cost,sha256=hashlib.sha256(f.read_bytes()).hexdigest())
for name,coord in [('result',E),('before',E[:-1]+[8])]:
 src=json.load(open(name+'.json'))
 hits=0
 for m,i,j,_,v in src:
  if v==None:continue
  hits+=1
  w=coord+inds(m^1<<i^1<<j)
  U=[L[h]for h in w];V=U+[L[j]]
  a,b,s,t=v
  D=lin(U,a)&lin(V,b)
  Q=basis(quad(U))[0];R=basis(quad(V))[0]
  assert solve(Q,D)!=None and solve(Q,L[j]^(D&lin(U,t)))!=None
  assert solve(R,L[i]^(D&lin(V,s)))!=None
  assert solve(Q,L[j])==None and solve(R,L[i])==None
 z[name+'_search']=[len(src),hits]
print(json.dumps(z,indent=2))
