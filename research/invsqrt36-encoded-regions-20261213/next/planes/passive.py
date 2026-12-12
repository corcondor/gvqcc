import itertools,json,sys,hashlib,pathlib
import kickmix,numpy as np
sys.path.insert(0,sys.argv[2]if len(sys.argv)>2 else '../base')
import sym
src=sys.argv[1] if len(sys.argv)>1 else '../early36.kmb'
digest=hashlib.sha256(pathlib.Path(src).read_bytes()).hexdigest()
assert digest=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
ops=str(kickmix.Circuit.from_file(src)).splitlines()[23:]
cases=[(9216,10829),(9313,10561),(9454,10561),(9561,10686),(9829,10829),(9829,13231),(11490,13231),(13231,13980),(13992,14073),(14085,14172),(14244,14357),(17429,17802),(17802,17999)]
def dormant(a,b):
 u=set(range(36));ro=u.copy()
 for op in ops[a:b]:
  w=[int(x[1:])for x in op.split()if x[0]=='q']
  u-=set(w)
  if w:
   if op.split()[0] in ('CCX','CX','X','SWAP','CSWAP','HMR'):ro.discard(w[-1])
   if op.split()[0] in ('SWAP','CSWAP'):ro.discard(w[-2])
 return u,ro
def pack(q,w):
 v=np.zeros(sym.N,dtype=np.uint32)
 for j,i in enumerate(w):
  v|=np.unpackbits(np.frombuffer(q[i].to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little')[:sym.N].astype(np.uint32)<<j
 return v
def test(q,w):
 p=np.unique(pack(q,w))
 return {'wires':w,'support':len(p),'max_for_1q_saved':2**(len(w)-1),'possible':bool(len(p)<=2**(len(w)-1))}
def min_collisions(values,n):
 # Ordered XOR-difference counts via a two-pass Walsh transform.
 def fwht(x):
  m=1
  while m<len(x):
   view=x.reshape(-1,2*m);left=view[:,:m].copy()
   view[:,:m]+=view[:,m:];view[:,m:]=left-view[:,m:]
   m*=2
  return x
 v=np.zeros(1<<n,dtype=np.int64);v[values]=1
 h=fwht(fwht(v)**2)//len(v)
 return int(h[1:].min())
def scan():
 st=sym.State();out=[]
 for a,b in sorted(cases):
  try:st.apply(ops[st.clock:a])
  except ValueError as e:
   if str(e)!='unclosed condition':raise
  u,ro=dormant(a,b)
  if any(any(x)for i,x in enumerate(st.q) if i in ro):
   print('coin',a,file=sys.stderr);continue
  q=[x.get(frozenset(),0)for x in st.q]
  w=[j for j in sorted(u)if q[j]]
  rw=[j for j in sorted(ro) if q[j]]
  t=test(q,w)
  r=test(q,rw)
  for rec in (t,r):
   if rec["possible"]:
    rec["min_ordered_xor_collisions"]=min_collisions(pack(q,rec['wires']),len(rec['wires']))
  zd=[j for j in u if not q[j]]
  print(a,b,t,r if w!=rw else '',zd,file=sys.stderr,flush=True)
  out.append(dict(start=a,end_exclusive=b,dormant=t,read_only=r,already_clean=zd))
 return out
if __name__=='__main__':
 print(json.dumps({'sha256':digest,'N':sym.N,'rows':scan()},indent=2))
