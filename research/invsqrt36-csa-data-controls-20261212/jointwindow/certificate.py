"""Composed arithmetic/selector window proof on csa_double36.kmb.
Original InvSqrt by Syed Asad Ali. See ../NOTICE.
"""
import hashlib,json,sys
from pathlib import Path
import numpy as np
import kickmix
root=Path(__file__).resolve().parent.parent
if not (root/'sym.py').is_file():root/= 'base'
sys.path.insert(0,str(root))
import sym

def pack(s,qs):
 return sum(np.unpackbits(np.frombuffer(s.q[j].get(frozenset(),0).to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little')[:sym.N].astype('u4')<<k for k,j in enumerate(qs))
ext=[0,2,3,4,5,6,10,11,13,17,19,22,28,29,32,33]
local=[12,20,26,35,31,1,16,27,34,21,18]
def q(s): 
 assert all(not k for y in s.q for k in y)
 return [r.get(frozenset(),0)for r in s.q]+[sym.ALL]
def rk(U):
 W={}
 for v in U:
  while v and v.bit_length()in W:v^=W[v.bit_length()]
  if v:W[v.bit_length()]=v
 return len(W)
def sampled(V,s):
 return [int.from_bytes(np.packbits(np.unpackbits(np.frombuffer(t.to_bytes((sym.N+7)//8,'little'),dtype='u1'),bitorder='little')[s],bitorder='little'),'little')for t in V]
def main():
 src=root/'csa_double36.kmb'
 print('sha256',hashlib.sha256(src.read_bytes()).hexdigest())
 T=str(kickmix.Circuit.from_file(str(src))).splitlines()[23:]
 st=sym.State();st.apply(T[:18957]);U=q(st)
 X=pack(st,local);Z=pack(st,ext);H=pack(st,[13,17,28,29])
 assert not any(U[j]for j in [7,8,9,14,15,23,24,25,30])
 vals,idx=np.unique(X[Z==256],return_index=True)
 ids=np.where(Z==256)[0][idx];assert len(ids)==768
 print('768-word exterior slice',len(ids),'fixed',256)
 # For each of 3 selectors, vary six exterior coordinates at fixed arithmetic input.
 keys=(Z<<11)|X
 changes=[5,3,6,4,10,15]
 wanted=np.array([(((k<<8)^sum((1<<j) for i,j in enumerate(changes)if m>>i&1))<<11)|int(vals[0]) for k in range(3)for m in range(64)],dtype=np.uint32)
 perm=np.argsort(keys)
 cube=perm[np.searchsorted(keys[perm],wanted)]
 assert np.all(keys[cube]==wanted)
 print('mixed cube',len(cube),'x local',vals[0],'ext axes',changes)
 st.apply(T[st.clock:19382]);Y=q(st)
 y=pack(st,local)
 data=json.loads((root/'base/witness.json').read_text())
 assert set(np.unique(X*2048+y).tolist())=={r[1]*2048+r[2]for r in data}
 assert rk(U)==27 and rk(U+Y)==35
 assert not any(Y[j]for j in [7,8,9,14,15,23,24,25,30])
 ss=sampled(U,ids);sy=sampled(Y,ids)
 assert rk(ss)==11 and rk(ss+sy)==19
 print('k,cut,rank growth,independent local directions,old outputs missing,lower,existing data AND')
 cuts=[19420]+[i+1 for i in range(19420,len(T)) if T[i].startswith('CSWAP')]
 for k,i in enumerate(cuts[:9]):
  st.apply(T[st.clock:i]);V=q(st);sv=sampled(V,ids)
  r=rk(U+V)-27;d=rk(ss+sv)-11
  assert d==8 and rk(ss+sv+sy)==19 and r==13+min(k,6)
  old=rk(U+V+Y)-27-r
  print(k,i,r,d,old,r+11-d,16+k)
  if not k:
   assert Y[1]==V[1]^U[22]^V[22]
   assert Y[27]==sym.ALL^V[23]^V[1]^U[32]^V[32]
  if k in [7,8]:
   cols=sampled(V,cube)
   # Check the projected columns against the abstract 4-wire x 2 shift table.
   z=[sum(((v>>j)&1)<<v for v in range(64)) for j in range(6)]
   def diag(v):return v*sum(1<<(64*h) for h in range(3))
   G=[((1<<64)-1)<<(64*h)for h in range(3)]+[diag(v)for v in z]
   assert rk(G+sampled(U,cube))==9
   A=[diag(v)for v in z[:3]+[0]+z[3:]+[0]]
   for a,b,c in [(0,1,6),(4,5,6),(2,3,4),(6,7,4),(0,2,2),(4,6,2),(1,3,2),(5,7,2)][:k]:
    h=sum(G[t]for t in range(3) if c>>t&1)
    v=h&(A[a]^A[b]);A[a]^=v;A[b]^=v
   print("projection",rk(G+A),rk(G+cols),rk(G+A+cols));assert rk(G+A)==rk(G+cols)==rk(G+A+cols)==15
 print('PASS conditional rank and two-lane projection')
if __name__=='__main__':main()
