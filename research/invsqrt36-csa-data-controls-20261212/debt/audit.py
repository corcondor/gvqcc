from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/"base"))
import sym,kickmix,numpy as np
parent=Path(__file__).resolve().parent.parent/'csa5_merged36.kmb'
if not parent.exists():parent=parent.parent/'base'/parent.name
s=str(kickmix.Circuit.from_file(str(parent))).splitlines()[23:]
def q(t):
 assert all(not k for z in t.q for k in z)
 return [z.get(frozenset(),0)for z in t.q]+[sym.ALL]
def test():
 n=sym.N;x=sym.State()
 x.apply(s[:9235]);A=q(x)
 words=np.zeros(n,np.uint64)
 for i,t in enumerate(A):words|=np.unpackbits(np.frombuffer(t.to_bytes((n+7)//8,'little'),dtype='u1'),bitorder='little')[:n].astype('u8')<<i
 w=np.sort(words)
 k=np.uint64((1<<13)|(1<<17)|(1<<28));pk,counts=np.unique(words&~k,return_counts=True);print("multiplicity",np.bincount(counts),flush=True)
 print('rank count',len(w),np.sum(w[:-1]==w[1:]))
 for m in [1,2,4,3,5,6,7]:
  a=sum(1<<i for j,i in enumerate([13,17,28]) if m>>j&1)
  ww=w^a;idx=np.minimum(np.searchsorted(w,ww),n-1);print(m,np.sum(w[idx]==ww),flush=True)
if __name__=='__main__':test()
# Any quadratic dependence holding for all inputs must hold on this subset.
n=16384
sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
x=np.random.default_rng(547).integers(1,3133453,n,dtype='u4')
t=sym.State()
t.q=[sym.scalar(int.from_bytes(np.packbits((x>>j)&1,bitorder='little'),'little'))for j in range(22)]+[{} for i in range(14)]
for i in [9235]+list(range(9369,11050,140)):
 t.apply(s[t.clock:i]);V=q(t)
 W=[u for u in V if u]
 D={}
 for j,y in enumerate(W):
  for z in W[j:]:
   u=y&z
   while u:
    k=u.bit_length()
    if k not in D:D[k]=u;break
    u^=D[k]
 print(i,len(W),len(D))
 assert len(W)==34 and len(D)==562
