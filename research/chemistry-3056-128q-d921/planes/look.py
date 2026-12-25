from inner import *
from rebuild import NativeKMB, Op, check
from collections import Counter,defaultdict
C=(1<<76)-1
D=(1<<77)-1
def delta(k):return [x^y for i,(x,y) in enumerate(zip(word(k),word(k-1))) if i%7!=6]
def rx(x,l):return sum((x>>(16*j+l)&1)<<j for j in range(77))
def high(x):return sum(65535<<(16*j)for j in ids(x))&M
def mx(x):return sum(1<<(16*j+x)for j in range(77))&M
def tr(A,n):return [sum(((v>>j)&1)<<i for i,v in enumerate(A)) for j in range(n)]
def classify(v):
 cols=[rx(v,j)&C for j in range(16)]
 nz=tuple(j for j in range(16)if cols[j])
 if all(x in (0,C)for x in cols):return 'low'
 if len(nz)==1:return 's'+str(nz[0])
 cmax=max(set(cols),key=cols.count)
 diffs=tuple(j for j in range(16)if cols[j]!=cmax)
 if not diffs:return 'ph'
 if len(diffs)==1:return 'm1_'+str(diffs[0])
 return 'm23'
class Bank:
 def __init__(self,k):
  self.k=k; t=NativeKMB.read(root/f'angle_k_{k}.kmb')
  b=word(k-1); q=addresses+b+[0]*(128-46)
  G=[M]+addresses+[b[7*i+5]^b[7*i+6] for i in range(5)]
  UV=[];target=[];self.terms=[]
  for op in t.ops:
   w=op.wires
   if op.raw==17:q[w[0]]^=M
   elif op.raw==33:q[w[1]]^=q[w[0]]
   elif op.raw==49:
    u,v=q[w[0]],q[w[1]]; x=u&v;UV.append((u,v));target.append(w[2]);G.append(x);q[w[2]]^=x
  nh=self.nh=sum(w>=46 for w in target);h=self.B=G[:17+nh];B=bs(h)
  self.uv=[]
  for i,(u,v)in enumerate(UV):
   r,m=red(B,u);s,n=red(B,v)
   assert not r and not s,(i,(r.bit_count(),s.bit_count()))
   self.uv.append((m,n))
  self.G=G
  self.cls=defaultdict(list)
  for i,v in enumerate(h[17:]):self.cls[classify(v)].append(i)
  self.tail=G[nh+17:]
  R=[red(bs(G),v) for v in delta(k)];assert all(not r for r,_ in R)
  self.R=[c for r,c in R]
  self.S=tr(self.R,len(G))[17:]
  self.mix=[i for i in range(nh,len(UV))if rx(G[17+i],0)&C]
  self.zn=[i for i in range(nh,len(UV))if i not in self.mix]
  self.Y=tr(delta(k),1219)
 def report(self):
  print(self.k,len(self.G)-17,self.nh,[(k,len(v))for k,v in self.cls.items()],len(self.mix),len(self.zn),rank([self.S[i]for i in self.mix]),rank(self.B),rank(self.G))
if __name__=='__main__':
 for k in [2,4,6,8,10,12,3,9,13,14]:
  b=Bank(k);b.report()

