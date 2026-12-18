from fractions import Fraction as F
from functools import cache
from collections import Counter
from pathlib import Path
import kickmix as km, hashlib, sys
N=[]
@cache
def node(i,x,y):
 if x==y:return x
 N.append((i,x,y));return len(N)+1
def vx(p):return N[p-2][0] if p>1 else -1
def choose(p,k):return N[p-2][1:] if vx(p)==k else (p,p)
@cache
def apply(a,b,op):
 if b<a:return apply(b,a,op)
 if b<2:return a*b if op=='&' else a^b
 if a==0:return 0 if op=='&' else b
 if a==b:return a if op=='&' else 0
 k=max(vx(a),vx(b))
 return node(k,*(apply(x,y,op) for x,y in zip(choose(a,k),choose(b,k))))
def mul(a,b):return apply(a,b,'&')
def add(a,b,*args):return apply(a,b,'+')
@cache
def ex(a):return F(a)if a<2 else (ex(N[a-2][1])+ex(N[a-2][2]))/2
def run(p):
 q=km.Circuit.from_file(p)
 b=[0 for i in range(q.num_bits)];ones=1;h=ones;st=[];c=Counter();uid=0
 for j,l in enumerate(str(q).splitlines(),1):
  op,*v=l.split();g=h
  if op=='POP_CONDITION':h=st.pop();continue
  if 'if' in v:g=mul(h,b[int(v[-1][1:])]);v=v[:-2]
  if op=='PUSH_CONDITION':st.append(h);h=g;continue
  if op=='BIT_INVERT':
   t=int(v[0][1:]);b[t]=add(b[t],g)
  if op=='HMR':
   t=int(v[1][1:]);b[t]=add(b[t],mul(g,add(node(uid,0,1),b[t])));uid+=1
  if op in ('CCX','CCZ','CSWAP'):c[op]+=ex(g)
  if op=='Z_POW':
   d=F(v[1]).denominator
   if d>=4:c['T'if d==4 else'angle']+=ex(g)
 assert not st and h==ones
 paid=sum(c[k]for k in('CCX','CCZ','CSWAP'))
 print(hashlib.sha256(Path(p).read_bytes()).hexdigest()[:16],q.num_qubits,q.num_bits,len(q),q.reaction_depth(),c,paid,float(paid),flush=True)
 return (paid,c['T'],c['angle'])

import math
def price(p,eps):
 s,t,n=run(p)
 return s,t,n,36*(float(s)+(float(t)+float(n)*(0.56*math.log2(1/eps)+5.3))/4)
if __name__=='__main__':
 for p in sys.argv[1:]:print('expected for eps=3.034714522048628e-13',p,price(p,3.034714522048628e-13))
