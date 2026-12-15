from kq705 import *
from kq668 import cross, G
from kq581Build import linear
import json
H=json.loads(Path("kq670.json").read_text())
O=cross()
for i,g,p,h,q,b in replay([4*x for x in range(4,16)],0,6413):
 if i==6413:X=q[:]
def pack(x):return sum(15<<(4*j) for j in range(12)if(x>>j)&1)
def ref(m,c):
 E=[reduce(int.__xor__,(w for j,(axes,w)in enumerate(O)if m>>j&1 and t in axes),0) for t in range(36)]
 if c<0:E=[(1<<10)if t in(22,25,29,31)else 0 for t in range(36)];c=0
 cols=[sum(((z>>k)&1)<<j for j,z in enumerate(H['eq']))for k in G]
 project=lambda x:sum(1<<G[i]for i in sl(x))
 p,r=linear(cols,c);d=project(p);r=[project(x)for x in r]
 Y=[pack(x^y)for x,y in zip(X,E)]
 reverse=branches();P=[]
 for s in range(32):
    w=[0]*5
    for j in range(12):
      e=sum(((Y[k]>>(4*j))&1)<<h for h,k in enumerate([1,21,27,7,34]))^s
      for z,x in enumerate(reverse[e]):
          w[4]|=1<<(4*j+z)
          for h in range(4):w[h]|=((x>>h)&1)<<(4*j+z)
    P.append(w)
 print('ref',m,c,hex(d),'dof',len(r))
 return Y,P,d,r
refs=[ref(0,-1)]+[ref(*x)for x in H['s']]
with open("ops706.rs","w")as f:
 def wr(s):print(s,file=f)
 wr('const Y:[[u64;36];6]='+str([z[0]for z in refs])+';')
 wr('const P:[[[u64;5];32];6]='+str([z[1]for z in refs])+';')
 wr('const D:[u64;6]='+str([z[2]for z in refs])+';')
 wr('const R:[u64;'+str(len(refs[0][3]))+']='+str(refs[0][3])+';')
 wr('#[inline(never)] fn rev(q:&mut[u64;36]){')
 cuts=clean()
 for a,b in reversed(list(zip(cuts,cuts[1:]))):
   ops,rest,sol,d=close(a,b);assert not rest and all(x!=None for x in sol)
   def ex(w):return '('+('^'.join('q['+str(k)+']' if k<36 else 'U' if k==36 else f'z{k}' for k in sl(w)) or '0')+')'
   wr('{')
   for t,(i,x,y)in enumerate(ops):wr(f'let z{t+37}={ex(x)}&{ex(y)};')
   for j,u in enumerate(sol):
       if u!=1<<j:wr(f'let b{j}={ex(u)};')
   for j,u in enumerate(sol):
       if u!=1<<j:wr(f'q[{j}]=b{j};')
   wr('}')
 wr('}')

