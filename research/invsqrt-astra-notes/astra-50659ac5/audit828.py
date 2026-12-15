"""Independent dual-cut proof on the decoded, final 50659ac5 KMB, not a sample."""
from formal581 import *
import json
from functools import reduce
from itertools import product
EXPECTED='50659ac594bfea6b4bdc80ddba14ba71c2f7f462735e4a876d1d82b9fc8848d8'
def rot(m,sign):
 I=list(indices(m))
 if not I:return []
 assert I[0]<36
 q=I[0]
 p=[f'CX q{j} q{q}' if j<36 else f'X q{q}'for j in I[1:]]
 g=f'Z q{q}'if sign==4 else f'Z_POW q{q} '+{1:'0.25',7:'1.75',2:'0.5',6:'1.5'}[sign]
 return p+[g]+p[::-1]

def xors(v,w):return reduce(int.__xor__,[w[j]for j in indices(v)],0)
def basis(xs):
 t={}
 for j,v in enumerate(xs):
   w=1<<j
   while v and v.bit_length() in t:
     a,b=t[v.bit_length()];v^=a;w^=b
   if v:t[v.bit_length()]=v,w
 return t
def solve(d,x):
 u=0
 while x:
   if x.bit_length()not in d:return None
   z,v=d[x.bit_length()];x^=z;u^=v
 return u
def main():
 assert sha('child828.kmb')==EXPECTED
 k=['']+read('child828.kmb');meta=json.loads(Path('child828.metadata.json').read_text())
 assert meta['child']==EXPECTED
 def at(a):
   b=[j for j in range(1,len(k))if k[j:j+len(a)]==a]; assert len(b)==1,b
   return b[0]
 T=meta['terms']
 left=sum([rot(t[4],t[2])for t in T],[]);right=sum([rot(t[5],8-t[2])for t in T],[])
 i=at(left);j=at(right)
 print('physical cuts',i,j,'physical sizes',len(left),len(right),flush=True)
 Q=[{0:plane(i)}for i in range(22)]+[{}for _ in range(14)];B=[{}for _ in range(6112)]
 Q,B,*_=replace(k[1:i],Q,B,i)
 X=Q+[one]
 Q,B,*_=replace(k[i:j],Q,B,j)
 Y=Q+[one]
 assert all(set(v)<={0}for v in X+Y)
 X=[v.get(0,0)for v in X];Y=[v.get(0,0)for v in Y]
 d=basis(X+Y)
 f=[solve(d,1<<j)for j in range(15)]
 print('ranks',len(basis(X)),len(basis(Y)),len(d),'low intersection dimension',sum(v!=None for v in f))
 assert all(v!=None and xors(v,X+Y)==1<<j for j,v in enumerate(f))
 witness=[(hex(v&((1<<37)-1)),hex(v>>37))for v in f]
 for a,b,u,t,m,n in T:
    F=xors(m,X);G=xors(n,Y);assert F^G==t
    print('weight',u,'support',hex(t),'integer masks +,-',hex(F&t),hex(G&t))
 delta=[((0x7f8>>j)&1)-((0x7f80>>j)&1)-(j==2) for j in range(15)]
 for a,b,u,t,m,n in T:
   F=xors(m,X);G=xors(n,Y)
   delta=[v-u*(((F>>j)&1)-((G>>j)&1))for j,v in enumerate(delta)]
 assert all(not z%8 for z in delta)
 print('exact signed deficit',delta,'all values divisible by 8')
 Path('rank828.json').write_text(json.dumps(dict(sha=EXPECTED,physical_cuts=[i,j],low_rank=len(f),all_inputs=N,all_hmr=True,witness_mask_pairs=witness),indent=2))
if __name__=='__main__':main()

