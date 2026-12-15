from kq622 import *
from itertools import product
import ast,collections
def sigs():
 z={}
 for line in Path('r708.log').read_text().splitlines():
    if not line.startswith('hit '):continue
    _,ty,d,*r=line[:line.index('[')].split()
    vec=ast.literal_eval(line[line.index('['):]);h=int(r[-1],16)
    spaces=[list(sl((h>>(4*k))&15))for k in range(12)]
    for jj in product(*spaces):
       T=[0]*36
       for j,v in zip(active,vec):
          x=sum(((v>>(4*k+k0))&1)<<k for k,k0 in enumerate(jj))
          T[j]=x^(4095 if x&1 else 0)
       z.setdefault((int(ty),int(d,16)),{})[tuple(T)]=(list(map(int,r[:-1])),jj)
 return z
if __name__=='__main__':
 z=sigs(); print('n',len(z),sum(len(v)for v in z.values()))
 for ty in [0,1,2]:
    tags={k:v for k,v in z.items()if k[0]==ty}
    print('ty',ty,len(tags),sum(len(v)for v in tags.values()))
    prev=[];a=set()
    for j in (1,14,15,18,34,16,35,26,29,25,31,22,32,0,3,24,4,19,2,11,6,5,10,33,12,20,8):
        prev.append(j)
        x=set(tuple(z[h] for h in prev)for m in tags.values() for z in m)
        count=collections.Counter(z[j]for m in tags.values()for z in m)
        if j in (1,14,15,18,34,16,35,26,29,25,31,8):print(j,len(x),len(count),[(hex(a),b)for a,b in count.most_common(3)])

