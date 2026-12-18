from cols import *
from collections import Counter
cuts=[(11,32,15,0),(29,32,11,0),(32,89,0,6),(32,64,0,0)]
def split(a,b,wa,wb):
 rows=[]
 d=next((i,j) for i in range(7)for j in range(i)if ((a>>i)&1)&((b>>j)&1) != ((b>>i)&1)&((a>>j)&1))
 fs=[i for i in range(7)if i not in d]
 for k,y,c in truth:
  for t,n in itertools.product(range(2),repeat=2):
   z=k^a*t^b*n
   if any(z>>j&1 for j in d):continue
   u=sum((z>>j&1)<<i for i,j in enumerate(fs))
   g=(y>>2&1)|((y>>3)&2)|((y&3)<<2)
   def v(q):return (q>>2&3)|((q&3)<<2)
   g^=v(wa*t)^v(wb*n)
   rows.append((u,t,n,g))
 return rows
if __name__=='__main__':
 for k,cut in enumerate(cuts):
  rows=split(*cut);p=[]
  for x in range(32):
   g=[(t,n,y)for u,t,n,y in rows if u==x]
   q=[]
   for a,b in itertools.product(range(2),repeat=2):
    T={((t^a)&(n^b),y)for t,n,y in g}
    if len(T)==len({w for w,y in T}):q.append((a,b))
   p.append((len(q),len(set(y for t,n,y in g)),len(g)))
  print(k,Counter(p), 'P',sum(y==2 for l,y,m in p))
