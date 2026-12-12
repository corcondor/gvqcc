exec(open('all_split_directions.py').read().split('out=[]')[0])
d=129; P=[x for x in D if not (x>>7&1) and x^d in D]
C=[a for a in range(256) if all((((x&a&127).bit_count()^(a>>7))&1)==(D[x]^D[x^129]) for x in P)]
print('derivative coefficients',C)
a=C[0]
H={}
for x,f in D.items():
 b=x>>7; y=(x&127)^b
 l=(((y&a&127).bit_count()^(a>>7))&1)
 h=f^(b*l)
 assert y not in H or H[y]==h
 H[y]=h
print('H domain',len(H))
def split(H,n):
 ans=[]
 for d in range(1,1<<n):
  j=d.bit_length()-1
  def ix(x):return ((x>>(j+1))<<j)|(x&((1<<j)-1))
  P=[x for x in H if not(x>>j&1) and x^d in H]
  Y=[(ix(x),H[x]^H[x^d]) for x in P]
  k,r=fit([x for x,y in Y],[y for x,y in Y],n-1)
  ans.append((k,d,len(Y),sum(y<<x for x,y in Y)))
 return sorted(ans)
print('base lower derivative',split(H,7)[:18])
def anf(f,n):
 a=[f[i] for i in range(1<<n)]
 for j in range(n):
  for i in range(1<<n):
   if i>>j&1:a[i]^=a[i^(1<<j)]
 return [i for i,b in enumerate(a) if b]
an=anf(H,7)
from collections import Counter
print('ANF degree histogram',Counter(x.bit_count() for x in an),an)
json.dump(dict(linear=a, base=H),open('affine_split129.json','w'),indent=2)

