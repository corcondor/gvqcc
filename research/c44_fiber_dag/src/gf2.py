"""GF(2) helpers adapted from saved PR175 port."""
def bits(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x^=b

def xor(vs):
 x=0
 for v in vs:x^=v
 return x

def red(p,v):
 while v and v.bit_length()-1 in p:v^=p[v.bit_length()-1]
 return v

def add(p,v):
 v=red(p,v)
 if not v:return False
 p[v.bit_length()-1]=v;return True

def null(vs,n):
 p={}
 for v in vs:add(p,int(v))
 return [complete(p,1<<i)for i in range(n)if i not in p]

def complete(p,v):
 for k,z in sorted(p.items()):
  if (z&v).bit_count()&1:v^=1<<k
 return v

def basis_coord(vs):
 p={}
 for i,x in enumerate(vs):
  v=int(x);c=1<<i
  while v:
   j=v.bit_length()-1
   if j not in p:p[j]=(v,c);break
   a,b=p[j];v^=a;c^=b
 return p

def solve(p,v):
 c=0
 while v:
  j=v.bit_length()-1
  if j not in p:return None
  a,b=p[j];v^=a;c^=b
 return c

