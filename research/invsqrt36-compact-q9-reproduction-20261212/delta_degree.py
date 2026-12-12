import json,itertools
D={int(k):v for k,v in json.load(open('loan_table.json'))['table'].items()}
def add(B,v,c):
 while v:
  j=v.bit_length()-1
  if j not in B:B[j]=(v,c);return True
  a,b=B[j];v^=a;c^=b
 return False
def solve(B,v):
 c=0
 while v:
  j=v.bit_length()-1
  if j not in B:return None
  a,b=B[j];v^=a;c^=b
 return c
def recode(x,a):
 k=(a&-a).bit_length()-1
 r=sum(((x>>i)&1)<<j for j,i in enumerate(p for p in range(8) if p!=k))
 return r,(x&a).bit_count()%2
for a in list(range(1,256)):
 T=[{},{}]
 for x,y in D.items():
  r,b=recode(x,a);T[b][r]=y
 i=T[0].keys()&T[1].keys(); target={k:T[0][k]^T[1][k] for k in i}
 def degree(T):
  rs=list(T);n=len(rs);s=sum(T[x]<<j for j,x in enumerate(rs))
  B={}
  for d in range(7):
   for m in range(128):
    if m.bit_count()==d:add(B,sum(((x&m)==m)<<j for j,x in enumerate(rs)),1<<m)
   z=solve(B,s)
   if z is not None:return d,len(B),[i for i in range(128) if z>>i&1]
 r=degree(target)
 if a in (128,1,2,4,8,16,32,64) or r[0]<=2:print(a,r,flush=True)
