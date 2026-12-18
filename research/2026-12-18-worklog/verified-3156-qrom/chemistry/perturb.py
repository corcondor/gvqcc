from prep import *
def inp(k,j):
 s,f=get(k);G=s.G[:91]
 x,=[x for x in s.ex if rx(s.G[j],x)]
 b,=[y for y in s.ex if y!=x and y!=s.c]
 J=[j0 for j0 in range(91,95) if j0!=j]
 V=G+[s.G[j0] for j0 in J]
 # Restrict all low-row functions to be uniform on 13 regular rows
 U=[high(rx(v,0))for v in V[:70]]+V[70:]+[mx[x],mx[b],mx[s.c]]
 B=bs(V);h=bs([rx(v,x)for v in U]);assert len(h)==76
 C0=[express(B,v)for v in U]
 vv=[express(B,apply(U,express(h,1<<i)))for i in range(76)]
 candidates=[tuple(map(int,v.split()[1:]))for v in Path(f'side_{k}_{j}.out').read_text().splitlines()[2:]]
 Z=raw(s)[1][0]
 A=[(y,z,0)for y,zs in Z.items()for z in zs]+[(y,z,1)for y,z in candidates]
 def put(*v):print(*[str(i&((1<<64)-1))+' '+str(i>>64)for i in v],file=out)
 with open(f'pt_{k}_{j}.in','w')as out:
  print(len(V),len(A),len(U),file=out)
  put(*C0)
  put(*vv)
  put(express(B,F^mx[x]^mx[b]^mx[s.c]),express(B,mx[b]),express(B,mx[s.c]),*[express(B,s.G[l])for l in J if rx(s.G[l],b)])
  put(rx(s.G[j],x),rx(s.G[91+((j-91)^1)],x))
  for i in [0,x,b]:
   for y in range(76+(i==0)):put(bitver(V,y*16+i))
  for y,z,b0 in A:
   print(y,z,b0,file=out);put(bitver(V,y*16+s.c)^(z<<70))
if __name__=='__main__':
 for k in [10,13,14]:
  for j in range(91,95):inp(k,j)
