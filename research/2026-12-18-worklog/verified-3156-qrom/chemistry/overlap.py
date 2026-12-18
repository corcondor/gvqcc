from joint import *
def cross(s,u,v):
 return XX(t for i,t in enumerate(s.out) if (((u>>(2*i))&(v>>(2*i+1)))^((v>>(2*i))&(u>>(2*i+1))))&1)
def prepare(s,z,grp,mask):
 W,Y=s.system(z);L=2*len(s.keep)
 a,b=[e for u,e in grp[:2]]
 unused=list(ids(C^(mask|grp[0][0]|grp[1][0])))
 codes=[0,a,b,a^b]
 T=apply(W,a)^apply(W,b)^spread(C,cross(s,a,b),76)
 M=[];library=[[W[i]^spread(C,cross(s,e,1<<i),76)for i in range(len(W))]for e in codes]
 with open(f'o{s.k}.in','w')as f:
  print(len(unused),s.r,len(W),file=f)
  for ix,y in enumerate(unused):
   for j,e in enumerate(codes):
    print(4*y+j,file=f)
    R=[Y,Y^apply(W,a),Y^apply(W,b),Y^T][j]
    active=library[j]
    M.append((active,R))
    for t in range(s.r):
     v=bitver(active+[R],t*76+y)
     print(*[(v>>i)&((1<<64)-1)for i in range(0,320,64)],file=f)
 return unused,M
def recover3(s,z,grp,mask):
 unused,M=prepare(s,z,grp,mask)
 selected=list(map(int,Path(f'o{s.k}.out').read_text().split()))
 assert len(selected)==12
 support=sum(1<<(q//4)for q in selected)
 assert support.bit_count()==12
 W=[0]*(2*len(s.keep)+s.r);R=0
 marks=[m for m,_ in grp[:2]]+[support]
 for q in selected:
  y,j=divmod(q,4)
  for i in ids(j):marks[i]^=1<<y
  V,D=M[4*unused.index(y)+j]
  mask1=repeat(1<<y,s.r)
  for i,u in enumerate(V):W[i]|=u&mask1
  R|=D&mask1
 v,rk=bucket(W,R,s.r,support);assert v is not None
 cuts=sum(1<<i for i in unused)^support
 e,u=s.system(z)
 t,rk=bucket(e,u,s.r,cuts);assert t is not None
 return [(marks[0],grp[0][1]),(marks[1],grp[1][1]),(support,v),(cuts,t)]
