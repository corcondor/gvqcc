from projection import *
def canonical(X):
 B=sorted([v for v,m in reduction(X)[0].values()],reverse=True)
 for j in range(1,len(B)):
  for i in range(j):
   if B[i]>>(B[j].bit_length()-1)&1:B[i]^=B[j]
 return tuple(B)
def vmask(u):
 for x,y in sorted(reduction(inputs)[0].values(),reverse=True):
  if u>>(x.bit_length()-1)&1:u^=x
 return u
zset=set();cat=Counter()
for i in range(4):
 for j in range(4):
  for k in range(4):
   for u in agate(ev(1,D[3:])^ev(k,D[5:]),X[6]^ev(i,D[5:]),X[7]^ev(j,D[5:])):
    v=canonical(list(map(vmask,u)))
    zset.add(v)
    if len(v)==2:print('rank2',i,j,k,[hex(x)for x in u])
print(Counter(map(len,zset)))
slope=set()
for m in (4,8,12):
 for a,b,c in seq(ev(m,D[3:])^(X[6]&X[7])):
  if b==0:slope.add(vmask(a))
print(len(slope))
print('slope classes',Counter(len(v)for v in zset for h in slope if rank(list(v)+[h])==len(v)))
def save(filename,rows):
 with open(filename,'w')as f:
  for v in sorted(rows):print(len(v),*v,file=f)
save('required.txt',zset);save('slope.txt',[(x,)for x in slope])
