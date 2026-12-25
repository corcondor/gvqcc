from sink import *
from rebuild import preparekill
def ready(k,h,i):
 U,P,O=data(k,h);d=len(U)
 need=[1<<i for i in range(17)]+[x for g in (O+[P[i-17]])for x in g]
 if rank(need)==d:return
 p=1<<i
 X=U[:17];B=bs(X)
 y=next(j for j in need if j&p)
 for j in need:
  t=j^y if j&p else j
  if add(B,apply(U,t))[0]:X.append(apply(U,t))
 assert len(X)==d-2
 Y=X+[apply(U,y)]
 print(k,i,rank(Y),'overwrite',bool(red(B,apply(U,y^p))[0]),'closure',len(close(Y[:17],Y)[0]),flush=True)
 try:
  Z=X+ [next(u for j,u in enumerate(U) if j!=i and red(B,u)[0])]
  preparekill(Z,len(X))
  print('initial ok',flush=True)
  preparekill(Y,17);print('final ok')
 except Exception as e:print(str(e)[:102])
if __name__=='__main__':
 for k in [5,1,7,11]:
  h=128 if k==5 else 127
  U,P,O=data(k,h)
  for i in range(17,len(U)):
   if any((a|b)>>i&1 for a,b in P):continue
   ready(k,h,i)
