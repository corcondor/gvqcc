from tensors import *
k=0
T,w,L=tensor(k)
q,tr,ph,hist,ev=simulate(k,save=True)
base=[F]+[v for v in addr if not any(sep(v))]
U=[col(y,0)for i,t,a,b,r in L for y in(a,b)]
ids0=[i for i,(p,w0,x,y,z)in enumerate(tr)if w0[-1]>=46 and i>=4]
H=[col(v,0)for v in base]+[col(tr[i][-1],0)for i in ids0]
V=[col(y,0)for y in delta(k)]
Y=(1<<144)-1
def span(H):return [v[0]for v in bs(H).values()]
def shape(H):
 b=bs(H)
 return len(b),rank([v&Y for v in H])
def lift(H):
 B=bs([v&Y for v in H]);return [v^apply(H,red(B,v&Y)[1])for v in H]
def repl(U):
 R=[0]*len(V)
 for i,(x,t,a,b,r)in enumerate(L):
  for j in ids(r):R[j]^=U[2*i]&U[2*i+1]
 return [a^b for a,b in zip(R,V)]
R=repl(U)
if __name__=='__main__':
 print('H',shape(H),'U',shape(U),'V',shape(V),'R',shape(R),shape(U+R),shape(U+R+H[:9]))
 print('redundant',[(a,hex(v>>144))for a,v in enumerate(lift(H))if v])
 print('R span',[(x,hex(v>>144))for x,v in enumerate(lift(U+R))if v][-6:])
 print('H pc',ids0[-14:])
 BH=bs(H)
 for i in range(28,95):
  at,t,x,y,r=L[i];a,b=U[i*2:i*2+2]
  aa=red(BH,a)[1];bb=red(BH,b)[1]
  print(i,at,aa.bit_length(),bb.bit_length(),max(0,aa.bit_length()-9),sum(i<at for i in ids0))
