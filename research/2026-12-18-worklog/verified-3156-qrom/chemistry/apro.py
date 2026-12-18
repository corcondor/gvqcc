from prep import *
def side(s,x):return [j for j in range(91,len(s.G))if j not in s.T and j!=getattr(s,"exclude",0) and rx(s.G[j],x)]
def prepare(k,q,ix,path='wild.in'):
 s,f=get(k)
 x,I=list(f.reg.items())[ix]
 labels={int(y):z for y,z in q['labels'].items()};m=sum(1<<y for y in labels)
 D=[u^sum(1<<y for y,z in labels.items()if z>>i&1) for i,u in enumerate(f.HH)]
 j0=min(I);bv=[v>>j0 for v in q['basis'] if set(ids(v))<=set(I)]
 bv.extend(q.get('extra',[[],[]])[ix])
 W=[rx(s.G[j],x)for j in side(s,x)]
 B=bs([v&C for v in f.B]+[rx(s.G[j],0)&C for j in s.J])
 assert len(B)==76
 R=[(express(B,w)>>(len(f.B)+j0))&((1<<len(I))-1) for w in W]
 with open(path,'w')as out:
  print(len(I),len(I)+len(W),len(bv),m&((1<<64)-1),m>>64,file=out)
  print(*bv,file=out)
  print(*R,file=out)
  print(*f.π,file=out)
  print(*([f.A[i]for i in I]+[0]*len(W)),file=out)
  print(*[bitver([f.G[i]for i in I]+W,y)for y in range(77)],file=out)
  print(*[bitver([D[i]for i in I],y)for y in range(77)],file=out)
 return s,f,D,x,I,bv
