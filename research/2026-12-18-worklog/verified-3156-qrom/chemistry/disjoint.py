from joint import *
import json
def write(k,m0=36,shift=None):
 s=shift if shift is not None else Shift(k);Q=json.loads(Path(f'local/k{k}_{m0}.json').read_text())
 z=Q['z'];mask=Q['summary']['covered_basis_mask']
 W,Y=s.system(z);unused=list(ids(C^mask));m=len(s.keep)*2+s.r
 with open(f'l{k}.in','w') as f:
  print(len(unused),s.r,m,file=f)
  for y in unused:
   print(y,file=f)
   for j in range(s.r):
    v=bitver(W+[Y],j*76+y)
    print(*[(v>>i)&((1<<64)-1)for i in range(0,320,64)],file=f)
 base=random.Random(10);sample=[]
 for i in range(200):
  p=sum(1<<y for y in base.sample(unused,12))
  v,rk=bucket(W,Y,s.r,p);sample.append(s.r*12-rk)
 print(k,s.r,m,Counter(sample))
