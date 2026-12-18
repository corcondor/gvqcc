from prep import *
import subprocess
def gen(k):
 s,f=get(k)
 # virtual direction extending side j to c, residual at w=1
 for j in range(91,95):
  dq=spread(C,s.ds[j-17],76)
  for (u,v),(a,b),d0 in zip(s.uv,s.masks,s.out):
   dq^=spread((b if (u>>j)&1 else 0)^(a if (v>>j)&1 else 0)^(C if ((u&v)>>j)&1 else 0),d0,76)
  cm=[XX(d0 for (u,v),d0 in zip(s.uv,s.out) if ((u>>j&v>>l)^(v>>j&u>>l))&1)for l in s.J]
  w=tomat(dq^s.Q,s.r)
  p=Path(f'side_{k}_{j}.in')
  with p.open('w')as out:
   print(s.n,s.r,file=out)
   for q in s.zq:print(*q,file=out)
   for t in range(76):
    print(w[t],*[x[t]^c for x,c in zip(s.L,cm)],file=out)
  subprocess.run(['./gamma','0'],stdin=p.open(),stdout=p.with_suffix('.out').open('w'),check=True)
