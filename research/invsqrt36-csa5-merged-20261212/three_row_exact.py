from pathlib import Path
from subprocess import run
import json
# Load the parent replay and exact candidate spaces without running the sparse scan.
exec(Path('three_row_trace.py').read_text().split('def actual(')[0])
def actual(T, initial):
 S=initial[:]; data=[];M=basis(T)
 def coord(D,r):
  z=solve(D,r)
  if z is not None:return z
  k=len(D);assert k<256
  add(D,r,1<<k);return 1<<k
 exe=str(Path('first.exe').resolve())
 while len(S)<len(T):
  assert S[0]==O
  N=basis(S);DP={};DZ={};n=len(S)-1; vals=[str(n)]
  for x in S[1:]:
   for y in S[1:]:
    t=x&y;p=coord(DP,solve(M,t,True));z=coord(DZ,solve(N,t,True))
    vals += [str((v>>(64*i))&((1<<64)-1)) for v in (p,z) for i in range(4)]
  a,b,tested=map(int,run([exe],input=' '.join(vals),capture_output=True,text=True,check=True).stdout.split())
  data.append([len(S),a,b,tested,len(DP),len(DZ)])
  if not a:break
  w=bx(x for i,x in enumerate(S[1:]) if a>>i&1)&bx(x for i,x in enumerate(S[1:]) if b>>i&1)
  assert solve(M,w) is not None and solve(N,w) is None
  S.append(w)
 return data,len(S)
for rec in sol:
 if not rec['attains']:continue
 f=rec['plane'];first=(f&-f).bit_length()-1;g=W[len(Y)+first]
 T=Y+[p^(g if f>>i&1 else 0) for i,p in enumerate(W[len(Y):]) if i!=first]
 d,k=actual(T,A)
 rec['exact_sweep']=d;rec['exact_product_rank']=k
 print(json.dumps(rec),flush=True)
Path('three_row_exact.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')

