from pathlib import Path
from itertools import combinations
prefix=Path('csa_upper_exact.py').read_text().split('chosen=')[0]
exec(prefix)
def ind(xs):
 A={};return [x for x in xs if add(A,x,0)]
def intersect(T,Q):
 A={}; out=[]
 for i,x in enumerate(T):
  r=solve(Q,x,True); m=solve(A,r)
  if m is None:add(A,r,1<<i)
  else:out.append(x^bx(t for j,t in enumerate(T) if m>>j&1))
 return out
def quadratic(x):
 A={}
 for i,a in enumerate(x):
  for b in x[i:]:add(A,a&b,0)
 return A
I=ind([O]+[initial[i] for i in U]); Y=ind(I+[q[i] for i in U]); W=ind(Y+lower+upper)
delta=len(W)-len(Y); rays=W[len(Y):]
assert len(W)-len(I)==9
all_m=[]
for mask in range(1,1<<delta):
 pivot=(mask&-mask).bit_length()-1
 T=Y+[v^(rays[pivot] if mask>>j&1 else 0) for j,v in enumerate(rays) if j!=pivot]
 S=I;h=[len(I)]
 while True:
  S1=intersect(T,quadratic(S))
  if len(S1)==len(S):break
  h.append(len(S1));S=S1
 all_m.append(dict(mask=mask,relaxed=h,passes=all(solve(basis(S),y) is not None for y in Y)))
result=dict(window=[lo,hi],words=len(w),entrance_rank=len(I),entrance_and_exit_rank=len(Y),old_trace_rank=len(W),all_m=all_m)
print(json.dumps(result),flush=True)
import subprocess
def actual(T, S):
 S=S[:]; M=basis(T); sweeps=[]
 def coord(A,x):
  z=solve(A,x)
  if z is not None:return z
  k=len(A);assert k<256
  add(A,x,1<<k);return 1<<k
 while len(S)<len(T):
  assert S[0]==O
  current=basis(S); P={};Z={};d=len(S)-1;vals=[str(d)]
  for a in S[1:]:
   for b in S[1:]:
    x=a&b
    uv=(coord(P,solve(M,x,True)),coord(Z,solve(current,x,True)))
    vals += [str((v>>(64*i))&((1<<64)-1)) for v in uv for i in range(4)]
  a,b,k=map(int,subprocess.run([str(Path('first').resolve())],input=' '.join(vals),capture_output=True,text=True,check=True).stdout.split())
  sweeps.append(dict(rank=len(S),left=a,right=b,examined=k,mod_target_rank=len(P),mod_live_rank=len(Z)))
  if not a:break
  x=bx(v for i,v in enumerate(S[1:]) if a>>i&1)&bx(v for i,v in enumerate(S[1:]) if b>>i&1)
  assert solve(M,x) is not None and solve(current,x) is None
  S.append(x)
 return len(S),sweeps,all(solve(basis(S),y) is not None for y in Y)
for r in all_m:
 if not r['passes']:continue
 mask=r['mask']
 pivot=(mask&-mask).bit_length()-1
 T=Y+[v^(rays[pivot] if mask>>j&1 else 0) for j,v in enumerate(rays) if j!=pivot]
 r['exact_rank'],r['sweeps'],r['required_outputs_reached']=actual(T,I)
Path('csa_whole_trace.json').write_text(json.dumps(result,indent=2)+'\n')
print([r for r in all_m if r['passes']],flush=True)

