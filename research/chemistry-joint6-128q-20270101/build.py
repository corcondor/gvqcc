"""Re-synthesize six low products, lift high controls and compress CX blocks."""
from compact import *
from alter import lifts
from tracehead import trace,vec,bitmap,N,np
from itertools import combinations
import json
light=(2,3,4,6,8,9,10,12,13,14)
def cx(i,j):return f'CX q{i} q{j}'
def cc(i,j,k):return f'CCX q{i} q{j} q{k}'
def prefix(k,s,src):
 A,D,S=trace(k,src)
 for idx,m in zip([17,24,31,38,45],[3,5,6,9,10]):
  assert D[idx]^D[idx-1]==vec(bitmap((np.arange(N)&m)==m))
 assert s[57:63]==[cc(*x) for x in [(0,31,46),(0,45,47),(2,3,48),(2,38,49),(2,45,50),(24,45,51)]]
 # Before restoring t_11, each of the first four values contains it.
 # Three later ANDs consume an earlier AND. Delay t_11 across the high block.
 first=[cx(17,2),cc(2,3,48),cx(17,2),cc(48,0,49),cc(48,1,50),cc(49,1,51),cc(17,2,46)]
 end=[cc(17,3,47)]+[cx(47,t) for t in [48,49,50,51]]
 stop=next(j for j in range(63,len(s)) if any(int(a[1:]) not in [*range(4,11),*range(52,128)] for a in s[j].split()[1:] if a.startswith('q')))
 high=s[63:stop]
 h=sum(l.startswith('CCX') for l in high)
 depth=lambda a:km.Circuit('\n'.join(a)+'\n').reaction_depth()
 limit=depth(s)
 base=s[:57]+first+high+end
 def assemble(skip):
  altered,changes=lifts(k,s,src,6+h,skip)
  return base+altered[stop:],dict(high_ccx=h,changed=changes,excluded=list(skip))
 trial,info=assemble(())
 if depth(trial)<=limit:return trial,info
 ids=[p['index'] for p in info['changed']]
 # Keep the largest number of simultaneous control displacements
 # that fits the parent reaction depth, with deterministic tie breaking.
 for size in range(1,len(ids)+1):
  for skip in combinations(ids,size):
   trial,info=assemble(skip)
   if depth(trial)<=limit:return trial,info
 raise ValueError(k)
def transform(seq,n):
 a=[1<<i for i in range(n)]
 for i,j in seq:a[j]^=a[i]
 return a
def transpose(a):
 b=[0]*len(a)
 for i,x in enumerate(a):
  for j in inds(x):b[j]|=1<<i
 return b
def tri(a,width):
 n=len(a);log=[]
 def add(i,j):a[j]^=a[i];log.append((i,j))
 for first in range(0,n,width):
  hi=min(n,first+width);mem={};mask=(1<<hi)-(1<<first)
  for j in range(first,n):
   v=a[j]&mask
   if not v:continue
   if v in mem:add(mem[v],j)
   else:mem[v]=j
  for i in range(first,hi):
   piv=[j for j in range(i+1,n) if a[j]>>i&1]
   if not a[i]>>i&1:add(piv[0],i)
   for j in piv:add(i,j)
 return log
def pmh(raw):
 if len(raw)<65:return raw
 edges=[tuple(int(x[1:]) for x in l.split()[1:]) for l in raw]
 wires=sorted(set(i for e in edges for i in e));n=len(wires)
 if len(edges)<n*2:return raw
 inv={i:j for j,i in enumerate(wires)}
 best=[(inv[i],inv[j]) for i,j in edges];A=transform(best,n)
 for backwards in [False,True]:
  C=transform(best[::-1],n) if backwards else A
  for flip in [False,True]:
   mat=[int(f'{x:0{n}b}'[::-1],2) for x in C[::-1]] if flip else C
   for rev in [False,True]:
    for w in (2,3,4,5):
     a=transpose(mat) if rev else mat.copy()
     left=tri(a,w);a=transpose(a);right=tri(a,w)
     assert a==[1<<i for i in range(n)]
     if len(left)+len(right)>=len(best):continue
     cur=[(j,i) for i,j in right]+left[::-1]
     if rev:cur=[(j,i) for i,j in reversed(cur)]
     if flip:cur=[(n-1-i,n-1-j) for i,j in cur]
     if backwards:cur.reverse()
     best=cur
 assert transform(best,n)==A
 return [cx(wires[i],wires[j]) for i,j in best]
def build(src,dst,weights):
 Path(dst).mkdir(exist_ok=True)
 shutil.copyfile(weights,Path(dst)/'submission.npz')
 log={}
 for k in range(15):
  name=f'angle_k_{k}.kmb'
  c=km.Circuit.from_file(str(Path(src)/name));s=str(c).splitlines()
  info={}
  if k in light:s,info=prefix(k,s,src)
  o=[]
  for typ,g in groupby(s,lambda l:l.startswith('CX ')):
   o+=pmh(list(g)) if typ else list(g)
  new=km.Circuit('\n'.join(o)+'\n')
  assert new.reaction_depth()<=c.reaction_depth()
  new.to_file(str(Path(dst)/name),format='kmb')
  log[k]=dict(**info,ops_in=len(c),ops_out=len(new),depth_in=c.reaction_depth(),depth_out=new.reaction_depth())
 print(json.dumps(log,indent=2))
if __name__=='__main__':build(*sys.argv[1:])
