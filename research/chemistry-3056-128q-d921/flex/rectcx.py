from pathlib import Path
from prune import compact
from inner import ids
import kickmix as km,sys,shutil
def orthogonal(G,how):
 if len(G)<6:return G
 A=[{},{}];r=[]
 for g in G:
  x=g.split();a=int(x[1][1:])if len(x)>2 else 128;b=int(x[-1][1:])
  A[0][b]=A[0].get(b,0)^(1<<a)
  A[1][a]=A[1].get(a,0)^(1<<b)
 def op(a,b):return f'CX q{a} q{b}' if a!=128 else f'X q{b}'
 if min(map(len,A))<2:return G
 while True:
  best=2
  for m in [0,1]:
   if how>>m&1==0:continue
   for i,v in A[m].items():
    if i==128 or v.bit_count()<=best:continue
    for j,w in A[m].items():
     if i==j:continue
     gain=w.bit_count()-(v^w).bit_count()
     if gain>best:best=gain;ii=i;jj=j;mm=m
  if best<=2:break
  s=A[mm][ii];A[mm][jj]^=s
  for a in ids(s):A[1-mm][a]^=1<<jj
  r.append(op(jj,ii) if mm else op(ii,jj))
 x=r+[op(i,j)for j,w in A[0].items()for i in ids(w)]+r[::-1]
 return x if len(x)<len(G)else G
def opt(c,how):
 S=set();T=set();seq=[];G=[]
 for g in str(c).splitlines():
  z=g.split();eligible=z[0]in ('X','CX')and 'if'not in z
  a=z[1]if len(z)>2 else 'x';b=z[-1]
  if not eligible or a in T or b in S:
   seq+=orthogonal(G,how);G=[];S.clear();T.clear()
  if eligible:G.append(g);S.add(a);T.add(b)
  else:seq.append(g)
 seq+=orthogonal(G,how)
 return compact(km.Circuit('\n'.join(seq)+'\n'))
def run(k):
 name=f'angle_k_{k}.kmb';candidates=[]
 for p in ('parent','layerout'):
  f=Path(p)/name;c=km.Circuit.from_file(str(f))
  candidates.append((c.reaction_depth(),len(c),p,0,c))
  for how in [1,3]:
   cc=opt(c,how);candidates.append((cc.reaction_depth(),len(cc),p,how,cc))
 d,n,p,h,t=min(candidates,key=lambda g:g[:4])
 if h:t.to_file('cand/'+name,format='kmb')
 else:shutil.copyfile(Path(p)/name,Path('cand')/name)
 print(k,d,n,p,h,flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
