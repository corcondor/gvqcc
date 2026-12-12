"""Compute a quotient map onto 6 active phase factors for the two-row schedule."""
from endpoint import *
from itertools import combinations,product
from concurrent.futures import ThreadPoolExecutor
import subprocess,tempfile,numpy as np
def add(B,z,t=0):
 while z and (i:=z.bit_length()) in B:
  a,b=B[i];z^=a;t^=b
 if z:B[z.bit_length()]=z,t;return None
 return t
def positions(u):
 while u:
  z=u&-u;yield z.bit_length()-1;u^=z
from functools import lru_cache
@lru_cache(None)
def systems(rel):
 # Columns in degree three of P times each of the six coordinate forms.
 # Rows projected to zero by the chosen quotient need not be matched.
 triples=list(combinations(range(6),3))
 def wedge(f,g,k):
  v=0
  for x in positions(f):
   for y in positions(g):
    if x!=k and y!=k and x!=y:v^=1<<triples.index(tuple(sorted((x,y,k))))
  return v
 cand=[[],[],[]];common=0;checked=0
 for f,g in combinations(range(1,64),2):
  if (f^g)<g:continue
  checked+=1;B={}
  for z in rel:add(B,z)
  for k in range(6):add(B,wedge(f,g,k),1<<k)
  ok=[]
  for idx,d in enumerate([1,1<<19,1^(1<<19)]):
   L=add(B.copy(),d)
   if L!=None:cand[idx].append([f,g,L])
   ok.append(L!=None)
  common+=int(all(ok))
 assert checked==651
 return dict(projected_relations=list(rel),tested_planes=checked,branch_counts=[len(v) for v in cand],
             same_plane_for_all=common,witnesses=cand)
def dim(V):
 H={}
 for w in V:add(H,w)
 return len(H)
def proj(q,w,i,j,exe):
 Y,p,r,D,E,k,b=exit_values(q,w)
 one=sym.ALL;a=[q[t]for t in A];c=q[w[-2]]^q[w[-1]]
 u=p[i-2] if i>1 else k
 v=r[j-2] if j>1 else b
 gap=i==j+2
 C=[] if gap else [a[i-1]^u,D[i-1],D[i],a[j-1]^v,E[j-1],E[j]]
 if not gap:assert dim([one]+C)==7
 H={};add(H,one);B=[]
 # Grant old carriers and all later R except the two lost carriers.
 prefix=([x^b for x in r[:j-1]]+([a[0]]if i==1 else [b,a[0]])) if i<j else []
 if (i,j)==(5,1):prefix=r[2:7]
 for z in C+prefix+E+[D[0],q[w[-2]],q[w[-1]]]+[k]+r[:min(j-1,max(0,i-2))]+[q[j] for j in A]+[q[t] for t in range(36) if t not in A+w]+[u]+r[:j-1]+r[j+1:7]:
  if add(H,z)==None:B.append(z)
 assert len(H)==len(B)+1
 for z in (u,v,*C):
  assert add(H,z)!=None
 Q=[one]+B+[z&t for z,t in combinations(B,2)]
 triples=list(combinations(range(len(B)),3))
 M=Q+[B[x]&B[y]&B[z] for x,y,z in sorted(triples,key=lambda x:x[-1]<6)]
 if gap:M+=[0]*19+[p[i]^r[j]]
 assert len(M)<16384
 buf=(str(len(M))+'\n').encode()+b''.join(z.to_bytes(2048,'little') for z in M)
 lower,*rel,total=map(int,subprocess.check_output([exe],input=buf).split())
 if gap:
  assert total==lower+1
 else:
  assert 20-len(rel)==total-lower
  assert systems(tuple(rel))['branch_counts'][2]==0
 print(i,j,len(B),total,total-lower,rel if not gap else None,file=sys.stderr)
 return dict(i=i,j=j,basis=len(B),cols=len(M)-19*int(gap),rank=total,diff=total-lower,
             relations=[] if gap else rel, test='p_plus_r_mod_D3' if gap else 'cubic_projection')
def main():
 n=16384
 x=np.r_[np.arange(1,2049),2049+np.random.default_rng(479).choice(sym.N-2048,n-2048,replace=False)]
 sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
 X=sym.State()
 for j in range(22):X.q[j]=sym.scalar(int.from_bytes(np.packbits(x>>j&1,bitorder='little'),'little'))
 with tempfile.TemporaryDirectory() as tmp:
  exe=Path(tmp)/'null'
  subprocess.run(['g++','-O3','-march=native','-std=c++17',str(Path(__file__).resolve().parent/'project.cpp'),'-o',str(exe)],check=True)
  res=[]
  for h,start,t,end,w in cases():
   X.apply(s[X.clock:t]);q=bits(X.q)
   with ThreadPoolExecutor(max_workers=5) as pool:
    res.append(list(pool.map(lambda z:proj(q,w,*z,exe),product([1,3,5],repeat=2))))
  return dict(parent=SHA,sample=n,windows=[[a,b]for _,a,t,b,w in cases()],checks=res,
              systems=[systems(z) for z in sorted(set(tuple(v['relations'])for row in res for v in row if v['test']=='cubic_projection'))])
if __name__=='__main__':print(json.dumps(main(),indent=1))
