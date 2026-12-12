"""Test the two off-diagonal cases by annihilating the unknown multiplier."""
from share import *
from itertools import combinations_with_replacement
def check_gap(q,w,i,j,exe):
 assert i==j+2
 Y,p,r,D,E,k,b=exit_values(q,w)
 H={};B=[];add(H,sym.ALL)
 for z in E+[D[0],q[w[-2]],q[w[-1]],k]+[q[t]for t in A]+[q[t]for t in range(36) if t not in A+w]+[p[i-2]]+r[:j-1]+r[j+1:7]:
  if add(H,z) is None:B.append(z)
 U=[sym.ALL]+B;d=p[i]^r[j]
 assert len(U)==39
 M=U+[a&b for a,b in combinations(B,2)]+[a&b&c for a,b,c in combinations(B,3)]
 N=M+[d&x for x in U]
 buf=(str(len(N))+'\n').encode()+b''.join(z.to_bytes(2048,'little') for z in N)
 lower,*rel,total=map(int,subprocess.check_output([exe],input=buf).split())
 assert total-lower==len(U) and not rel
 V=U+[p[i-1],r[j-1]]
 G={}
 for x,y in combinations_with_replacement(V,2):add(G,x&y)
 rank=len(G)
 assert add(G,d) is None
 return dict(i=i,j=j,dim_U=len(U),dim_D3_U=lower,dim_with_dU=total,
             kernel=len(rel),dim_D2_V=rank,dim_with_d=len(G))
def run():
 n=16384
 x=np.r_[np.arange(1,2049),2049+np.random.default_rng(479).choice(sym.N-2048,n-2048,replace=False)]
 sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
 X=sym.State()
 for j in range(22):X.q[j]=sym.scalar(int.from_bytes(np.packbits(x>>j&1,bitorder='little'),'little'))
 with tempfile.TemporaryDirectory() as tmp:
  exe=Path(tmp)/'null'
  subprocess.run(['g++','-O3','-march=native','-std=c++17','-DTAIL=39',str(Path(__file__).resolve().parent/'project.cpp'),'-o',str(exe)],check=True)
  res=[]
  for h,start,t,end,w in cases():
   X.apply(s[X.clock:t]);q=bits(X.q)
   with ThreadPoolExecutor(max_workers=2) as pool:
    res.append(list(pool.map(lambda i:check_gap(q,w,i,i-2,exe),[3,5])))
  return dict(parent=SHA,sample=n,checks=res)
if __name__=='__main__':print(json.dumps(run(),indent=1))
