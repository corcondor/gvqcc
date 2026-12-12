"""Allow a product to be built before either preceding carry disappears."""
from share import *
from itertools import combinations_with_replacement as pairs
active=[m for m in range(64)if m.bit_count()==3 or (m.bit_count()==4 and ((m&3)==3 or (m&24)==24)) or (m.bit_count()==5 and (m&27)==27)]
@lru_cache(None)
def solve(rel):
 # Projected variables include AB and DE as extra (nonlinear) carry directions.
 mon=[1,2,4,8,16,32,3,24]
 target=(1<<active.index(7))^(1<<active.index(56));hits=0;tests=0
 # The projection of L can be affine, including a constant.
 # Constants are allowed as well. Affine shifts of P matter when P includes
 # earlier carries, so test P plus all three elements of the same plane too.
 # Include the projected dependent factor cases (including zero).
 for i,j in [(0,x)for x in range(256)]+list(combinations(range(1,256),2)):
  if (i^j)<j:continue
  form=set()
  for u in positions(i):
   for v in positions(j):
    w=mon[u]|mon[v];form.symmetric_difference_update([w])
  for shift in ((j,) if i==0 else (0,i,j,i^j)):
   f=form.symmetric_difference(mon[u] for u in positions(shift))
   B={}
   for z in rel:add(B,z)
   for k in range(7):
    col=0
    for w in f:
     m=w|(1<<k if k<6 else 0)
     if m in active:col^=1<<active.index(m)
    add(B,col,1<<k)
   tests+=1
   if add(B.copy(),target)!=None:hits+=1
 assert tests==43436 and hits==0
 return dict(relations=list(rel),tests=tests,hits=hits)
def more(q,w,i,j,exe):
 Y,p,r,D,E,k,b=exit_values(q,w)
 one=sym.ALL;a=[q[t]for t in A];c=q[w[-2]]^q[w[-1]]
 u=p[i-2] if i>1 else k
 v=r[j-2] if j>1 else b
 C=[a[i-1]^u,D[i-1],D[i],a[j-1]^v,E[j-1],E[j]]
 assert dim([one]+C)==7
 H={};add(H,one);B=[]
 prefix=([x^b for x in r[:j-1]]+([a[0]]if i==1 else [b,a[0]])) if i<j else []
 if (i,j)==(5,1):prefix=r[2:7]
 E=E.copy();E[j+1]^=one
 for z in C+prefix+E+[D[0],q[w[-2]],q[w[-1]]]+[k]+r[:min(j-1,max(0,i-2))]+[q[j] for j in A]+[q[t] for t in range(36) if t not in A+w]+[u]+r[:j-1]+r[j+1:7]:
  if add(H,z)==None:B.append(z)
 assert p[i-1]==u^(C[0]&C[1]) and r[j-1]==v^(C[3]&C[4])
 M={0:one}
 terms=[(1<<t,x)for t,x in enumerate(B)]+[(3,C[0]&C[1]),(24,C[3]&C[4])]
 for x,y in pairs(terms,2):
  z=x[0]|y[0];qxy=x[1]&y[1];M[z]=qxy
  for t,e in enumerate(B):M[z|(1<<t)]=qxy&e
 assert len(M)<16384
 tail=[M.pop(t) for t in active]
 N=list(M.values())+tail
 buf=(str(len(N))+'\n').encode()+b''.join(z.to_bytes(2048,'little') for z in N)
 lower,*rel,total=map(int,subprocess.check_output([exe],input=buf).split())
 assert len(active)-len(rel)==total-lower
 print(i,j,len(B),total,total-lower,rel,file=sys.stderr)
 return dict(i=i,j=j,basis=len(B),cols=len(N),rank=total,diff=total-lower,relations=rel)
def run():
 n=16384
 x=np.r_[np.arange(1,2049),2049+np.random.default_rng(479).choice(sym.N-2048,n-2048,replace=False)]
 sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
 X=sym.State()
 for j in range(22):X.q[j]=sym.scalar(int.from_bytes(np.packbits(x>>j&1,bitorder='little'),'little'))
 with tempfile.TemporaryDirectory() as tmp:
  exe=Path(tmp)/'null'
  subprocess.run(['g++','-O3','-march=native','-std=c++17','-DTAIL='+str(len(active)),str(Path(__file__).resolve().parent/'project.cpp'),'-o',str(exe)],check=True)
  res=[]
  for h,start,t,end,w in cases():
   X.apply(s[X.clock:t]);q=bits(X.q)
   with ThreadPoolExecutor(max_workers=5) as pool:
    res.append(list(pool.map(lambda z:more(q,w,*z,exe),[(i,j) for i,j in product([1,3,5],repeat=2)if i!=j+2])))

  return dict(parent=SHA,sample=n,checks=res,active=active,systems=[solve(R)for R in sorted(set(tuple(u['relations'])for row in res for u in row))])
if __name__=='__main__':print(json.dumps(run(),indent=1))
