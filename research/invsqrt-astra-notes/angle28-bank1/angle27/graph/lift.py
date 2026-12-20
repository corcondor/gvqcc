"""Direct 2-adic test on the physical high-product tensor, including dirty-control checks."""
from tetra import *
def rankp(a,p):
 a=a.astype(np.int64)%p;r=0
 for i in range(a.shape[1]):
  t=np.nonzero(a[r:,i])[0]
  if not t.size:continue
  j=r+t[0];a[[r,j]]=a[[j,r]];a[r]=(a[r]*pow(int(a[r,i]),-1,p))%p
  a[r+1:]=(a[r+1:] - a[r+1:,i,None]*a[r])%p;r+=1
 return r
def anal(f,k=1):
 t=NativeKMB.read(Path(f))
 fw=simulate(k,getwords(k-1),True,t)
 bw=simulate(k,getwords(k),True,t)
 assert all(not any(e[2]) for e in [fw,bw])
 assert all(e[0]==addr+getwords(z)+[0]*82 for e,z in zip([fw,bw],[k,k-1]))
 tag=[getwords(k-1)[i]^getwords(k-1)[i-1] for i in range(6,35,7)]
 R=[F]+addr[:4]+addr[7:]+tag;T=[small(x)for x in R]
 assert len(T)==14 and rank(T)==14
 pc=[];s=0;split=[]
 for (i,w,a,b,x),(j,v,c,d,h)in zip(fw[1],bw[1]):
  if hi(small(x))!=x:continue
  assert x==h and hi(small(a))==a and hi(small(b))==b
  u,v=small(a),small(b);z=small(x)
  assert red(bs(T),u)[0]==red(bs(T),v)[0]==0
  ta,tb,tz=bits([u,v,z]).astype(np.int64)
  for p in (2,3,5):
   assert np.array_equal(mixed(ta,tb,p),tz)
  assert red(bs(T),z)[0]
  T.append(z);pc.append(i)
  split.append([i,hex(u),hex(v),hex(z)])
 # Whole trace lifted to integers. Do not infer a GF(2) relation from a real determinant.
 Z=bits(T);rp={p:rankp(Z,p)for p in [2,3,5]}
 assert rp[2]==len(T)
 assert len(fw[1])==len(pc)+99
 return dict(source=f,sha=sha(f),paid=len(fw[1]),rank=rp,number_of_upper_products=len(pc),first_78_last_pc=pc[77],rolling=len(pc)-78,hmr=len(fw[3]),direct_and_low=99,record=split)
if __name__=='__main__':
 out=[]
 for f in sys.argv[1:]:
  a=anal(f);out.append(a);print(f,a['paid'],a['rank'],a['rolling'])
 Path('products.json').write_text(json.dumps(out,indent=1))
