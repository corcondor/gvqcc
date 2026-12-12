"""Test a new intermediate product against simultaneous data and sign requirements."""
from share import *
def span(xs):
 z=[0]
 for x in xs:z+=[y^x for y in z]
 return z
def comb(mask,words):
 z=0
 for i in positions(mask):z^=words[i]
 return z
def test(B,Y,d,one):
 U=[one]+B
 q=U+[x&y for x,y in combinations(B,2)]
 H={}
 for x in q:add(H,x)
 K=[]
 for k,b in enumerate(U):
  v=add(H,Y&b,1<<k)
  if v!=None:K.append(v)
 assert K[0]==1 and len(K)<14
 ans=[];nested=0;ok=0
 for h in span(K[1:])[1:]:
  a=comb(h,U)
  if not a or a==one:continue
  affine=[];quad=[]
  for mask in (a,one^a):
   M={}
   for x in U:add(M,x&mask)
   affine.append(add(M.copy(),Y&mask)!=None)
   if affine[-1]:
    nested+=1;R={}
    for x in q:add(R,x&(mask^one))
    for u in U:add(R,Y&u&(mask^one))
    ok+=int(add(R,d&(mask^one))!=None)
   for x in q[len(U):]:add(M,x&mask)
   quad.append(add(M.copy(),d&mask)!=None)
  if len(affine)==2 and all(affine):ans.append((h,sum(quad)))
 return [len(K)-1,2**(len(K)-1)-1,len(ans),sum(n==2 for h,n in ans),nested,ok]
def row(q,w):
 _,p,r,D,E,k,b=exit_values(q,w)
 X=[q[t]for t in range(36)if t not in w]+[D[0],k,q[w[-2]],q[w[-1]]]+D[1:]+[q[w[9]]^p[7]]
 o=[]
 for i,j in product([1,3,5],range(8)):
  H={};B=[];add(H,sym.ALL)
  for x in X+r[:j]+([p[i-2]] if i>1 else []):
   if add(H,x)==None:B.append(x)
  for x in [D[i-1],D[i],E[j],b if not j else r[j-1]]:
   assert add(H,x)!=None
  out=test(B,r[j],p[i],sym.ALL)
  print(i,j,len(B),out,file=sys.stderr)
  o.append([i,j,len(B)]+out)
 return o
def run():
 n=4096
 x=np.r_[np.arange(1,257),257+np.random.default_rng(219).choice(sym.N-256,n-256,replace=False)]
 sym.N=n;sym.ALL=(1<<n)-1;sym.ONE=sym.scalar(sym.ALL)
 X=sym.State()
 for j in range(22):X.q[j]=sym.scalar(int.from_bytes(np.packbits(x>>j&1,bitorder='little'),'little'))
 out=[]
 for h,a,t,e,w in cases():
  X.apply(s[X.clock:t]);d=row(bits(X.q),w);out.append(dict(span=[a,e],rows=d))
  assert all(not v[-1] and not v[-3] for v in d)
 return dict(parent=SHA,restriction=n,fields=['i','j','dim_without_constant','kernel_mod_constant','possible_H','arithmetic_slices','both','ordered_single_slice','nested_both'],cases=out)
if __name__=='__main__':print(json.dumps(run(),indent=1))
