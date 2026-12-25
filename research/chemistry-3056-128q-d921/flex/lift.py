from filter import *
def combos(A):
 L=[0]
 for a in A:L+= [t^a for t in L]
 return L
def solve(k):
 n=76
 O=plane_data(k);H,P,T,V,E,R,C,L,X=ext(k)
 s0=[i for i,v in enumerate(O)if not any(v)]
 Z=[P[i]for i in s0]
 assert R[0]==0 and len(R)==13 and len(E)==3
 # The reference mixed images are a basis after skipping the zero images.
 assert rank([sum(x<<(76*j)for j,x in enumerate(r))for r in O])==len(P)-len(Z)
 assert rank(H+P)==len(H)+len(P)
 assert all(T)
 for t in H:
  r=[(proj(t,j)^proj(t,0))&((1<<76)-1)for j in R[1:]]
  assert all(v in (0,(1<<76)-1)for v in r)
 B=bs(H+Z);piv=sorted(B,reverse=True)
 def q(x):
  for i in piv:
   if x>>i&1:x^=B[i][0]
  return x
 def profile(t):
  b=t&1
  h=(proj(t,0)&((1<<76)-1))^(((1<<76)-1)*b)
  l=sum((((t>>r)^b)&1)<<i for i,r in enumerate(R[1:]))
  return h|(l<<76)
 H0=H;H=H+Z;BH=bs(H);F=list(map(profile,H));Bf=bs(F)
 K=[apply(H,y)for y in null(F)]
 assert len(Bf)==87 and rank(K)==len(K)

 def lift(v):
  r,m=red(Bf,v);assert not r
  v=apply(H,m);return v^(M if v&1 else 0)
 K=[a^(M if a&1 else 0)for a in K if a!=M]
 assert rank(K)==len(K)
 Kc=combos(K)
 U=H
 def find(x,y,Y,t):
  w=q(x&y)^q(t);b=[q(x&r)for r in Y]
  c=[q(y&r) for r in K];K2=[[q(r&s)for s in Y]for r in K]
  for j,u in enumerate(Kc):
   a=[v^XX(K2[z][i]for z in ids(j))for i,v in enumerate(b)]
   r,m=red(bs(a),w^apply(c,j))
   if not r:
    p=x^u;v=y^apply(Y,m)
    assert not q((p&v)^t)
    return p,v
 def test(src,y,L):
  a=comb(O,src);c=comb(O,y)
  p=apply(P,src);t=apply(P,y)
  p^=lift(profile(p))^(M if p&1 else 0)
  assert profile(p)==0
  A=transpose(a,n);C=transpose(c,n)
  covered=set()
  for l,r in L:
   h=s=0;ph=ps=0
   for i,(aa,cc) in enumerate(zip(A,C)):
    z=aa^r; b=cc^(l&aa)
    assert b in (0,l,z,l^z)
    if not i:continue
    assert l
    if not z:ph|=1<<i
    if z==l:ps|=1<<i
    if not b:continue
    if b==l:s|=1<<i
    elif b==z:h|=1<<i
    else:s|=1<<i;h|=1<<i
   assert not (ph and ps)
   v=lift(h|(l<<n));w=p^lift(s|(r<<n))
   if ph or ps:
    if ps:w^=v
    extra=[lift(1<<i)for i in ids(ph|ps)]
    sol=find(w,v,K+extra,t)
    if sol and ps:sol=(sol[0]^sol[1],sol[1])
   else:
    if v in covered:continue
    covered.add(v)
    sol=find(v,p,U,t)
    if sol:sol=sol[::-1]
   if sol:
    x,y0=sol
    assert not q(x^p)and not q(y0)and not q((x&y0)^t)
    return [red(B,x^apply(P,src))[1],red(B,y0)[1],red(B,(x&y0)^t)[1]]
  return None
 Z=[]
 for kind in 'ab':
  for row in json.load(open(f'results/{kind}{k}.json')):
   for y,L in row['live']:
    src=row['src']
    u=test(sum(1<<i for i in src),sum(1<<i for i in y),L)
    Z.append(dict(src=src,target=y,lift=u))
    if u:print(k,src,y,u,flush=True)
 Path(f'results/l{k}.json').write_text(json.dumps(Z))
if __name__=='__main__':solve(int(sys.argv[1]))
