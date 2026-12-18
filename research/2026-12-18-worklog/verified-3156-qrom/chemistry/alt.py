from prep import *
def search(k):
 s,f=get(k);G=s.G[:91];care=F^mx[s.c]
 for j in range(91,95):
  x,=[x for x in s.ex if rx(s.G[j],x)]
  b,=[y for y in s.ex if y!=x and y!=s.c]
  B=bs([rx(v,x) for v in G])
  om=91+((j-91)^1)
  candidates=[tuple(map(int,v.split()[1:]))for v in Path(f'side_{k}_{j}.out').read_text().splitlines()[2:]]
  Z=raw(s)[1][0]
  J=[j0 for j0 in range(91,95) if j0!=j]
  V=G+[s.G[j0] for j0 in J]
  all0=[(y,z,0)for y,zs in Z.items()for z in zs]+[(y,z,1)for y,z in candidates]
  Eq={}
  for d,p,e,e2,e3,extra in itertools.product(range(2),range(1),range(2),range(2),range(2),range(4)):
   P=rx(s.G[j],x)^(rx(s.G[om],x) if d else 0)^(C if p else 0)
   u=express(B,P)
   g=apply(G,u)
   if e:g^=(F^mx[b]^mx[x]^mx[s.c])
   if e2:g^=mx[b]
   if e3:g^=mx[s.c]
   g^=apply([s.G[l]for l in J if rx(s.G[l],b)],extra)
   K=null([v&care for v in V]+[w&g&care for w in V])
   act=[]
   def mk(v):
    mask=rx(apply(V,v),s.c)
    h1=v>>70 & ((1<<21)-1)
    return sum(((mask>>y&1)^dot(z,h1))<<i for i,(y,z,j)in enumerate(all0))
   gm=mk(express(bs(V),g));dv=[mk(v)for v in [1<<i for i in range(len(V))]]
   out=[apply(dv,v&((1<<len(V))-1))^(apply(dv,v>>len(V))&gm)for v in K]
   L=span(out)
   yield(len(L),k,j,d,p,e,e2,e3,extra,L,all0)
if __name__=='__main__':
 for k in [9,10,13,14]:
  sols=list(search(k));print(k)
  print(Counter(t[0] for t in sols));print([t[:9] for t in sorted(sols,reverse=True)[:8]])
def select(k,threshold=40):
 seen=set();peak=0
 for *t,L,A in search(k):
  if len(L)<5:continue
  Y=defaultdict(int);req=0
  for i,(y,z,b) in enumerate(A):
   Y[y]|=1<<i;req|=(1-b)<<i
  if len(Y)<threshold:continue
  rep=[];head=0
  for y,v in Y.items():
   if v&(v-1):rep.append(v)
   else:head|=v
  for w in vals(L):
   k0=w^req
   if (k0&head).bit_count()+len(rep)<threshold:continue
   r=(k0&head).bit_count()+sum(1 for v in rep if k0&v)
   peak=max(peak,r)
   if r<threshold or k0 in seen: continue
   seen.add(k0)
   yield r,t,L,A,w,k0
if __name__=='__main__':
 for k in [9,10,13,14]:
  sols=list(select(k));print(k,'sol',Counter(t[0]for t in sols),flush=True)
  Path(f'alt_{k}.json').write_text(json.dumps(sols))
