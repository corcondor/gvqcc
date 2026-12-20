from core import *
def generate(k,n,stages,N,seed):
 rng=random.Random(seed);W,R,U,T0=get()
 chi=orth(R[:16]+W+T0,160)[:d]
 G=R[:14];seq=[];B=span(G)
 while len(G)<n:
  a=rng.getrandbits(len(G))&~1;b=rng.getrandbits(len(G))&~1
  v=val(a,G)&val(b,G)
  if any((v&q).bit_count()%2 for q in chi):continue
  if not add(B,v,1<<len(G))[0]:continue
  G.append(v);seq.append((a,b))
 order=list(range(95));random.Random(341).shuffle(order)
 t=N-n-sum(m-r for m,r in stages)-2;assert not t%2
 E=R[14:16]+[W[j*2+i]for j in order[:t//2]for i in [0,1]]

 print("dual",list(map(hex,chi)),flush=True)
 for m,r in stages:
  B=span(G+E);n=len(G);assert len(B)==n+len(E)
  def step():
   for it in range(25000):
    A=[rng.getrandbits(n)&~1 for j in range(m)]
    L=[rng.randint(1,(1<<r)-1)for j in range(m)]
    if len(span(L))<r:continue
    Z=[]
    for i,(a,l) in enumerate(zip(A,L)):
     u=val(a,G)
     for j,g in enumerate(G):
      z=rem(B,u&g);Z.append(sum(z<<(160*b)for b in ix(l)) | sum(((z&v).bit_count()%2)<<(160*r+d*i+s)for s,v in enumerate(chi)))
    K=ker(Z)
    for _ in range(20):
     x=val(rng.getrandbits(len(K)),K)
     pairs=[(a,x>>(j*n)&((1<<n)-1))for j,a in enumerate(A)]
     Y=[val(a,G)&val(b,G)for a,b in pairs]
     if len(span(G+Y))==n+m and len(span(G+Y+E))==len(B)+m-r:
      print('step',n,m,r,it,len(K),flush=True)
      return Y,pairs
   raise RuntimeError((n,m,r))
  Y,S=step();G+=Y;seq+=S
  U=span(G);E=[v for v in E if add(U,v,0)[0]]
 assert len(G+E)==N
 return G,seq,order,G+E
def run(k,n,groups,N,seed):
 G,seq,order,target=generate(k,n,groups,N,seed)
 n=len(G)
 B=span(target)
 def rem(x):
  for y in sorted(B,reverse=True):
   if x>>(y-1)&1:x^=B[y][0]
  return x
 pi={};tab=[]
 for i in range(N):
  row=[]
  for j in range(N):
   t=rem(target[i]&target[j])
   if add(pi,t,1<<len(pi))[0]:pass
   row.append(express(pi,t))
  tab.append(row)
 assert len(pi)==160-N
 # Rebase the table after each chosen product.
 rng=random.Random(k);start=time.time()
 T0=[row[:n]for row in tab[:n]]
 while len(G)<(92 if d==4 else 90):
  f=str(len(G))+' '+str(rng.getrandbits(63))+'\n'+'\n'.join(' '.join(f'{t&((1<<64)-1)} {t>>64}'for t in r)for r in T0)
  p=subprocess.run(['./gt' if d>=9 and len(G)<56 else './grow'],input=f,text=True,capture_output=True,check=True)
  x,h,y,z,num=map(int,p.stdout.split());a=x|(h<<64);b=y|(z<<64)
  g=val(a,G)&val(b,G);assert not rem(g)
  if not proj(span(G),g)[0]:continue
  seq.append((a,b));S=[express(pi,rem(g&u))for u in G]
  for i,r in enumerate(T0):r.append(S[i])
  T0.append(S+[0]);G.append(g)
  print(len(G),num,round(time.time()-start,2),flush=True)
 return order,G,seq,target
if __name__=='__main__':
 d=int(sys.argv[1])
 if d==4:
  n=22;groups=[(5,1),(4,1),(3,1),(5,2)]+[(2,1)]*4
 elif d==6:
  n=19;groups=[(6,1),(4,1),(3,1),(3,1)]+[(2,1)]*4+[(3,2)]
 elif d==8:
  n=19;groups=[(7,1),(4,1),(3,1),(3,1),(2,1),(2,1)]
 elif d==9:
  n=23;groups=[(5,1),(3,1),(3,1),(2,1),(2,1)]
 else:raise ValueError
 order,G,seq,target=run(1,n,groups,92 if d==4 else 108-d,554)

 rng=random.Random(67)
 for x in ([] if d==4 else R[14:16]):
  a,b,v=pairmake(G,x,rng)
  g=val(a,G)&val(b,G)
  assert not proj(span(target),g)[0]
  G.append(g);seq.append((a,b))
 Path('regenerated%d.json'%d).write_text(json.dumps([order,seq],indent=1))
 assert json.loads(Path('witness%d.json'%d).read_text())==json.loads(Path('regenerated%d.json'%d).read_text())
 print('PASS',d)
