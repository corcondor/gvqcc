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
   assert r==1
   Q=span(chi);U=chi+[z for z in orth(G+E,160)if add(Q,z,1)[0]]
   assert len(U)==160-len(B)
   def projv(x):return sum(((x&z).bit_count()%2)<<i for i,z in enumerate(U))
   cols=[projv(u&v)for u in G for v in G]
   mat=' '.join(f'{t&((1<<64)-1)} {t>>64}'for t in cols)
   for _ in range(800):
    arg=f'{n} {m} {d} {len(U)-d} {rng.getrandbits(63)} '+mat
    h=subprocess.run(['./multi'],input=arg,text=True,check=True,capture_output=True)
    A=list(map(int,h.stdout.split()));pairs=list(zip(A[1::2],A[2::2]))
    Y=[val(a,G)&val(b,G)for a,b in pairs]
    if len(span(G+Y))==n+m and len(span(G+E+Y))==len(B)+m-r:
     print('multi',n,m,A[0],_,flush=True)
     return Y,pairs
   raise ValueError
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
 while len(G)<90:
  f=str(len(G))+' '+str(rng.getrandbits(63))+'\n'+'\n'.join(' '.join(f'{t&((1<<64)-1)} {t>>64}'for t in r)for r in T0)
  p=subprocess.run(['./gt' if len(G)<56 else './grow'],input=f,text=True,capture_output=True,check=True)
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
 assert d==10
 n=21;groups=[(5,1),(3,1),(3,1),(2,1),(2,1),(2,1)]
 order,G,seq,target=run(1,n,groups,108-d,554)

 rng=random.Random(67)
 for x in R[14:16]:
  a,b,v=pairmake(G,x,rng)
  g=val(a,G)&val(b,G)
  assert not proj(span(target),g)[0]
  G.append(g);seq.append((a,b))
 Path('regenerated%d.json'%d).write_text(json.dumps([order,seq],indent=1))
 assert json.loads(Path('witness%d.json'%d).read_text())==json.loads(Path('regenerated%d.json'%d).read_text())
 print('PASS',d)
