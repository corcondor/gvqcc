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
 E=R[14:16]+[W[j*2+i]for j in order[:32]for i in [0,1]]+[W[2*26+1]]
 print("dual",list(map(hex,chi)),flush=True)
 for m,r in stages:
  B=span(G+E);n=len(G);assert len(B)==n+len(E)
  def step():
   # Compute the image of the first m-1 left factors under all right masks in the common arithmetic kernel.
   for trial in range(100):
    U=[rng.getrandbits(n)&~1 for j in range(m-1)]
    if not all(U):continue
    cols=[];tags=[]
    for i,a in enumerate(U):
     t=val(a,G)
     h=[t&v for v in G]
     K=ker([sum(((q&x).bit_count()%2)<<l for l,q in enumerate(chi))for x in h])
     for b in K:
      cols.append(val(b,h));tags.append(b<<(n*i))
    D=span(G+E+cols)
    w=160-len(D)
    if w>64:continue
    Z=orth(G+E+cols,160)
    def projv(x):return sum(((x&z).bit_count()%2)<<i for i,z in enumerate(Z))
    values=[projv(u&v)for u in G for v in G]
    mat=' '.join(f'{t} 0'for t in values)
    D2=span(G+E+cols+[1<<i for i in range(160)])
    def signal(x):
     h=val((express(D2,x)>>(len(G)+len(E)))&((1<<len(cols))-1),tags)
     return sum((((h>>(n*j))&((1<<n)-1))%65536)<<(j*16) for j in range(m-1))
    mat+=' '+str(m-1)+' '+' '.join(str(signal(x&y))for x in G for y in G)
    for rep in range(8):
     arg=f'{n} {rng.getrandbits(63)} '+mat
     h=subprocess.run(['./screen'],input=arg,text=True,capture_output=True)
     if h.returncode:print('failed',h.returncode);break
     a,_,b,_,it=map(int,h.stdout.split())
     v=val(a,G)&val(b,G)
     z=val(express(D,v)>>(len(G)+len(E)),tags)
     S=[(u,(z>>(n*j))&((1<<n)-1))for j,u in enumerate(U)]+[(a,b)]
     Y=[val(u,G)&val(v,G)for u,v in S]
     if len(span(G+Y))==n+m and len(span(G+E+Y))==len(B)+m-r:
      print('induced',n,m,w,it,trial,rep,flush=True)
      return Y,S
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
 assert d==11
 n=23;groups=[(4,1),(3,1),(2,1),(2,1),(2,1)]
 order,G,seq,target=run(1,n,groups,109-d,554)

 rng=random.Random(67)
 for x in R[14:16]:
  a,b,v=pairmake(G,x,rng)
  g=val(a,G)&val(b,G)
  assert not proj(span(target),g)[0]
  G.append(g);seq.append((a,b))
 Path('regenerated11.json').write_text(json.dumps([order,seq],indent=1))
 assert json.loads(Path('regenerated11.json').read_text())==json.loads(Path('witness11.json').read_text())
 print('PASS',d)