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
    if trial<4:print('w',w,n,m,trial,flush=True)
    if w>64:continue
    Z=orth(G+E+cols,160)
    def projv(x):return sum(((x&z).bit_count()%2)<<i for i,z in enumerate(Z))
    values=[projv(u&v)for u in G for v in G]
    mat=' '.join(f'{t} 0'for t in values)
    D2=span(G+E+cols+[1<<i for i in range(160)])
    def signal(x):
     h=val((express(D2,x)>>(len(G)+len(E)))&((1<<len(cols))-1),tags)
     return ((((express(D2,x)>>len(G))&65535))<<(16*(m-1))) | sum((((h>>(n*j))&((1<<n)-1))%65536)<<(j*16) for j in range(m-1))
    mat+=' '+str(m)+' '+' '.join(str(signal(x&y))for x in G for y in G)
    for rep in range(8):
     arg=f'{n} {rng.getrandbits(63)} '+mat
     h=subprocess.run(['./screen'],input=arg,text=True,capture_output=True)
     if h.returncode:print('failed',h.returncode);break
     a,_,b,_,it=map(int,h.stdout.split())
     v=val(a,G)&val(b,G)
     z=val(express(D,v)>>(len(G)+len(E)),tags)
     S=[(u,(z>>(n*j))&((1<<n)-1))for j,u in enumerate(U)]+[(a,b)]
     Y=[val(u,G)&val(v,G)for u,v in S]
     if trial<4 and rep<2:print('trial',trial,rep,n,m,it,len(span(G+Y)),len(span(G+E+Y)),len(B),flush=True)
     if len(span(G+Y))==n+m and len(span(G+E+Y))==len(B)+m-r:
      print('induced',n,m,w,it,trial,rep,flush=True)
      return Y,S
   raise ValueError
  Y,S=step();G+=Y;seq+=S
  U=span(G);E=[v for v in E if add(U,v,0)[0]]
 assert len(G+E)==N
 return G,seq,order,G+E
if __name__=='__main__':
 d=12
 G,seq,order,target=generate(1,23,[(4,1),(3,1),(2,1),(2,1)],97,554)
 assert len(G)==len(span(G))==34 and len(target)==len(span(target))==97
 dct=dict(initial=G[:14],sequence=seq,order=order,target_rank=97,achieved_rank=34,required_R_W_T0=len(span(R+W+T0)),envelope=len(span(G+W+R+T0)))
 Path('prefix12.json').write_text(json.dumps(dct,indent=1))
 print('prefix',len(G),len(target),dct['envelope'])
