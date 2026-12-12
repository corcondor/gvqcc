from route import *
from expected import count
def pulse(X,t):return [f'CX q{i} q{t}'for i in X]
def add(a,b,t):
 x=pulse(a[1:],a[0]);y=pulse(b[1:],b[0]);assert a[0]not in b
 return x+y+[f'CCX q{a[0]} q{b[0]} q{t}']+y[::-1]+x[::-1]
def change(X,Y,w):
 o=[];A=X[:]
 for i,v in enumerate(Y):
  m=solve(basis(A)[0],v);assert m is not None and m>=1<<i
  if not m>>i&1:
   j=m.bit_length()-1
   o.append(f'SWAP q{w[i]} q{w[j]}');A[i],A[j]=A[j],A[i];m^=(1<<i)^(1<<j)
  o+=pulse([w[k]for k in inds(m)if k!=i],w[i]);A[i]=v
 return o
def generate(n=8400):
 t,I,Q,C=cuts('double36',n)
 p=[];w=[13,17,28,29,9,25,30,31];U=[682,409,120,7]
 def tr(m):return [w[i]for i in inds(m)]
 def grow(test):
  B=basis(U)[0];M=sorted(range(1,1<<len(U)),key=lambda h:(h.bit_count(),h))
  for a,b in combinations(M,2):
   D=xor(U,a)&xor(U,b)
   if test(D)and rem(B,D):
    a1=tr(a);b1=tr(b)
    if set(a1)<=set(b1):a1,b1=b1,a1
    a1.sort(key=lambda j:j in b1)
    print('product',a1,b1,D)
    p.extend(add(a1,b1,w[len(U)]));U.append(D);return
  raise ValueError()
 for _ in range(2):grow(lambda v:v in span(W))
 def ctrl(v):return pulse(tr(solve(basis(U)[0],v)),23)
 p+=ctrl(1023)+t[19402:19424]+ctrl(1023)
 cuts0=[len(p)];L=[]
 for j in range(4):L.append(enumerate_AB(t,I,Q,C,j)[0])
 ops=[e for y in zip(L[0],L[1])for e in y]+L[2]+L[3]
 for k,seq,A in words():
  if seq in ([7,1,5,6,0,8,9],[5,0,3,7,1,9,6]):
   ops+=list(exact(k,seq,A,C,Q[[15,22][k-4]].copy()))
 assert len(ops)==28
 for i in range(19432,19820):
  r=t[i]
  if r.startswith('CZ')or r.endswith('q23'):continue
  if not r.startswith('CSWAP'):p.append(r);continue
  j=I.index(i)-1
  a,b,v,*args=ops[j]
  cuts0.append(len(p));g=ctrl(v);p+=g
  if j in (20,27):
   dest=7 if j==20 else 14
   p+=add([23],args[0],dest)+pulse([dest],a)+pulse([dest],b)
  else:p.append(f'CSWAP q23 q{a} q{b}')
  p+=g
  if j in (10,13):p.append(f'SWAP q15 q{22 if j==10 else 32}')
 cuts0.append(len(p))
 for _ in range(2):grow(lambda v:all((v&h).bit_count()%2==0 for h in [120,771]))
 cuts0.append(len(p))
 p+=change(U,[682,409,120,7,682&120,409&120,682&(409^(409&120)),7&(682^409)],w)
 p+=['HMR q7 b2701','HMR q14 b2702'];cuts0.append(len(p))
 u,_=masks(n);u.apply(t[:19386]);z=u.fork();z.apply(t[19386:19820],True);s=u.fork();s.apply(p,True)
 delta=sym.add(s.sign,z.sign)
 print('wires',[i for i in range(36)if s.q[i]!=z.q[i]],'phase',[(list(k),v.bit_count())for k,v in delta.items()])
 assert s.q==z.q
 o=[]
 for k,v in delta.items():
  assert len(k)==1
  j=next(iter(k));b=j[0]if isinstance(j,tuple)else j[5:]
  V=[];labels=[];r=u.fork();pos=0
  for cut in cuts0:
   r.apply(p[pos:cut]);pos=cut
   if b in ['b2701','b2702']and cut<cuts0[-1]:continue
   R=[x.get(frozenset(),0)for x in r.q]+[sym.ALL]
   for x,xx in enumerate(R):
    for y in range(x,37):
     if not xx&R[y]:continue
     V.append(xx&R[y]);labels.append((cut,('NEG'if x==36 else f'Z q{x}'if x==y or y==36 else f'CZ q{x} q{y}')+' if '+b))
   m=solve(basis(V)[0],v)
   if m is not None:break
  assert m is not None
  if b=="b525":o+=[(labels[i][0],labels[i][1].replace("b525",d))for i in inds(m)for d in ("b519","b520","b526")]
  else:o+=[labels[i]for i in inds(m)]
 for cut,r in sorted(o,reverse=True):p.insert(cut,r)
 a=u.fork();a.apply(p,True)
 print('final',len(p),len(sym.add(a.sign,z.sign)));assert a.q==z.q and a.sign==z.sign
 return p
def build():
 p=generate()
 raw=str(kickmix.Circuit.from_file(str(BASE/'csa_double36.kmb'))).splitlines()
 parent=raw[23:];start=19382;stop=19816
 assert parent[start:stop]==fetch('double36')[19386:19820]
 rows=raw[:23+start]+p+parent[stop:];name='dynamic36.kmb'
 kickmix.Circuit('\n'.join(rows)+'\n').to_file(name,format='kmb')
 assert str(kickmix.Circuit.from_file(name)).splitlines()==rows
 print(count(name),flush=True)
 sym.N=3133452;sym.ALL=(1<<sym.N)-1;sym.ONE=sym.scalar(sym.ALL)
 t=sym.State();t.apply(parent[:start]);a=t.fork();b=t.fork()
 a.apply(parent[start:stop],True);b.apply(p,True)
 print("full differences",[(j,sym.add(a.q[j],b.q[j]).get(frozenset(),0).bit_count())for j in range(36)if a.q[j]!=b.q[j]],[(list(k),v.bit_count(),(v&-v).bit_length())for k,v in sym.add(a.sign,b.sign).items()])
 assert a.q==b.q and a.sign==b.sign and a.stack==b.stack and a.rot==b.rot
 bad={k for k in a.bits.keys()|b.bits.keys() if a.bits.get(k)!=b.bits.get(k)}
 assert not bad.intersection(' '.join(parent[stop:]).split())
 print('PASS',sym.N,'inputs arbitrary outcomes, complete wire and phase equivalence')
if __name__=='__main__':build()
