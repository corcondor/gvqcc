from twin import *
import hashlib,json
K=13;d=Hi(K);b=Second(K);Q=choose(d,'g');R=choose(b,'b')
I=pickle.load(open('initial13.pkl','rb'));Tr=pickle.load(open('trial.pkl','rb'))
sel=pickle.load(open('next.pkl','rb'))
if Path('next55.pkl').exists():sel+=pickle.load(open('next55.pkl','rb'))
def verify_ys(t,y,L):
 for z in L:
  # Compute the whole transformed high value, mixed products, new shared selector, and tail.
  V=bitver(t.Y,16*y+t.x)^(z<<15)
  m=(1<<98)-1
  def prod(j):
   u,v=t.M[j][4:];return dot(V,u)&dot(V,v)
  for j in [*range(53,74),77]:
   if prod(j)^((V>>(17+j))&1):V^=1<<(17+j)
  out=sum(dot(V,h&m)<<i for i,h in enumerate(t.R))
  for j in range(81,len(t.M)):
   if prod(j):out^=t.S[j]
  expect=bitver(delta(t.k),16*y+t.x)
  assert out==expect
def release(a,c,chain,Z,u,v,w):
 W=d.H[:20]+[I[chain[0]][2]]
 assert apply(W,u)&apply(W,v)==w
 W.append(w)
 assert len(W)==rank(W)==22
 assert d.mask&a==d.mask and all(c>>y&1 for y in b.I)
 L=[express(d.B,h)for h in W[20:]+[a,c]]
 T=express(d.B,a&c);labels=[]
 J=0
 for t,g in [(d,a),(b,c)]:
  for y in ids(g&C):
   ls=Z[J];J+=1
   for z in ls:
    assert all(not dot(z,h)for h in L)
    assert dot(z,T)==1
   verify_ys(t,y,ls)
   labels.append(dict(row=t.x,high=y,options=list(map(hex,ls))))
 assert J==len(Z)
 return dict(gA=hex(a),gB=hex(c),w=hex(a&c),seed1=list(map(hex,I[chain[0]][:3])),seed2=list(map(hex,[u,v,w])),labels=labels)
Z=[release(*q)for q in sel]
D=dict(bank=K,preimage_sha256=hashlib.sha256(Path('parent/angle_k_13.kmb').read_bytes()).hexdigest(),Arow=d.x,Brow=b.x,IA=d.I,IB=b.I,mask_pairs=sum(1 for _ in open('common13.out')),directions=len(I),seed_count_by_active=Counter(len(q[-1])for q in Tr),rank22=Z,scope='local two-row model only, initial 20 dimensions retained, no accepted bank')
Path('evidence.json').write_text(json.dumps(D,indent=1))
print('local labels verified',len(Z))
