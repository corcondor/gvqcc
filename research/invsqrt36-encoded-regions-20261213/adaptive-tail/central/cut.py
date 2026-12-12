"""Full-domain central cut. Original builder Syed Asad Ali, see NOTICE. Run with path to folder containing early36.kmb and base/."""
import sys,numpy as np,itertools,json,kickmix,hashlib,subprocess,tempfile,pathlib
folder=pathlib.Path(sys.argv[1]);src=folder/"early36.kmb"
sys.path.insert(0,str(folder/"base"));import sym
sha=hashlib.sha256(src.read_bytes()).hexdigest()
assert sha=="49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2"
s=str(kickmix.Circuit.from_file(str(src))).splitlines()[23:]
st=sym.State();st.apply(s[:16398])
assert all(not any(q) for q in st.q)
assert [i for i,w in enumerate(st.q) if not w]==[14,23]
W=[8,1,27,31,9,25,5,21,18,24,29]
V=W+[i for i,w in enumerate(st.q) if w and i not in W]
full=[sym.ALL]+[st.q[i][frozenset()] for i in V]
x,a,b,ss,y,t,f,j,l,r,m=full[1:12]
one=sym.ALL
P=j^((f^ss)&(j^l));h=P^((x^ss^P)&(a^P))
F=a^((a^b)&(x^P^t));Y=y^b^h^t
G=h^((b^h)&(y^h^ss));T=one^r^ss
L=full+[P,h,F,G,Y&F,T&G]
st.apply(s[16398:16479])
assert all(not any(q) for q in st.q)
exit_values={i:full[k+1] for k,i in enumerate(V)}
exit_values.update({25:t^T^G^(T&G),29:m^one^r^Y^F^(Y&F)^G,24:r^one,9:y})
assert all(st.q[i]==sym.scalar(exit_values.get(i,0)) for i in range(36))
def relations(L):
 ids=np.random.default_rng(145).choice(sym.N,5000,replace=False);ids[:2000]=np.arange(2000)
 def sample(u):
  b=np.frombuffer(u.to_bytes((sym.N+7)//8,'little'),'u1')
  return int.from_bytes(np.packbits(b[ids//8]>>(ids%8)&1,bitorder='little'),'little')
 v=list(map(sample,L));mono=list(itertools.combinations_with_replacement(range(len(L)),2))
 mono=[(a,b) for a,b in mono if not (a==b and a!=0)]
 B={};extra=[]
 for i,(a,b) in enumerate(mono):
  x=v[a]&v[b];r=1<<i
  while x and x.bit_length() in B:
   z,p=B[x.bit_length()];x^=z;r^=p
  if x:B[x.bit_length()]=x,r;continue
  for row,p in extra:
   if (row&r).bit_count()&1:r^=p
  bits=[(a,b)for j,(a,b)in enumerate(mono)if r>>j&1]
  f=0
  for a,b in bits:f^=L[a]&L[b]
  if not f:yield bits;continue
  u=f.bit_length()-1;V=[w>>u&1 for w in L];row=sum(1<<j for j,(a,b)in enumerate(mono)if V[a]&V[b])
  assert (row&r).bit_count()&1;extra.append((row,r))
def rank(A):
 d={}
 for t in A:
  while t and t.bit_length() in d:t^=d[t.bit_length()]
  if t:d[t.bit_length()]=t
 return len(d)
R=list(relations(L))
assert len(R)==24
assert rank(L)==len(L)==41
mat=[]
for g in R:
 row=[0]*len(L)
 for i,j in g:
  if i:row[i]^=1<<j;row[j]^=1<<i
  elif j:row[0]^=1<<j
 mat.append(row)
with tempfile.TemporaryDirectory() as td:
 exe=td+'/rank2'
 subprocess.run(['g++','-std=c++17','-O3','rank2.cpp','-o',exe],check=True)
 raw=subprocess.check_output([exe],input=(' '.join(map(str,[len(L),len(mat)]+sum(mat,[])))).encode()).decode().splitlines()
S=[tuple(map(int,k.split())) for k in raw]
names=['1']+['q'+str(i) for i in V]+['P','h','F','G','YF','TG']
def name(v):return '+'.join(n for i,n in enumerate(names) if v>>i&1)
def evalv(v):
 r=0
 for i,x in enumerate(L):
  if v>>i&1:r^=x
 return r
for i,j,k in S:assert evalv(i)&evalv(j)^evalv(k) in (0,one)
I=[1<<i for i in range(1,35)]
x,a,b,s,y,t,f,j,l,r,m=I[:11]
P,h,F,G,YF,TG=[1<<i for i in range(35,41)]
O=[x,a,b,s,y,t^s^r^G^TG,f,j,l,r,m^r^y^b^h^t^F^YF^G]+I[11:]
plans=[]
def coordinates(t,V):
 B={}
 for i,v in enumerate(V):
  st=1<<i
  while v and v.bit_length() in B:
   u,w=B[v.bit_length()];v^=u;st^=w
  assert v
  B[v.bit_length()]=(v,st)
 d=0
 while t and t.bit_length() in B:
   u,w=B[t.bit_length()];t^=u;d^=w
 return None if t else d
def search(hist,V,S):
 W=lambda a:coordinates(a,V)
 if all(W(a)!=None for a in O):
  p=[];N=len(I)
  for i,g in enumerate(hist):
   Z=O+[a for g in hist[i:] for a in g[:2]]
   k=rank([W(a)&((1<<(N+i+1))-1) for a in Z])
   p.append(k)
  plans.append(dict(ops=[[name(a),name(b),name(c)] for a,b,c in hist],required=p))
  return
 if len(hist)>=6:return
 for a,b,c in S:
  if W(c)!=None or W(a)==None or W(b)==None:continue
  search(hist+[(a,b,c)],V+[c],S)
search([],I,S)
assert len(plans)==9 and all(len(p['ops'])==6 and p['required'][2]==37 for p in plans)
print(json.dumps(dict(parent=sha,interval=[16398,16479],inputs=sym.N,entry_nonzero=V,parent_products=7,augmented_dimension=len(L),
 quadratic_relations=len(R),rank_two_relations=len(S),plans=plans,
 scope='All nonlinear data products restricted to the span of the 34 live inputs, 1, and 6 specified nonlinear functions. Phase constraints relaxed. Assumes full data restoration at the exit.',min_paid_in_span=7),indent=2))
