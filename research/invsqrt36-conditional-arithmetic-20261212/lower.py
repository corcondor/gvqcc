"""Joint output obstruction, for a four-product window. Original builder Syed Asad Ali."""
from cells import *
import subprocess
from itertools import product
X,g,F,cnt=get()
W,r,y,p,s,a,c,e,A,G,j,flag=X
num=numbers(X[1:],len(cnt));tokens=numbers(g[:4],len(cnt))
m={}
for k,tok in zip(num,tokens):m[int(k)]=m.get(int(k),0)|(1<<int(tok))
idx=np.unique(num,return_index=True)[1]
def compact(t):return col(to_np([t],len(cnt))[0,idx])
B=list(map(compact,X));f=compact(F)
L=span(B[1:]);one=B[0]
def cuts():
 # Let Y be all Boolean functions of the 5 controls. A single section
 # makes *every* function of g affine simultaneously, with F still hard.
 def rank(U):return len(mat(U)[0])
 Y=[W]
 for u in g:Y=[x&u for x in Y]+[x&(W^u) for x in Y]
 L0=X[:7]+X[8:]+g[:4]
 ranks=[rank(Z)for Z in (L0,Y,[W]+g+[flag],L0+Y,L0+Y+[e])]
 assert ranks==[15,32,7,40,41]
 assert flag==reduce(and_,g) and g[4]==W^a
 print("ranks L0, Y, known intersection, sum, sum+e:",ranks)
 R=mat(X)[0];opts=span(X);patterns=[]
 for i in range(4):
  zero=sum(1<<v for v in range(16) if not(v>>i&1))
  fixed={k:int(not(x&zero)) for k,x in m.items() if not x&zero or not x&~zero}
  patterns.append([z for z in range(4096) if all(((z&(k*2+1)).bit_count()&1)==v for k,v in fixed.items())])
 for t in product(*patterns):
  if not all(mask>>sum(((x&(k*2+1)).bit_count()&1)<<i for i,x in enumerate(t))&1 for k,mask in m.items()):continue
  section=reduce(and_,[W^v^opts[j]for v,j in zip(g,t)])
  assert section.bit_count()==len(m)==150
  D=mat([x&section for x in X])[0]
  if all(solve(D,v&section)!=None for v in Y):break
 else:raise AssertionError("missing universal section")
 print("universal section masks:",t,"words",section.bit_count(),"inputs",int(cnt[vec(section)].sum()))
 assert t==(1,1,2080,257) and int(cnt[vec(section)].sum())==293570
 assert [opts[j]for j in t]==[W,W,a^flag,W^A]
 assert not (a&flag or A&flag or (A&~a))
 donors=[]
 for u in range(1,32):
  for v in range(u+1,32):
   if u^v<v:continue
   def aff(h):return xorlist(g,vec(h))^(0 if h.bit_count()&1 else W)
   K=aff(u)&aff(v)
   assert solve(mat(L0+[e^K])[0],K)==None
   assert solve(D,K&section)!=None
   donors.append(K)
 assert len(donors)==155
 print("checked donor planes:",len(donors),"functions in Y outside known intersection:",2**32-2**7)
def test(C,z,t=f):
 return solve(mat([x&z for x in C])[0],t&z)!=None
def splits():
 assert len(mat(B)[0])==len(B)==12
 Q=quad(B)
 cubic=mat([x&y for x in B for y in Q])[0]
 assert solve(cubic,f)==None
 print("Cubic rank, augmented:",len(cubic),len(cubic)+1)
 cases=[(j,k)for j,x in enumerate(L[1:],1) for k in [0,1] if test(Q,x^k*one)]
 assert cases==[(2,1),(202,1)]
 assert not test(B,L[202]^one)
 assert not any(test(B,L[2]&(x^k*one))for j,x in enumerate(L[1:],1) if j!=2 for k in [0,1])
 print("Only quadratic slices (parity=0): 2 and 202. No affine sub-slice on parity 2 = 1.")
def exact(exe):
 data='11 150\n'+''.join('%d %d\n'%(k,(f>>i)&1)for i,k in enumerate(sorted(m)))
 p=subprocess.run([exe],input=data,capture_output=True,text=True,check=True)
 print(p.stderr,end='')
 assert 'selector 202 first 0 ' in p.stderr
 def lk(k):return L[k%2048]^one*(k>>11)
 lines=p.stdout.splitlines()
 assert len(lines)==28
 for line in lines:
  _,i,u,h,_=line.split();i,u,h=map(int,(i,u,h))
  z=one^(L[i]&lk(u))^((L[i]^one)&lk(h))
  P=B+[z&v for v in B]
  assert solve(mat(P)[0],f)==None
  for x in L[1:]:
   assert solve(mat(P+[z&x&v for v in B])[0],f)==None
 print("nonlinear selectors with a feasible last product: 0")
if __name__=='__main__':
 cuts();splits();exact(sys.argv[1])
