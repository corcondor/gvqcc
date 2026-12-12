"""Joint correction synthesis + executable local gate sequences. Original builder Syed Asad Ali."""
from core import *
sys.path.insert(0,'fixdata')
import layout as lt,check_layout as proof
def fit():
 # first successful edge with five directions. Input to fit: a and sign factors only.
 ids=E+[1,6,7,9]
 V=[L[k]for k in ids];W=V[:-1]
 a=B[20];p=B[9];q=B[13]^B[7]
 h1=quad(V);h2=quad(W)
 r1=B[16];r2=B[9]
 C=[(a&x&p)^((a&x&q)<<768)^((a&x)<<1536)for x in V]
 C+=[x for x in h1]+[x<<768 for x in h2]+[x<<1536 for x in h2]
 tar=r1^(r2<<768)
 # The three quadratic residuals use separate coefficient vectors. Only b is common.
 panel=(1<<24)-1
 cnt=0
 while True:
  m=panel^(panel<<768)^(panel<<1536)
  A=basis([x&m for x in C])[0];r=solve(A,tar&m);assert r!=None
  miss=tar^lin(C,r)
  if not miss:break
  err=(miss&one) |(miss>>768)&one |(miss>>1536)&one
  bad=inds(err)[:6];assert not err&panel
  panel|=sum(1<<i for i in bad);cnt+=1
  print('counterexamples x',*[data[j][0] for j in bad])
 beta=r&((1<<len(V))-1);b=lin(V,beta)
 print('initial 24, refinements',cnt,'words',panel.bit_count(),'b indices', [ids[i]for i in inds(beta)],'total checked',len(data))
 assert b==B[6]
 D=a&b
 for title,cols,v in [('B16',h1,r1),('B9',h2,r2)]:
  M=basis(cols)[0];print(title,'quadratic, augmented',len(M),len(M)+int(solve(M,v)==None))
  assert solve(M,v)==None
 return D
def share(D):
 ops,m,_=lt.make([21,14,4,3,18])
 def reg():return {w:L[i]for i,w in m.items()}
 z=m.pop(16);i=2104;j=2105;h=2106
 op=lt.product([m[20]],[m[6]],z)
 ops+=[f'HMR q{z} b{i}']+lt.guard(i,op+lt.correct({**reg(),z:D},B[16]))
 w=m.pop(9)
 use=lt.correct({**reg(),z:D},B[9])
 other=lt.controlled([[m[20]],[m[6]],[m[13],m[7]]],'CCZ')+lt.correct(reg(),B[9]^(D&(B[13]^B[7])))
 ops+=[f'HMR q{w} b{j}']+lt.guard(j,lt.guard(i,use)+[f'BIT_INVERT b{i}']+lt.guard(i,other)+[f'BIT_INVERT b{i}'])
 ops+=lt.guard(i,[f'HMR q{z} b{h}']+lt.guard(h,lt.correct(reg(),D)))
 return ops,m
def check(ops,m,name):
 a=proof.check_layout(t,s,u,v,ops,m)
 print(name,'instructions',len(ops),'live',sorted(set(m)-set(lt.EXIT)),'distinct coins',len(a.hmr),'sign terms',len(a.sign))
 Path(name+'.ops').write_text('\n'.join(ops)+'\n')
def assess(ordered):
 f=[L[i]for i in E];n=0
 for h,ii in enumerate(ordered):
  x=f+[B[k]for k in ordered[h+1:]]
  d=1;cols=x
  while solve(basis(cols)[0],B[ii])==None:
   cols=trim([u&v for u in cols for v in x]);d+=1
   assert d<11
  n+=max(0,d-2)*0.5
  print(ii,'degree',d,end=' ')
 print('immediate cost lower bound',n)
if __name__=='__main__':
 D=fit()
 t,s,u,v=proof.load()
 ops,m=share(D);check(ops,m,'donor')
 for ix,order in enumerate([[14,16,18,9,7,4,3,21],[14,16,18,9,7,4,1,21],[14,16,18,9,7,21,6,3],[14,16,18,9,7,21,6,1]]):
  ops,m,_=lt.make(order)
  a,b=sorted(set(m)-set(lt.EXIT))
  check(ops,m,'two'+str(ix))
  assess([a,b]);assess([b,a])
 # Alternative with three survivors with a 16/9 pair deferred to BEFORE overwrite.
 ops,m,_=lt.make([14,4,3,18,16,9,21])
 check(ops,m,'pre')
 print('PASS stated live coordinates only, no installation in full KMB')
