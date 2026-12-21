"""Optional floating-point discovery only. Run with ONE new directory as argument.

The independent interval checkers never import this file, NumPy, or SciPy.
Different numerical packages may pick different slice bases or LP optima.
Recheck any regenerated tables before use.
"""
import numpy as np, itertools as it
from scipy.linalg import null_space
from scipy.optimize import linprog
from pathlib import Path
import json,sys
folder=Path(sys.argv[1]);folder.mkdir()
r,p,c,k=1.337101179601852976,.747068190505550047,.610359497514856465,1.069501963217287967
u=r**2;D=1+u;w=np.exp(2j*np.pi/3)
X=np.array([np.roll([0,r,w**s],j) for j,s in it.product(range(3),repeat=2)])
d=D*((u-1)*D-(u*u+u-1)*c)/((u*u-u-1)*D+(1-u**3)*c);z=D-c-u*d;h=D-u*c-u*c*c/z
e=(D*(1+1/u)-3*p)/((1+r/k)/u+u+r*k-1);S=(D-e*(1+r/k))/u;T=D-e*(u+r*k);W=D-S-u*T;m=k*S;n=T
A=[(h-2*r*c*d/z)/3,(h+r*c*d/z)/3,(h+r*c*d/z)/3,c,d]
B=[S*(2*m-n)/(3*m),S*(n+m)/(3*m),T*(2*n-m)/(3*n),T*(m+n)/(3*n),e]
R=[];seen=set()
for pat,weights in [('01236',A),('01346',B)]:
 for a,i,j,sg in it.product(range(3),range(3),range(3),[1,-1]):
  ids=[]
  for t in map(int,pat):
   l,s=divmod(t,3);ids.append(3*((l+a)%3)+(sg*s+[i,j,-i-j][l])%3)
  key=tuple(sorted(ids));v=np.zeros(9);v[ids]=weights
  if key not in seen:seen.add(key);R.append(v)
R=np.array(R);print('active',len(R))
def flat(M):return np.array([a.real for a in M.diagonal()]+[a for i,j in [(0,1),(1,2),(2,0)] for a in (M[i,j].real,M[i,j].imag)])
def gram(x):return np.outer(x,x.conj())
def dgram(x,y):return np.outer(x,y.conj())+np.outer(y,x.conj())
I=np.eye(3);H=[np.array([e,e*1j]) for e in I];axes=np.array(H).reshape(6,3)
G=[]
for test in [np.diag([1j,-1j,0]),np.diag([0,1j,-1j])]+[a*np.outer(I[i],I[j])-a.conjugate()*np.outer(I[j],I[i]) for i,j in [(0,1),(1,2),(2,0)] for a in [1,1j]]:
 v=[]
 for i,x in enumerate(X):
  y=test@x;h=(i//3+1)%3;y-=x*y[h]/r
  v+=list(y[[(h+1)%3,(h+2)%3]].view(float))
 G.append(v)
G=np.array(G).T;U=null_space(G.T)
# Each ray changes in two coordinates only. Columns of U give a real slice modulo PSU(3).
allR=[];allY=[];allGrad=[]
for vec in R:
 J=np.flatnonzero(vec);F=D*I-sum(vec[i]*gram(X[i])for i in J);h=np.argmax(F.diagonal().real);v=F[:,h]/np.sqrt(F[h,h].real)
 assert np.linalg.norm(F-gram(v))<1e-12
 jac=np.stack([flat(gram(X[i])) for i in J]+[flat(dgram(v,t))for t in axes]).T
 ri=np.linalg.pinv(jac);allR.append(ri);allY.append(flat(F));L=np.zeros((9,36))
 for i in J:
  for a in range(4):L[:,4*i+a]=vec[i]*flat(dgram(X[i],axes[2*((i//3+2+a//2)%3)+a%2]))
 g=jac[:,5:]@ri[5:,:]@L;allGrad.append(g[:3,:].sum(0)/(3*D))
Y=np.stack(allY).T;C=np.eye(9)[1:];C[:2,0]=-1
T0=C@Y;T=np.vstack([np.ones(81),T0]);G0=np.stack(allGrad).T@np.eye(81);M=np.linalg.pinv(T)[:,1:];print('mix',np.linalg.norm(M,np.inf),'branch inv',max(np.linalg.norm(J,np.inf) for J in allR),'rank',np.linalg.matrix_rank(np.vstack([T,U.T@G0])))

def lp(U,floor):
 Gr=U.T@G0;C=np.vstack([T,Gr]);rep=[];result=[]
 for i,s in it.product(range(28),[1,-1]):
  out=linprog(-s*Gr[i],A_eq=np.delete(C,i+9,0),b_eq=np.r_[1,np.zeros(35)],bounds=(floor,None),method='highs')
  if not out.success:print(out.message);break
  rep.append(out.x);result.append(-out.fun)
 print('gamma',floor,min(result),max(result));return np.array(rep),result
scale=10**13
rn=lambda a:np.rint(a*scale).astype(np.int64)
Uq=rn(U);Gq=rn(np.linalg.inv(np.column_stack([Uq/scale,G])));Wq=rn(np.linalg.inv(np.stack([flat(gram(x)) for x in X]).T))
Mq=rn(M);Mq[-1,:]-=Mq.sum(0)
P,res=lp(Uq/scale,.00101);Pq=rn(P)
for row in Pq:row[np.argmax(row)]+=scale-sum(row)
from pathlib import Path
print('uniform floor',min(Pq.flat)/scale)
out=dict(scale=scale,U=Uq.tolist(),M=Mq.tolist(),P=Pq.tolist(),R=rn(np.array(allR)).tolist(),G=Gq.tolist(),W=Wq.tolist())
# The 72 extreme points of the L1 ball in the zero-sum hyperplane.
qv=[]
for i,j in it.permutations(range(9),2):
 direction=(np.eye(9)[i]-np.eye(9)[j])/2
 result=linprog(np.zeros(81),A_eq=np.vstack([np.ones(81),R.T[:8]]),b_eq=np.r_[1,(np.ones(9)*p/3+.469*direction)[:8]],bounds=(.00001,None),method='highs')
 assert result.success
 row=rn(result.x);row[np.argmax(row)]+=scale-sum(row);qv.append(row.tolist())
Dmat=R.T-p/3
inverse=rn(np.linalg.pinv(Dmat));inverse[-1,:]-=inverse.sum(0)
out['witness']=qv;out['inverse']=inverse.tolist()
(folder/'local28.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
U=np.array(out['U'])/10**13;Gs=U.T@G0
P=[];scale=10**14;rn=lambda x:np.rint(x*scale).astype(np.int64)
vals=[]
for i,s in it.product(range(28),[1,-1]):
 g=np.delete(Gs,i,axis=0)
 # minimize scalar + balance multiplier, s*g[j]+g_others^T w - Y^T beta <=scalar
 obj=np.r_[np.zeros(35),1.]
 M=np.column_stack([g.T,-T0.T,-np.ones(81)])
 r0=linprog(obj,A_ub=M,b_ub=-s*Gs[i],bounds=[(-1,1)]*27+[(None,None)]*9,method='highs',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
 assert r0.success,r0.message
 pr=-r0.ineqlin.marginals
 p1=rn(pr);p1[np.argmax(p1)]+=scale-sum(p1)
 assert p1.min()>=0;p1=p1.tolist()
 val=s*Gs[i]@pr-np.sum(abs(g@pr)); assert abs(val-r0.fun)<1e-8
 vals.append(val);P.append(dict(pi=p1,delta=rn(np.insert(r0.x[:27],i,s)).tolist(),beta=rn(r0.x[27:-1]).tolist()))
print('min,max',min(vals),max(vals),'argmin',np.argmin(vals), 'delta',P[np.argmin(vals)]['delta'])
print('largest residual',max(np.linalg.norm(T0@pi['pi']/scale,1)for pi in P),'max beta',max(max(abs(np.array(x['beta'])/scale)) for x in P))
(folder/'facets.json').write_text(json.dumps(P,separators=(',',':'))+'\n')
