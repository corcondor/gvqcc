"""Phase synthesis on the actual forward and inverse traces. No path or shot sampling."""
from model import *
from itertools import combinations
import json,hashlib,sys,math
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def packi(v):return np.array([x.to_bytes(20,'little')for x in v],dtype='S20').view('uint8').reshape(len(v),20)
def bits(v):return np.unpackbits(packi(v),bitorder='little',axis=1)
def delta(x,p):return (x-x**p)//p
def mixed(x,y,p):
 return (delta(x,p)+delta(y,p)-delta(x+y,p))//((2**p-2)//p)
# Collapse only wires that depend on the column y alone. All x=0 samples exist.
def small(v):return sum((v>>(128*t)&65535)<<(16*t)for t in range(10))
def hi(x):return sum((x>>(16*t)&65535)<<(128*t) for t in range(10))*sum(1<<(16*x)for x in range(8))&F
def nonzero(x):return [int(v)for v in ids(x)]
def solve(W,t,seed,show=None,tries=8,age=None):
 # Q -> P (i<j) -> address -> demand. L is incidence of endpoints, M is the pair evaluation.
 idsq=list(W);U=list(W.values());n=len(U);z=bits(U).astype(np.int16)
 u,v=np.triu_indices(n,1)
 B=mixed(z[u],z[v],2)
 if show:assert np.array_equal(B,mixed(z[u],z[v],3)) and np.array_equal(B,mixed(z[u],z[v],5))
 # add singleton phases as diagonal edges with one endpoint
 M=np.concatenate([z,B]).astype(np.float64)
 cols=[int.from_bytes(r,'little')for r in np.packbits(M.astype('uint8'),bitorder='little',axis=1)]
 a=np.r_[np.arange(n),u];b=np.r_[np.arange(n),v]
 f=bits([t])[0].astype(np.float64)
 # Analytic regularization via the resolvent of the row Gram matrix.
 Z=z.astype(np.float64)
 tau=1+np.log1p(age)/8
 K=M.T@M+Z.T@(tau[:,None]*Z)
 lam=np.linalg.eigvalsh(K)[-1]
 # diagonal rescaling and graph-weighted simultaneous selection
 rng=np.random.default_rng(seed);best=None;winner=-1
 for k in range(tries):
  if k%2==0:
   ridge=lam*10**(-1-4*(k//2)/max(1,tries//2-1))
   response=np.linalg.solve(K+ridge*np.eye(160),f)
   score=abs(M@response)
   path=tau*abs(Z@response)
   score*=1+(path[a]+path[b])/max(path.mean()*2,1e-12)
   # backpropagate weights through Q--P--address--demand
   g=np.bincount(a,score,n)+np.bincount(b,score,n)
   score*=1+0.2*(g[a]+g[b])/max(g.mean(),1e-12)
  r=score if not k else score*rng.exponential(size=len(cols))
  order=np.argsort(-r,kind='stable')
  J=[];bas={};r0=t;acc=0
  for ii in order:
   i=int(ii)
   if add(bas,cols[i],1<<len(J))[0]:
    J.append(i)
    r0,acc=red(bas,r0,acc)
    if not r0:break
  if r0:return None
  s=[J[i] for i in ids(acc)]
  if best==None or len(s)<len(best):best=s;winner=k
 assert XX(cols[i]for i in best)==t
 if show:
  import scipy.sparse as sp
  L=sp.csr_matrix((np.ones(len(cols)+len(u)),(np.r_[a,v],np.r_[np.arange(len(cols)),np.arange(n,len(cols))])),shape=(n,len(cols)))
  A=sp.bmat([[None,L,sp.csr_matrix(Z),None],[L.T,None,sp.csr_matrix(M),None],[sp.csr_matrix(Z.T),sp.csr_matrix(M.T),None,sp.csr_matrix(f[:,None])],[None,None,sp.csr_matrix(f[None,:]),None]],format='csr',dtype=np.int8)
  sp.save_npz(show/'adjacency.npz',A)
  info=dict(parts=[n,len(cols),160,1],wires=idsq,ids=best,rows=A.shape[0],edges=A.nnz//2,rank=len(bs(cols)),ages=[int(x)for x in age],triangles=int(np.sum(((Z[a]+Z[b])*(M!=0)))-np.sum(Z)),ridge_winner=winner,primes=[2,3,5],lam=lam,goal=hex(t))
  (show/'adjacency.json').write_text(json.dumps(info,indent=1))
 return [Op(128,(),None,0)if i<n and idsq[i]<0 else Op(144,(idsq[i],),None,0)if i<n else Op(160,(idsq[a[i]],idsq[b[i]]),None,0) if idsq[a[i]]>=0 else Op(144,(idsq[b[i]],),None,0) for i in best]
def cancel(lines):
 out=[]
 for x in lines:
  if out and out[-1]==x:out.pop()
  else:out.append(x)
 return out
def go(path,folder,k,tries=8):
 f=Path(path);d=Path(folder);d.mkdir(exist_ok=True,parents=True);t=NativeKMB.read(f)
 graphs=[]
 for i,j in [(k-1,k),(k,k-1)]:
  q,tr,ph,h,ev=simulate(k,getwords(i),True,t)
  assert not any(ph) and q==addr+getwords(j)+[0]*82
  graphs.append([w for w in ev if w[1]=='H'])
 O=t.ops;out=[];beg=0;log=[];first=True;prev=0;last={}
 for (p,_,idx,Q),(p2,_,idx2,Q2) in zip(*graphs):
  for pc in range(prev,p):
   if O[pc].raw in (17,33,49,80):last[O[pc].wires[-1]]=pc+1
  prev=p
  m=O[p];w=m.wires[0];y=small(Q[w])
  if not y or Q[w]!=Q2[w] or hi(y)!=Q[w]:continue
  j=p+1
  while j<len(O)and O[j].raw in [17,33,128,144,160]:j+=1
  block=O[p+1:j];lin=cancel([op for op in block if op.raw in [17,33]])
  if m.measurement!=0 or any(x.condition not in [None,0]for x in block)or len(block)-len(lin)<10:continue
  W={-1:(1<<160)-1}
  for l,z0 in enumerate(Q):
   if l!=w and z0 and z0==Q2[l]and hi(small(z0))==z0:W[l]=small(z0)
  repl=solve(W,y,idx+1559,d if first else None,tries,np.array([p-last.get(l,0)for l in W]))
  if repl is None or len(lin)+len(repl)>=len(block):continue
  out.extend(O[beg:p+1]+repl+lin);beg=j
  log.append([p,idx,len(block),len(repl),len(lin),len(W)])
  first=False
 out.extend(O[beg:]);t.ops=out;dest=d/f.name;dest.write_bytes(t.to_bytes());t=NativeKMB.read(dest)
 for i,j in [(k-1,k),(k,k-1)]:
  q,tr,ph,h,ev=simulate(k,getwords(i),False,t)
  assert not any(ph) and q==addr+getwords(j)+[0]*82
 s=dict(parent=sha(f),child=sha(dest),ops=[len(O),len(t.ops)],changes=len(log),paid=len(tr),hmr=len(ph),exact=True,pc_idx_block_terms_linear_wires=log)
 (d/'graph.json').write_text(json.dumps(s,indent=1));print(str(f),len(O),len(out),len(log),len(tr),sha(dest),flush=True)
if __name__=='__main__':go(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]))
