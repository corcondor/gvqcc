"""Search simultaneous rank-44 factor changes, including coupled negative curvature and tail reallocation."""
from pathlib import Path
import argparse,itertools,json
import numpy as np
from scipy import linalg as la
from donor_screen import packed
class Groups:
 def __init__(self,z,ref,words):
  self.z=z;self.ref=ref;self.w=z['W'];self.r,self.b,self.c=self.w.shape;self.words=words;F=ref['F'];self.F=F
  A=packed(words[76:],z['tree_edges']);self.P=A.reshape(len(A),self.r,self.b).transpose(1,0,2)
  self.q,self.l=map(np.array,zip(*[la.qr(p,mode='economic',check_finite=False)for p in self.P]))
  self.Xold=packed(z['angle_words'][76:],z['tree_edges']).reshape(len(A),self.r,self.b).transpose(1,0,2)@self.w
  self.Y=self.q.transpose(0,2,1)@self.Xold
  flat=np.concatenate(self.q,axis=1);self.k=(flat.T@flat).reshape(self.r,self.b,self.r,self.b).transpose(0,2,1,3).copy()
  self.h=self.q.transpose(0,2,1)@(F@self.q)
  self.y=self.Y.copy();self.build()
 def build(self):
  self.a=self.y@self.y.transpose(0,2,1)
  self.m=np.stack([sum(self.k[t,s]@self.a[s]@self.k[s,t] for s in range(self.r))-self.h[t] for t in range(self.r)])
 def update(self,t,y):
  v=y@y.T;change=v-self.a[t];self.a[t]=v;self.y[t]=y
  for s in range(self.r):self.m[s]+=self.k[s,t]@change@self.k[t,s]
 def sweep(self,n):
  for _ in range(n):
   for t in range(self.r):
    T=self.a[t]-self.m[t];e,V=la.eigh((T+T.T)/2,subset_by_index=[self.b-self.c,self.b-1],check_finite=False)
    self.update(t,V*np.sqrt(np.maximum(e,0)))
 def dense(self):
  x=np.concatenate(list(self.q@self.y),axis=1);return float(1000*la.norm(self.F-x@x.T))
 def saddle(self,n,m):
  # Use the n weakest active factors and m most negative excluded residual
  # directions per group. All cross-group Hessian blocks remain present.
  ds=[];gs=[];uall=[];ball=[];vals=[]
  for i in range(self.r):
   U,sv,_=la.svd(self.y[i],full_matrices=True,check_finite=False)
   active=U[:,:self.c];excluded=U[:,self.c:];G=excluded.T@self.m[i]@excluded
   ev,V=la.eigh((G+G.T)/2,subset_by_index=[0,m-1],check_finite=False)
   ys=active*sv
   self.y[i]=ys
   uu=excluded@V;loc=self.q[i]@uu;bb=self.q[i]@ys[:,-n:]
   aa=np.repeat(loc,n,axis=1);bb=np.tile(bb,(1,m))
   uall.append(aa);ball.append(bb);vals.extend(np.repeat(ev,n))
   ds.append(uu)
  self.build()
  A=np.concatenate(uall,axis=1);B=np.concatenate(ball,axis=1);ab=A.T@B
  mat=2*((A.T@A)*(B.T@B)+ab*ab.T)
  mat.flat[::len(mat)+1]+=2*np.asarray(vals)
  evals,evec=la.eigh(mat,subset_by_index=[0,1],check_finite=False)
  direction=np.zeros_like(self.y)
  for i in range(self.r):direction[i,:,-n:]=ds[i]@evec[i*n*m:(i+1)*n*m,0].reshape(m,n)
  return evals,direction
 def cubic_step(self,d):
  x=np.concatenate(list(self.q@self.y),axis=1);v=np.concatenate(list(self.q@d),axis=1)
  E=x@x.T-self.F;L=x@v.T+v@x.T;M=v@v.T
  a=2*np.sum(E*L);b=np.sum(L*L)+2*np.sum(E*M);c=2*np.sum(L*M);d4=np.sum(M*M)
  roots=np.roots([4*d4,3*c,2*b,a]);ts=[0]+[float(s.real)for s in roots if abs(s.imag)<1.e-9]
  t=min(ts,key=lambda v:v*(a+v*(b+v*(c+v*d4))));self.y+=t*d;self.build();return t,[float(v)for v in [a,b,c,d4]]
 def knock(self,count,rng,nondeterminism):
  # Retain the leading (C-count) modes. Rank-1 residual additions compete
  # globally across nine groups for the newly vacated directions.
  rr=self.r;cc=self.c
  available=[]
  for i in range(rr):
   U,sv,_=la.svd(self.y[i],full_matrices=False,check_finite=False);yy=U*sv;yy[:,-count:]=0;self.update(i,yy);available.append(cc-count)
  for k in range(count*rr):
   opts=[]
   for i in range(rr):
    if available[i]==cc:continue
    e,V=la.eigh(-self.m[i],subset_by_index=[self.b-3,self.b-1],check_finite=False)
    ev=e[-1];j=2
    if nondeterminism and rng.random()<.15:
     j=int(rng.integers(3));ev=e[j]
    val=ev*(1+nondeterminism*rng.normal());opts.append((val,i,max(0,ev),V[:,j]))
   _,i,ev,v=max(opts,key=lambda x:x[0]);yy=self.y[i].copy();yy[:,available[i]]=v*np.sqrt(ev);available[i]+=1;self.update(i,yy)
 def save(self,out):
  # Transport the old one-body contraction under per-group Procrustes gauge,
  # then refit offsets globally to that contraction.
  from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
  Y=np.stack([q@la.orthogonal_procrustes(q,v,check_finite=False)[0]for q,v in zip(self.y,self.Y)])
  w=np.stack([la.solve_triangular(l,y)for l,y in zip(self.l,Y)])
  x=np.concatenate(list(self.q@Y),axis=1);old=np.concatenate(list(self.Xold),axis=1)
  d=la.lstsq(x,old@(self.z['H2_I']-self.w.sum(1)).ravel(),cond=1e-10,check_finite=False)[0]
  u=reconstruct_u_vectors(self.words[76:]/64,self.z['tree_edges']).reshape(self.r,self.b,76)
  np.savez_compressed(out,**dict(self.z,W=w,H2_I=w.sum(1)+d.reshape(self.r,self.c),angle_words=self.words,U=u))
def run(src,ref,output,word_path):
 z=dict(np.load(src));reference=np.load(ref);words=np.load(word_path)['angle_words'] if word_path else z['angle_words'];M=Groups(z,reference,words);output.mkdir(exist_ok=True)
 hist=[];best=1e6
 def report(name,extra):
  nonlocal best
  f=M.dense();row=dict(method=name,e2_mha=f,**extra);hist.append(row);print(row,flush=True)
  if f<best:best=f;M.save(output/'submission.npz')
  (output/'result.json').write_text(json.dumps(hist,indent=2))
 report('start',{});M.sweep(128);report('als',dict(sweeps=128));start=M.y.copy();rng=np.random.default_rng(20261205)
 for n,m in [(6,6),(10,12),(16,12)]:
  e,d=M.saddle(n,m);t,p=M.cubic_step(d);report('mixed_hessian',dict(active_modes=n,excluded_modes=m,eigenvalues=e.tolist(),quartic=p,alpha=t))
  if p[1]<-1e-7:
   M.sweep(160);report('saddle_escape_als',{});start=M.y.copy()
 for k,noise in [(2,0),(6,0),(12,0),(4,.28),(12,.36)]:
  M.y=start.copy();M.build();M.knock(k,rng,noise);M.sweep(96);report('global_tail_reallocation',dict(dropped=k,noise=noise))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('ref',type=Path);p.add_argument('output',type=Path);p.add_argument('--words',type=Path);a=p.parse_args();run(a.parent,a.ref,a.output,a.words)
