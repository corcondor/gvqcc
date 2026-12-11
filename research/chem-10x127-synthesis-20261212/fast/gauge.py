from intscan import *
from dfthcsos.scoreinfra.dfthc_math import reconstruct_u_vectors
def parity(w):return (w>>6)^(w>>5&1)
def gauge(w,r,edges):
 t=w.copy();s=np.zeros((len(t),76),dtype=int)
 for k in range(74,-1,-1):
  i,j=edges[k]
  angle=np.where(s[:,i]==s[:,j],t[:,k],-t[:,k])%128
  flip=parity(angle)^r[:,k]
  t[:,k]=angle^(flip*64);s[:,i]^=flip
 assert np.array_equal(parity(t),r)
 x,y=[reconstruct_u_vectors(b/64,edges) for b in (w,t)]
 print('gauge error',np.max(np.abs(y-x*(1-2*s[:,:1]))),flush=True)
 assert np.max(np.abs(y-x*(1-2*s[:,:1])))<1.e-10
 return t
def decode(t,n):
 return np.array([[int.from_bytes(b.to_bytes((n+7)//8,'little'),'little')>>j&1 for b in t] for j in range(n)]).reshape(n,5,7)@(1<<np.arange(7))
def old(n):
 t=[0]*35;w=[]
 for k in range(15):
  t,p,_=run(circ(k),t,n);w.append(decode(t,n))
 return np.hstack(w)
if __name__=='__main__':
 z=np.load('chemistry/freeze9_C41_gap.npz');w=z['angle_words'];n=len(w)
 w0=old(n);np.save('fast/native.npy',w0)
 r=parity(w0)
 assert np.array_equal(w0[:1219],w[:1219])
 print('parity native tail',np.unique(r[1219:],axis=0).shape,r[1219:].sum(axis=0))
 t=gauge(w,r,z['tree_edges'])
 assert np.array_equal(t[:1219],w[:1219])
 np.save('fast/words.npy',t)
 T=table(t)+[[0]*35]
 for k in range(15):
  l=circ(k);u=T[k-1];v=T[k];a,p,_=run(l,u,n);b,q,_=run(l,v,n)
  print(k,'phases',count(p),count(q),'mismatch',count(diff(diff(a,v),diff(b,u))),count(diff(a,v)),count(diff(p,q)),flush=True)
