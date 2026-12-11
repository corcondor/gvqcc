from pathlib import Path
import kickmix as km, numpy as np
base=Path('chemistry/base_3185')
words=np.load(base/'submission.npz')['angle_words']
N=len(words);ALL=(1<<(2*N))-1
def init(k):
 t=np.r_[words[:,(k-1)*5:k*5] if k else np.zeros_like(words[:,:5]),words[:,k*5:k*5+5]]
 d=np.c_[(np.arange(2*N)[:,None]%N>>np.arange(11))&1,((t[:,:,None]>>np.arange(7))&1).reshape(2*N,35)]
 return [int.from_bytes(np.packbits(a,bitorder='little').tobytes(),'little') for a in d.T]+[0]*82
def reduce(B,v,k=0):
 while v:
  i=v.bit_length()
  if i not in B:break
  w,l=B[i];v^=w;k^=l
 return v,k
def basis(W):
 B={}
 for i,v in enumerate(W):
  z,b=reduce(B,v,1<<i)
  if z:B[z.bit_length()]=(z,b)
 return B
def inspect(k):
 w=init(k);lines=str(km.Circuit.from_file(base/f'angle_k_{k}.kmb')).splitlines(); products=[];subs=[];idx=[];ccx=[]
 for i,l in enumerate(lines):
  op,*s=l.split()
  if op not in ('X','CX','CCX','HMR'):continue
  u=[int(a[1:]) for a in s]
  if op=='X':w[u[0]]^=ALL
  if op=='CX':w[u[1]]^=w[u[0]]
  if op=='HMR':w[u[0]]=0
  if op=='CCX':
   a,b,t=u;r=w[a]&w[b];wc=w[:];wc[t]=0
   B=basis(wc+[ALL])
   z,f=reduce(B,r)
   if not z:subs.append((i,f))
   products.append(r);idx.append(i)
   ccx.append((w[a],w[b],r,t))
   w[t]^=r
 assert w[46:]==[0]*82
 return lines,ccx,idx,subs
if __name__=='__main__':
 for k in range(15):
  lines,c,i,s=inspect(k);initv=init(k)+[ALL];r=len(basis(initv+[t[2] for t in c]))-len(basis(initv));print(k,len(c),r,s,flush=True)
