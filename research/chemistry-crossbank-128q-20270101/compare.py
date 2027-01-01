from cycle_data import *
import json,hashlib
from collections import Counter
def rect(x):
 a=np.unpackbits(np.frombuffer(x.to_bytes(153,'little'),np.uint8), bitorder='little')[:1216].reshape(76,16)
 b=a^a[:,:1]
 return b^b[:1]
def pack(x,lo):return bitmap(x[:,lo].ravel())
def extract(name,k,w):
 n,F,G=parse(Path(name)/f'angle_k_{k}.kmb',w,k)
 U,_=split(F)
 z=np.logical_or.reduce([rect(u).any(0) for u in U])
 lo=np.where(~z)[0].tolist()
 R=[(pack(rect(a&b),lo),c) for a,b,c in G]
 old=w[:,5*k-5:5*k] if k else np.zeros((N,5),dtype='uint8')
 nxt=w[:,5*k:5*k+5]
 bits=lambda d:[bitmap((d[:,i//7]>>(i%7))&1) for i in range(35)]
 src=F[:47];goal=[(v>>N)|((v&MASK)<<N) for v in src[12:47]]
 out=rows([c for _,c in R],46)[11:]
 def comb(mask):
  v=0
  for i in globals()['bits'](mask):v^=R[i][0]
  return v
 assert [comb(mask) for mask in out]==[pack(rect(x),lo) for x in bits(old^nxt)] or k not in [8,9,14]
 stat=dict(paid=n,head=n-len(G),tail=len(G),input_rank=len(basis(src)),output_increment=len(basis(src+goal))-len(basis(src)),direction_rank=len(basis([s for _,s in R])),U=len(U),ordinary=lo)
 return stat,R,G,U
def data(src):
 p=np.load(src+'/submission.npz');w=p['angle_words']
 return w,[extract(src,k,w)for k in range(15)]
def join(R):
 s=0
 for a,b in R:
  for j in globals()['bits'](b):s^=a<<(j*1216)
 return s
def compare(old,new,k):
 q,r,g,h=old;Q,R,G,H=new
 assert q['ordinary']==Q['ordinary']
 a=dict((s,x)for x,s in r);b=dict((s,x)for x,s in R)
 assert len(a)==len(r) and len(b)==len(R)
 changed=[(a.get(s,0)^b.get(s,0),s)for s in sorted(set(a)|set(b))if a.get(s,0)!=b.get(s,0)]
 d=join(changed)
 return dict(common_directions=len(a.keys()&b.keys()),common_rectangles=len(set(r)&set(R)),changes=len(changed),difference_rank=len(basis([x for x,s in changed])),direction_rank=len(basis([s for x,s in changed])),net_bits=d.bit_count(),common_head=len(h)+len(H)-len(basis(h+H)),samples=[(s,x.bit_count())for x,s in changed[:4]])
def live(p):
 w=p['angle_words'];v=np.zeros((N,76),bool);v[:,0]=True;L=[]
 for i,(a,b)in enumerate(p['tree_edges']):
  L.append(v[:,a].copy());v[:,b]=v[:,a]&(w[:,i]%64!=0);v[:,a]&=w[:,i]%64!=32
 return np.array(L).T
if __name__=='__main__':
 w,t=data('new');z,u=data('cb')
 r={'new':[a[0]for a in t],'cb':[a[0]for a in u]}
 l=live(np.load('new/submission.npz'))
 for k in (8,9,14):
  ch=w!=z;ch[:,:5*k]=0;ch[:,5*k+5:]=0
  r[k]=dict(compare(t[k],u[k],k),changed_words=int(ch.sum()),changed_rows=int(ch.any(1).sum()),live=int((ch&l).sum()),edits=[[int(i),int(j),int(w[i,j]),int(z[i,j]),bool(l[i,j])] for i,j in zip(*np.where(ch))])
 print(json.dumps(r,indent=2))
