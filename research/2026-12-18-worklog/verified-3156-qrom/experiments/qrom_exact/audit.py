from state import *
from itertools import combinations
x=np.arange(1,3133453,dtype=np.uint32)
M=(1<<len(x))-1
out=[(17168,18),(17188,15),(17134,15),(17154,18),(17083,15),(17049,15),(17112,15)]
q=dict(sim(x,[15915,16543,16991]+[i for i,_ in out]))
def rank(zz):return len(zz)-len(list(kernel(zz)))
def subset(w,a,b):return (w[28]^(M if a==0 else 0))&(w[14]^(M if b==0 else 0))
for span in [15915,16543,16991]:
 w=q[span]
 if span==15915:
  C=[13,17,28,14,1,7,26,9,8]
  s=np.zeros(len(x),dtype='u2')
  for k,j in enumerate(C):
   arr=np.unpackbits(np.frombuffer(w[j].to_bytes((len(x)+7)//8,'little'),dtype='u1'),bitorder='little')[:len(x)]
   s|=arr.astype('u2')<<k
  print('A/B signatures',len(np.unique(s)),len(np.unique(s&31)));continue
 if span==16543:
  assert w[15]==(M^w[13])&(M^w[17])
  for a,b in [(1,1),(0,1)]:
   m=subset(w,a,b)
   vec=[M,w[13],w[17],w[1],w[15],w[18]]+[w[i]for i in (9,8,10,2,0)]
   r=rank([z&m for z in vec])
   assert r==11
   print('C',a,b,m.bit_count(),'rank',r)
  continue
 g=M^w[18]
 vec=[w[i] for i in [31,3,11,33,26,7]]+[g,0]
 mat=[]
 for (u,v) in [(0,0),(1,0),(0,1),(1,1)]:
  m=subset(w,u,v)
  r=rank([m]+[z&m for z in vec[:-1]])
  print('D',u,v,m.bit_count(),'rank',r)
  if u and v:
   assert m==7
   print('D rare data',[z&m for z in vec]);print('D rare targets',[(M^q[i][j])&m for i,j in out])
   continue
  assert r==8
  dependencies=[loc(z) for z in kernel([x&m for x in w]+[m])]
  check_unused={14,15,28,36} if u or v else {14,15,17,28,36}
  assert all(set(row)<=check_unused for row in dependencies)
  print('linear dependencies on all lines',dependencies)
  ids=[1,2,3,4,5,6,7]if not(u or v)else [0,1,2,3,4,5,6]if u else [1,0,1,2,3,4,5]
  assert all(not ((M^q[i][j]^vec[p])&m) for (i,j),p in zip(out,ids))
  mat.append([(1<<p)&127 for p in ids])
 ranks=[rank([u^v for u,v in zip(aa,bb)]) for aa,bb in combinations(mat,2)]
 print('pairwise ranks',ranks,'lower bound',(sum(ranks)+1)//2)
