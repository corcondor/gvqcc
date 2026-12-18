from state import *
from copy import deepcopy
class Span:
 def __init__(self):
  self.val={};self.keys=[]
 def reduce(self,v,c=0):
  while v:
   z = self.val.get(v.bit_length())
   if z is None:break
   v^=z[0];c^=z[1]
  return v,c
 def add(self,v,k):
  v,c=self.reduce(v)
  if v:
   self.val[v.bit_length()]=(v,c^(1<<len(self.keys)))
   self.keys.append(k)
 def solve(self,v):
  w,c=self.reduce(v)
  return None if w else [self.keys[j] for j in loc(c)]
x=np.unique(np.r_[np.arange(1,1025,dtype=np.uint32),rnd(4096),np.array([j*(4**k) for k in range(9) for j in range(1,48) if j*(4**k)<3133453],dtype=np.uint32)])
st=dict(sim(x,{*range(16991,17123),17125,17146,17162,17177,17203}))
q=st[16991];M=(1<<len(x))-1
s,t=q[28],q[14];a,b,c,dd,e,f,g=[q[j] for j in [31,3,11,33,26,7,18]];g^=M;r=q[13]&q[17]&q[1];v=q[13]&q[1]&(q[28]^q[14])
fx=[M^st[i][15] for i in [17049,17112,17083]]+[st[17122][15]]
old=[st[i][18] for i in [17020,17054,17121]]
base=q.copy();base[18]=0;base+=[M]
def extend(sf,i,pair):
 for j,u in enumerate(pair):
  for k,w in enumerate(base+list(pair)+globals().get("upper",[])):sf.add(u&w,(i,j,k))
def sumxor(ll,m):
 v=0
 for j,u in enumerate(ll):
  if m>>j&1:v^=u
 return v
st.update(dict(sim(x,set(range(17122,17204)))))
fx=fx[:3]+[M^st[i][j]for i,j in [(17154,18),(17134,15),(17188,15),(17168,18)]]
old=old+[st[i][j]for i,j in [(17159,18),(17194,18),(17200,15)]]
sf=Span()
for j,z in enumerate(base):
 for k,w in enumerate(base):sf.add(z&w,(0,j,k))
def paths():
 raw=open('out2').read().strip().splitlines()
 for i in range(0,len(raw),7):
  z=raw[i].split()
  if z[:3]!=['depth','6','endpoint']:break
  yield i//7+1,int(z[3]),[tuple(map(int,line.split()))for line in raw[i+1:i+7]]
def read(file='ofast'):
 raw=open(file).read().strip().splitlines()
 ct=sum(s.startswith('depth 10 calls') and int(s.split()[-1]) or 0 for s in raw)
 assert len(raw)==10*ct+12
 for i in range(ct):
  yield i+1,0,[tuple(map(int,line.split()))for line in raw[10*i:10*i+10]]
def walk(path,li,seed,vals):
 hmr=[];ws=[(seed,0)];o=[0]*len(fx)
 for i,(j,erase,ctl,use,h) in enumerate(path):
  aa,bb=ws[-1];dirs=(aa,bb,aa^bb)
  k=dirs[j];z=dirs[(j+1)%3]
  if erase:hmr.append((i+1,z));z=0
  z^={10:s,12:t,6:s^t}[ctl] &((k if use else 0)^vals[i])
  ws.append((k,z))
  g0=7 if len(path)==10 else 3
  if h%(g0+1):o[h%(g0+1)-1]=z
  if h//(g0+1):o[h//(g0+1)-1]=z^k
 dirs=(k,z,k^z)
 if len(path)==10:hmr.extend([(11,dirs[(li+1)%3]),(12,dirs[li])])
 else:
  o[-1]=dirs[li]
  hmr.append((7,dirs[(li+1)%3]))
 return hmr,ws,o
def solve(path,li):
 v=Span();N=len(x)
 def flat(lst):return sum(z<<(j*N) for j,z in enumerate(lst))
 for i in range(len(fx)):
  for j,z in enumerate(base):v.add(z<<(i*N),('o',i,j))
 for i in range(len(path)):
  for j,z in enumerate(base):
   rr=[0]*len(path);rr[i]=z
   v.add(flat(walk(path,li,0,rr)[2]),('v',i,j))
 w=v.solve(flat([z^u for z,u in zip(fx,walk(path,li,g,[0]*len(path))[2])]))
 if w is None:return None
 vals=[0]*len(path);oo=fx.copy()
 for h,i,j in w:(oo if h=='o'else vals)[i]^=base[j]
 assert walk(path,li,g,vals)[2]==oo
 return w,vals
def check(ii,li,path,out=False):
 sol=solve(path,li)
 if sol is None:print('fail',ii);return
 w,vals=sol
 hmr,ws,o=walk(path,li,g,vals)
 sp=deepcopy(sf)
 for j,u in enumerate(old):sp.add(u^(r if j in [1,2] else 0)^(v if j==2 else 0),("template",j))
 if out:print('hit',ii,w)
 res=[]
 if len(path)==6:
  for i in [17125,17146,17162,17177]:extend(sp,i,(st[i][15],st[i][18]))
 for i in range(12 if len(path)==10 else 7,-1,-1):
  if len(path)==6 and i==7:extend(sp,i,[o[-1]])
  elif i in (11,12) and globals().get("relax_last",False):extend(sp,i,ws[-1])
  elif i==11:extend(sp,i,[hmr[-1][1]])
  elif i<11:extend(sp,i,ws[i])
  for j,z in hmr:
   if j==i:
    opts=[k for k in range(4) if sp.solve(z^sumxor([r,v]+old,k))!=None]
    if out:print(i,*[hex(k)[2:]for k in opts])
    res.append(opts)
 return res
def minprice(w):
 if any(not s for s in w):return 10
 if all(0 in s for s in w):return 0
 if all(0 in s or 1 in s for s in w):return 0.25
 if any(all(0 in s or z in s for s in w)for z in (2,3)):return 0.5
 return 0.625

if __name__=='__main__':
 print('sample points',len(x))
 full=fx
 for name,coll in [('fixed suffix',paths()),('variable suffix',read()),('split5',read('ofive'))]:
  fx=full[:3]+[st[17122][15]] if name=='fixed suffix' else full
  counts=Counter()
  for ii,li,path in coll:
   opts=check(ii,li,path)
   if opts is None:counts['unsolved']+=1
   else:counts[minprice(opts)]+=1
  print(name,counts)
