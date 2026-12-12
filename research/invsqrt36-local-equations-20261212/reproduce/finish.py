"""Build a 36Q derivative. Original builder Syed Asad Ali. See NOTICE."""
from macro import *
def loadL(path):
 return str(kickmix.Circuit.from_file(path)).splitlines()[23:]
def alias(src):
 # Reconstruct classical value of every bit as a BDD and use immutable aliases.
 L=loadL(src);B,G,*_=parse(src);val=[0]*3000;f=0;prev={};S=[];out=[];expr={}
 W=Counter(op(x)[2] for x in L)
 for i,x in enumerate(L):
  g,w,j,c=op(x)
  if c!=None:
   v=val[c];x=x.split(' if ')[0]+' if b'+str(prev.get(v,c))
  if g=='HMR':
   h=B.node(f,0,1);f+=1;val[j]=B.mux(G[i],h,val[j])
  if g=='BIT_INVERT':val[j]=B.XOR(val[j],G[i])
  if j!=None and W[j]==1:prev.setdefault(val[j],j)
  out.append(x)
 assert f==B.nvars
 keep=set();out2=[]
 for x in out[::-1]:
  g,w,j,c=op(x)
  if g=='BIT_INVERT' and j not in keep:continue
  if c!=None:keep.add(c)
  out2.append(x)
 return merge(simplify(out2[::-1]))
def squeeze(L,G):
 # Commuting short affine sandwiches over isolated diagonal gates.
 out=L[:];todo=[op(l)for l in L]
 for i,(g,w,j,c)in enumerate(todo):
  if not out[i]or g not in ('CX','X')or G[i]!=1:continue
  t=w[-1];u=w[0]if g=='CX' else None;cuts=[];gain=2
  for k in range(i+1,min(len(L),i+180)):
   if not out[k]:continue
   if '\n' in out[k]:break
   h,v,jj,cc=todo[k]
   if h==g and w==v and G[k]==1:
    if gain>0:
     out[i]=out[k]=None
     for y,l in cuts:out[y]=l
    break
   if h in ('Z','CZ','NEG'):
    if t not in v:continue
    z=[a for a in v if a!=t]
    if u!=None and u not in z:z.append(u)
    extra=['NEG','Z','CZ'][len(z)]+''.join(' q'+str(a)for a in z)
    if cc!=None:extra+=f' if b{cc}'
    if '\n' in out[k]:break
    cuts.append((k,out[k]+'\n'+extra));gain-=1
    if gain<=0:break
   elif h in ('X','CX','CCX'):
    if v[-1]==u or t in v[:-1]:break
   elif h.endswith('SWAP') or h in ('HMR','Z_POW','CCZ'):
    if t in v or u in v:break
 return [a for x in out if x for a in x.splitlines()]
def remove_swaps(L):
 P=list(range(36));R=[]
 for l in L:
  g,w,j,c=op(l)
  if g=='SWAP':
   assert c==None;a,b=w;P[a],P[b]=P[b],P[a];continue
  R.append(' '.join('q'+str(P[int(v[1:])])if v.startswith('q') else v for v in l.split()))
 for i in range(36):
  if P[i]==i:continue
  j=P.index(i);R.append(f'SWAP q{i} q{P[i]}');P[i],P[j]=P[j],P[i]
 return R
def build(f='compact.kmb',new=False):
 assert hashlib.sha256(Path('start.kmb').read_bytes()).hexdigest()=='8f175a39e4dfb50980a8b133b84bb34f2a8f9d7cbabead2999ed9b9b56358407'
 write(direct(raw,new)[23:],'macro.kmb')
 compile('macro.kmb',f,-1)
 for it in range(2):
  L=alias(f);write(L,f)
  B,G,D,_=parse(f)
  if it==0:
   assert all(G[k]==1 for k,x in enumerate(L)if x.startswith('SWAP'))
   L=remove_swaps(L);write(L,f);B,G,D,_=parse(f)
  L=squeeze(L,G);write(L,f)
  B,G,*_=parse(f)
  L=merge(commute(L,G));write(L,f)
  print(it,len(L),flush=True)
 return count(f)
if __name__=='__main__':print(build()); print(build("small.kmb",True))
