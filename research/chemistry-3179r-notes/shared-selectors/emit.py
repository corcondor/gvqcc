from joint import *
from hashlib import sha256
from pathlib import Path
import shutil, json
def express(B,x):
 a,u=red(B,x)
 assert not a, ('not in span',a.bit_count(),len(B),list(ids(a))[:5])
 return u
def high(t):
 return XX((65535<<(16*j))for j in ids(t))&F
def one(s):return (s&-s).bit_length()-1
class Program:
 def __init__(pg,k,G):
  pg.k=k;pg.ix=G[:17]
  pg.W=bs(pg.ix)
  pg.head=[];pg.tail=[];pg.labels=[]
  pg.delta=delta(k)[:]
  pg.G=G
 def mul(pg,a,b,label):
  x,y=express(pg.W,a),express(pg.W,b)
  assert not (x<2 or y<2 or (x^y)<2)
  pg.head.append((x,y,label))
  assert add(pg.W,a&b,1<<len(pg.ix))[0]
  pg.ix.append(a&b)
 def selector(pg,x,y,label):
  A=bs([v&mx[x]for v in pg.ix])
  u=express(A,mixmask(x,y))
  pg.mul(mx[x],apply(pg.ix,u),label)
 def pay(pg,a,b,s,label):
  u,v=express(pg.W,a),express(pg.W,b)
  for i in ids(s):pg.delta[i]^=a&b
  if min(u,v,u^v)<=1:
   print('affine!',label)
   return
  pg.tail.append((u,v,s,label))
 def finish(pg):
  pg.free=[express(pg.W,z)for z in pg.delta]
  assert len(pg.head)<=82
  return pg
def formula(obj):
 k=obj['k'];sf=Shift(k);G=sf.G;M=sf.M;S=sf.S
 c=sf.c;z=obj['z'];grp=obj['grp'];rows=obj['rows']
 pg=Program(k,G)
 for i in range(17,sf.first):
  _,a,b,w,*_=M[i-17]
  pg.mul(a,b,'orig'+str(i-17))
 assert set(range(sf.first,91))==set(sf.J)
 for v,h,g,x in rows:
  pg.mul(high(h)^mx[x],high(g)^mx[c],f'h{v}')
 Gd=G[:]
 for t,d in zip(sf.J,z):
  Gd[t]^=mixmask(c,d)
  express(pg.W,Gd[t])
 for j in range(91,99):
  if j in sf.T:Gd[j]=0;continue
  e=[x for x in sf.ex if rx(G[j],x)]
  assert len(e)==1
  x=e[0];y=rx(G[j],x)
  pg.selector(x,y,f'x{x}_{j}')
  assert pg.ix[-1]==G[j]
 for j,(mask,sol) in enumerate(grp):pg.selector(c,mask,f'x{c}_{j}')
 for t,i in enumerate(sf.keep):
  u,v=sf.uv[t];a=apply(Gd,u);b=apply(Gd,v)
  for h,(mask,sol)in enumerate(grp):
   if sol>>(2*t)&1:a^=mixmask(c,mask)
   if sol>>(2*t+1)&1:b^=mixmask(c,mask)
  pg.pay(a,b,S[i],'tail'+str(i))
 return pg.finish()
class Emit:
 def __init__(sf):
  sf.ops=[];sf.audit=[]
  sf.D=[11+i*7+j for i in range(5)for j in range(6)]
  sf.w=[None]+list(range(11))+[17+i*7 for i in range(5)]+list(range(46,128))
  sf.tag=[Op(33,(i-1,i))for i in sf.w[12:17]]
 def prod(sf,u,v,t,phase=False):
  W=sf.w;O=sf.ops
  a=one(u&~1)
  sw=v>>a&1
  if sw:v^=u
  b=one(v&~1)
  assert a>=1 and b>=1 and a!=b
  pre=[]
  def adj(x,j):
   if x&1:pre.append(Op(17,(W[j],)))
   for h in ids(x&~(1|1<<j)):pre.append(Op(33,(W[h],W[j])))
  adj(u,a);adj(v,b)
  if sw:pre.append(Op(33,(W[a],W[b])))
  O.extend(pre)
  pc=len(O)
  if phase:O.append(Op(160,(W[a],W[b]),None,0))
  else:O.append(Op(49,(W[a],W[b],t)))
  O.extend(reversed(pre))
  return pc
 def compile(sf,pg):
  O=sf.ops;W=sf.w
  O.extend(sf.tag)
  for i,(u,v,label)in enumerate(pg.head):
   pc=sf.prod(u,v,W[17+i]);sf.audit.append([label,pc,hex(u),hex(v)])
  for j,v in enumerate(pg.free):
   if v&1:O.append(Op(17,(sf.D[j],)))
   for h in ids(v&~1):O.append(Op(33,(W[h],sf.D[j])))
  for u,v,s,label in pg.tail:
   p=one(s);D=sf.D
   fan=[Op(33,(D[p],D[j]))for j in ids(s^(1<<p))]
   O.extend(fan)
   pc=sf.prod(u,v,D[p])
   sf.audit.append([label,pc,hex(u),hex(v),hex(s)])
   O.extend(reversed(fan))
  first=len(O)
  for i in reversed(range(len(pg.head))):
   u,v,label=pg.head[i]
   m=len(O)
   O.append(Op(80,(W[17+i],),0))
   pc=sf.prod(u,v,None,True)
   sf.audit.append(['hmr'+label,m,pc])
  O.extend(sf.tag)
  t=load(pg.k);t.ops=O
  t.header=tuple(1+max(max(g.wires)for g in O) if i==1 else z for i,z in enumerate(t.header))
  t=NativeKMB.parse(t.to_bytes())
  return t,first
def test(k,t):
 old=getwords(k-1);new=getwords(k)
 for x,y in [(old,new),(new,old)]:
  out,tr,ph,hist,events=simulate(k,x,t=t)
  expect=addr+y+[0]*82
  assert out==expect,[(i,(a^b).bit_count())for i,(a,b)in enumerate(zip(out,expect))if a!=b]
  assert not any(ph)
 return len(tr),len(ph)
def produce(pg,folder):
 k=pg.k;e=Emit();t,m=e.compile(pg)
 p=folder/f'angle_k_{k}.kmb'
 p.write_bytes(t.to_bytes());t=NativeKMB.read(p)
 (folder.parent/f'pc{k}.json').write_text(json.dumps(e.audit,indent=1),'utf8')
 a,h=test(k,t)
 print('bank',k,'head',len(pg.head),'tail',len(pg.tail),'full',a,'first_hmr',m,'hmr',h,'ops',len(t.ops),'sha',sha256(p.read_bytes()).hexdigest())
 return a
def family(folder):
 folder.mkdir(exist_ok=True,parents=True)
 for p in root.iterdir():
  if p.suffix in('.kmb','.npz')and not (folder/p.name).is_file():shutil.copyfile(p,folder/p.name)
def check(folder):
 sumc=0;hm=0
 for k in range(15):
  t=NativeKMB.read(folder/f'angle_k_{k}.kmb')
  assert t.header[1]<=128
  a,h=test(k,t)
  sumc+=a;hm+=h
 print('All 1219 x 2 x 15 transitions, HMR coefficients zero. Total',sumc,'hmr/pass',hm)
if __name__=='__main__':
 path=Path.cwd()/(sys.argv[1]if len(sys.argv)>1 else 'chem3166')/'dfthcsos'
 assert not path.exists(),path
 family(path)
 for k in map(int,sys.argv[2:]or[9,3,6,4,2,8,12]):
  obj=json.loads((here/'coefficients.json').read_text('utf8'))[str(k)]
  pg=formula(obj)
  produce(pg,path)
 check(path)
