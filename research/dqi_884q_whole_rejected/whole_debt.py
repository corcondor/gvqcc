"""Whole raw-S regular Thiele tape: across-roundtrip HMR debt, tower norm and rank42 integration. Research, NOT ADOPTED."""
import compile as old
from compile import *
from rank42 import CODES
import hashlib,struct,json,collections

class NewTape(Tape):
 def zc(self,q,k):self.gop(144,q,k=k)
 def frame(self,w,fn):
  R=rows([1<<i for i in range(len(w))],fn,len(w));op=[]
  for i in range(len(w)):
   j=next(j for j in range(i,len(w)) if R[j]>>i&1)
   if j!=i:R[i],R[j]=R[j],R[i];op.append((34,w[i],w[j]))
   for j in range(len(w)):
    if j!=i and R[j]>>i&1:R[j]^=R[i];op.append((33,w[i],w[j]))
  assert R==[1<<i for i in range(len(w))]
  for t,a,b in reversed(op):self.gop(t,a,b)
 def lin_debt(self,L,k):
  for q in bits(L):self.zc(q,k)
 def norm_data(self,A,B,small):
  bs,cs,d,T=(B8,C8,EPS,T8) if small else (B64,C64,DEL,T64)
  la=rows(bs,lambda x:cs[mul(x,x)],len(bs));lb=rows(bs,lambda x:cs[mul(d,mul(x,x))],len(bs))
  return T,[compose(A,l)^compose(B,r) for l,r in zip(la,lb)]
 def norm_make(self,u,v,out,small):
  A,B=[1<<q for q in u],[1<<q for q in v];T,L=self.norm_data(A,B,small)
  return self.product(A,B,T,out,L)
 def norm_debt(self,u,v,coins,small):
  A,B=[1<<q for q in u],[1<<q for q in v];T,L=self.norm_data(A,B,small)
  for l,k in zip(L,coins):self.lin_debt(l,k)
  self.product_debt(A,B,T,coins)
 def inv8_data(self,s):
  G=[1<<q for q in s];L=[compose(G,l) for l in rows(B8,lambda x:C8[power(x,6)],3)]
  T=[(1<<i,1<<j,C8[power(B8[i]^B8[j],6)^power(B8[i],6)^power(B8[j],6)]) for i in range(3) for j in range(i+1,3)]
  return G,L,T
 def inv8_add(self,s,si):
  G,L,T=self.inv8_data(s);return self.product(G,G,T,si,L)
 def inv8_debt(self,s,coins):
  G,L,T=self.inv8_data(s)
  for l,k in zip(L,coins):self.lin_debt(l,k)
  self.product_debt(G,G,T,coins)
 def swap_scale(self,w,s,tmp,T,coins=None):
  self.product([1<<q for q in w],[1<<q for q in s],T,tmp)
  for q,r in zip(w,tmp):self.sw(q,r)
  if coins is None:return [self.hmr(q) for q in tmp]
  for q,k in zip(tmp,coins):self.gop(80,q,m=k)
  return coins
 def inv6_inplace(self,w,work):
  n,ni,t=work[:3],work[3:6],work[6:9];U,V=w[:3],w[3:]
  self.norm_make(U,V,n,True);self.inv8_add(n,ni)
  for a,b in zip(U,V):self.cx(b,a)
  for v in (U,V):
   m=self.swap_scale(v,ni,t,T8);self.product_debt([1<<q for q in v],[1<<q for q in n],T8,m)
  self.inv8_debt(ni,[self.hmr(q) for q in n]);self.norm_debt(U,V,[self.hmr(q) for q in ni],True)
 def inv6_debt(self,w,coins,work):
  n,ni=work[:3],work[3:6];U,V=w[:3],w[3:]
  cn=self.norm_make(U,V,n,True);ci=self.inv8_add(n,ni)
  A,B=[1<<q for q in U],[1<<q for q in V];J=[1<<q for q in ni]
  self.product_debt([a^b for a,b in zip(A,B)],J,T8,coins[:3]);self.product_debt(B,J,T8,coins[3:]);ci();cn()
 def inv_whole(self,forward):
  a=W(0);U,V=a[:6],a[6:];n=list(range(12,18));ni=list(range(18,24));aux=list(range(24,33));self.tmp=list(range(33,36))
  self.frame(a,C12.__getitem__);self.norm_make(U,V,n,False)
  if forward:
   self.inv6_inplace(n,ni+aux[:3]);s=n
  else:
   for q,r in zip(n,ni):self.cx(q,r)
   self.inv6_inplace(ni,aux);s=ni
  for q,r in zip(U,V):self.cx(r,q)
  for k,v in enumerate((U,V)):
   m=self.swap_scale(v,s,aux[:6],T64,list(range(6*k,6*k+6)) if forward else None)
   if not forward:self.product_debt([1<<q for q in v],[1<<q for q in n],T64,m)
  if not forward:self.inv6_debt(ni,[self.hmr(q) for q in n],aux)
  self.norm_debt(U,V,[self.hmr(q) for q in s],False)
  if not forward:
   for i,(q,r) in enumerate(zip(U,V)):
    self.zc(q,i);self.zc(r,i);self.zc(r,i+6)
   for i in range(12):self.gop(64,m=i)
  self.frame(a,lambda x:span(B12)[x]);self.finish()
 def madd(self,a,b,z,work):
  w=list(a)+list(b)+list(z)
  for code in CODES:
   x,y=code%64,code//64%64
   if code<4096:self.cx(w[x],w[y])
   else:self.cc(w[x],w[y],w[code//4096-1])
 def scale_batch(self,words,d,work,reverse=False):
  t=work[:12];s=work[:21];di=work[21:33];rwork=work[33:44]
  root,cl=self.root(d,rwork)
  for q in d:self.x(q)
  self.cx(root,d[0]);self.invadd(d,di,s)
  src,other=(di,d) if reverse else (d,di)
  for a in words:
   self.madd(a,src,t,s)
   for q,r in zip(a,t):self.sw(q,r)
   coins=[self.hmr(q) for q in t];self.tmp=s[12:15];self.product_debt([1<<q for q in a],[1<<q for q in other],T45,coins)
  self.inverase(d,di,s);self.cx(root,d[0])
  for q in d:self.x(q)
  cl()

def parse(path):
 b=path.read_bytes();v=memoryview(b);nt,np,priv,*bounds=struct.unpack_from('<7i',v);p=28;ts=[]
 for _ in range(nt):
  pub,coin,n=struct.unpack_from('<3i',v,p);s=p;p+=12+24*n;ts.append(bytes(v[s:p]))
 return b,p,nt,np,priv,bounds,ts

def tpl(t):return struct.pack('<3i',t.public,t.coin,len(t.g))+b''.join(struct.pack('<6i',*g) for g in t.g)
def oldtpl(key):
 c=old.Compile();i=c.template(key);return tpl(c.templates[i])
def newtpl(key):
 k=key[0];t=NewTape(12 if k in ('IF','IR') else 0)
 if k in ('IF','IR'):t.inv_whole(k=='IF');return t
 if k=='M':t.madd(W(0),W(1),W(2),[])
 elif k=='S':t.scale_batch([W(0)],W(1),list(range(24,84)),key[1])
 elif k=='B':
  n=key[1];t.scale_batch([W(i) for i in range(1,n+1)],W(0),list(range(12*(n+1),12*(n+1)+60)),key[2])
 else:raise ValueError(key)
 return t.finish()
def main():
 base=Path('program.bin');b,p,nt,np,priv,bounds,ts=parse(base);mp={hashlib.sha256(x).digest():i for i,x in enumerate(ts)};repl={};used={};oi=mp[hashlib.sha256(oldtpl(('I',))).digest()]
 keys=[('M',),('S',False),('S',True)]+[('B',n,r) for n in range(1,36) for r in (False,True)]
 for k in keys:
  x=oldtpl(k);i=mp.get(hashlib.sha256(x).digest())
  if i is None:continue
  assert ts[i]==x;ntp=newtpl(k);ts[i]=tpl(ntp);repl[i]=k
 for k in ('IF','IR'):
  t=newtpl((k,));used[k]={'id':len(ts),'paid':sum(g[0] in (48,49) for g in t.g),'ops':len(t.g),'private':t.coin-t.public};ts.append(tpl(t))
 recs=bytearray();stack=[];calls=collections.Counter();nc=0
 for i in range(np):
  tid,mask,n=struct.unpack_from('<3i',b,p);s=p;p+=12+4*n;words=struct.unpack_from('<'+'i'*n,b,s+12)
  if tid==oi:
   assert n==1 and mask==-1
   if i<bounds[0]:
    debt=nc;nc+=1;stack.append((words,debt));tid=used['IF']['id'];calls['IF']+=1
   else:
    assert i>=bounds[2] and stack;w,debt=stack.pop();assert w==words;tid=used['IR']['id'];calls['IR']+=1
   mask=4095+debt;recs+=struct.pack('<3i',tid,mask,n)+b[s+12:p]
  else:
   if tid in repl:calls[str(repl[tid])]+=1
   recs+=b[s:p]
 assert not stack and nc==2485 and p==len(b)
 newpriv=max(struct.unpack_from('<2i',x)[1]-struct.unpack_from('<i',x)[0] for x in ts)
 out=Path('new_program.bin');out.write_bytes(struct.pack('<7i',len(ts),np,newpriv,*bounds)+b''.join(ts)+recs)
 rec={'debt_instances':nc,'debt_bits':12*nc,'private_temp_bits':newpriv,'macros':np,'calls':dict(calls),'new_inverse':used};print(json.dumps(rec,indent=2),flush=True);Path('compiler_new.json').write_text(json.dumps(rec,indent=2))
 raw=Path('fixtures_quot.bin').read_bytes();oldB=51239;Q=884;B=49140+12*nc+newpriv;size=(900+oldB+2)*8;assert len(raw)==2*size
 with open('new_fixtures.bin','wb') as f:
  for i in range(2):
   a=raw[i*size:(i+1)*size];assert not any(a[Q*8:900*8]);assert not any(a[(900+49140)*8:(900+oldB)*8]);f.write(a[:Q*8]+a[900*8:(900+49140)*8]+bytes((B-49140)*8)+a[-16:])
if __name__=='__main__':main()
