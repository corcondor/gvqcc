"""Exact KMB parser and Boolean-polynomial replay, research only.
Original circuit builder: Syed Asad Ali (Apache-2.0).
Place owner-provided invsqrt36_1421_4375.kmb next to this file.
"""
import struct,hashlib,functools,itertools,collections,sys,json,time
from pathlib import Path
import numpy as np
D=Path(__file__).parent;N=3133452
H=struct.Struct('<4I9Q');S=struct.Struct('<QQ');COL={0:(),1:(7,),2:(5,6),3:(2,3,4)}
def parse(raw):
 h=H.unpack_from(raw,16);p=16+H.size;sec=[]
 while p<len(raw):
  k,n=S.unpack_from(raw,p);p+=S.size;sec.append((k,raw[p:p+n]));p+=n
 c=dict(sec);it={k:iter(memoryview(c[k]).cast('I')) for k in range(2,10)}
 ops=[(v,tuple(next(it[k]) for k in COL[(v>>4)&3]),next(it[8]) if v&64 else None,next(it[9]) if v&128 else None) for v in c[1]]
 assert len(ops)==h[4] and all(next(x,None) is None for x in it.values())
 return raw[:16],h,sec,ops
def ser(K,ops):
 pre,h,sec,_=K;c={k:bytearray() for k in range(1,10)}
 for v,w,m,b in ops:
  c[1].append(v)
  for k,j in zip(COL[(v>>4)&3],w):c[k]+=struct.pack('<I',j)
  if v&64:c[8]+=struct.pack('<I',m)
  if v&128:c[9]+=struct.pack('<I',b)
 h=list(h);h[4:10]=[len(ops)]+[len(c[k])//4 for k in (2,5,7,8,9)]
 return pre+H.pack(*h)+b''.join(S.pack(k,len(c.get(k,v)))+bytes(c.get(k,v)) for k,v in sec)
def fmt(o):
 v,w,m,b=o; names={0:'NEG',1:'PUSH' if b is not None else 'POP',16:'Z',17:'X',19:'ROT',32:'CZ',33:'CX',34:'SWAP',48:'CCZ',49:'CCX',50:'CSWAP',64:'BIT0',65:'BIT1',66:'BIT_XOR',80:'HMR'}
 return ' '.join([names.get(v&127,str(v)),*['q'+str(i) for i in w],*(['b'+str(m)] if m is not None else []),*(['if','!'*(b>>31)+'b'+str(b&0x7fffffff)] if b is not None else [])])
K=None
def add(a,b):
 c=a.copy()
 for m,v in b.items():
  z=c.get(m,0)^v
  if z:c[m]=z
  else:c.pop(m,None)
 return c
def mul(a,b):
 c={}
 for m,v in a.items():
  for n,w in b.items():
   z=c.get(m|n,0)^(v&w)
   if z:c[m|n]=z
   else:c.pop(m|n,None)
 return c
def pivot(p):
 m=max(p);return m,p[m].bit_length()
def basis(cols):
 B={}
 for i,f in enumerate(cols):
  w=1<<i
  while f:
   p=pivot(f)
   if p not in B:B[p]=(f,w);break
   z,v=B[p];f=add(f,z);w^=v
 return B
def solve(B,f):
 w=0
 while f:
  p=pivot(f)
  if p not in B:return None
  z,v=B[p];f=add(f,z);w^=v
 return w
def mask(w):return [i-1 for i in range(w.bit_length()) if w>>i&1] if w is not None else None
class BDD:
 def __init__(self):self.nodes=[None,None];self.tab={};self.nvars=0;self.cache={};self.pc={0:0.,1:1.}
 def node(self,v,l,h):
  if l==h:return l
  k=v,l,h
  if k not in self.tab:self.tab[k]=len(self.nodes);self.nodes.append(k)
  return self.tab[k]
 def fresh(self):v=self.nvars;self.nvars+=1;return self.node(v,0,1)
 def apply(self,op,a,b):
  if a>b:a,b=b,a
  if op=='&':
   if a==0:return 0
   if a==1:return b
   if a==b:return a
  else:
   if a==0:return b
   if a==b:return 0
   if a<2 and b<2:return a^b
  k=op,a,b
  if k in self.cache:return self.cache[k]
  va=self.nodes[a][0] if a>=2 else float('inf');vb=self.nodes[b][0] if b>=2 else float('inf');v=min(va,vb)
  x,y=self.nodes[a][1:] if va==v else (a,a);z,w=self.nodes[b][1:] if vb==v else (b,b)
  r=self.node(v,self.apply(op,x,z),self.apply(op,y,w));self.cache[k]=r;return r
 def AND(self,a,b):return self.apply('&',a,b)
 def XOR(self,a,b):return self.apply('^',a,b)
 def NOT(self,a):return self.XOR(a,1)
 def mux(self,g,a,b):return self.XOR(b,self.AND(g,self.XOR(a,b)))
 @functools.lru_cache(None)
 def anf(self,i):
  if i<2:return frozenset([0]) if i else frozenset()
  v,l,h=self.nodes[i];a,b=self.anf(l),self.anf(h)
  return a^frozenset(t|(1<<v) for t in a^b)
 def prob(self,x):
  if x not in self.pc:
   _,a,b=self.nodes[x];self.pc[x]=(self.prob(a)+self.prob(b))*.5
  return self.pc[x]
def meta(ops):
 B=BDD();b=[0]*K[1][2];g=[1];gs=[];coins={};paid=0
 for i,(v,w,m,c) in enumerate(ops):
  v&=127;co=g[-1]
  if c is not None:co=B.AND(co,B.NOT(b[c&0x7fffffff]) if c>>31 else b[c])
  gs.append(co)
  if v==1:
   if c is None:g.pop()
   else:g.append(co)
  elif v==80 and co:
   fresh=B.fresh();coins[i]=B.nodes[fresh][0];b[m]=B.mux(co,fresh,b[m])
  elif v==66:b[m]=B.XOR(b[m],co)
  elif v in (64,65):b[m]=B.mux(co,v-64,b[m])
  if v in (48,49,50):paid+=B.prob(co)
 return B,gs,coins,paid
def trace(ops,xs,lo=0,hi=None,initial=None,full=False):
 a=(1<<len(xs))-1;one={0:a};B,gs,coins,paid=meta(ops)
 q=[{0:int.from_bytes(np.packbits((xs>>j)&1,bitorder='little'),'little')} for j in range(22)]+[{} for _ in range(14)];q=[{m:v for m,v in f.items() if v} for f in q];ini=q[:];st={};sg={};rot=[];hist=[]
 if initial is not None:q=initial[:]
 for i,(v,w,m,c) in enumerate(ops):
  if hi is not None and i>hi:break
  if i>=lo and not full:st[i]=q[:]
  v&=127;g={m:a for m in B.anf(gs[i])}
  if v in (0,16,32,48):
   if full:
    z=g
    for j in w:z=mul(z,q[j])
    sg=add(sg,z)
  elif v==19:
   if full:rot.append(mul(g,q[w[0]]))
  elif v==80:
   if full:
    hist.append((m,B.anf(gs[i])))
    if i in coins:sg=add(sg,mul(mul(g,q[w[0]]),{1<<coins[i]:a}))
   q[w[0]]=mul(q[w[0]],add(one,g))
  elif v==17:q[w[0]]=add(q[w[0]],g)
  elif v==33:q[w[1]]=add(q[w[1]],mul(q[w[0]],g))
  elif v==49:q[w[2]]=add(q[w[2]],mul(mul(q[w[0]],q[w[1]]),g))
  elif v in (34,50):
   u,t=w[-2:];z=mul(add(q[u],q[t]),g)
   if v==50:z=mul(z,q[w[0]])
   q[u]=add(q[u],z);q[t]=add(q[t],z)
  elif v not in (1,64,65,66):raise ValueError(v)
 if full:return q,sg,rot,hist,paid
 return st,B,gs,paid

def sha(b):return hashlib.sha256(b).hexdigest()
def normal(f,mm):
 out={}
 for mask,v in f.items():
  r=0
  while mask:
   bit=mask&-mask;r|=1<<mm[bit.bit_length()-1];mask^=bit
  out[r]=out.get(r,0)^v
  if not out[r]:del out[r]
 return out
def compare(parent,child,lo,hi,newlength,n=3133452,chunk=262144):
 a,b=parent[-1],child[-1];assert a[:lo]==b[:lo] and a[hi:]==b[lo+newlength:]
 A,B=meta(a),meta(b);oldc,newc=A[2],B[2];ma={};mb={};j=0
 for i in range(len(a)):
  if lo<=i<hi:continue
  i2=i if i<lo else i+newlength-(hi-lo)
  if i in oldc or i2 in newc:
   assert i in oldc and i2 in newc,(i,i2)
   ma[oldc[i]]=mb[newc[i2]]=j;j+=1
 for k in oldc.values():
  if k not in ma:ma[k]=j;j+=1
 for k in newc.values():
  if k not in mb:mb[k]=j;j+=1
 assert dict(parent[2])[10]==dict(child[2])[10]
 start=time.monotonic();checked=0
 for x in range(1,n+1,chunk):
  xs=np.arange(x,min(n+1,x+chunk),dtype=np.uint32)
  p,ps,pr,ph,pp=trace(a,xs,full=True);q,qs,qr,qh,qp=trace(b,xs,full=True)
  assert pp==A[-1] and qp==B[-1]
  assert len(pr)==len(qr)
  init=[{0:int.from_bytes(np.packbits((xs>>j)&1,bitorder='little'),'little')} for j in range(22)]+[{} for _ in range(14)]
  init=[{m:v for m,v in f.items() if v} for f in init]
  assert p==q==init,('data restoration',x)
  assert normal(ps,ma)==normal(qs,mb),('sign',x)
  assert [normal(f,ma) for f in pr]==[normal(f,mb) for f in qr],('rot',x)
  checked+=len(xs);print('miter',checked,'seconds',round(time.monotonic()-start,3),flush=True)
 return dict(inputs=checked,parent_expected_paid=A[-1],candidate_expected_paid=B[-1],parent_ops=len(a),candidate_ops=len(b),width=child[1][1],all_formal_measurement_histories=True,rotation_predicates=len(pr),phase_equal=True,data_equal=True,seconds=time.monotonic()-start)
PARENTS={
 'be74d28cb413fa6fd5592fe9a413b1e9dd8a0ba54d965904b0b3c23709d42e8d':1420.5,
 'dfdc5f823bccd6b53f0db7d0b6f422845f38b3724da9e8c73813fc9c48c01c8f':1420.375,
}
def run():
 global K
 import argparse,base64,zlib
 ap=argparse.ArgumentParser();ap.add_argument('parent',type=Path);ap.add_argument('--out',type=Path,required=True);ap.add_argument('--limit',type=int,default=N);args=ap.parse_args()
 assert 1<=args.limit<=N
 raw=args.parent.read_bytes();digest=sha(raw);assert digest in PARENTS,('unrecognized parent SHA',digest)
 K=parse(raw);assert K[1][1:3]==(36,6112) and ser(K,K[-1])==raw
 d=zlib.decompress(base64.b64decode((D/'patch_payload.b64').read_text()));assert sha(d)=='a7767de86a4f15df7cbc19bf7aaf30013f5600f3fe0f0bdce4b4bc0d6639f2b8'
 patch=json.loads(d);ops=lambda p:[(v,tuple(w),m,b) for v,w,m,b in p];orig=ops(patch['original_ops']);new=ops(patch['replacement_ops']);old=K[-1]
 sites=[i for i in range(len(old)-len(orig)+1) if old[i:i+len(orig)]==orig];assert len(sites)==1,('anchor mismatch',sites)
 lo=sites[0];hi=lo+len(orig);fresh={m for m,n in patch['measurements']}
 assert all(m not in fresh and (b is None or b&0x7fffffff not in fresh) for v,w,m,b in old),('fresh measurement IDs already used',fresh)
 assert not any(b==1699 for v,w,m,b in old[hi:]),'old private phase bit is not private'
 childops=old[:lo]+new+old[hi:];childraw=ser(K,childops);child=parse(childraw);assert ser(child,child[-1])==childraw
 paid=meta(childops)[-1];assert meta(old)[-1]==PARENTS[digest] and paid==PARENTS[digest]-.5
 args.out.mkdir(parents=True,exist_ok=True);tmp=args.out/'candidate_UNVERIFIED.kmb';tmp.write_bytes(childraw)
 print('candidate',sha(childraw),'width',child[1][1],'expected_paid',paid,flush=True)
 r=compare(K,child,lo,hi,len(new),n=args.limit);r.update(parent_sha256=digest,candidate_sha256=sha(childraw),range=[lo,hi],status='PASS' if args.limit==N else 'PARTIAL',official_verifier_rerun=False,expected_cost_change=-18.0)
 if args.limit==N:
  dest=args.out/f'invsqrt36_{int(paid)}_{round((paid-int(paid))*10000):04d}_symbolic.kmb';tmp.replace(dest);r['candidate_file']=str(dest)
 (args.out/'miter_receipt.json').write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2),flush=True)
if __name__=='__main__':run()
