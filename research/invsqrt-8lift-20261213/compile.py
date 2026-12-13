"""Exact 96-address eight-product lift, rank-coset search and physical replay.
Original builder of inherited KMB/normalization: Syed Asad Ali. See NOTICE/LICENSE.
This is a coefficient-access component, NOT a complete InvSqrt phase oracle.
"""
import sys, argparse, json, csv, base64, zlib, hashlib
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent
P=D.parent/'openai-math-global-geometry-20261213'/'interval-joint'
sys.path.insert(0,str(P))
from optimize import restore,parse,serialize,sha
WIDTHS=[25,5,14,12,6,1]
OFFSETS=[33685696,4,-8038,97,-39,0]
ROWS=[list(map(int,r)) for r in csv.reader((D.parent/'invsqrt-hybrid-qrom-20261213'/'coefficients.csv').open())]
WORDS=[[r[4+i]-o for r in ROWS] for i,o in enumerate(OFFSETS)]
assert len(ROWS)==96 and all(0<=v<1<<w for row,w in zip(WORDS,WIDTHS) for v in row)
ALL=(1<<96)-1
VS=[sum(((a>>i)&1)<<(a-32) for a in range(32,128)) for i in range(7)]
TGT=[sum(((a>>i)&1)<<j for j,a in enumerate(row)) for row,w in zip(WORDS,WIDTHS) for i in range(w)]
SEQ=[(217,99),(389,456),(266,989),(1048,996),(1659,3762),(6421,6799),(4970,15857),(19117,29218)]
def form(m,vs):
 x=ALL if m&1 else 0
 for i,v in enumerate(vs,1):
  if m>>i&1:x^=v
 return x
def add(v,m,p):
 while v:
  i=v.bit_length()-1
  if i not in p:p[i]=(v,m);return None
  x,c=p[i];v^=x;m^=c
 return m
def solve(v,p):
 m=0
 while v:
  x,c=p[v.bit_length()-1];v^=x;m^=c
 return m
def qrank(v):
 p={}
 for x in [ALL]+v:add(x,0,p)
 for i,x in enumerate(v):
  for y in v[:i]:add(x&y,0,p)
 return p
initial=qrank(VS);assert len(initial)==28
for v in TGT:add(v,0,initial)
assert len(initial)==86
ranks=[28]
for a,b in SEQ:
 VS.append(form(a,VS)&form(b,VS));ranks.append(len(qrank(VS)))
assert ranks==[28,33,39,46,54,63,73,84,96]
assert 28+5*7+7*6//2<86
aff=[ALL]+VS;p={}
for i,v in enumerate(aff):assert add(v,1<<i,p) is None
pairs=[(i,j) for i in range(15) for j in range(i)];kernel=[]
for k,(i,j) in enumerate(pairs):
 v=add(VS[i]&VS[j],1<<(16+k),p)
 if v is not None:kernel.append(v>>16)
assert len(p)==96 and len(kernel)==25
def mat(q):
 r=[0]*15
 for k,(i,j) in enumerate(pairs):
  if q>>k&1:r[i]^=1<<j;r[j]^=1<<i
 return r
KER=[mat(v) for v in kernel]
TAR=[mat(solve(v,p)>>16) for v in TGT]
def decomp(a):
 a=a[:];ans=[]
 while any(a):
  i=next(i for i,v in enumerate(a) if v);j=(a[i]&-a[i]).bit_length()-1
  u=a[j];v=a[i];assert u>>i&1 and v>>j&1
  for k in range(15):
   if u>>k&1:a[k]^=v
   if v>>k&1:a[k]^=u
  ans.append((u<<1,v<<1))
 return ans
def prepare():
 (D/'rank_input.txt').write_text(f'{len(TAR)} {len(KER)}\n'+'\n'.join(' '.join(map(str,m)) for m in KER+TAR)+'\n')
 print('ranks',ranks,'target+base rank',86,'nullity',len(KER),'rank input sha',sha((D/'rank_input.txt').read_bytes()))
def read():
 out={}
 for fn in sorted(D.glob('rank_output*.txt')):
  for l in fn.read_text().splitlines():
   i,old,new,mask,*rows=map(int,l.split());assert len(rows)==15
   v=TAR[i][:]
   for k,m in enumerate(KER):
    if mask>>k&1:v=[a^b for a,b in zip(v,m)]
   assert v==rows and len(decomp(rows))*2==new
   assert len(decomp(TAR[i]))*2==old
   out[i]=(new,rows,mask,old)
 assert set(out)==set(range(63));return [out[i] for i in range(63)]
class Build:
 def __init__(self,Q):self.Q=Q;self.ops=[];self.coins=0;self.checks={}
 def g(self,c,*w,m=None,b=None):self.ops.append((c|(128 if b is not None else 0),tuple(w),m,b))
 def frame(self,ws,a,b):
  aa=a>>1;bb=b>>1;n=len(ws)
  i,k=next((i,k) for i in range(n) for k in range(i+1,n) if (((aa>>i)&1)*((bb>>k)&1))^(((aa>>k)&1)*((bb>>i)&1)))
  A,B=ws[i],ws[k]
  goal=(((aa>>i)&1)|(((aa>>k)&1)<<1),((bb>>i)&1)|(((bb>>k)&1)<<1));queue=[((1,2),[])];seen={(1,2)}
  while queue:
   v,path=queue.pop(0)
   if v==goal:ops=path;break
   for w,op in [((v[1],v[0]),(34,A,B)),((v[0]^v[1],v[1]),(33,B,A)),((v[0],v[1]^v[0]),(33,A,B))]:
    if w not in seen:seen.add(w);queue.append((w,path+[op]))
  for h,q in enumerate(ws):
   if h in (i,k):continue
   if aa>>h&1:ops.append((33,q,A))
   if bb>>h&1:ops.append((33,q,B))
  if a&1:ops.append((17,A))
  if b&1:ops.append((17,B))
  return A,B,ops
 def apply(self,ops,rev=False):
  for c,*w in ops[::-1] if rev else ops:self.g(c,*w)
 def measure(self,q):
  m=self.coins;self.coins+=1;self.g(80,q,m=m);return m
 def normalize(self,tab):
  start=self.coins
  for c,w,m,b in tab:
   self.ops.append((c,tuple(w),None if m is None else m+start,None if b is None else b+start))
   if m is not None:self.coins=max(self.coins,m+start+1)
 def build(self,norm,results):
  self.normalize(norm['pre']);self.checks[len(self.ops)]=('norm',)
  ws=list(range(15,22));saved=[];base=self.Q-8
  for i,(a,b) in enumerate(SEQ):
   q=base+i;A,B,ops=self.frame(ws,a,b);self.apply(ops);self.g(49,A,B,q);self.apply(ops,True);saved.append((A,B,q,ops));ws.append(q)
  cap=self.Q-31;cnt=0;meas=[];decomps=[]
  ap={}
  for i,v in enumerate(aff):assert add(v,1<<i,ap) is None
  for wi,w in enumerate(WIDTHS):
   for lo in range(0,w,cap):
    hi=min(w,lo+cap)
    for bit in range(lo,hi):
     q=23+bit-lo;f=TGT[cnt];new,rows,mask,old=results[cnt];factors=decomp(rows);d=f
     for a,b in factors:
      d^=form(a,VS)&form(b,VS);A,B,ops=self.frame(ws,a,b);self.apply(ops);self.g(49,A,B,q);self.apply(ops,True)
     mask=solve(d,ap)
     if mask&1:self.g(17,q)
     for i,v in enumerate(ws,1):
      if mask>>i&1:self.g(33,v,q)
     decomps.append((factors,mask));cnt+=1
    self.checks[len(self.ops)]=('read',wi,lo,hi,base)
    for q in range(23,23+hi-lo):meas.append(self.measure(q))
    self.checks[len(self.ops)]=('clear',base)
  for m,(factors,mask) in zip(meas,decomps):
   for a,b in factors:
    A,B,ops=self.frame(ws,a,b);self.apply(ops);self.g(32,A,B,b=m);self.apply(ops,True)
   if mask&1:self.g(17,23);self.g(16,23,b=m);self.g(17,23)
   for i,q in enumerate(ws,1):
    if mask>>i&1:self.g(16,q,b=m)
  for A,B,q,ops in saved[::-1]:
   self.apply(ops);m=self.measure(q);self.g(32,A,B,b=m);self.apply(ops,True)
  self.checks[len(self.ops)]=('norm',);self.normalize(norm['post'])
 def replay(self,ops):
  N=3133452;x=np.arange(1,N+1,dtype=np.uint32);U=(1<<N)-1
  def pack(a):return int.from_bytes(np.packbits(a,bitorder='little'),'little')
  ini=[pack((x>>i)&1) for i in range(22)]+[0]*(self.Q-22);q=ini[:]
  s=(22-(np.floor(np.log2(x)).astype(np.int64)+1))//2;norm=x.astype(np.uint64)<<(2*s).astype(np.uint64)
  code=[0,1,2,3,4,12,6,7,8,14,10];enc=norm^np.array(code,np.uint64)[s];anchors=(norm>>15).astype(np.int64)-32
  exp=[pack((enc>>i)&1) for i in range(22)]+[pack(s>0)];lv=[pack(np.array([(v>>i)&1 for i in range(96)],np.uint8)[anchors]) for v in VS[7:]]
  debt={};last={b:i for i,(c,w,m,b) in enumerate(ops) if c in (144,160)};paid=checks=hmr=0
  def check(i):
   nonlocal checks
   if i not in self.checks:return
   kind,*args=self.checks[i];assert q[:23]==exp
   if kind=='norm':assert not any(q[23:])
   elif kind=='read':
    wi,lo,hi,base=args;val=np.array(WORDS[wi],np.int64)[anchors]
    for j in range(hi-lo):assert q[23+j]==pack((val>>(lo+j))&1)
    assert q[base:]==lv and not any(q[23+hi-lo:base]);checks+=(hi-lo)*N
   else:base=args[0];assert q[base:]==lv and not any(q[23:base])
  for i,(c,w,m,b) in enumerate(ops):
   check(i)
   if c==17:q[w[0]]^=U
   elif c==33:q[w[1]]^=q[w[0]]
   elif c==34:q[w[0]],q[w[1]]=q[w[1]],q[w[0]]
   elif c==49:q[w[2]]^=q[w[0]]&q[w[1]];paid+=1
   elif c==50:z=(q[w[1]]^q[w[2]])&q[w[0]];q[w[1]]^=z;q[w[2]]^=z;paid+=1
   elif c==80:debt[m]=q[w[0]];q[w[0]]=0;hmr+=1
   elif c in (144,160):
    debt[b]^=q[w[0]] if c==144 else q[w[0]]&q[w[1]]
    if last[b]==i:assert debt.pop(b)==0
   else:raise ValueError(c)
  check(len(ops));assert q==ini and not any(debt.values()) and checks==N*63
  return dict(inputs=N,coefficient_bit_checks=checks,formal_coins=hmr,paid=paid,errors=0)
def compile_all():
 raw=zlib.decompress(base64.b64decode((D/'normalization.json.zlib.b64').read_text()))
 assert sha(raw)=='62dc8917bc7dd793367046f64b3c5eafcfecce89626b12277fab9c2a5b79a106'
 norms=json.loads(raw);results=read();K,parent=restore();assert parent=='b1bf192354e906b5f4dde5d3efb1f5baa58fedd314f9613e65c832739cefe183'
 prefix,h,sec,_=K;lookup=sum(r[0]//2 for r in results);receipt=dict(scope='coefficient-access component ONLY',parent=parent,ranks=ranks,required_rank=86,retained_lift_lower_bound=8,nullity=25,lookup_paid=lookup,rank_results=results,candidates=[])
 for Q in (34,35,36):
  c=Build(Q);norm=norms[str(Q)];c.build(norm,results);hh=list(h);hh[1]=Q;hh[2]=c.coins;hh[10]=0
  buf=serialize(prefix,hh,[(i,b'' if i==10 else v) for i,v in sec],c.ops)
  _,_,_,ops=parse(buf);assert ops==c.ops
  replay=c.replay(ops);assert replay['paid']==norm['normalization']+8+lookup
  fn=D/f'COEFF_ONLY_8LIFT_q{Q}.kmb';fn.write_bytes(buf);a=dict(Q=Q,sha256=sha(buf),ops=len(ops),**replay);receipt['candidates'].append(a);print(json.dumps(a),flush=True)
 (D/'receipt.json').write_text(json.dumps(receipt,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('mode',choices=('prepare','compile'));a=p.parse_args()
 (prepare if a.mode=='prepare' else compile_all)()
