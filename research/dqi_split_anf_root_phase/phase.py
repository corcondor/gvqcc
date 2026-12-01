#!/usr/bin/env python3
"""Research-only 35-root phase, not raw-syndrome decoder. KMB v2."""
from array import array
import struct,hashlib,pathlib,json,random,argparse
H=struct.Struct('<16s4I9Q'); P=struct.Struct('<QQ'); MAGIC=bytes.fromhex('d750c7d5c329d326e3cc9f6834f2b8bf')
MASK=4096*12
ARITY={0:(),1:(7,),2:(5,6),3:(2,3,4)}
class Emit:
 def __init__(self,Q):
  self.Q=Q;self.cols={k:array('B' if k==1 else 'I') for k in range(1,10)};self.bit=MASK;self.paid=0;self.hmrs=0
 def op(self,k,q=(),b=None,c=None):
  op=k|(128 if c is not None else 0);self.cols[1].append(op)
  for j,v in zip(ARITY[(op>>4)&3],q,strict=True):self.cols[j].append(v)
  if b is not None:self.cols[8].append(b)
  if c is not None:self.cols[9].append(c)
  if k==49:self.paid+=1
 def hmr(self,t,a,b):
  m=self.bit;self.bit+=1;self.hmrs+=1
  self.op(80,(t,),m);self.op(32,(a,b),c=m);self.op(64,b=m)
 def bytes(self,roots):
  def reg(name,ids):
   n=name.encode();return struct.pack('<II',len(n),len(ids))+n+array('I',ids).tobytes()
  regs=[reg('R'+str(j),[0x80000000|i for i in range(24*j,24*(j+1))]) for j in range(roots)]+[reg('mask',list(range(MASK)))]
  h=H.pack(MAGIC,2,self.Q,self.bit,len(regs),len(self.cols[1]),len(self.cols[2]),len(self.cols[5]),len(self.cols[7]),len(self.cols[8]),len(self.cols[9]),0,0,0)
  s=[(0,r) for r in regs]+[(k,v.tobytes()) for k,v in self.cols.items()]+[(10,b''),(11,bytes(8))]
  return h+b''.join(P.pack(k,len(v))+v for k,v in s)
def build(roots=35,a=4,clean_groups=3,clean_slots=None):
 assert roots>=2 and 1<=a<=10 and 0<=clean_groups<=12
 b=12-a;stride=(1<<a)-1;high=(1<<b)-1-b
 inputq=24*roots;nc=stride*clean_groups if clean_slots is None else clean_slots;assert 0<=nc<=12*stride;work=max(a,b-1);Q=inputq+nc+work
 E=Emit(Q);pool=list(range(inputq+nc,Q))
 def mob(reverse=False):
  for j in (range(11,-1,-1) if reverse else range(12)):
   for x in range(4096):
    if x>>j&1:
     for k in range(12):E.op(66,b=12*x+k,c=12*(x^(1<<j))+k)
 mob()
 for r in range(roots):
  addr=list(range(24*r,24*r+12));val=list(range(24*r+12,24*r+24));low=addr[:a];hi=addr[a:];other=[q for q in range(inputq) if q not in addr and q not in val]
  nd=12*stride-nc;assert len(other)>=nd
  cache={};clean={};dirty={};pos=0
  for k in range(12):
   cache[k,0]=val[k]
   for s in range(1,1<<a):
    if k*stride+s-1<nc:
     q=inputq+k*stride+s-1;clean[k,s]=q
    else:q=other[pos];pos+=1;dirty[k,s]=q
    cache[k,s]=q
  for (k,s),q in clean.items():
   i=s.bit_length()-1;E.op(49,(cache[k,s^(1<<i)],low[i],q))
  def dirty_update():
   for k in range(12):
    if (k+1)*stride<=nc:continue
    def rec(s,parent,start,depth):
     for i in range(start,a):
      ns=s|(1<<i)
      if (k,ns) in clean:rec(ns,clean[k,ns],i+1,depth);continue
      t=pool[depth];E.op(49,(parent,low[i],t));E.op(33,(t,dirty[k,ns]));rec(ns,t,i+1,depth+1);E.hmr(t,parent,low[i])
    rec(0,val[k],0,0)
  def sweep(terms):
   def emit(h,wire):
    for (k,s),q in terms.items():
     idx=12*((h<<a)|s)+k
     E.op(16,(q,),c=idx) if wire is None else E.op(32,(wire,q),c=idx)
   emit(0,None)
   def rec(s,parent,start,depth):
    for i in range(start,b):
     ns=s|(1<<i)
     if parent is None:t=hi[i];emit(ns,t);rec(ns,t,i+1,depth)
     else:
      t=pool[depth];E.op(49,(parent,hi[i],t));emit(ns,t);rec(ns,t,i+1,depth+1);E.hmr(t,parent,hi[i])
   rec(0,None,0,0)
  if dirty:sweep(dirty);dirty_update()
  sweep(cache)
  if dirty:dirty_update()
  for (k,s),q in reversed(list(clean.items())):
   i=s.bit_length()-1;E.hmr(q,cache[k,s^(1<<i)],low[i])
 mob(True)
 assert E.paid==roots*(nc+2*nd+high*(1+bool(nd)))
 return E

def decode(raw):
 h=H.unpack_from(raw);assert h[0]==MAGIC and h[1]==2;off=H.size;cols={}
 for _ in range(h[4]+11):
  k,n=P.unpack_from(raw,off);off+=P.size;v=memoryview(raw)[off:off+n];off+=n
  if k:cols[k]=v
 assert off==len(raw) and len(cols[1])==h[5]
 return h,cols

def verify(raw,roots,lanes,seed):
 h,C=decode(raw);rng=random.Random(seed);F=(1<<lanes)-1
 masks=[rng.getrandbits(lanes) for _ in range(MASK)];bits=masks+[0]*(h[3]-MASK)
 addrs=[[(i*(2*r+1)+r*101)%4096 for i in range(lanes)] for r in range(roots)]
 vals=[[rng.randrange(4096) for i in range(lanes)] for r in range(roots)]
 if lanes>=2:vals[0][0]=0;vals[-1][-1]=4095
 def packed(xs,j):return sum(((x>>j)&1)<<i for i,x in enumerate(xs))
 init=[packed(xs,j) for a,v in zip(addrs,vals) for xs in (a,v) for j in range(12)];q=init+[0]*(h[2]-len(init));want=0
 for aa,vv in zip(addrs,vals):
  for i,(x,y) in enumerate(zip(aa,vv)):
   p=0
   while y:
    bit=y&-y;k=bit.bit_length()-1;y^=bit;p^=(masks[12*x+k]>>i)&1
   want^=p<<i
 c={k:iter(C[k].cast('I')) for k in range(2,10)};phase=0;paid=0
 for op in C[1]:
  k=op&127;w=tuple(next(c[j]) for j in ARITY[(op>>4)&3]);m=next(c[8]) if op&64 else None;g=bits[next(c[9])] if op&128 else F
  if k==49:q[w[2]]^=g&q[w[0]]&q[w[1]];paid+=g.bit_count()
  elif k==33:q[w[1]]^=g&q[w[0]]
  elif k==16:phase^=g&q[w[0]]
  elif k==32:phase^=g&q[w[0]]&q[w[1]]
  elif k==80:
   coin=rng.getrandbits(lanes)&g;phase^=q[w[0]]&coin;q[w[0]]&=F^g;bits[m]=(bits[m]&(F^g))|coin
  elif k==64:bits[m]&=F^g
  elif k==66:bits[m]^=g
  else:raise ValueError(op)
 for it in c.values():assert next(it,None) is None
 qe=0
 for u,v in zip(q,init+[0]*(len(q)-len(init))):qe|=u^v
 be=0
 for u,v in zip(bits,masks+[0]*(len(bits)-len(masks))):be|=u^v
 return dict(seed=seed,shots=lanes,phase_errors=(phase^want).bit_count(),qubit_errors=qe.bit_count(),classical_errors=be.bit_count(),mean_paid=paid/lanes)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--roots',type=int,default=35);p.add_argument('--lanes',type=int,default=1024);p.add_argument('--a',type=int,default=4);p.add_argument('--clean-groups',type=int,default=3);p.add_argument('--clean-slots',type=int);p.add_argument('--out',type=pathlib.Path,default=pathlib.Path('phase.kmb'));args=p.parse_args();e=build(args.roots,args.a,args.clean_groups,args.clean_slots);raw=e.bytes(args.roots);args.out.write_bytes(raw);stats=dict(Q=e.Q,roots=args.roots,static_paid=e.paid,hmr=e.hmrs,ops=len(e.cols[1]),sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw));print(json.dumps(stats),flush=True);v=[verify(raw,args.roots,args.lanes,s) for s in (139,20261201)];stats['replay']=v;args.out.with_suffix('.json').write_text(json.dumps(stats,indent=2)+'\n');print(json.dumps(v),flush=True);assert all(not any(x[k] for k in ('phase_errors','qubit_errors','classical_errors')) for x in v)
