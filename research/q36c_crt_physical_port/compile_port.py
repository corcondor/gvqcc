"""Exact commuting layer replacement, no new quantum wires or HMR."""
from field_chart import chunk, comb
from crt42 import all_schemes, dot
from collections import deque
from pathlib import Path
import struct,sys,json
def indices(x):
 while x:
  b=x&-x;yield b.bit_length()-1;x^=b
def emit_term(a,b,v,ca,cb):
 assert a and b and a!=b and v and not dot(a,v) and not dot(b,v)
 t=next(indices(v));mask=1<<t;g=[(33,t,q,0) for q in indices(v^mask)]
 a&=~mask;b&=~mask
 codes={q:((a>>q)&1)|(((b>>q)&1)<<1) for q in indices(a|b)}
 first={}
 for q,c in codes.items():first.setdefault(c,q)
 assert len(first)>=2
 choices=[]
 for c,x in first.items():
  for d,y in first.items():
   if c==d:continue
   dec={0:(0,0),c:(1,0),d:(0,1),c^d:(1,1)}
   ops=[]
   for q,k in codes.items():
    if q in (x,y):continue
    i,j=dec[k]
    if i:ops.append((33,q,x,0))
    if j:ops.append((33,q,y,0))
   todo=deque([((c,d),[])]);seen=set()
   while todo:
    p,path=todo.popleft()
    if p in seen:continue
    seen.add(p)
    if p==(1,2):break
    todo.append(((p[0]^p[1],p[1]),path+[(33,x,y,0)]))
    todo.append(((p[0],p[0]^p[1]),path+[(33,y,x,0)]))
   else:raise RuntimeError('no 2x2 reduction')
   choices.append((len(ops)+len(path),x,y,ops+path))
 _,x,y,ops=min(choices,key=lambda z:z[0]);g+=ops
 if ca:g.append((17,x,0,0))
 if cb:g.append((17,y,0,0))
 return g+[(49,x,y,t)]+list(reversed(g))
def exact_gate_check(g,a,b,v,ca,cb):
 support=set(q for op,x,y,t in g for q in ((x,) if op==17 else (x,y) if op==33 else (x,y,t)))
 R={q:1<<q for q in support};I=R.copy();C=0;hits=0
 for op,x,y,t in g:
  if op==33:
   R[y]^=R[x];I[x]^=I[y]
   if (C>>x)&1:C^=1<<y
  elif op==17:C^=1<<x
  elif op==49:
   assert R[x]==a and R[y]==b and I[t]==v and ((C>>x)&1)==ca and ((C>>y)&1)==cb;hits+=1
  else:raise AssertionError(op)
 assert hits==1 and not C and all(R[q]==I[q]==1<<q for q in support)
def read_groups(p):
 with open(p) as f:
  for h in f:
   l,r=map(int,h.split());ts=[]
   for i in range(42):
    a,b,c,x,y=f.readline().split();ts.append((int(a,16),int(b,16),int(c,16),int(x),int(y)))
   yield l,r,ts
def main(src,patch):
 ss=all_schemes();tot=origops=newops=0;hist={};cert=0;prefix=struct.Struct('<QQI');gate=struct.Struct('<BIII')
 with open(patch,'wb') as out:
  for l,r,ts in read_groups(src):
   ar,br,oc,ca,cb=chunk(ts)
   choices=[]
   for k,(_,s) in enumerate(ss):
    mapped=[(comb(ar,a),comb(br,b),comb(oc,c),dot(a,ca),dot(b,cb)) for a,b,c in s]
    cost=sum(a.bit_count()+b.bit_count()+v.bit_count() for a,b,v,_,_ in mapped)
    choices.append((cost,k,mapped))
   _,k,mapped=min(choices,key=lambda x:x[0]);hist[k]=hist.get(k,0)+1
   assert all(not dot(a,u) and not dot(b,u) for a,b,_,_,_ in mapped for _,_,u,_,_ in mapped)
   gates=[]
   for a,b,v,ac,bc in mapped:
    g=emit_term(a,b,v,ac,bc);exact_gate_check(g,a,b,v,ac,bc);cert+=1;gates+=g
   assert sum(x[0]==49 for x in gates)==42
   out.write(prefix.pack(l,r,len(gates)));out.write(b''.join(gate.pack(*x) for x in gates));tot+=1;origops+=r-l;newops+=r-l-42+len(gates)
   if tot%100==0:print('compiled',tot,flush=True)
 d={'groups':tot,'old_ccx':tot*42,'new_ccx':cert,'exact_gate_conjugations':cert,'old_region_ops':origops,'new_region_ops':newops,'added_ops':newops-origops,'scheme_choices':hist}
 print(json.dumps(d));Path('compiler_receipt.json').write_text(json.dumps(d,indent=2)+'\n')
if __name__=='__main__':main(*sys.argv[1:])
