import sys,json,inspect,textwrap
from itertools import combinations_with_replacement
from functools import reduce as fold
import kickmix,sym,numpy as np
from native_kmb import NativeKMB
from inv_guard import audit
S=str(kickmix.Circuit.from_file('early36.kmb')).splitlines()[23:]
B,g,depth,*_=audit(NativeKMB.read('early36.kmb'))
O=[[i,s] for i,s in enumerate(S) if s.startswith('CCZ ')]; assert len(O)==66
N=int(sys.argv[1]) if len(sys.argv)>1 else 8192
width=int(sys.argv[2]) if len(sys.argv)>2 else 72
sym.N=N;sym.ALL=(1<<N)-1;sym.ONE=sym.scalar(sym.ALL)
t=sym.State();xs=np.random.default_rng(548).integers(1,3133453,N,dtype='u4');xs[:N//2]=np.arange(1,N//2+1)
t.q=[sym.scalar(int.from_bytes(np.packbits(xs>>j&1,bitorder='little'),'little'))for j in range(22)]+[{}for j in range(14)]
src=textwrap.dedent(inspect.getsource(sym.State.apply)).replace("    check(self.stack == [ONE], 'unclosed condition')","    return")
exec(src,sym.__dict__);step=sym.apply
want=set(k for p,_ in O for k in range(max(0,p-width),min(p+width+1,len(S))))
T={};guards=[];known={j for s in S for j in s.split() if j.startswith('b')}
req={p for p,_ in O}
for k,s in enumerate(S):
 if k in want:
  T[k]=(t.q.copy()+[sym.ONE],t.stack[-1],tuple(guards),t.bits.copy())
 if s.startswith('PUSH_CONDITION'):guards.append(s.split()[-1])
 if s=='POP_CONDITION':guards.pop()
 step(t,[s])
def get_target(p,s):
 q,H,st,bits=T[p];gate,_,guard=s.partition(' if ')
 recipe=st+((guard,)if guard else ())
 en=sym.mul(H,bits[guard]) if guard else H
 target=fold(sym.mul,[q[int(x[1:])] for x in gate.split()[1:]],en)
 return recipe,en,target
def try_case(p,s):
 recipe,en,target=get_target(p,s)
 seen=set(); ids={};G={};lab=[]
 def col(v):
  z=0
  for m,x in v.items():
   j=ids.setdefault(m,len(ids));z|=x<<(j*N)
  return z
 def red(v,c):
  while v:
   k=v.bit_length()
   if k not in G:break
   a,b=G[k];v^=a;c^=b
  return v,c
 f=col(target)
 if not f:return []
 for k in sorted(range(max(0,p-width),min(len(S),p+width+1)),key=lambda k:(abs(p-k),k)):
  Q,H,R,bits=T[k]
  if recipe[:len(R)]!=R:continue
  add=recipe[len(R):]
  actual=fold(sym.mul,[bits.get(a,{}) for a in add],H)
  if actual!=en:continue
  # Restrict each physical wire to the executed histories before taking products.
  U=[sym.mul(en,x) for x in Q]; lookup={}
  for a,x in enumerate(U):
   if not x:continue
   v=col(x)
   if v not in lookup:lookup[v]=(a,x)
  pairs=list(lookup.values())
  for n,(a,x) in enumerate(pairs):
   for b,y in pairs[n:]:
    v=col(sym.mul(x,y))
    if not v or v in seen:continue
    seen.add(v)
    z,c=red(v,1<<len(lab))
    if z:G[z.bit_length()]=z,c;lab.append((k,a,b,add))
  z,c=red(f,0)
  if not z:return [r for j,r in enumerate(lab) if c>>j&1]
 return None
out=[]
for p,s in O:
 a=try_case(p,s); out.append(dict(op=p,gate=s,prob=B.prob(g[p]),replacement=a))
 print(p,B.prob(g[p]),None if a is None else len(a),flush=True)
json.dump(dict(samples=N,radius=width,records=out),open(f'guarded_scan_{width}.json','w'),indent=2)
