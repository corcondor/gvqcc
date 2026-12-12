import sys, itertools
from pathlib import Path
sys.path.insert(0,str(next(q for p in Path(__file__).resolve().parents for q in (p,p/'longadder',p/'paper'/'longadder') if (q/'long.py').exists())))
from long import *
import numpy as np
assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
s=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
w=sym.State();u=0
R=np.r_[np.arange(256),np.random.default_rng(19893).choice(sym.N-256,16384-256,replace=False)+256]
one=(1<<len(R))-1
def read(a):
 assert all(not m for m in a)
 z=a.get(frozenset(),0)
 raw=np.frombuffer(z.to_bytes((sym.N+7)//8,'little'),dtype=np.uint8)
 return int.from_bytes(np.packbits(np.unpackbits(raw,bitorder='little')[R],bitorder='little'),'little')
class G:
 def __init__(self,vals=()):
  self.b={}
  for v in vals:self.add(v)
 def red(self,v):
  while v and (k:=v.bit_length()) in self.b:v^=self.b[k]
  return v
 def add(self,v):
  z=self.red(v)
  if z:self.b[z.bit_length()]=z
  return z
# For each row, charge only the quadratic part AFTER the initial seed has
# disappeared. At every subsequent nonlinear gate, enlarge the space by all
# terms containing a new target. Conditional gates are over-approximated by
# allowing each coefficient of a classical monomial as a separate signal.
# Linear gates and HMR can only reduce the simultaneous coefficient span.
stops=[16798,16933,17091,17270,17438,17818,17995,20319]
targets=[];spaces=[];snapshots=[];u=0
def coefficients(q):
 return [read({frozenset():a})for a in q.values() if a]
ref=sym.State()
for j,t in enumerate(stops):
 ref.apply(s[u:t])
 if j<4:
  a,b,seed,A,D,target,scratch,old=rows[j]
  v=w.fork();v.apply(s[u:a])
  i=next(i for i in range(a,b)if s[i].startswith('CCX'))
  seed=read(v.q[seed]);v.apply(s[a:i+1])
  p0=read(v.q[int(s[i].split()[-1][1:])])^seed
 if not spaces:w.apply(s[:t]);u=t
 while u<t:
  k=u+1;new=set()
  op=s[u].split(' if ')[0].split()
  if op[0] in ('CCX','CSWAP'):
   new.update(int(x[1:])for x in op[-(2 if op[0]=='CSWAP' else 1):])
  # Continue a conditional block across calls without altering the symbolic
  # stack. Sym.apply checks that each supplied instruction list is balanced.
  old_stack=w.stack[:]
  w.stack=[sym.ONE]
  # Closing all conditions does not modify any data or classical bits.
  if op[0]=='PUSH_CONDITION':
   gate,_,bit=s[u].partition(' if ')
   assert bit
   old_stack.append(sym.mul(old_stack[-1],w.bits[bit]))
  elif op[0]=='POP_CONDITION':
   old_stack.pop()
  else:
   w.stack=old_stack[:]
   w.apply([s[u]]+['POP_CONDITION']*(len(old_stack)-1))
  w.stack=old_stack;u=k;w.clock=k
  if new:
   C=[one]+[c for q in w.q for c in coefficients(q)]
   for x,y in itertools.product(C,[c for i in new for c in coefficients(w.q[i])]):
    for h in spaces:h.add(x&y)
 if j<4:
  targets.append(p0)
  C=[one]+[c for q in w.q for c in coefficients(q)]
  spaces.append(G(x&y for x,y in itertools.combinations_with_replacement(C,2)))
 assert w.q==ref.q and w.bits==ref.bits and w.stack==ref.stack
 outside=[bool(q.red(y))for q,y in zip(spaces,targets)]
 assert all(outside)
 snapshots.append(dict(cut=t,ranks=[len(q.b)for q in spaces],p0_outside=outside))
print(json.dumps(dict(parent=SHA,restriction_size=len(R),snapshots=snapshots),indent=2))
