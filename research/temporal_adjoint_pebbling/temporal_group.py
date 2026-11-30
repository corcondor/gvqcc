"""Retain common factors; recompute with current allocation to uncompute.
Requires temporal_compile.py and the pinned witness from the companion ZIP.
"""
from temporal_compile import *
class Grouped(Compiler):
 def __init__(self,defs):
  super().__init__(defs);self.in_progress=set();self.clear_calls=collections.Counter();self.holds=0
 def load(self,i):
  if i<len(BASE) or i in self.live:return False
  self.take(i);self.computations[i]+=1;self.body(i);return True
 def clear(self,i):
  self.clear_calls[i]+=1;self.body(i);self.release(i)
 def cost(self,i):
  if i<len(BASE):return 0
  return len(self.defs[i])+2*sum(self.cost(j)for p in self.defs[i]for j in p if j>=len(BASE))
 def body(self,i):
  assert i not in self.in_progress;self.in_progress.add(i)
  self.group(self.defs[i],self.live[i]);self.in_progress.remove(i)
 def emit_pair(self,a,b,t):
  x,y=self.value(a),self.value(b)
  if x is None and y is None:self.emit(0 if t is None else 17,*(()if t is None else (t,)))
  elif x is None or y is None or x==y:
   z=y if x is None else x;self.emit(16 if t is None else 33,*((z,)if t is None else (z,t)))
  else:self.emit(32 if t is None else 49,*((x,y)if t is None else (x,y,t)))
 def group(self,terms,t=None):
  pending=list(map(tuple,terms))
  while pending:
   counts=collections.Counter(i for a,b in pending for i in set((a,b)))
   pivot=max(counts,key=lambda i:((counts[i]-1)*self.cost(i),counts[i],i))
   group=[p for p in pending if pivot in p];pending=[p for p in pending if pivot not in p]
   new=self.load(pivot)
   if new and len(group)>1:self.holds+=1
   for a,b in group:
    other=b if a==pivot else a;old=self.load(other)
    self.emit_pair(pivot,other,t)
    if old:self.clear(other)
   if new:self.clear(pivot)
 def phase(self,w):
  for i in w['target_representation']:
   if i in self.defs:self.group(self.defs[i])
   else:self.emit_pair(i,0,None)
  assert not self.live and set(self.free)==set(FREE)
  return self.ops
def main2():
 import temporal_compile as tc
 tc.Compiler=Grouped
 tc.main()
if __name__=='__main__':main2()
