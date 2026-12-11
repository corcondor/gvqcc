"""Audit variable dependencies on the successful branches. Only validation is omitted.
The explicit dense matrix identity, excluded from the algorithmic count, is
removed from the in-memory source before instrumentation. Input-dependent GF
values are marked V, including results of linear operations. The lead must be public.
Run python3 audit_public.py with assertions enabled. Standard library only.
"""
import inspect, pathlib, collections, random
ns={'__name__':'fma'}
exec(pathlib.Path(__file__).with_name('fma_screen.py').read_text().replace('assert out==ordinary(right,left,s)[:outn]','pass'),ns)
class V(int):
 def __xor__(self,w):return V(int(self)^int(w))
 def __rxor__(self,w):return V(int(self)^int(w))
base=ns['mul'];inv=ns['inv']
def v(x):return isinstance(x,V)
def mul2(a,b):
 assert not (v(a) and v(b)) or inspect.currentframe().f_back.f_code.co_name=='charged'
 return V(base(a,b)) if v(a) or v(b) else base(a,b)
def iv(x):
 assert not v(x) or inspect.currentframe().f_back.f_code.co_name=='solve'
 return V(inv(x)) if v(x) else inv(x)
ns.update(mul=mul2,inv=iv)
rng=random.Random(0)
for jet,locator in [(False,True),(False,False),(True,False)]:
 nodes=[0]*70 if jet else list(range(70)); passed=0
 for _ in range(50):
  xs=rng.sample(range(1,4096),35)
  ys=[rng.randrange(1,4096) for _ in xs]
  raw=ns['moments'](xs,ys)
  ss=list(map(V,raw))
  d=ns['samples'](ss,nodes,jet)
  ns['counts']=collections.Counter()
  try:out,_=ns['solve'](nodes,d,[1]+[0]*69 if jet else [1]*70,True,True,jet,locator)
  except ZeroDivisionError:continue
  assert out[0][-1]==1 and not v(out[0][-1])
  if locator:ns['raw_numerator'](out[0],ss)
  passed+=1
 print(jet,locator,passed,ns['counts'])
