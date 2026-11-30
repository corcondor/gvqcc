"""Exact Boolean polynomial check of physical schedules against the witness.
The weaker nested terminal flag conditions do not imply the witness.
"""
from temporal_compile import *
from temporal_group import Grouped
from functools import lru_cache
Z=frozenset();O=frozenset([0])
@lru_cache(maxsize=100000)
def mul(a,b):
 if not a or not b:return Z
 if a==O:return b
 if b==O or a==b:return a
 z=set()
 for x in a:
  for y in b:
   k=x|y
   if k in z:z.remove(k)
   else:z.add(k)
 return frozenset(z)
def atom(i):return frozenset([1<<i])
def formula(w,defs,qs):
 vals={i:qs[x] if x is not None else O for i,x in enumerate(BASE)}
 for i,ps in sorted(defs.items()):
  f=Z
  for a,b in ps:f^=mul(vals[a],vals[b])
  vals[i]=f
 t=Z
 for i in w['target_representation']:t^=vals[i]
 return t
def main():
 w,defs=load_witness(ROOT/'closure_witness.json'); qs=[Z if i in FREE else atom(i) for i in range(37)]
 expected=formula(w,defs,qs);checks=[]
 for C in [Compiler,Grouped]:
  p=C(defs);ops=p.phase(w);q=qs[:];phase=Z
  for o in ops:
   assert o.condition==880
   t=o.raw&127;v=o.wires
   if t==17:q[v[0]]^=O
   elif t==33:q[v[1]]^=q[v[0]]
   elif t==49:q[v[2]]^=mul(q[v[0]],q[v[1]])
   elif t==0:phase^=O
   elif t==16:phase^=q[v[0]]
   elif t==32:phase^=mul(q[v[0]],q[v[1]])
   else:raise AssertionError(o)
  assert q==qs and phase==expected
  checks.append(dict(compiler=C.__name__,terms=len(phase),degree=max(map(int.bit_count,phase)),ops=len(ops),exact=True))
  print(checks[-1],flush=True)
 erased=[9,36,10,32,22,8,11,25,27];controls=[(17,19,36),(3,21,10),(6,12,32),(24,30,22),(31,33,8),(28,16,11),(0,15,25),(34,1,27),(18,23,4)]
 neg={v for a,b,g in controls for v in (a,b)}
 q=[Z if i in FREE else atom(i)^(O if i in neg else Z) for i in range(37)]
 for i in reversed(range(9)):
  a,b,g=controls[i];q[erased[i]]=mul(mul(q[a]^O,q[b]^O),q[g])
 residual=formula(w,defs,q)^q[9];assert residual
 s=min(residual,key=lambda m:(m.bit_count(),m))
 def val(p):return sum((m&s)==m for m in p)%2
 assert val(residual)==1
 data=dict(schedule_checks=checks,nested_model_residual_terms=len(residual),nested_model_witness_true_atom_indices=[i for i in range(37)if s>>i&1],nested_model_input_wires=[val(x)for x in q],witness_phase=val(formula(w,defs,q)),original_flag=val(q[9]),scope='Counterexample only to the relaxed abstract nested-flag model; not a legal input counterexample.')
 (ROOT/'symbolic_receipt.json').write_text(json.dumps(data,indent=2)+'\n');print(json.dumps(data,indent=2))
if __name__=='__main__':main()
