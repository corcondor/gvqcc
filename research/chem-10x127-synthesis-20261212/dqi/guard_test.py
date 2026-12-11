"""Classical pivot tests on the same unseen data. No label in decision.
No reversible selector; avoid interpreting the selected result as a KMB.
"""
import numpy as np, json
from native import *
from dqi import verify_submission_dqi as v
from choose import tr
from direct_native import chart
spec=v.ProblemSpecDQI.benchmark_instance();table=v.FieldTables(km.GF2Field(spec.degree));rng=np.random.default_rng(20261212)
def go():
 nodes=list(range(70));fac=ghosts()
 tested=[0,31,4]
 flags=[];extra=[];cnt=collections.Counter()
 for batch in range(8):
  s,m,ph=v.sample_shots(spec,table,rng,256)
  for x in s:
   p,w,skip,over=convert(x.tolist(),fac,nodes)
   checks=[chart(tr(p,a)) if a else chart(p[:35]+[1]) for a in tested]
   sel=next((a for a,t in zip(tested,checks) if t[0]),None)
   cnt[str(sel)]+=1
   flags.append([t[0] for t in checks])
   if not checks[0][0] or not checks[1][0]:extra.append(dict(id=len(flags)-1,weight=w,overlap=over,status=checks,selected=sel))
 sets=[]
 for a in tested:
  path=D/('heldout_shift'+str(a)+'.json' if a else 'heldout.json')
  z=json.load(open(path))
  assert len(z)==16 and all(not (r['restore'] or r['scratch'] or r['public'] or r['private']) for r in z)
  def errors(seed):return {r['batch']*256+x for r in z if r['seed']==seed for x in r['failed']}
  assert errors(37)==errors(217)
  sets.append(errors(37))
 report={'shifts':tested,'n':len(flags),'selection_counts':dict(cnt),'exceptions':extra,'paired':[]}
 for j in (1,2):
  fail=set();uncovered=[]
  for idx,row in enumerate(flags):
   if not row[0] and not row[j]:uncovered.append(idx)
   if idx in sets[0 if row[0] else j]:fail.add(idx)
  report['paired'].append(dict(shift=tested[j],old=sorted(sets[0]),new=sorted(sets[j]),repaired=sorted(sets[0]-sets[j]),created=sorted(sets[j]-sets[0]),both_bad=sorted(sets[j]&sets[0]),guarded_fail=sorted(fail),no_regular=uncovered))
 print(cnt,report['paired'])
 (D/'selector.json').write_text(json.dumps(report,indent=1))
if __name__=='__main__':go()
