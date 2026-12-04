"""Merge independently evaluated lower bounds by emitted address permutation."""
import argparse,json
from pathlib import Path
import numpy as np

def merge(patterns,group_bounds,old_bounds,out,unresolved):
    catalog=json.loads(patterns.read_text())['results']
    rows=json.loads(group_bounds.read_text())['rows']
    previous=json.loads(old_bounds.read_text())['cases_by_representative']
    # Two address maps can have different pairings but identical ordered group membership.
    orig=np.arange(1143)//127
    def group_key(pairs):
        g=orig.copy()
        for x,y in pairs:
            a,b=x-76,y-76;g[a]=orig[b];g[b]=orig[a]
        return g.astype(np.int8).tobytes()
    known={};data=[]
    for v in previous:
        k=group_key(v['transferred_pairs'])
        known[k]=max(known.get(k,0.),v['strongest_lower_mha'])
    for p,s in zip(catalog,rows,strict=True):
        assert (p['d'],p['control'],p['bias'])==(s['d'],s['mask'],s['bias'])
        pairs=tuple((x,x^p['d']) for x in p['left']);k=group_key(pairs)
        known[k]=max(known.get(k,0.),s['joint_mha'])
        data.append((k,p,pairs,s))
    candidates=[];used=set()
    for k,p,pairs,s in data:
        if known[k]<=20 and k not in used:
            candidates.append(dict(d=p['d'],control=p['control'],bias=p['bias'],pairs=pairs,
                                   lower_bound_mha=known[k]))
            used.add(k)
    summary=dict(float64=True,total_legal=9728,moving_parameter_triples=7232,
      swap_patterns=len(data),ordered_partitions=len(known),
      excluded_swap_patterns=sum(known[k]>20 for k,_,_,_ in data),
      excluded_distinct_partitions=sum(v>20 for v in known.values()),
      minimum_mha=min(known.values()),maximum_mha=max(known.values()),
      unresolved_partitions=len(candidates))
    out.write_text(json.dumps(summary,indent=2)+'\n')
    unresolved.write_text(json.dumps(dict(results=candidates),separators=(',',':'))+'\n')
    print(summary)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ['catalog','group_bounds','restricted_bounds','output','unresolved']:p.add_argument(n,type=Path)
    a=p.parse_args();merge(a.catalog,a.group_bounds,a.restricted_bounds,a.output,a.unresolved)
