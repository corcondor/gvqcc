"""Measure the collective effect of the inverse-design targets before circuit constraints."""
import argparse
import json
from pathlib import Path
import numpy as np
from multigroup import Groups

def run(src,ref,targets,out):
    z=dict(np.load(src));r=np.load(ref);old=z['angle_words'];points=json.loads(targets.read_text())
    best={}
    for p in sorted(points,key=lambda p:p['e2_warm_mha']):
        best.setdefault(p['address'],p)
    rows=sorted(best)
    words=old.copy()
    for row in rows:
        p=best[row];words[row,slice(5*p['bank']+p['lane'],5*p['end'],5)]^=1<<p['bit']
    results={}
    for name,chart in [('same_dictionary',old),('one_pulse_per_row',words)]:
        M=Groups(z,r,chart);record={}
        for count in (0,16,64,128):
            M.sweep(count);record[str(count)]=M.dense()
        results[name]=record
    data=dict(selected_rows=len(rows),changed_words=int(np.count_nonzero(words!=old)),
              groups=len(set(p['group']for p in best.values())),sweep_counts_are_additional=True,
              numerical_only=True,onebody_constraint_enforced=False,paid_cost_measured=False,e2_mha=results)
    out.write_text(json.dumps(data,indent=2)+'\n');print(data,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('ref',type=Path);p.add_argument('targets',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args();run(a.source,a.ref,a.targets,a.out)
