"""Collect lower bounds for the restricted representative patterns by address-map key."""
import argparse
import json
from pathlib import Path
def collect(directory):
    def load(n):return json.loads((directory/n).read_text())
    screen=load('restricted_screen.json')['results']
    stages=load('joint_dual_screen.json')['results']
    feedback=load('dual_sweep.json')['results']
    m={(r['d'],r['mask'],r['bias']):r for r in feedback}
    cases=[]
    for s,r in zip(screen,stages,strict=True):
        key=r['d'],r['mask'],r['bias']
        if key!=(s['d'],s['control'],s['bias']):raise ValueError('parameter mismatch')
        lower=r['lower_bound_mha']
        steps=m[key]['history_mha'] if key in m else []
        cases.append(dict(d=key[0],mask=key[1],bias=key[2],transferred_pairs=s['pairs'],
                 moved_atom_lower_mha=lower,all_atom_sweep_lower_mha=steps or None,
                 strongest_lower_mha=max([lower]+steps)))
    ans=dict(cases=len(cases),total_exclusions=sum(r['strongest_lower_mha']>20 for r in cases),
             cases_by_representative=cases)
    (directory/'restricted_rebuilt.json').write_text(json.dumps(ans,indent=2)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('directory',type=Path);a=p.parse_args();collect(a.directory)
