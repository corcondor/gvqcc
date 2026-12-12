"""Turn a shortened-code certificate into one cofactor replacement at each site."""
import argparse
import json
from functools import reduce
from operator import xor
from pathlib import Path

def materialize(words,recipes,idx):
    selected=words[idx]
    groups={}
    for j in selected['recipes']:
        r=recipes[j];groups.setdefault((r['bank'],r['index']),[]).append(r)
    patches=[]
    for key,items in groups.items():
        if not (all(i['da']==0 for i in items) or all(i['db']==0 for i in items)):
            raise ValueError(f'nonlinear cross terms at {key}; cannot combine by XOR')
        patch=dict(items[0])
        patch.update({k:reduce(xor,(r[k] for r in items)) for k in ['da','db','aff']})
        patches.append(patch)
    return dict(selected,bank=patches[0]['bank'],id=idx,patches=patches)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('shortlist',type=Path);p.add_argument('sources',type=Path);p.add_argument('id',type=int);p.add_argument('out',type=Path)
    a=p.parse_args();data=materialize(json.loads(a.shortlist.read_text()),json.loads(a.sources.read_text()),a.id)
    a.out.write_text(json.dumps([data],indent=2)+'\n')
