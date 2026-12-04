"""Reconstruct full multi-group projectors and refit the groups on candidate codes."""
import argparse
import json
from pathlib import Path
import numpy as np
from multigroup import Groups
from history_transport import factors
from native_kmb import NativeKMB,Op

def updated(words,r):
    y=words.copy()
    y[np.ix_(r['rows'],range(5*r['bank']+r['lane'],75,5))]^=1<<r['power']
    return y

def emit(parent,out,r):
    out.mkdir(exist_ok=True,parents=True)
    for k in range(15):
        source=parent/f'angle_k_{k}.kmb';c=NativeKMB.read(source)
        if k==r['bank']:
            _,reps,tab=factors(parent,k);n=len(np.load(parent/'submission.npz')['angle_words'])
            parity=0;replacements={};prefix=[];bit=7*r['lane']+r['power']
            for j,(at,typ,v,dirs) in enumerate(reps):
                if not (int(r['certificate'],16)>>j)&1:continue
                parity^=tab[j]
                if typ=='constant':prefix.append(Op(17,(11+bit,)))
                elif typ=='address':prefix.append(Op(33,(v,11+bit)))
                else:
                    a,b,t=v
                    mask=(1<<t)^sum(1<<q for q,ds in enumerate(dirs) if ds>>bit&1)
                    assert not mask&((1<<a)|(1<<b))
                    if not mask:replacements[at]=[];continue
                    dest=t if (mask>>t)&1 else (mask&-mask).bit_length()-1
                    copies=[Op(33,(dest,q)) for q in range(128) if q!=dest and mask>>q&1]
                    replacements[at]=copies+[Op(49,(a,b,dest))]+copies[::-1]
            target=sum(1<<i for i in r['rows']);assert parity==target|(target<<n)
            c.ops=prefix+[item for i,op in enumerate(c.ops) for item in replacements.get(i,[op])]
        (out/source.name).write_bytes(c.to_bytes())
    (out/'recipe.json').write_text(json.dumps(r,indent=2))

def run(parent,ref,results,out,count):
    z=dict(np.load(parent/'submission.npz'));ref=dict(np.load(ref))
    rows=json.loads(results.read_text())['shortlist']
    scores=[];held=[]
    for r in rows[:count]:
        words=updated(z['angle_words'],r)
        model=Groups(z,ref,words);initial=model.dense()
        model.sweep(8);e2=model.dense()
        scores.append(dict(**r,projected=initial,unconstrained_eight_sweeps=e2))
        print(r['bank'],r['lane'],len(r['rows']),initial,e2,flush=True)
        if not held or e2<held[0]:
            held=[e2];emit(parent,out/'candidate',r);model.save(out/'candidate'/'submission.npz')
        (out/'reranking.json').write_text(json.dumps(scores,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ('parent','reference','screen','output'):p.add_argument(n,type=Path)
    p.add_argument('--top',type=int,default=12);a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True);run(a.parent,a.reference,a.screen,a.output,a.top)
