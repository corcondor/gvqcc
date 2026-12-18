"""Regenerate the four accepted initial bases, mixed products and tail markers by search."""
from replay_ext import *
from labels import make_labels
import alt, altsearch, ptsearch, extend, perturb, subprocess, atail
for k,position,seed,pos in [(9,8,6008,1),(10,86,86,12),(13,774,774,12),(14,124,124,1)]:
    cert=json.loads(Path(f'certificate{k}.json').read_text())
    q,t=json.loads(Path(cert['source']).read_text())
    make_labels(k)
    extend.gen(k)
    if k==9:
        sols=list(alt.select(k))
        Path('alt_9.json').write_text(json.dumps(sols))
        n,idx,a,p=sorted(altsearch.inputs(k),reverse=True)[position]
        assert q['idx']==idx and q['ex']==a
    else:
        for j in range(91,95):
            perturb.inp(k,j)
            with open(f'pt_{k}_{j}.in')as f,open(f'pt_{k}_{j}.out','w')as g:
                subprocess.run(['./perturb','40','2'],stdin=f,stdout=g,check=True)
        n,idx,a,p=sorted(ptsearch.inputs(k),reverse=True)[position]
        assert q['ex'][2:]==[idx]+a
    r=subprocess.run(['./multi' if k==9 else './multipt','40',str(seed),'35','6','13'],input=p,capture_output=True,check=True)
    selected=json.loads(r.stdout.splitlines()[pos])
    assert all(selected[w]==q[w]for w in selected)
    pg,s,f,V,z,m,tr=build(k,q)
    assert tr==t
    assert rank([rx(v,s.c)for v in pg.ix])==76
    atail.run(cert['source'],seed=cert['seed'])
    tail=json.loads(Path(f'new{k}/certificate{k}.json').read_text())
    assert tail['markers']==cert['markers']
    print('Verified search',k,flush=True)
