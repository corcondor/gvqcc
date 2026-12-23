"""Use one extra high direction before the first cut, subject to all short fiber equations."""
from inner import *
import json,random,collections
p=Path(sys.argv[1]);dest=Path(sys.argv[2]);d=json.loads(p.read_text())
f=d['n_f8'];F=(1<<f)-1;U=d['U81_199'];nf=len(U);H=d['H_199']
masks={int(a):b for a,b in json.loads(p.with_suffix('.rows').read_text()).items()}
for i in range(f,min(masks)):masks[i]=[sum((h>>i&1)<<t for t,h in enumerate(H[:f]))]
for i in masks:
    masks[i]=[m for m in masks[i] if all(((u&m).bit_count()^(u>>i))&1==0 for u in U+d['vchain'])]
print(collections.Counter(map(len,masks.values())),flush=True)
assert min(map(len,masks.values()))
order=sorted(masks,key=lambda i:len(masks[i]))
rng=random.Random(int(sys.argv[3]) if len(sys.argv)>3 else d['bank']+1000)
T=bs(U+d['partial_controls']+[d[g][j]for g in ['hu_199','hv_199'] for j in d['first_gates']])
for epoch in range(10000):
    left=rng.randrange(1<<nf);a=apply(U,left)
    W=[a&u for u in U]
    checks=[((1<<i)^rng.choice(masks[i])) for i in order[:max(nf-12,sum(len(m)==1 for m in masks.values()))]]
    tail=orth([sum(((w&x).bit_count()&1)<<i for i,w in enumerate(W))for x in checks],nf)
    if len(tail)<=2:continue
    for right in [apply(tail,rng.randrange(1<<len(tail)))for _ in range(200)]:
        z=apply(W,right)
        if not red(T,z)[0]:continue
        xp={i:next((m for m in masks[i] if not ((z>>i)^(m&z).bit_count())&1),None)for i in order}
        if None in xp.values():continue
        def upd(v):return (v&F)^sum(((v&m).bit_count()&1)<<i for i,m in xp.items())
        assert z==upd(z)
        for key in ['hu_199','hv_199','coeff_H_199','partial_controls']:d[key]=list(map(upd,d[key]))
        d['H_199']=list(map(upd,H[:f]))+H[f:]
        d['U144_gates'].append([left,right,z]);U.append(z)
        d['trial_free']=epoch
        dest.write_text(json.dumps(d))
        print('found',epoch,len(U));sys.exit(0)
raise ValueError('no admissible product found')
