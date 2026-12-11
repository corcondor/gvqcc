"""Native tests on 19 double failures and one adversarial triple failure.
Independent masks across lanes, outputs compared with direct GF dot products.
"""
from native import *
from direct_native import chart
from choose import tr
groups=[z['roots'] for f in json.load(open(D/'large_guard.json')) for z in f['witnesses']]
triple=json.load(open(D/'counter.json'))['roots']
assert len(groups)==19
rng=np.random.default_rng(8472); n=256
mask=rng.integers(0,4096,(n,4095),dtype=np.int64);raw=[];ph=[];fac=ghosts();example_moments=[]
for i in range(n):
 roots=groups[i%19] if i<128 else triple
 amps=rng.integers(1,4096,len(roots)).tolist()
 s=gf.moments(roots,amps)
 b,w,sk,over=convert(s,fac,list(range(70)));raw.append(b)
 ph.append(sum((int(mask[i,gf.LOG[x]])&a).bit_count() for x,a in zip(roots,amps))%2==1)
 if i>=128:example_moments.append(s)
 p=b[:35]+[1]
 assert not chart(p)[0] and not chart(tr(p,31))[0]
 assert chart(tr(p,4))[0]==(i<128)
qin=np.zeros((897,n),bool);qin[:840]=pack(raw);bb=pack(mask);ph=np.array(ph)
out=[];bad=set(range(128,256))
for shift in [0,31,4,1]:
 name='pn_raw_shift'+str(shift)+'.kmb' if shift else 'pn_raw_phase.kmb'
 c=km.Circuit.from_file(str(D/name),format='kmb')
 for seed in [37,217]:
  r=native(c,qin,bb,ph,seed)
  r.update(shift=shift,double_errors=sum(j<128 for j in r['failed']),triple_errors=sum(j>=128 for j in r['failed']))
  if shift in (0,31,4):bad.intersection_update(r['failed'])
  out.append(r);print(shift,seed,r['double_errors'],r['triple_errors'],flush=True)
print('simultaneous wrong:',sorted(bad))
examples=[]
for i in sorted(bad)[:2]:
 examples.append(dict(lane=i,expected=bool(ph[i]),S=example_moments[i-128],mask=mask[i].tolist()))
(D/'witness.json').write_text(json.dumps(dict(runs=out,triple_shared_wrong=sorted(bad),examples=examples),indent=1))
