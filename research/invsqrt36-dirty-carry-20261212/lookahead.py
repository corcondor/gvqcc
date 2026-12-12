"""Trace the first gate obstruction through later HMRs instead of assuming immediate restoration."""
from pathlib import Path
import json,kickmix,sym
r=str(kickmix.Circuit.from_file('combined36.kmb')).splitlines()[23:]
s=sym.State();s.apply(r[:15629])
P=s.q[7]
stops=[15764,15765,15768,15769,15780,15781,15797,15798,15854,16046]
f=s.fork();g=s.fork()
f.apply(r[15629:15764],True);g.apply(['SWAP q7 q14']+r[15631:15764],True)
out=[];cur=15764
for i in stops:
    f.apply(r[cur:i],True);g.apply(r[cur:i],True);cur=i
    diffs=[sym.add(a,b) for a,b in zip(f.q,g.q)]
    debt=sym.add(f.sign,g.sign)
    out.append(dict(cut=i,dirty_wires=[j for j,d in enumerate(diffs) if d],pure_P_wires=[j for j,d in enumerate(diffs) if d==P],coin_independent_differences=[j for j,d in enumerate(diffs) if d and not any(d)],support_counts={j:next(iter(d.values())).bit_count() for j,d in enumerate(diffs) if d and not any(d)},phase_terms=len(debt)))
print(json.dumps(dict(input_count=sym.N,exact_all_coin_histories=True,trace=out),indent=2))
