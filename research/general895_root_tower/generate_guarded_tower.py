"""Root-gated GF4096 inverse using retained GF64/GF8 tower; see #519 parent."""
import json
from pathlib import Path
from collections import Counter
import scale_kernel as sk
from packed_shared import inv
a=list(range(12,24)); root=840
n6=list(range(853,859));n3=list(range(859,862));g3=list(range(862,865));i3=list(range(865,868));i6=list(range(868,874));r=list(range(874,886))
blocks=[(n6,sk.norm_terms(a,6,sk.mul6,sk.K6,sk.T6)),(n3,sk.norm_terms(n6,3,sk.mul8,sk.K3,sk.T3)),(g3,sk.bilinear([root],n3,[(1,1<<j,1<<j) for j in range(3)])),(i3,sk.inv3_terms(g3)),(i6,sk.conjprod_terms(n6,i3,3,sk.T3)),(r,sk.conjprod_terms(a,i6,6,sk.T6))]
opening=sk.Tape();opening.frame(a,[sk.SUB[1<<j] for j in range(12)])
for out,terms in blocks:opening.block(out,terms)
opening.frame(r,sk.BASIS);opening.frame(a,sk.BASIS)
closing=sk.Tape();closing.frame(a,[sk.SUB[1<<j] for j in range(12)]);closing.frame(r,[sk.SUB[1<<j] for j in range(12)])
for out,terms in reversed(blocks):closing.block(out,terms,True)
closing.frame(a,sk.BASIS)
n=8192;values=[j%4096 for j in range(n)];root_vals=[j//4096 for j in range(n)]
x=[0]*895
for j in range(12):x[a[j]]=sum(((v>>j)&1)<<i for i,v in enumerate(values))
x[root]=sum(v<<i for i,v in enumerate(root_vals));v,debt=sk.simulate(opening,x);assert not any(debt)
y=[(inv(z) if z else 0)*g for z,g in zip(values,root_vals)]
for j in range(12):assert v[r[j]]==sum(((z>>j)&1)<<i for i,z in enumerate(y))
assert all(v[j]==x[j] for j in a+[root])
z,d=sk.simulate(closing,v);assert z==x and not any(d)
def emit(fn,t,clear=False):
    out=[f'void {fn}(Full&t){{']
    for op,*args in t.g:
        if op=='CX':i,j=args;out.append(f't.cx({i},{j});')
        elif op=='CCX':i,j,k=args;out.append(f't.ccx({i},{j},{k});')
        elif op=='SWAP':i,j=args;out.append(f't.sw({i},{j});')
        elif op=='HMR':i,b=args;out.append(f't.op(80,{i},0,0,C1+{b});')
        elif op=='ZP':i,ms=args;out += [f't.op(144,{i},0,0,0,C1+{b});' for b in ms]
        elif op=='CZP':i,j,ms=args;out += [f't.op(160,{i},{j},0,0,C1+{b});' for b in ms]
        else:raise ValueError(op)
    if clear:out += [f't.op(64,0,0,0,C1+{b});' for b in range(t.nb)]
    return '\n'.join(out+['}'])
assert closing.nb==33
Path('guarded_tower.inc').write_text(emit('tower_open',opening)+'\n'+emit('tower_close',closing,True)+'\n')
rec=dict(cases=n,phase_coefficients=n*closing.nb,errors=0,opening=dict(Counter(g[0] for g in opening.g)),closing=dict(Counter(g[0] for g in closing.g)),output=r,width=895,workspace=33)
Path('tower_certificate.json').write_text(json.dumps(rec,indent=2));print(rec)
