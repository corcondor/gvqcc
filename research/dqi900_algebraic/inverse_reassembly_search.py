"""Try exact nonlinear reassembly contractions on the current GF64 inverse.

Every accepted candidate is checked on all 64 source values. No claim about
the complete decoder is made until the serialized full KMB is patched/replayed.
"""
import json,sys,time
from pathlib import Path
import z3
sys.path.insert(0,sys.argv[1])
import cubic_inverse130 as C

def basis(values):
    rows={}
    for v in values:
        while v:
            p=v.bit_length()-1
            if p in rows:v^=rows[p]
            else:rows[p]=v;break
    return rows
def rem(x,rows):
    for p,v in sorted(rows.items(),reverse=True):
        if x>>p&1:x^=v
    return x

values=[]
for x in range(64):
    s=1|(x<<1)
    for j,(a,b) in enumerate(C.QUADRATIC_GATES):s|=(((a&x).bit_count()&1)&((b&x).bit_count()&1))<<(7+j)
    extended=s
    for j,(a,b) in enumerate(C.NORM_GATES):extended|=(((a&x).bit_count()&1)&((b&s).bit_count()&1))<<(15+j)
    n=sum(((mask&extended).bit_count()&1)<<i for i,mask in enumerate(C.NORM_OUTPUTS));values.append((s,n))
def tt(f):return sum(f(v)<<i for i,v in enumerate(values))
signals=[(1<<64)-1]+[tt(lambda v,j=j:v[0]>>(1+j)&1) for j in range(14)]+[tt(lambda v,j=j:v[1]>>j&1) for j in range(2)]
old=[tt(lambda v,a=a,b=b:((a&(v[0]>>1)).bit_count()&1)&((b&v[1]).bit_count()&1)) for a,b,w in C.cubic_data()['reassembly']]
targets=[sum((C.km.GF2Field(6).invert(x)>>j&1)<<x for x in range(64)) for j in range(6)]

def solve(target,base):
    s=z3.Solver();s.set(timeout=7000)
    aa=[z3.Bool('a'+str(i)) for i in range(17)];bb=[z3.Bool('b'+str(i)) for i in range(17)];cc=[z3.Bool('c'+str(i)) for i in range(len(base))]
    def expression(coeff,vs):
        r=z3.BitVecVal(0,64)
        for c,v in zip(coeff,vs):r=r^z3.If(c,z3.BitVecVal(v,64),z3.BitVecVal(0,64))
        return r
    s.add((expression(aa,signals)&expression(bb,signals))==(expression(cc,base)^z3.BitVecVal(target,64)))
    started=time.monotonic();status=s.check();r=dict(status=str(status),seconds=time.monotonic()-started)
    if status==z3.sat:
        model=s.model();r.update(left=sum(int(z3.is_true(model.eval(v,model_completion=True)))<<i for i,v in enumerate(aa)),right=sum(int(z3.is_true(model.eval(v,model_completion=True)))<<i for i,v in enumerate(bb)),correction=sum(int(z3.is_true(model.eval(v,model_completion=True)))<<i for i,v in enumerate(cc)))
        def combine(mask,vs):
            r=0
            for i,v in enumerate(vs):
                if mask>>i&1:r^=v
            return r
        assert (combine(r['left'],signals)&combine(r['right'],signals))==target^combine(r['correction'],base)
    return r

result=[]
for group in range(3):
    keep=[i for i in range(9) if i//3!=group];base=signals+[old[i] for i in keep];rows=basis(base);ts=[]
    for t in targets:
        v=rem(t,rows)
        if v:ts.append(t);rows=basis([*rows.values(),t])
    assert len(ts)==2
    solutions=[]
    for t in [ts[0],ts[1],ts[0]^ts[1]]:
        r=solve(t,base);r['target']=hex(t);solutions.append(r);print(json.dumps(dict(group=group,**r)),flush=True)
    result.append(dict(group=group,keep=keep,solutions=solutions))
Path(sys.argv[2]).write_text(json.dumps(result,indent=2)+'\n')
