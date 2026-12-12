"""Fuse adder branches in early36.kmb. All offsets are zero-based native operations."""
from pathlib import Path
import sys
import hashlib
import json
import kickmix
ROOT=next(p for parent in Path(__file__).resolve().parents for p in (parent,parent/'result')
          if (p/'base'/'sym.py').exists() and (p/'projection'/'early36.kmb').exists())
sys.path.insert(0,str(ROOT/'base'))
from expected import count
import sym
EARLY=ROOT/'projection'/'early36.kmb'
def replace1(s):
    assert s[11489]=='HMR q9 b1180' and s[11590]=='CCX q27 q23 q7 if b1181' and s[11967]=='CX q14 q5'
    # Use the short path for both values of b1180. Inject the missing phase,
    # 1+q7+q7*(q9+q27*q23), while its controls are live.
    out=[]
    for t in range(11503,11655):
        if t in (11504,11510,11514,11520,11526,11531,11533,11537,11539,11543,11546,11552,11558,11563,11565,11569,11573,11579,11583,11585,11592,11596,11598,11602):continue
        out.append(s[t].removesuffix(" if b1181"))
        if t==11590:out+=['PUSH_CONDITION if b1180','NEG','Z q7','CZ q7 q9','CCZ q7 q27 q23','POP_CONDITION']
    out+=[s[i] for i in (11861,11916,11923,11945,11952,11959,11965,11966)]
    return 11501,11967,out
def check(s,r,a,b):
    c=b+len(r)-len(s)
    assert s[:a]==r[:a] and s[b:]==r[c:]
    left=sym.State();left.apply(s[:a]);right=left.fork()
    left.apply(s[a:b],True);right.apply(r[a:c],True)
    assert all(len(x.hmr)==len(set(x.hmr)) for x in (left,right))
    qdiff=[i for i in range(36) if left.q[i]!=right.q[i]]
    sdiff=sym.add(left.sign,right.sign)
    bdiff={k for k in left.bits.keys() | right.bits.keys() if left.bits.get(k,{})!=right.bits.get(k,{})}
    live=sorted(bdiff.intersection(' '.join(s[b:]).split()))
    assert not qdiff and not sdiff and not live and left.rot==right.rot and left.stack==right.stack==[sym.ONE]
    return dict(inputs=sym.N,parent_cut=[a,b],child_cut=[a,c],qubit_mismatches=qdiff,phase_polynomial_nonzero_coefficients=len(sdiff),live_bit_mismatches=live,status="PASS")
if __name__=='__main__':
    assert hashlib.sha256(EARLY.read_bytes()).hexdigest()=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
    orig=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()
    s=orig[23:]
    a,b,out=replace1(s)
    r=s[:a]+out+s[b:]
    k=kickmix.Circuit('\n'.join(orig[:23]+r)+'\n')
    k.to_file('fusion_rejected.kmb',format='kmb')
    assert str(kickmix.Circuit.from_file('fusion_rejected.kmb')).splitlines()==orig[:23]+r
    data=count('fusion_rejected.kmb')
    data.update(reaction_depth=k.reaction_depth(),equivalence=check(s,r,11489,b),
                baseline_mean_paid=count(str(EARLY))['mean_paid'],
                parent_sha256=hashlib.sha256(EARLY.read_bytes()).hexdigest(),
                status='NOT_ADOPTED')
    data['delta_paid']=data['mean_paid']-data['baseline_mean_paid']
    assert data['delta_paid']==0.125
    print(json.dumps(data,indent=2))
