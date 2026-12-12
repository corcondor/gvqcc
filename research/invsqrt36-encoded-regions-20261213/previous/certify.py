"""Cross-check the reloaded parent and child circuits on every input, symbolically in the measurement coins."""
import sys,json,hashlib
from pathlib import Path
import kickmix
sys.path.insert(0,'base')
import sym
def read(p):
    h=hashlib.sha256(Path(p).read_bytes()).hexdigest()
    raw=str(kickmix.Circuit.from_file(p)).splitlines()
    return h,raw[:23],raw[23:]
def compare(parent,child):
    h,reg,s=read(parent);j,reg1,r=read(child)
    assert h=='49fbf8fb859e21785396a6254db08e4d718f64308341d3b1b56453eda89bdee2'
    a,b=map(int,sys.argv[2:4])
    c=b+len(r)-len(s)
    assert reg==reg1 and s[:a]==r[:a] and s[b:]==r[c:]
    left=sym.State();left.apply(s[:a]);right=left.fork()
    left.apply(s[a:b],True);right.apply(r[a:c],True)
    for x in (left,right):assert len(x.hmr)==len(set(x.hmr))
    qdiff=[i for i in range(36) if left.q[i]!=right.q[i]]
    sdiff=sym.add(left.sign,right.sign)
    bdiff={k for k in left.bits.keys() | right.bits.keys() if left.bits.get(k,{})!=right.bits.get(k,{})}
    live=sorted(bdiff.intersection(' '.join(s[b:]).split()))
    d=dict(parent_sha256=h,circuit_sha256=j,inputs=sym.N,parent_cut=[a,b],child_cut=[a,c],
           prefix_suffix_and_registers_identical=True,
           parent_distinct_HMR=len(left.hmr),child_distinct_HMR=len(right.hmr),
           qubit_mismatches=qdiff,sign_polynomial_nonzero_coefficients=len(sdiff),
           matched_edited_Z_POW=len(left.rot),rotation_sequence_and_masks_equal=left.rot==right.rot,
           live_bit_mismatches=live,dead_bits_changed=len(bdiff),condition_stack_equal=left.stack==right.stack==[sym.ONE],
           method="All inputs bit-parallel. Independent Boolean coins for each HMR within each circuit, paired by destination in the changed interval. Exact Boolean ANF. Common prefix and suffix.")
    if qdiff or sdiff or left.rot!=right.rot or live or left.stack!=right.stack:
        print(d);print(list(sdiff)[:6]);raise AssertionError('inequivalent')
    d['status']='PASS'
    return d
if __name__=='__main__':print(json.dumps(compare('early36.kmb',sys.argv[1] if len(sys.argv)>1 else 'bridge_pair36.kmb'),indent=2))
