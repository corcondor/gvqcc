"""Generate a checkable row bitset certificate from the selected raw bank and gate recipe."""
from pathlib import Path
import argparse,json,sys
import numpy as np

def build(a):
    sys.path.insert(0,str(a.verifier))
    from verify_native_extended import parse,targets,initial
    old=np.load(a.family/'submission.npz')['angle_words'];new=np.load(a.candidate/'submission.npz')['angle_words']
    rec=json.load(open(a.candidate/'triple.json'));bank=rec['bank'];c=parse(a.family/f'angle_k_{bank}.kmb');n=len(old);m=(1<<n)-1
    sites={spec['index']:spec for spec in rec['sites']};D=[]
    for direction in (0,1):
        st=initial(c,targets(old)[bank+direction],n);et=initial(c,targets(new)[bank+direction],n);traces={}
        def lin(tag):
            v=0
            while tag:
                b=tag&-tag;tag^=b;j=b.bit_length()-1;v^=m if j==128 else et[j]
            return v
        for i,(op,q,_,_) in enumerate(c['ops']):
            if op==49:
                a0,b0,t=q;v=st[a0]&st[b0];u=et[a0]&et[b0]
                if i in sites:
                    s=sites[i]
                    u=((et[a0]^lin(s['da']))&(et[b0]^lin(s['db'])))^lin(s['aff'])
                    traces[i]=u^v
                elif u!=v:raise ValueError(('other paid site changes',i))
                st[t]^=v;et[t]^=u
            else:
                for d in [st,et]:
                    if op==17:d[q[0]]^=m
                    elif op==33:d[q[1]]^=d[q[0]]
                    elif op==34:d[q[0]],d[q[1]]=d[q[1]],d[q[0]]
                    elif op==80:d[q[0]]=0
        D.append([traces[s['index']]for s in rec['sites']])
    if len(rec['rows'])!=1:raise ValueError('emitter supports one-row output instances')
    row=rec['rows'][0]; d=rec['deltas'][0];g=rec['group'];dirs=rec['directions']
    outside=m^(((1<<127)-1)<<(76+127*g))
    print('physical delta populations',[[v.bit_count()for v in u]for u in D], 'common off-group', (D[0][0]&outside).bit_count())
    buf='''import Std

namespace C44.PhysicalTriple

/-- Bit i is the observed activation difference at legal address i, including
    the affine correction to the dirty target. The source and patched bank
    are executed in lockstep on their actual forward and reverse endpoints. -/
'''
    for orient,tr in zip(('forward','reverse'),D):
        for j,v in enumerate(tr):buf+=f'def {orient}{j} : Nat := {hex(v)}\n'
    buf+='\n'
    for j,value in enumerate(dirs):buf+=f'def dir{j} : Nat := {hex(value)}\n'
    buf+=f'''def expected : Nat := {hex(d)}
def outside : Nat := ((1 <<< 1219) - 1) ^^^ (((1 <<< 127) - 1) <<< (76+127*{g}))

def output (a b c j : Nat) : Nat :=
  (if dir0.testBit j then a else 0) ^^^
  (if dir1.testBit j then b else 0) ^^^
  (if dir2.testBit j then c else 0)

def exactAtEveryBit (a b c : Nat) : Bool :=
  (List.range 35).all (fun j => output a b c j == (if expected.testBit j then 1 <<< {row} else 0))

theorem directions_cancel : dir0 ^^^ dir1 ^^^ dir2 = 0 := by decide +kernel

theorem actual_forward : exactAtEveryBit forward0 forward1 forward2 = true := by decide +kernel
theorem actual_reverse : exactAtEveryBit reverse0 reverse1 reverse2 = true := by decide +kernel

theorem actual_off_group :
    (forward0 &&& outside) = (forward1 &&& outside) ∧
    (forward0 &&& outside) = (forward2 &&& outside) ∧
    (forward0 &&& outside) ≠ 0 := by decide +kernel

set_option maxRecDepth 8192 in
theorem exact_nonlocal_count :
    ((List.range 1219).filter (fun i => (forward0 &&& outside).testBit i)).length =
      {rec['canceled_outside']} := by decide +kernel

end C44.PhysicalTriple

#print axioms C44.PhysicalTriple.directions_cancel
#print axioms C44.PhysicalTriple.actual_forward
#print axioms C44.PhysicalTriple.actual_reverse
#print axioms C44.PhysicalTriple.actual_off_group
#print axioms C44.PhysicalTriple.exact_nonlocal_count
'''
    a.out.write_text(buf)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for v in ('family','candidate','verifier','out'):p.add_argument('--'+v,type=Path,required=True)
    build(p.parse_args())
