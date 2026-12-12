"""Uncompute measured carries without re-materializing their last nonlinear terms."""
from pathlib import Path
import json,sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'adders'))
from fuse import *
from compact import patch
def patches(s):
 for a in (14053,14141,14302):
  cond=s[a].split()[-1]
  _,u,v,tmp=s[a+1].split()
  _,p,_=s[a+2].split()
  _,c,d=s[a+4].split()
  _,_,m=s[a+7].split()
  assert s[a:a+10]==[f'PUSH_CONDITION if {cond}',f'CCX {u} {v} {tmp}',f'CX {p} {tmp}',f'Z {tmp}',f'CZ {c} {d}',f'CZ {d} {tmp}',f'CX {p} {tmp}',f'HMR {tmp} {m}',f'CZ {u} {v} if {m}','POP_CONDITION']
  assert not any(m in op.split() for op in s[a+10:])
  yield a,a+10,[f'CCZ {u} {v} {d} if {cond}',f'CZ {p} {d} if {cond}',f'CZ {c} {d} if {cond}',f'CZ {u} {v} if {cond}',f'Z {p} if {cond}']
 yield 14607,14613,['CCX q4 q35 q9','X q9']
 starts=[16747,16763,16872,16891,17018,17037,17060,17186,17205,17231,17488,17506,17874,17892]
 for a in starts:
  cond=s[a].split()[-1]
  _,u,v,tmp=s[a+1].split()
  _,p,tmp1=s[a+2].split()
  _,c,d=s[a+4].split()
  _,tmp2,m=s[a+9].split()
  assert tmp==tmp1==tmp2 and len({u,v,tmp,p,c,d})==6
  assert s[a:a+13]==[f'PUSH_CONDITION if {cond}',f'CCX {u} {v} {tmp}',f'CX {p} {tmp}',f'Z {tmp}',f'CZ {c} {d}',f'CZ {d} {tmp}','POP_CONDITION',f'CX {c} {d}',f'CX {p} {tmp} if {cond}',f'HMR {tmp} {m}',f'PUSH_CONDITION if {cond}',f'CZ {u} {v} if {m}','POP_CONDITION']
  assert not any(m in op.split() for op in s[a+13:])
  yield a,a+13,[f'CCZ {u} {v} {d} if {cond}',f'CZ {p} {d} if {cond}',f'CZ {c} {d} if {cond}',f'CX {c} {d}',f'CZ {u} {v} if {cond}',f'Z {p} if {cond}']
def certify(ops,rows,idx,edits):
 left=sym.State();a=c=0;proof=[]
 for l,h,repl in edits:
  l+=idx;h+=idx
  assert ops[a:l]==rows[c:c+l-a]
  left.apply(ops[a:l]); c+=l-a
  right=left.fork()
  left.apply(ops[l:h],True);right.apply(rows[c:c+len(repl)],True)
  assert not left.rot and not right.rot and left.q==right.q and left.sign==right.sign
  assert left.stack==right.stack==[sym.ONE] and len(left.hmr)==len(set(left.hmr))
  diff={k for k in left.bits.keys()|right.bits.keys() if left.bits.get(k,{})!=right.bits.get(k,{})}
  assert not diff.intersection(' '.join(ops[h:]+rows[c+len(repl):]).split())
  proof.append(dict(parent_cut=[l,h],child_cut=[c,c+len(repl)],dead=sorted(diff)))
  a=h;c+=len(repl)
 assert ops[a:]==rows[c:]
 return dict(status="PASS",inputs=sym.N,qubit_mismatches=[],phase_polynomial_nonzero_coefficients=0,windows=proof)
def run():
 path=HERE.parent/'adders'/'shorter.kmb'
 orig=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()
 s=orig[23:];a,b,out=patch(s)
 parent=str(kickmix.Circuit.from_file(str(path))).splitlines()
 assert orig[:23]+s[:a]+out==parent[:23+a+len(out)] and s[12878:]==parent[23+12428:]
 root_check=check(s,parent[23:],11489,12878)
 idx=len(parent)-len(orig)
 ops=parent[23:];rows=ops.copy()
 edits=list(patches(s))
 for l,h,repl in edits[::-1]:
  rows[l+idx:h+idx]=repl
 m=kickmix.Circuit('\n'.join(parent[:23]+rows)+'\n')
 m.to_file('direct36.kmb',format='kmb')
 r=str(kickmix.Circuit.from_file('direct36.kmb')).splitlines()
 assert r==parent[:23]+rows
 st=count('direct36.kmb');st.update(reaction_depth=m.reaction_depth(),windows_early=[l for l,h,o in edits],
  parent=count(str(path)),first_stage=root_check,equivalence=certify(ops,r[23:],idx,edits))
 assert st['mean_paid']==1422.1875
 print(json.dumps(st,indent=2))
if __name__=='__main__':run()
