"""Check the exact cared words at entry, coefficient witnesses and all HMR signs.
Derivative of Syed Asad Ali's circuit. See NOTICE."""
from sym import State,ALL
import kickmix,json,contextlib,io
from pathlib import Path
from build import decode
from native_kmb import NativeKMB
from forest import Y,solve_tree,add,solve,vec
tape=str(kickmix.Circuit.from_file('start.kmb')).splitlines()
W=list(range(15,22))+[30,35]
q=State()
q.apply(tape[23:12894])
assert all(not q.q[j] for j in [22,27,34])
assert all(not m for j in W for m in q.q[j])
cells=[ALL]
for j in W:
 a=q.q[j].get(frozenset(),0)
 cells=[x&~a for x in cells]+[x&a for x in cells]
assert [i for i,v in enumerate(cells) if v]==Y and len(Y)==191
assert len({i%256 for i in Y})==191
for line in tape[12894:20427]:
 op,*args=line.split()
 if op in ('X','CX','CCX','HMR','SWAP','CSWAP'):
  w=[int(x[1:]) for x in args if x.startswith('q')]
  assert 35 not in w and (30 not in w or op=="CX" and w[0]==30)
f,Q=json.loads(Path('solution.json').read_text())
rank,x,K=solve_tree(f)
coef=sum(t<<(37*i)for i,t in enumerate(Q))
B={}
for i,t in enumerate(K):add(B,t,1<<i)
assert solve(B,coef^x)!=None
k=NativeKMB.read('start.kmb');m=k.header[2]
dec,end=decode(f,Q,2797,m)
comp=NativeKMB.read('forest.kmb')
# Use exact KMB op sequences and their textual counterparts.
i=next(i for i in range(12871,len(comp.ops)-len(dec)) if comp.ops[i:i+len(dec)]==dec)
assert comp.ops[i+len(dec):]==k.ops[20404:]
assert 'HMR q35 b2146' == str(kickmix.Circuit.from_file('forest.kmb')).splitlines()[12894]
before=q.q.copy()
q.apply(['HMR q35 b2146'],True)
q.apply(str(kickmix.Circuit.from_file('forest.kmb')).splitlines()[i+23:i+23+len(dec)],True)
assert not q.sign and q.q==before and len(set(q.hmr))==len(q.hmr)
print('All 3133452 legal inputs. 191 exact words. Rank',rank,'nullity',len(K),'decoder paid',sum(o.raw==49 for o in dec),'all local measurement signs cancel.')
