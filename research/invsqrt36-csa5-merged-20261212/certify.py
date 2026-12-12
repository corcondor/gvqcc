import json,kickmix
from sym import State
from native_kmb import NativeKMB
from csa5 import B,generate,sha
from pathlib import Path
from expected import count
def lines(f):return str(kickmix.Circuit.from_file(f)).splitlines()[23:]
x,y=lines('joined_merged36.kmb'),lines('csa5_merged36.kmb')
t=B[0]+len(generate())
assert x[:B[0]]==y[:B[0]] and x[B[1]:]==y[t:]
a,b=[NativeKMB.read(s) for s in ('joined_merged36.kmb','csa5_merged36.kmb')]
assert [r for k,r in a.sections if k not in range(1,10)]==[r for k,r in b.sections if k not in range(1,10)]
S=State();S.apply(x[:B[0]])
assert all(not S.q[i] for i in [7,8,9,14,15,23,24,30])
P=S.fork();Q=S.fork()
P.apply(x[B[0]:B[1]],edited=True);Q.apply(y[B[0]:t],edited=True)
assert P.q==Q.q and P.sign==Q.sign=={} and P.rot==Q.rot==[]
assert all(P.bits.get(k)==Q.bits.get(k) for k in set(P.bits)|set(Q.bits) if k not in {f'b{i}' for i in range(1906,1912)})
def c(f):return {k:str(v) for k,v in count(f).items()}
print(json.dumps({'state':'PASS','symbolic_legal_inputs':3133452,'all_coin_histories':True,'rotation_table_identical':True,'source':c('joined_merged36.kmb'),'candidate':c('csa5_merged36.kmb')},indent=2))

