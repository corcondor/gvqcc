"""Rebuild the accepted 95-pair seed directly from its shuffle index."""
import reorder as m
from reorder import *
from check513 import inspect
D=json.loads((SCR/f'bank{BANK}.json').read_text())
m.sd=D['sd']
cdef,all_gates=m.spaces(m.sd)
for m.sh in range(D['sh']+1):
    BW={};gates=[]
    if not m.fill(cdef,BW,gates,36):continue
    if not m.fill(all_gates,BW,gates,95):continue
    if m.sh==D['sh']:
        obj=m.specialize(gates,BW)
        assert obj and json.loads(json.dumps(obj))==D
        m.verify(obj)
        print(json.dumps(inspect(D)))
        break
else:
    raise ValueError('missing accepted shuffle')
