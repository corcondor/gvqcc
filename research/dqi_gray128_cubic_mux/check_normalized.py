"""Normalized exact 7-wire charts from the six physical Gray128 intervals.
Local physical instruction-by-instruction comparison was also performed in the
conversation artifact. This standalone SDK test reproduces the chart semantics.
"""
import json
import numpy as np
import kickmix as km
from pathlib import Path
DATA=[
(398054927,398055041,[[4,2,64],[4,75,23],[97,39,20],[26,115,120],[107,95,59],[22,44,47],[81,67,37],[83,94,114]],[1,2,94,8,16,114,83],[48,130,48,68,8,0,9,0]),
(398217143,398217257,[[8,2,64],[8,71,30],[100,46,24],[19,118,113],[103,95,55],[26,41,47],[84,70,44],[86,91,114]],[1,2,4,91,16,114,86],[48,48,8,9,130,68,0,0]),
(398373670,398373784,[[8,64,2],[8,102,92],[7,77,24],[112,87,51],[103,126,117],[88,41,109],[22,70,13],[86,122,83]],[83,86,4,122,16,32,64],[48,48,8,9,130,68,0,0]),
(398531255,398531369,[[16,2,4],[16,39,27],[69,83,24],[42,79,108],[103,63,107],[26,112,115],[13,7,81],[15,62,78]],[1,2,15,8,62,32,78],[48,48,8,9,130,68,0,0]),
(398692278,398692392,[[1,4,2],[1,78,85],[98,101,17],[28,118,58],[110,95,124],[21,41,109],[82,70,97],[86,31,54]],[31,86,4,8,16,54,64],[48,48,8,9,130,68,0,0]),
(398854664,398854778,[[2,16,1],[2,57,90],[13,30,66],[112,93,101],[61,123,124],[82,38,62],[73,25,14],[89,115,85]],[89,115,85,8,16,32,64],[48,48,8,9,130,68,0,0])]
COLORS=[[0,1,2,4],[3,5,6,7]]
def frame(rows):
    rows=list(rows);p={}
    def add(x):
        while x:
            k=x.bit_length()-1
            if k in p:x^=p[k]
            else:p[k]=x;return True
        return False
    assert all(add(x) for x in rows)
    for i in range(7):
        if add(1<<i):rows.append(1<<i)
    assert len(rows)==7
    ops=[]
    for i in range(7):
        j=next(j for j in range(i,7) if rows[j]>>i&1)
        if i!=j:rows[i],rows[j]=rows[j],rows[i];ops.append((1,i,j))
        for j in range(7):
            if j!=i and rows[j]>>i&1:rows[j]^=rows[i];ops.append((0,i,j))
    assert rows==[1<<i for i in range(7)]
    return ops[::-1]
def build(triples,aff,new):
    cb=km.CircuitBuilder();cb.set_max_qubits(7)
    q=list(cb.create_quantum_register(7,'Q'));b=list(cb.create_classical_register(9,'B'));s=b[8]
    fs=[frame(t) for t in triples]
    def apply(ops,guard=None):
        if guard is not None:cb.push_condition(guard)
        for op,a,c in ops:
            if op:cb.swap(q[a],q[c])
            else:cb.cx(q[a],q[c])
        if guard is not None:cb.pop_condition()
    if not new:
        for i,f in enumerate(fs):
            cb.push_condition(b[i]);apply(f);cb.ccz(q[0],q[1],q[2]);apply(f[::-1]);cb.pop_condition()
    else:
        for col in COLORS:
            cb.bit_store(s,False)
            for i in col:cb.bit_store(s,True,control=b[i]);apply(fs[i],b[i])
            cb.push_condition(s);cb.ccz(q[0],q[1],q[2]);cb.pop_condition()
            for i in col[::-1]:apply(fs[i][::-1],b[i])
            cb.bit_store(s,False)
    apply(frame(aff))
    return cb.finish_circuit()
if __name__=='__main__':
    receipt=[]
    x=((np.arange(128)[None,:]>>np.arange(7)[:,None])&1).astype(bool)
    for k,(lo,hi,triples,aff,masks) in enumerate(DATA):
        assert all(sum((m>>i)&1 for i in col)<=1 for m in masks for col in COLORS)
        cs=[]
        for name,new in [('old',False),('new',True)]:
            c=build(triples,aff,new);fn=f'{name}{k}.kmb';c.to_file(fn,format='kmb');cs.append(km.Circuit.from_file(fn))
        assert [int(c.operation_statistics().num_toffoli_like) for c in cs]==[8,2]
        totals=[0,0]
        for m in masks*4:
            y=np.repeat(((m>>np.arange(9))&1)[:,None],128,axis=1).astype(bool);results=[]
            for j,c in enumerate(cs):
                sim=km.Simulator(batch_size=128,seed=20261129,debug_print=False,counting_operations=True)
                sim.use_same_registers_as(c);sim.write_across_shots('Q',x);sim.write_across_shots('B',y);sim.do(c)
                p=int(sim.operation_statistics().num_toffoli_like);totals[j]+=p
                results.append((sim.read_across_shots('Q'),sim.read_across_shots('B'),sim.read_phase_flipped_across_shots(),p))
            assert all(np.array_equal(a,b) for a,b in zip(*results))
        receipt.append(dict(lo=lo,hi=hi,shots=4096,static_old=8,static_new=2,executed_old=totals[0],executed_new=totals[1],mismatches=0))
    Path('receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt,indent=2))
