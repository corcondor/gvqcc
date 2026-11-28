"""Serialize and replay the actual 840-bit chart and inverse in KickMix."""
from pathlib import Path
import json
import numpy as np
import kickmix as km
from verify_sparse_chart import edges,act,polynomial,encode

def main():
    out=[]
    rng=np.random.default_rng(20261129)
    for cubic in (False,True):
        e=edges(cubic)
        circs=[]
        for label,ee in [('forward',e),('inverse',e[::-1])]:
            b=km.CircuitBuilder()
            b.set_max_qubits(840)
            q=list(b.create_quantum_register(840,'S'))
            for a,c in ee:b.cx(q[a],q[c])
            cc=b.finish_circuit()
            fn=f'chart_{int(cubic)}_{label}.kmb'
            cc.to_file(fn,format='kmb')
            circs.append(km.Circuit.from_file(fn,format='kmb'))
        d=len(polynomial(cubic))-1
        vals=[0]+[1<<j for j in range(840)]+[encode(polynomial(cubic),j) for j in range(12*d)]
        vals += [sum(int(z)<<i for i,z in enumerate(rng.integers(0,2,840))) for _ in range(256)]
        q=km.array([km.q(i) for i in range(840)])
        for i in range(0,len(vals),64):
            v=vals[i:i+64]
            x=np.array([[(s>>j)&1 for j in range(840)] for s in v],dtype=bool).T.copy()
            w=[act(s,e) for s in v]
            y=np.array([[(s>>j)&1 for j in range(840)] for s in w],dtype=bool).T.copy()
            sim=km.Simulator(batch_size=len(v),seed=17+i,debug_print=False)
            sim.use_same_registers_as(circs[0])
            sim.write_across_shots(q,x)
            sim.do(circs[0])
            assert np.array_equal(sim.read_across_shots(q),y)
            sim.do(circs[1])
            assert np.array_equal(sim.read_across_shots(q),x)
            assert not sim.read_phase_flipped_across_shots().any()
        out.append(dict(degree=d,shots=len(vals),CX=len(e),Q=840,errors=0))
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
