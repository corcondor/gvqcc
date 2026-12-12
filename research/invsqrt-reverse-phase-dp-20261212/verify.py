"""Exhaustive verification in turns mod 2^128 plus an independent native replay."""
import json
from pathlib import Path
from fractions import Fraction
import numpy as np
import kickmix as km
from kmb import read
from cost import cost

edges=[(0,2),(0,3),(1,2),(1,3)]

def verify(path):
    h,g,r=read(Path(path).read_bytes())
    n=sum(1 for row in r if row[0]==80)
    assert set(row[2] for row in r if row[0]==80)==set(range(n))
    assert sum(row[0]==19 for row in r)==5
    paid=0
    executions=0
    for x in range(32):
        for tape in range(1<<n):
            q=x
            b=0
            stack=[True]
            turns=0
            measured=set()
            for o,w,m,c,a in r:
                code=o&127
                enabled=stack[-1] and (c is None or b>>c&1)
                if code==1:
                    if c is None:
                        stack.pop()
                    else:
                        stack.append(enabled)
                    continue
                if not enabled:
                    continue
                paid+=int(code in (48,49,50))
                if code==66:
                    b^=1<<m
                elif code==80:
                    assert m not in measured
                    measured.add(m)
                    coin=tape>>m&1
                    b=(b&~(1<<m))|(coin<<m)
                    turns+=(coin&(q>>w[0]))<<127
                    q&=~(1<<w[0])
                elif code in (33,49):
                    if all(q>>i&1 for i in w[:-1]):
                        q^=1<<w[-1]
                elif code in (16,32,48):
                    if all(q>>i&1 for i in w):
                        turns+=1<<127
                elif code==19:
                    if q>>w[0]&1:
                        turns+=int.from_bytes(a,'little')
                else:
                    raise ValueError(code)
            flag=(x&1)&((x>>1)^(x>>2))&((x>>3)^(x>>4))
            assert q==x and len(measured)==n and stack==[True]
            desired = (flag<<119) + sum(((x&1)&(x>>(i+1))&(x>>(j+1))) << (123-b)
                                       for b,(i,j) in enumerate(edges))
            assert turns%(1<<128)==desired
            executions+=1
    C=cost(r)
    assert Fraction(paid,executions)==Fraction(C["paid"])
    return dict(total_paid=C["paid"],measurement_bits=n,
                width=h[2],op_count=len(r),general_angles=5,exact_cases=executions)

def run(name):
    c=km.Circuit.from_file(name)
    n=32768
    xs=np.arange(n)%32
    tape=((xs[None,:]>>np.arange(5)[:,None])&1).astype(bool)
    sim=km.Simulator(batch_size=n,seed=20261212,debug_print=False,counting_operations=True)
    sim.write_across_shots(c.register_data['x'],tape)
    sim.do(c)
    assert np.array_equal(sim.read_across_shots(c.register_data['x']),tape)
    assert not sim.read_across_shots(km.array([km.q(i) for i in range(5,c.num_qubits)])).any()
    for i in range(n):
        a,b,c1,d,e=map(int,tape[:,i])
        values=(a*b*d,a*b*e,a*c1*d,a*c1*e)
        desired=Fraction(sum(v<<(4-j) for j,v in enumerate(values))+(sum(values)%2),256)
        assert (sim.read_shot_phase(i)-desired)%2==0
    st=sim.operation_statistics()
    assert st.num_z_pow(min_clifford_hierarchy_level=4)==5*n
    return dict(shots=n,mean_paid=st.num_toffoli_like/n,output_errors=0,
                phase_errors=0,rotations=5,reaction_depth=c.reaction_depth())


if __name__=='__main__':
    report={}
    for file in ['example_keep.kmb','phase9.kmb','phase8.kmb','phase7.kmb']:
        report[file]=dict(exact=verify(file),native=run(file))
    print(json.dumps(report,indent=2))
