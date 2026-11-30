"""Exact Boolean-polynomial proof of the extracted physical AND/phase core.

Every measured helper receives a fresh symbolic measurement bit. This checks
the actual 55 gate operands; it does not prove the preceding coordinate map.
"""
import json,sys
from pathlib import Path

def add(a,b):return a^b
def product(a,b):
    c=set()
    for x in a:
        for y in b:
            z=x|y
            if z in c:c.remove(z)
            else:c.add(z)
    return c

def main():
    src,out=map(Path,sys.argv[1:]);data=json.loads(src.read_text())
    gates=[g for g in data['gates'] if 465217473<=g['index']<465217528]
    assert len(gates)==55
    chain=[g for g in gates if g['opcode']==49];phasegate=[g for g in gates if g['opcode']==48]
    assert len(chain)==10 and len(phasegate)==1
    helper=[g['t'] for g in chain]
    inputs=[chain[0]['a'],chain[0]['b']]+[g['b'] for g in chain[1:]]+[phasegate[0]['b']]
    parity=phasegate[0]['t'];assert len(set(inputs+[parity]+helper))==23
    quantum={w:{1<<i} for i,w in enumerate(inputs+[parity])}
    initial={w:v.copy() for w,v in quantum.items()};quantum.update({w:set() for w in helper})
    classical={};phase=set();coin=13;measurements=0
    for g in gates:
        op=g['opcode']
        if op==17:quantum[g['a']]^={0}
        elif op==49:quantum[g['t']]^=product(quantum[g['a']],quantum[g['b']])
        elif op==48:phase^=product(product(quantum[g['a']],quantum[g['b']]),quantum[g['t']])
        elif op==80:
            m={1<<coin};coin+=1;measurements+=1
            phase^=product(m,quantum[g['a']]);quantum[g['a']]=set();classical[g['bit']]=m
        elif op==160:phase^=product(classical[g['cond']],product(quantum[g['a']],quantum[g['b']]))
        else:raise AssertionError(g)
    expected=initial[parity].copy()
    for w in inputs:expected=product(expected,initial[w]^{0})
    assert phase==expected
    assert all(quantum[w]==p for w,p in initial.items())
    assert all(not quantum[w] for w in helper)
    assert all(not (term>>13) for term in phase)
    result=dict(raw_sha256=data['raw_sha256'],start=465217473,end=465217528,
        gates=55,CCX=10,CCZ=1,HMR=10,locator_wires=inputs,parity_wire=parity,helper_wires=helper,
        precondition='The ten helper qubits are zero; enclosing scopes are active and already latched. If inactive, the entire core is skipped.',
        phase='parity * product(1 + locator_bit[i], i=0..11) over GF(2)',
        proof='Exact algebraic normal form with 13 independent data bits and 10 independent HMR coins.',
        all_data_restored=True,all_helpers_zero=True,all_measurement_terms_cancel=True,
        phase_monomials=len(phase),formal_lean_proof=False,full_coordinate_preparation_proved=False)
    out.write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))

if __name__=='__main__':main()
