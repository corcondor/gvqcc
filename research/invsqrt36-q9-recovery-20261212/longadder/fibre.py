"""The four unused lines alone cannot be compressed to three even nonlinearly.

With all other wires unchanged, at least 11 distinguishable normalized basis
states must fit on the unused wires. The lower bound is ceil(log2 11)=4.
Restricting the input to the eleven powers of four already proves the bound.
The argument permits arbitrary reversible encoding inside the four-wire register.
It does not rule out moving information to other wires, using conditionally
clean workspace, or rescheduling the forward and inverse arithmetic jointly.
"""
from long import EARLY,SHA,kickmix,hashlib,json,sym
def run():
    assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
    s=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
    u=16698;v=17912
    tokens=set(' '.join(s[u:v]).split())
    idle=[i for i in range(36) if f'q{i}' not in tokens]
    assert idle==[13,17,28,29]
    state=sym.State();state.apply(s[:u])
    assert all(not m for q in state.q for m in q)
    cases=[]
    for j in range(11):
        x=4**j
        bits=[(q.get(frozenset(),0)>>(x-1))&1 for q in state.q]
        outside=sum(b<<i for i,b in enumerate(bits) if i not in idle)
        label=sum(bits[i]<<k for k,i in enumerate(idle))
        assert outside==10860633981 and label==10-j
        cases.append(dict(x=x,idle_label=label,remaining_wires_in_original_positions=outside))
    return dict(parent=SHA,interval=[u,v],idle_wires_low_to_high=idle,
                distinct_normalized_states=len(cases),capacity_of_three_wires=8,
                minimum_wires_if_other_wires_fixed=4,examples=cases)
if __name__=='__main__':print(json.dumps(run(),indent=2))
