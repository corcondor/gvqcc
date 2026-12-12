"""Symbolic bridge between real KMB cuts and the local lower bounds.
Original InvSqrt builder Syed Asad Ali. See NOTICE. All indices are zero-based.
"""
import json
import numpy as np
from sym import State, ONE, ALL, N, add, mul
from build import text, compile_switch
from solver import rank

def val(poly):
    assert not any(poly)
    return poly.get(frozenset(),0)

def witness(wires, targets):
    # A separating finite restriction rules out a universal quadratic, exactly.
    subset = np.unique(np.r_[np.arange(4096),np.random.default_rng(776).integers(N,size=32768)])
    def panel(v):
        packed=np.frombuffer(v.to_bytes((N+7)//8,'little'),np.uint8)
        return int.from_bytes(np.packbits(np.unpackbits(packed,bitorder='little')[subset],bitorder='little'),'little')
    data = list(map(panel, wires+[ALL]))
    cols = [x & y for i,x in enumerate(data) for y in data[:i+1]]
    base = rank(cols)
    ts = list(map(panel,targets))
    return dict(panel=len(subset), quadratic_rank=base, union_rank=rank(cols+ts),
                marginal_ranks=[rank(cols+[v])-base for v in ts])

def main():
    r=text('small.kmb')[23:]
    z=text('tree36.kmb')[23:]
    assert z == r[:8225]+compile_switch()+r[8239:15787]+[v+' if b1385' for v in r[15788:15794]]+r[15795:16070]+r[16071:]
    state=State()
    state.apply(r[:8225])
    assert state.stack==[ONE]
    q=list(map(val,state.q))
    assert q[15]==0
    a=q[13]&q[1]
    f0=a&q[17]
    f1=a&(q[14]^q[28]^q[17])
    out={'x_domain':N,'switch':witness(q,[f0,f1,f0^f1])}
    assert out['switch']['marginal_ranks']==[1,1,1]
    # B522 is dead after the branch. All other state is restored exactly.
    u,v=state.fork(),state.fork()
    u.apply(r[8225:8239],True)
    v.apply(compile_switch(),True)
    assert u.q==v.q==state.q and u.sign==v.sign
    assert all(u.bits[b]==v.bits[b] for b in u.bits if b!='b522')
    assert all('b522' not in line.split() for line in r[8239:])
    assert not u.rot and not v.rot
    # Check independent measurement support for the 2 selectors.
    s,t=state.bits['b519'],state.bits['b522']
    assert all(len(h)==1 and w==ALL for h,w in list(s.items())+list(t.items()))
    assert s and t and s!=t
    for k in set(s)|set(t):
        (name,clock),=k
        assert r[clock-1].startswith('HMR ') and ' if ' not in r[clock-1]
        assert sum((x.startswith('PUSH_CONDITION'))-(x=='POP_CONDITION') for x in r[:clock-1])==0
    out['switch']['selector_coin_counts']=[len(s),len(t)]
    assert u.sign==add(mul(s,{frozenset():f1}),mul(t,{frozenset():f0}))
    state.apply(r[8225:15786])
    assert r[15786]=='HMR q30 b1385'
    B=val(state.q[30])
    state.apply(r[15786:15787])
    live=list(map(val,state.q))
    immediate=0
    for line in r[15788:15794]:
        y=ALL
        for w in line.split()[1:]:
            y &= live[int(w[1:])]
        immediate ^= y
    residual=B^immediate
    # Prefix ran with polynomial variables for each measurement, not random tapes.
    state.apply(r[15787:16070])
    assert not state.q[9]
    assert r[16070:16073]==['CZ q11 q9 if b1385','CCX q20 q24 q9','CZ q11 q9 if b1385']
    state.apply(r[16070:16072])
    later=val(state.q[9])&val(state.q[11])
    assert residual==later
    out['postpone']=witness(live,[B,later])
    out['postpone'].update(nonzero_delta=residual.bit_count(),after_extension=witness(live,[B^later])['marginal_ranks'])
    assert out['postpone']['marginal_ranks']==[1,1] and out['postpone']['after_extension']==[0]
    # Five-variable illustration at a different cut. Confirm the local full cube.
    m=State()
    m.apply(r[:15984])
    f=val(m.q[23])
    X=[val(m.q[i]) for i in (6,5,10,24,26)]
    assert f==(ALL^X[0])&(ALL^X[1])&(ALL^X[2])&(ALL^X[3])&X[4]
    vals=[ALL]
    for y in X:
        vals=[x&z for x in vals for z in (y,ALL^y)]
    assert all(vals)
    out['five_body']={'words':len(vals),'min_multiplicity':min(x.bit_count() for x in vals),'support':f.bit_count()}
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    main()
