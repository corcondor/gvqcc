"""Endpoint-only lower bound on the two consecutive additions in early36."""
import sys, json
from itertools import combinations
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'space'))
from transport import X, SHA, s, n, sym, insert, reduce


def snapshot(t):
    X.apply(s[X.clock:t])
    assert not any(any(v) for v in X.q)
    return [v.get(frozenset(),0) for v in X.q]


def run():
    x=snapshot(9313)
    y=snapshot(9561)
    B={}
    insert(sym.ALL,B)
    inputs=[i for i,z in enumerate(x) if insert(z,B) is None]
    rank_X=len(B)
    outputs=[i for i,z in enumerate(y) if insert(z,B) is None]
    assert (rank_X,len(B))==(33,42)
    assert outputs==[0,2,3,4,19,22,25,31,32]
    granted=[25,31]
    U=[sym.ALL]+[x[i] for i in inputs]+[y[i] for i in granted]
    rest=[i for i in outputs if i not in granted]
    D={}
    for w in U:
        assert insert(w,D) is None
    for a,b in combinations(U[1:],2):
        insert(a&b,D)
    D2=len(D)
    A=D.copy()
    for j in rest:
        assert insert(y[j],A) is None
    H=D.copy()
    for z in U:
        assert insert(y[22]&z,H) is None
    for a,b,c in combinations(U[1:],3):
        insert(a&b&c,D)
    rank3=len(D)
    assert not reduce(y[22],D)[0]
    for j in rest:
        if j!=22:
            assert insert(y[j],D) is None
    return dict(sha256=SHA,interval=[9313,9561],sample=n,input_basis=inputs,
                output_basis_mod_X=outputs,dim_X=rank_X,dim_X_plus_Y=len(B),
                granted=granted,dim_U=len(U),dim_D2=D2,dim_D2_plus_Y=len(A),
                dim_D2_plus_y22_U=len(H),kernel_dimension=len(U)+D2-len(H),
                dim_D3=rank3,dim_D3_plus_Y=len(D),sole_cubic_direction=22,
                hidden_directions_at_least=2,data_products_at_least=11)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
