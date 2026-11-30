"""Affine-product CEGAR using CryptoMiniSat's native XOR constraints."""
import sys, time, os
from pathlib import Path
from search_reversible import basis, reduce


def factor_exchange_xor(I,W,lost,rows,seconds):
    vendor=Path(__file__).resolve().parent/'artifacts/solver_vendor'
    if vendor.exists():sys.path.insert(0,str(vendor))
    from pycryptosat import Solver
    started=time.monotonic();ones=(1<<rows)-1
    ib=list(basis([v^(ones if v&1 else 0) for v in I]).values());wb=list(W.values());n=len(ib);m=len(wb)
    aa=list(range(1,n+1));bb=list(range(n+1,2*n+1));cc=list(range(2*n+1,2*n+m+1));nextvar=2*n+m+1
    solver=Solver(threads=1);solver.add_clause(aa);solver.add_clause(bb);checked=set();rounds=0;history=[]
    def constrain(row):
        nonlocal nextvar
        a,b,p=nextvar,nextvar+1,nextvar+2;nextvar+=3
        solver.add_xor_clause([a]+[x for x,v in zip(aa,ib) if (v>>row)&1],False)
        solver.add_xor_clause([b]+[x for x,v in zip(bb,ib) if (v>>row)&1],False)
        solver.add_clause([-a,-b,p]);solver.add_clause([a,-p]);solver.add_clause([b,-p])
        solver.add_xor_clause([p]+[x for x,v in zip(cc,wb) if (v>>row)&1],bool((lost>>row)&1));checked.add(row)
    initial_rows=rows if os.environ.get('CHEM3260_XOR_ALL_ROWS')=='1' else min(rows,48)
    for row in range(initial_rows):constrain(row)
    while time.monotonic()-started<seconds:
        sat,model=solver.solve(time_limit=max(.001,seconds-(time.monotonic()-started)));rounds+=1
        history.append(dict(round=rounds,constraints=len(checked),status='unknown' if sat is None else 'sat' if sat else 'unsat'))
        if sat is not True:return dict(status='unknown' if sat is None else 'unsat',rounds=rounds,constraints=len(checked),seconds=time.monotonic()-started,history=history,backend='CryptoMiniSat')
        def value(ids,vs):
            out=0
            for x,v in zip(ids,vs):
                if model[x]:out^=v
            return out
        a,b,c=value(aa,ib),value(bb,ib),value(cc,wb);bad=(a&b)^lost^c
        if not bad:
            assert not reduce(a,basis(I)) and not reduce(b,basis(I))
            return dict(status='exact',a=hex(a),b=hex(b),rounds=rounds,constraints=len(checked),seconds=time.monotonic()-started,history=history,backend='CryptoMiniSat')
        count=0
        while bad and count<48:
            bit=bad&-bad;row=bit.bit_length()-1;assert row not in checked;constrain(row);bad^=bit;count+=1
    return dict(status='timeout',rounds=rounds,constraints=len(checked),seconds=time.monotonic()-started,history=history,backend='CryptoMiniSat')
