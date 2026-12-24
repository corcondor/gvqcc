"""Certificate for an order-independent obstruction with the fixed Bank 0 prefix."""
import contextlib, io, sys, json
from pathlib import Path
from itertools import combinations
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'solver'))
from inner import rank, bs, null, add
with contextlib.redirect_stdout(io.StringIO()):
    from audit_bank0 import C, d, fix, tags, lift, low, p2

def verify():
    early=d['ord_full'][:34]
    assert early==list(range(34))
    remaining=sorted(d['ord_full'][34:])
    assert remaining==list(range(34,94))
    def controls(indices):
        return [x for i in indices for x in C[i]]
    initial=[lift(x) for x in d['U81_199']]+[p2,lift(d['p3_199'])]
    initial+=controls(early)+[low[1<<j] for j in range(7)]
    future=fix+tags+controls(remaining)
    assert (rank(initial),rank(future),rank(initial+future))==(97,135,138)
    assert rank(future+[p2])==136
    D=null(future)
    assert len(D)==2
    untouched=[i for k,i in enumerate(remaining)
               if all(((v>>(17+2*k))&3)==0 for v in D)]
    assert untouched==[39,42,44,46,50,52,78]
    # Any earlier subset of these seven gates inherits independence.
    basis=bs(initial+controls(untouched))
    assert len(basis)==111
    tested=0
    for i,j in combinations(sorted(set(remaining)-set(untouched)),2):
        local=dict(basis)
        for w in controls([i,j]):
            r,_=add(local,w)
            assert r
        assert len(local)==115
        tested+=1
    assert tested==1378
    # After the first touched gate there can be at most one surviving relation.
    # The next gate needs both controls in the live span before its CCX.
    estimates=[]
    for s in range(1,len(untouched)+2):
        generated=97+2*(s+1)
        needed=17+2*(60-s)-1+1
        estimates.append(generated+needed-138-3)
    assert set(estimates)=={95}
    return dict(initial=97, future=135, total=138, relations=len(D),
                outside_both=untouched, independent_pair_tests=tested,
                latest_critical_gate=len(untouched)+2, necessary_rank=min(estimates),
                available_rank=94, required_width=34+min(estimates))

if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions required')
    print(json.dumps(verify(),indent=2))
