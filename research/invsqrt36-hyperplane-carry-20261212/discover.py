"""Discover free sign representations with a specified wire removed.
The measurement cuts and the ripple template are fixed. The sign terms,
the surviving prefix carry, and the delayed correction cut are solved.
Original InvSqrt circuit builder Syed Asad Ali. See NOTICE and LICENSE.txt.
"""
from itertools import combinations
from pathlib import Path
import hashlib
import json
import kickmix
import numpy as np
import sym

PIN='117850570fe31942abee7f8f2287952ee188ab1f0b837caae00d2782a9865613'

def table(rows,xs,cuts):
    # Use all symbolic HMR bits even in the sample search. Only extract coin-
    # independent wire functions. The final all-input check is separate.
    sym.N=len(xs)
    sym.ALL=(1<<len(xs))-1
    sym.ONE=sym.scalar(sym.ALL)
    state=sym.State()
    state.q=[sym.scalar(int.from_bytes(np.packbits(xs>>j & 1,bitorder='little'),'little'))
             for j in range(22)]+[{} for _ in range(14)]
    out={}
    last=0
    for i in sorted(cuts):
        state.apply(rows[last:i])
        q=[x.get(frozenset(),0) for x in state.q]
        assert all(x==sym.scalar(z) for x,z in zip(state.q,q))
        out[i]=q
        last=i
    return out

class SignSpace:
    def __init__(self,q,exclude=()):
        active=[j for j,v in enumerate(q) if v and j not in exclude]
        self.terms=[()]+[(i,) for i in active]+list(combinations(active,2))
        self.basis={}
        for i,term in enumerate(self.terms):
            col=sym.ALL
            for j in term:
                col&=q[j]
            v,c=self.reduce(col)
            if v:
                self.basis[v.bit_length()]=v,c^(1<<i)
    def reduce(self,v):
        c=0
        while v and v.bit_length() in self.basis:
            a,b=self.basis[v.bit_length()]
            v^=a
            c^=b
        return v,c
    def query(self,v):
        r,c=self.reduce(v)
        return dict(rank=len(self.basis),augmented_rank=len(self.basis)+int(bool(r)),
                    terms=None if r else [t for j,t in enumerate(self.terms) if c>>j&1])

def search(path='small.kmb',seed=515):
    assert hashlib.sha256(Path(path).read_bytes()).hexdigest()==PIN
    rows=str(kickmix.Circuit.from_file(str(path))).splitlines()[23:]
    xs=np.unique(np.r_[np.arange(1,4097),np.random.default_rng(seed).integers(1,3133453,size=32768)]).astype(np.uint32)
    delayed=range(19908,19950)
    saved=(sym.N,sym.ALL,sym.ONE)
    states=table(rows,xs,{19554,19692,19753,19767,19863}|set(delayed))
    # Test each possible prefix of the b1613 repair. q8's old content will
    # be unavailable and the carry that occupied it has just been measured.
    first=states[19554]
    release=SignSpace(first,[8]).query(first[8])
    after=SignSpace(states[19692],[8])
    carry={f'q{j}':after.query(first[j]) for j in (14,7,30)}
    # Test the complete nonzero 3-bit coefficient space, not just its generators.
    combinations_rank={}
    for k in range(1,8):
        v=0
        for t,j in enumerate((14,7,30)):
            if k>>t&1:v^=first[j]
        test=after.query(v)
        combinations_rank[str(k)]=test['augmented_rank']
    assert [k for k,v in combinations_rank.items() if v==len(after.basis)]==['1']
    # Test the second retained carry after measuring q30 and restoring q31.
    next_row=states[19863].copy()
    next_row[30]=0
    next_row[31]^=next_row[35]
    next_carry=SignSpace(next_row,[8]).query(states[19767][15])
    # Without the old q8, measure raw q9 instead of q9 xor q8. Remove q9
    # after HMR. Its original successor is zero by 19911. The new arithmetic
    # product written to q8 by gate 19942 becomes available at cut 19943.
    trials={}
    for i in delayed:
        q=states[i].copy()
        q[9]=0
        if 19909<=i<=19914:q[33]^=q[8]  # omit parent CX at 19908 and 19914
        if i<=19942:q[8]=0
        trials[i]=SignSpace(q).query(states[19753][9])
    ok=[i for i,t in trials.items() if t['terms'] is not None]
    # Deterministic tie-break for these Gaussian-elimination representatives.
    # This does not minimize the number of Z/CZ over every possible basis.
    winner=min(ok,key=lambda i:(len(trials[i]['terms']),-i))
    sym.N,sym.ALL,sym.ONE=saved
    return dict(parent_sha256=PIN,seed=seed,panel=len(xs),release_19554=release,
                carry_test_19692=carry,augmented_ranks_by_mask=combinations_rank,next_carry_test=next_carry,delayed_sign=dict(
                    tested_cuts=[min(delayed),max(delayed)],cuts=len(delayed),feasible=ok,
                    last_failure=trials[min(ok)-1],first_success=trials[min(ok)],
                    selected_cut=winner,selected=trials[winner]))

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable Python assertions')
    print(json.dumps(search(),indent=2))
