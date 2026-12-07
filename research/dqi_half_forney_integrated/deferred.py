"""Deferred projective normalization, derived from pinned #655 (Apache-2.0).
Original Syed Asad Ali and all upstream credits retained. Research only.
The 12-bit scale remains live from the forward transform until its inverse.
No fixed-profile extension or raw-S DQI claim.
"""
import collections, json
from pathlib import Path
import solve
import packed_return as pr
import packed_quotient as pq

class Deferred(solve.Fusion):
    def solve(self,X,Y,rhs,profile):
        self.g=self.work[3] # 876..887: not touched by inverse/scale emitter
        self._projective(X,Y,rhs,profile)
        r=self.work[0]
        self.inverse_add(self.g,r)
        for row in rhs:
            for w in row:self.word_scale(w,r,self.g)
        self.inverse_add(self.g,r)
        # Deliberately retain g across scan. Exact reverse erases it at leaf.

    def _projective(self,X,Y,rhs,profile):
        n=len(X);k=profile[0];assert len(Y)>k and all(len(row)==n for row in rhs)
        assert 0<=k<n
        Y=Y[:k+1];lead=Y[-1];lower=Y[:-1];r=self.work[0];g=self.g
        assert not set(g)&set(q for w in X+Y+sum(rhs,[]) for q in w)
        if not k:
            assert len(profile)==1
            # Leaf scale = lead; g is still clean. No inverse or RHS products.
            self.xorword(lead,g)
            return
        self.inverse_add(lead,r)
        for w in lower:self.word_scale(w,r,lead)
        self.inverse_add(lead,r)
        start=len(self.ops);self.divide_monic(X,lower,True);end=len(self.ops)
        for row in rhs:self.divide_monic(row,lower)
        assert len(profile)>1 and 0<=profile[1]<k
        self._projective(lower,X[:k],[row[:k] for row in rhs],profile[1:])
        # Low child solution carries g; align ONLY high quotient slots.
        self.inverse_add(g,r)
        for row in rhs:
            for w in row[k:]:self.word_scale(w,g,r)
        self.inverse_add(g,r)
        neg=X[1:k][::-1];start2=len(self.ops)
        self.divide(neg,lower[::-1],self.blocked)
        end2=len(self.ops);t=X[1:][::-1];d=n-k
        for row in rhs:
            if d and k:self.toeplitz(t,row[:k],row[k:],d-1,-1,1,self.blocked)
            self.upper(t,row[:k]);self.rotate_words(row,k)
        self.ops.extend(reversed(self.ops[start2:end2]))
        self.ops.extend(reversed(self.ops[start:end]))
        # Restore original polynomial and roll the same lead into the scale.
        self.inverse_add(lead,r)
        for w in lower:self.word_scale(w,lead,r)
        self.word_scale(g,lead,r)
        self.inverse_add(lead,r)

def main():
    pr.check_rank42()
    profile=list(range(16,-1,-1))
    old,work=solve.construct(profile)
    assert old.scales==578 and old.reciprocals==66
    solve.Fusion=Deferred
    new,work=solve.construct(profile)
    assert new.scales==354 and new.reciprocals==98
    assert new.g==tuple(range(876,888))
    # The 21-bit inverse scratch excludes the live gauge; 12-bit scale scratch
    # and the phase scanner's 11 root bits likewise exclude it.
    assert set(new.g).isdisjoint([q for w in work[1:] for q in w][:21]+list(work[4])+list(range(840,851)))
    # Ordinary paid product tape unchanged; only the logical S/I macros differ.
    ordinary=lambda t:sum(g[0]==1 for g in t.ops)
    assert ordinary(old)==ordinary(new)
    print(json.dumps(dict(old_scales=old.scales,new_scales=new.scales,
        old_reciprocals=old.reciprocals,new_reciprocals=new.reciprocals,
        ordinary_CCX=ordinary(new),model_delta=7296,
        scope="fixed-profile P,N stage; not raw-S DQI")),flush=True)
    for name,ops in [('forward',iter(new.ops)),('reverse',solve.reverse_ops(new.ops))]:
        c=solve.emit(ops,work)
        rec=solve.serialize(c,'deferred_'+name+'.kmb')
        assert rec['Q']==900 and rec['paid']==120540,rec
        rec.update(direction=name,scales=new.scales,reciprocals=new.reciprocals,live_gauge=list(new.g))
        print(json.dumps(rec),flush=True)
        Path('deferred_'+name+'.json').write_text(json.dumps(rec,indent=2)+'\n')
        del c
    # Preserve #655 independent fixture construction, exact quotient congruence,
    # phase scanner, serialized byte replay and final all-900-wire restoration.
    # Only permit the explicitly live gauge after forward.
    src=Path('integrated.cpp').read_text()
    oldcheck='for(int i=840;i<Q;i++)assert(!w.q[i]);'
    assert src.count(oldcheck)==1
    src=src.replace(oldcheck,'for(int i=840;i<Q;i++)if(i<876||i>=888)assert(!w.q[i]);')
    Path('deferred_integrated.cpp').write_text(src)
if __name__=='__main__':main()
