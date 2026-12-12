"""Produce collisions for a proposed scratch line on the post-adder normalized states."""
from long import EARLY,SHA,kickmix,hashlib,json,sym
import numpy as np
def run():
    assert hashlib.sha256(EARLY.read_bytes()).hexdigest()==SHA
    s=str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
    u=0;w=sym.State();cases=[]
    references=[i for i,row in enumerate(s) if 16451<=i<19560 and 'q29' in row.split()]
    assert not references
    for t in [16450,16698,17912,19557]:
        w.apply(s[u:t]);u=t
        assert w.q[29]==sym.scalar((1<<63)-1)
        X=np.zeros(sym.N,np.uint64)
        for j,q in enumerate(w.q):
            if j==29 or not q:continue
            assert set(q)=={frozenset()}
            packed=q[frozenset()].to_bytes((sym.N+7)//8,'little')
            X|=np.unpackbits(np.frombuffer(packed,dtype=np.uint8),bitorder='little')[:sym.N].astype(np.uint64)<<j
        small={int(x):k+1 for k,x in enumerate(X[:63])}
        assert len(small)==63
        hits=np.flatnonzero(np.isin(X[63:],X[:63]))+63
        pairs=[[small[int(X[k])],int(k+1)] for k in hits]
        assert [1,65536] in pairs and len(pairs)==47
        cases.append(dict(cut=t,positive_count=63,collision_count=len(pairs),first_pair=pairs[0],equal_word_without_q29=int(X[0])))
    return dict(parent=SHA,inputs=sym.N,predicate='q29 is 1 iff 1 <= x <= 63 at the cuts tested',unused_interval=[16451,19560],measure_and_restore_from_other_35_impossible=cases)
if __name__=='__main__':print(json.dumps(run(),indent=2))
