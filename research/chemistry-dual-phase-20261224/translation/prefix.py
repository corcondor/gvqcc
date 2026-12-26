"""Compute the high-rank cost of retaining an initial segment of the parent."""
import json
from pathlib import Path
import sys
from inner import rank, apply, ids, XX, bs, add, null
here=Path(__file__).resolve().parent
base=Path(sys.argv[1]) if len(sys.argv)>1 else here.parents[1]/'chemistry-h131-128q-20261224/solver/certs'
def probe(bank):
    src=json.loads((base/f'angle_k_{bank}_replay.json').read_text(encoding='utf-8-sig'))
    f=json.loads((here/f'fold{bank}.json').read_text())
    short=[int(s,16)for s in json.loads((here/f'lift{bank}.json').read_text())]
    tr=next(z for z in json.loads((here.parent/'analysis/translate.json').read_text()) if z['bank']==bank)
    d=int(f['relation'],16)
    def ext(x):
        assert (x&d).bit_count()%2==0
        return x|sum(((x&m).bit_count()&1)<<(128+i)for i,m in enumerate(short))
    P=src['U81_199'][:1+tr['initial_high_columns']]
    R=[src['p2_199'],src['p3_199']]+[ext(int(w,16))for w in tr['translation_masks']]
    assert len(R)==5 and rank(P[:14]+R)==19
    V=[ext(int(w,16)) for w in f['high_vu']]
    req=R+V[:70]
    sizes=[rank(P[:n]+req) for n in range(14,len(P)+1)]
    cutoff=max(n for n,r in enumerate(sizes,14) if r<=92)
    # On the 128 complete rows the three splitting columns vanish.
    # For each a modulo constants solve the entire linear condition on b.
    one=(1<<128)-1
    X=[v&one for v in P[:cutoff] if v&one]
    U=bs(X)
    T=bs(X+[x&one for x in req])
    assert X[0]==one and len(U)==len(X)==16 and len(T)==89
    def residue(B,w):
        for j in sorted(B,reverse=True):
            if w>>j&1:w^=B[j][0]
        return w
    Q=[[v&w for v in X[1:]] for w in X[1:]]
    M=[[[residue(B,x)for x in row]for row in Q]for B in (U,T)]
    V=[[0]*(len(X)-1) for _ in range(2)]
    hits=0
    for m in range(1,1<<(len(X)-1)):
        j=(m&-m).bit_length()-1
        for i in range(2):V[i]=[x^y for x,y in zip(V[i],M[i][j])]
        # ker modulo T properly contains ker modulo U iff the former has lower rank.
        hits+=rank(V[1])<rank(V[0])
    return dict(left_classes=(1<<(len(X)-1))-1,productive_classes=hits,bank=bank,opening=35,total_parent_prefix=len(P),max_retained_prefix=cutoff,
                ranks_starting_at_14=sizes,available=92,min_replaced=len(P)-cutoff)
if __name__=='__main__':print(json.dumps([probe(k)for k in (1,5,7,11)],indent=2))
