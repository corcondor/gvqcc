"""Check the unpublished-in-the-candidate T90 rank obstruction.

Run with the sibling circuit helpers on PYTHONPATH and ANGLE_PARENT set.
This checks the interpolation table, dimensions, fixed-tail order obstruction
and the 31 one-tag omissions. It does not generate or score a KMB.
"""
import json
from pathlib import Path
from itertools import combinations
from inner import M, addresses, word, rank, add, bs, null, ids, XX

d = json.loads(Path(__file__).with_name('T90_attempt.json').read_text())
def lift(x):
    return sum(1<<a for j in ids(x) for a in d['rows'][j].values())
def complete(U,V):
    B=bs(U)
    return U+[v for v in V if add(B,v)[0]]
def closure_dim(U,L):
    relations=bs(L)
    live=U.copy()
    basis=bs(U)
    for i,a in enumerate(live):
        for b in live[:i]:
            r,c=add(relations,a&b)
            if not r:
                v=XX(L[j] for j in ids(c))
                if add(basis,v)[0]:live.append(v)
    return len(live)

G=d['gates']
fix=[M]+addresses[:4]+addresses[7:]+addresses[4:7]
tags=list(map(lift,d['fix14_199'][9:]))
low=[sum(1<<a for row in d['rows'] for bit,a in row.items() if int(bit) and w>>(int(bit)-1)&1)for w in range(128)]
H=[[d[k][i] for k in ('hu_199','hv_199')] for i in range(94)]
C=[[lift(H[i][j])^low[G[i][j]] for j in range(2)] for i in range(94)]
for j,w in enumerate(w for i,w in enumerate(word(0)) if i%7<6):
    f=lift(d['coeff_H_199'][j]) ^ low[d['coeff_L']>>(7*j)&127]
    for (u,v),(_,_,direction) in zip(C,G):
        if direction>>j&1: f^=u&v
    assert w==f
assert len(d['rows'])==227 and d['n_f8']==128
assert rank(d['H_199'])==131
T=d['U81_199']+[d['p2_199'],d['p3_199']]+sum(H[:34],[])
assert rank(T)==90 and rank([v&((1<<128)-1)for v in T])==87
tail=d['tail']
mid=[i for i in range(34,94) if i not in tail]
last=sum([C[i]for i in tail],[])
future=sum([C[i]for i in mid],[])+fix+tags+last
assert len(mid)==22 and rank(future)==136
relations=null(future)
assert len(relations)==1
free=[i for j,i in enumerate(mid) if not (relations[0]>>(2*j)&3)]
supported=[i for i in mid if i not in free]
assert free==[39,42,46,50]
# Even after all four free pairs, the first two supported pairs need
# both high directions each. After one supported pair breaks the sole
# relation, the remaining rank minus possible additions is at least 93.
for a,b in combinations(supported,2):
    assert rank(T+sum([H[i] for i in free+[a,b]],[]))==90+2*(len(free)+2)
assert rank(fix+tags+last)==93
hist={}
for m in range(1,32):
    omit=next(ids(m))
    kept=[tags[i]^(tags[omit] if m>>i&1 else 0) for i in range(5) if i!=omit]
    L=complete(fix,kept+last)
    assert len(L)==92
    k=closure_dim(fix,L)
    hist[k]=hist.get(k,0)+1
assert min(hist)==17 and max(hist)==19
print(json.dumps(dict(full_fibres=128,short_fibres=99,output_columns=30,
    dim_H=131,dim_T=90,dim_T_full=87,remaining_rank=136,
    free_pairs=free,supported_pairs=len(supported),
    opening_pairs_checked=len(list(combinations(supported,2))),
    one_tag_omission_closure_histogram=hist),indent=2))
