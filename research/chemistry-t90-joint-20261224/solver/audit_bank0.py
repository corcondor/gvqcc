import json
from pathlib import Path
from inner import apply, red
from inner import M, addresses, word, rank, add, bs, null, ids, XX

d = json.loads(Path(__file__).with_name('bank0_replay.json').read_text())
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
p2=lift(d['p2_199'])
edge=d['tail'].index(93)*2
unshift=last.copy();unshift[edge]^=p2
assert G[93][:2]==[16,96]
f=fix+tags
print('ranks',rank(f+last),rank(f+unshift),rank(f+last+[p2]),rank(f+unshift+[p2]))
assert rank(f+last)==92 and rank(f+last+[p2])==93
assert rank(f+unshift)==rank(f+unshift+[p2])==93
HH=d['H_199'][:128]
for key in ('hu_199','hv_199','coeff_H_199'):
    shifted=[(i,x^apply(HH,x&((1<<128)-1))) for i,x in enumerate(d[key]) if x^apply(HH,x&((1<<128)-1))]
    assert shifted==([(93,d['p2_199'])] if key=='hu_199' else [])
D=null(f+last)
assert len(D)==1
support=[i for j,i in enumerate(tail)if (D[0]>>(17+2*j))&3]
assert len(support)==30 and 93 in support
B=bs(f+last)
shifted_links=[i for i,v in enumerate(d['vchain']) if red(B,lift(v))[0]]
print('coupled',shifted_links)
for i in shifted_links:assert not red(B,lift(d['vchain'][i])^p2)[0]
print('dependency',support)
L=complete(f,last)
print('closure',closure_dim(fix,L))
print('first',len(T),rank(T))
print('unprotected',rank(future),rank(future+[p2]))
print('V links',len(d['vchain']))
assert shifted_links==[6,7]
assert closure_dim(fix,L)==89
assert rank(future)==135 and rank(future+[p2])==136
assert len(d['stage3'])==21 and len(d['stream'])==41
