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

fg=d['first_gates']
assert len(fg)==35 and fg==d['ord_full'][:35]
tail=d['tail']
mid=d['ord_full'][35:56]
assert len(mid)==21 and tail==d['ord_full'][56:]
U=d['U81_199']
T=U+[d['p2_199'],d['p3_199']]+sum([H[i]for i in fg],[])
assert rank(T)==90 and rank([v&((1<<128)-1)for v in T])==87
A=U+[d['p2_199'],d['p3_199']]
def extend(x,y):
    assert not red(bs(A),x)[0] and not red(bs(A),y)[0]
    z=x&y
    assert red(bs(A),z)[0]
    A.append(z)
for x,y in d['stage3']:extend(x,y)
assert rank(A)==90 and rank(T+A)==90
for x,y in d['stream']:extend(x,y)
assert rank(A)==131
p2=lift(d['p2_199'])
L=complete(fix+tags+[p2],sum([C[i]for i in tail],[]))
assert len(L)==94 and closure_dim(fix,L)==92
def qspan(U):return bs([x&y for i,x in enumerate(U)for y in U[:i+1]])
K=fix+tags
links=d['vchain']
assert len(links)==9
for z in links:
    x=lift(z)
    assert not red(qspan(K),x)[0] and not red(bs(L),x)[0]
    K.append(x)
outside=[i for i,z in enumerate(links) if red(bs(T),z)[0]]
print('external',outside,'initial',len(U),'stage3',len(d['stage3']),'stream',len(d['stream']))
print('terminal',len(L),'closure',closure_dim(fix,L))
print('before restoration',rank(T+sum([H[i]for i in mid],[])))
print('future',rank(L+sum([C[i]for i in mid],[])))
assert len(outside)==2

# Verify the two initial products, the paired additions and the two links
# that were moved inside the first target. Exclude a10 on the 128 full rows.
f8=(1<<128)-1
projected=[x&f8 for j,x in enumerate(U) if j!=8]
head=[x&f8 for i in fg for x in H[i]]
middle=[x&f8 for i in mid for x in H[i]]
assert rank(projected[:13]+head+middle)==125
sizes=list(range(13,23))
profile=[rank(projected[:n]+head) for n in sizes]
assert profile==[83,83,83,84,84,85,85,86,87,87]
for link,n in [(2,20),(3,21)]:
    x=links[link]&f8
    assert red(bs(projected[:n-1]+head),x)[0]
    assert not red(bs(projected[:n]+head),x)[0]
print('first target ranks',list(zip(sizes,profile)))
