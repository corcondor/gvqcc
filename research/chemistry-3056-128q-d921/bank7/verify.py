"""Verify two sizes of Chemistry ANGLE plans from PR #705 and its extensions.
H129: accepted, complete prefix and stream, triangular phase closure.
H128: exploratory, missing prefix and final erasure, no score claimed.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

from inner import bs, add, red, orth, apply, rank, ids
from rebuild import preparekill, redx, word, addresses, M, N

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")


def complete(X, Y):
    B = bs(X)
    assert len(B) == len(X)
    return X + [v for v in Y if add(B, v)[0]]


def intersect(X, Y, n):
    return orth(orth(X, n) + orth(Y, n), n)


def verify(bank=7,hsize=128):
    d=json.loads((HERE/'bank7.json').read_text())
    P0=json.loads((HERE/'projection.json').read_text())
    pa=json.loads((HERE/'families.json').read_text())
    accepted=False
    assert d['ord_full'][:35]==P0['order']
    assert d['gates']==P0['gates']
    nr=236 if accepted else 239
    fcount=hsize-4
    K=7+hsize
    assert d['bank'] == bank
    rows = [{int(k): a for k, a in r.items()} for r in d['rows']]
    assert len(rows) == d['nr'] == nr
    assert sum(len(r) == 8 for r in rows) == fcount
    assert all(1 <= len(r) <= 2 for r in rows[fcount:])
    assert sorted(a for r in rows for a in r.values()) == list(range(N))
    assert N == 1219
    H, gates = d['H_199'], d['gates']
    assert len(H) == rank(H) == d['dimH'] == hsize
    assert len(gates) == 94
    # Complete representatives determine the interpolation basis.
    # Four independent directions are left after restriction to those rows.
    full = (1 << fcount) - 1
    assert [v & full for v in H[:fcount]] == [1 << i for i in range(fcount)]
    assert all(not v & full for v in H[fcount:])

    def lift(v):
        assert 0 <= v < (1 << len(rows))
        return sum(1 << a for i in ids(v) for a in rows[i].values())

    target, before = word(bank), word(bank - 1)
    fixed = [M] + addresses[:4] + addresses[7:]
    fixed += [target[i] ^ target[i - 1] for i in range(6, 35, 7)]
    U = d['U81_199']
    assert U[:14] == d['fix14_199']
    assert list(map(lift, U[:14])) == fixed
    assert len(U) == 61 == 14 + len(d['U144_gates'])
    for n, (a, b, *z) in enumerate(d['U144_gates'], 14):
        assert not z or z==[U[n]]
        assert 0 <= min(a, b) <= max(a, b) < 1 << n
        assert apply(U, a) & apply(U, b) == U[n]
    p1, p2, p3 = (d[f'p{j}_199'] for j in (1, 2, 3))
    assert H[-4:] == [U[8], H[-3], p2, p3]
    assert red(bs(U),H[-3])[0]==0
    assert lift(p1) == addresses[10] ^ lift(H[-3])
    assert lift(H[-3]).bit_count() == 8*(128-fcount)
    assert lift(p2) == lift(p1) & addresses[5]
    assert lift(p3) == lift(p1) & addresses[6]
    x, y, z = addresses[4], addresses[5] ^ lift(p2), addresses[6] ^ lift(p3)
    for r in rows:
        for lo, a in r.items():
            assert lo == sum(((v >> a) & 1) << i for i, v in enumerate([x, y, z]))
    L = [x, y, z, x & y, x & z, y & z, x & y & z]
    selectors = []
    for lo in range(1, 8):
        sel = M
        for j, v in enumerate(L[:3]):
            sel &= v if lo >> j & 1 else M ^ v
        selectors.append(sel)
    assert rank(selectors + L) == 7
    h, v = d['hu_199'], d['hv_199']
    C = d['coeff_H_199']
    assert rank(H + U + h + v + C) == hsize
    A, B = [], []
    for i, (u0, v0, m) in enumerate(gates):
        assert 0 < m < 1 << 30
        A.append(lift(h[i]) ^ apply(selectors, u0))
        B.append(lift(v[i]) ^ apply(selectors, v0))
    changes = [a ^ b for i, (a, b) in enumerate(zip(target, before)) if i % 7 < 6]
    assert len(C) == len(changes) == 30
    for j, expected in enumerate(changes):
        out = lift(C[j]) ^ apply(selectors, d['coeff_L'] >> (7 * j) & 127)
        for i, (_, _, m) in enumerate(gates):
            if m >> j & 1:
                out ^= A[i] & B[i]
        assert out == expected, (bank, j)

    order = d['ord_full']
    assert sorted(order) == list(range(94))
    assert d['min_m0'] == 35 and d['n_tail_keep'] in (40,41)
    base = U + [p2, p3]
    T = complete(base, [w for i in order[:35] for w in (h[i], v[i])])
    assert len(T) == 91
    j=order[35]
    pc=d.get("partial_controls",[])
    expected={1:[h[j]^v[j]],5:[],7:[],11:[v[j]]}
    assert pc==[v[j]] and d['take']==[j,2] and j==45
    assert P0['hu']==[x&full for x in h] and P0['hv']==[x&full for x in v]
    short=range(124,239)
    old=P0['short']
    chosen=[sum(((x>>i)&1)<<n for n,x in enumerate(H[:124])) for i in short]
    Ld=[0]*30
    for x,y,(s,t,m) in zip(h,v,gates):
        for l in ids(m):Ld[l]^=(x if t&1 else 0)^(y if s&1 else 0)
    A0=[x&full for x in base+Ld]
    assert rank(A0)==89
    def eval0(m):
        y=sum(((x&m).bit_count()%2)<<i for i,x in enumerate(C))
        for x,z,(_,_,t) in zip(h,v,gates):
            if (x&m).bit_count()%2 and (z&m).bit_count()%2:y^=t
        return y
    for i,a,b in zip(short,old,chosen):
        family=pa[str(i)]
        assert b in family and a in family and len(family)==len(set(family))
        goal=eval0(a)
        for z in family:
            assert 0<=z<=full and all(((z^a)&w).bit_count()%2==0 for w in A0)
            assert eval0(z)==goal
    groups={}
    for i in short:groups.setdefault(rows[i][0]&~112,[]).append(i)
    def delta(x):
        return sum((((x>>i)^(x>>g[0]))&1)<<i for g in groups.values() for i in g[1:])
    seq=[];U0=base[:]
    for a0,b0 in [(0,0)]+d['prefix_stage3']:
        if a0:U0.append(a0&b0)
        vv=len(U0)-rank([delta(x)for x in U0])
        opts=[len([z for z in pa[str(i)] if all(not ((z^chosen[i-124])&x).bit_count()%2 for x in U0)])for i in short]
        seq.append(dict(generated=len(U0),group_constant=vv,choices=sum(opts),variable_rows=sum(t>1 for t in opts)))
    assert rank(T+U0)==92 and rank(T+U0[:-1])==91
    assert not red(bs(T),U0[-1]^pc[0])[0] and red(bs(T),U0[-1])[0]
    T=complete(T,pc)
    assert len(T)==91+len(pc)
    live, required = bs(base), bs(T)
    for a, b in d['stage3' if accepted else 'prefix_stage3']:
        assert not red(live, a)[0] and not red(live, b)[0]
        assert not red(required, a & b)[0] and add(live, a & b)[0]
    prefix = len(live)
    assert len(live)==len(base)+len(d['stage3' if accepted else 'prefix_stage3'])
    assert rank([x&full for x in T])==len(T)-4
    assert rank([x&full for x in H])==fcount
    assert rank(base)==63
    assert prefix==72

    # The live span includes 17 fixed inputs. The fixed inputs contain the
    # constant as a virtual wire. Thirty work outputs are outside this span.
    G = list(map(lift, H)) + L
    basis = bs(G)
    assert len(basis) == K

    def coord(v):
        return redx(basis, v)

    def back(m):
        return apply(G, m)

    def high(V):
        hi = intersect(V, [1 << i for i in range(hsize)], K)
        return [apply(H, m) for m in hi]

    f = list(map(coord, fixed + addresses[4:7]))
    ab = [(coord(a), coord(b)) for a, b in zip(A, B)]
    Q = complete(f, [coord(t) for t in L[3:] + list(map(lift, T))])
    peak = len(Q)
    attained = T
    cuts = 0
    pending = []
    progress = {int(i): v for i, v in d.get("stream_progress", {}).items()}
    witnessed = sum(map(len, progress.values()))
    witnessed=len(d['stream'])
    stream=iter(d['stream'])
    simultaneous=double=0
    for pos, i in enumerate(order):
        following = complete(Q, list(ab[i]))
        peak = max(peak, len(following))
        inc = len(following) - len(Q)
        if inc:
            assert pos >= 35
            U0, T0 = high(Q), high(following)
            assert len(T0) == len(U0) + inc
            assert rank(attained + T0) == len(attained) + inc
            pending.append([pos, U0, T0, attained])
            active = bs(U0)
            larger = bs(T0)
            previous = bs(attained)
            ops=[next(stream) for _ in range(inc)]
            if inc==2:
                double+=1
                if all(not red(active,x)[0] for pair in ops for x in pair):
                    simultaneous+=1
            for lhs, rhs in ops:
                assert not red(active, lhs)[0] and not red(active, rhs)[0]
                product = lhs & rhs
                assert not red(larger, product)[0]
                assert add(previous, product)[0] and add(active, product)[0]
            assert len(active)==len(T0) and len(previous)==len(attained)+inc
            attained = complete(attained, T0)
        Q = following
        if 35 <= pos + 1 <= 94 - d["n_tail_keep"]:
            need = f + [w for j in order[pos + 1:] for w in ab[j]]
            keep = complete(f, intersect(Q, need, K))
            if len(keep) < len(Q):
                ordered = complete(keep, Q)
                assert len(ordered) == len(Q)
                preparekill(list(map(back, ordered)), len(keep))
                cuts += 1
                Q = keep
    assert witnessed == hsize-len(T)
    assert next(stream,None) is None
    assert not progress
    assert len(attained) == hsize and peak <= 99
    V = [back(m) * ((1 << N) + 1) for m in Q]
    outputs = [a | b << N for i, (a, b) in enumerate(zip(target, before)) if i % 7 < 6]
    try:
        preparekill(V[:17]+outputs+V[17:],47)
    except AssertionError as exc:
        assert not accepted and str(exc)==d['terminal']
        closure=str(exc)
    else:
        assert accepted
        closure='PASS'
    return dict(bank=bank,H=hsize,addresses=N,outputs=30,prefix=prefix,target=len(T),
                unchanged_head_pairs=len(P0['order']),short_rows_changed=sum(a!=b for a,b in zip(old,chosen)),
                mask_nullity=124-rank(A0),stages=seq,missing=len(T)-prefix,retirements=cuts,
                peak_assuming_prefix=peak+29,stream=witnessed,last_erasure=closure,accepted=accepted)

if __name__ == '__main__':
    print(json.dumps(verify(),indent=2))
