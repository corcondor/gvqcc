"""For a PR700 directory of KMB and submission.npz; see README_ja.md."""
import json
import os
from itertools import combinations
from pathlib import Path
import subprocess
import sys
from collections import defaultdict

os.environ['ANGLE_PARENT'] = str(Path(sys.argv[1]).resolve())
from inner import M, addresses, word
from inner import root, ids, XX, bs, add, red, orth, apply, rank
from rebuild import NativeKMB, transpose as tr

C = (1 << 76) - 1


def rx(v, x):
    return sum(((v >> (16*y+x)) & 1) << y for y in range(76))


def classify(v):
    values = [rx(v, j) for j in range(16)]
    support = [j for j in range(16) if values[j]]
    if all(x in (0, C) for x in values):
        return 'low'
    if len(support) == 1:
        return 's'+str(support[0])
    ordinary = max(set(values), key=values.count)
    return 'high' if values.count(ordinary) >= 15 else 'm23'


class Bank:
    def __init__(self, k):
        ops = NativeKMB.read(root / f'angle_k_{k}.kmb').ops
        prev = word(k-1)
        q = addresses + prev + [0]*82
        G = [M] + addresses + [prev[7*i+5] ^ prev[7*i+6] for i in range(5)]
        controls, targets = [], []
        for op in ops:
            w = op.wires
            if op.raw == 17:
                q[w[0]] ^= M
            elif op.raw == 33:
                q[w[1]] ^= q[w[0]]
            elif op.raw == 49:
                u, v = q[w[0]], q[w[1]]
                controls.append((u, v))
                targets.append(w[2])
                G.append(u & v)
                q[w[2]] ^= u & v
        self.nh = sum(w >= 46 for w in targets)
        assert all((w >= 46) == (j < self.nh) for j,w in enumerate(targets))
        self.B = G[:17+self.nh]
        self.cls = defaultdict(list)
        for i, v in enumerate(self.B[17:]):
            self.cls[classify(v)].append(i)
        def decode(B, v):
            r, code = red(B, v)
            assert r == 0
            return code
        head = bs(self.B)
        self.uv = [(decode(head, u), decode(head, v)) for u, v in controls]
        self.mix = [i for i in range(self.nh,len(controls)) if rx(G[17+i],0)]
        self.delta = [u ^ v for i,(u,v) in enumerate(zip(word(k),prev)) if i%7 != 6]
        basis = bs(G)
        assert len(basis) == len(G)
        self.S = tr([decode(basis,v) for v in self.delta], len(G))
        sx = [c for c in self.cls if c.startswith('s') and len(self.cls[c]) == 1]
        assert len(sx) == 1
        self.sel = self.cls[sx[0]][0]
        self.x = int(sx[0][1:])
        assert self.x > 2
        d = rx(self.B[17+self.sel], self.x)
        self.flip = d.bit_count() > 38
        self.rows = list(ids(C ^ d if self.flip else d))
        states = tr([rx(v,self.x) for v in self.B], 76)
        values = tr([rx(v,self.x) for v in self.delta], 76)
        assert all(self.ev(t) == values[i] for i,t in enumerate(states))
        self.T = [states[y] for y in self.rows]

    def ev(self, state):
        lin = apply(self.S,state)
        return lin ^ XX(self.S[17+i] for i in range(self.nh, len(self.uv))
                        for u,v in [self.uv[i]] if (u&state).bit_count() & (v&state).bit_count() & 1)


def query(exe, b, calls):
    payload = []
    for masks, pairs in calls:
        L = [b.ev(x) for x in masks]
        Q = [b.ev(x^y)^L[i]^L[j] for i,x in enumerate(masks) for j,y in enumerate(masks[:i])]
        payload.extend([len(masks),len(pairs),*Q])
        for t, target in pairs:
            r = b.ev(t)
            payload.extend([r^target]+[b.ev(t^x)^r for x in masks])
    data = subprocess.check_output([exe], input=' '.join(map(str,payload)).encode())
    vals = iter(data.decode().splitlines())
    for masks, pairs in calls:
        result = []
        for t, target in pairs:
            count, witness = map(int,next(vals).split())
            if count:
                assert b.ev(t ^ apply(masks,witness)) == target
            result.append((count, witness))
        yield result
    assert next(vals,None) is None


def groups(exe,b,size):
    # t is a common change of head signals. Selector coordinate of t is fixed to 1.
    U = sorted(b.cls['high'] + b.cls['m23'])+[b.sel]
    W = [1<<(17+i) for i in U]
    n = len(W)-1
    J = [tr([b.ev(h^v)^b.ev(h)^b.ev(v) for v in W],30) for h in b.T]
    L = orth(b.S[17+b.nh:],30)
    linear = bs([sum(((b.S[17+i]&e).bit_count()&1)<<j for j,i in enumerate(U)) for e in L])
    calls, eligible = [], []
    tested = 0
    for rows in combinations(range(len(b.T)),size):
        tested += 1
        R = dict(linear)
        for ri in rows[1:]:
            for x,y in zip(J[rows[0]],J[ri]):
                add(R,x^y)
        ker = orth([v for v,_ in R.values()], n+1)
        base = next((v for v in ker if v>>n),None)
        if base is None:
            continue
        ker = [v^base if v>>n else v for v in ker if v != base]
        assert all(not (v>>n) for v in ker)
        h = b.T[rows[0]]
        calls.append(([apply(W,v) for v in ker],[(h^apply(W,base), b.ev(h))]))
        eligible.append((rows,base,ker))
    valid = []
    for (rows,base,ker),[(count,w)] in zip(eligible,query(exe,b,calls)):
        if count:
            change = apply(W,base^apply(ker,w))
            assert all(b.ev(b.T[r]^change)==b.ev(b.T[r]) for r in rows)
            valid.append([b.rows[r] for r in rows])
    return dict(tested=tested,linear_feasible=len(eligible),quadratic_feasible=valid)


def release(exe,b):
    P = [1<<(17+i) for i in b.cls['m23']]
    basis = {}
    for i in b.mix:
        add(basis,b.S[17+i],0)
    free = []
    for i in sorted(b.cls['high'],reverse=True):
        r,m = add(basis,b.S[17+i],1<<(17+i))
        if not r:
            free.append(m)
    pairs = [(t^(1<<(17+b.sel)),b.ev(t)) for t in b.T]
    trials = []
    for n in range(5):
        masks = P + free[:n]
        vals = next(query(exe,b,[(masks,pairs)]))
        trials.append([count for count,_ in vals])
        if all(trials[-1]):
            # Validate all 1,219 addresses using the new head values, without asserting reachability.
            new = b.B[:]
            changes = []
            for y,(_,w) in zip(b.rows,vals):
                d = apply(masks,w) ^ (1<<(17+b.sel))
                changes.append(d)
                for i in ids(d):
                    new[i] ^= 1<<(16*y+b.x)
            assert new[17+b.sel] == (sum(1<<(16*y+b.x) for y in range(76)) if b.flip else 0)
            assert all(b.ev(t) == target for t,target in zip(tr(new,1219), tr(b.delta,1219)))
            return dict(counts=trials, free=[[i-17 for i in ids(m)] for m in free[:n]],
                        changes=[hex(d) for d in changes], rank=rank(changes))
    raise ValueError('no row assignment')


if __name__ == '__main__':
    exe = Path(__file__).resolve().with_name('rows')
    out = {}
    for k in [2,3,4,6,8,9,10,12,13,14]:
        b = Bank(k)
        out[k]=dict(x=b.x,selector=b.sel,constant=int(b.flip),rows=b.rows,
                    m23=len(b.cls['m23']), triples=groups(exe,b,3),
                    quads=groups(exe,b,4),relaxed=release(exe,b))
        print(k,out[k]['triples']['linear_feasible'], len(out[k]['triples']['quadratic_feasible']),
              out[k]['quads'], len(out[k]['relaxed']['free']),flush=True)
    Path('results.json').write_text(json.dumps(out,indent=2)+'\n')
