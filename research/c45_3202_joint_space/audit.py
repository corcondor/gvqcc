#!/usr/bin/env python3
"""Research-only reproducibility port of the exact C45 joint-space audit.

Input: PR639 candidate.zip, Git blob 9297ba76e9c5312806ac3d2a4c853e0d5b23fb75.
This is a diagnostic, not a new KMB synthesizer or an official verifier.
The Python port mirrors the executed BigInt experiments; its execution on
the real ZIP is not claimed in the accompanying receipt.
Uses Python 3.10+, NumPy. No network or submission code.
"""
import argparse
import hashlib
import io
import itertools
import json
import struct
import zipfile
import numpy as np

N = 1219
MASK = (1 << (2 * N)) - 1
HEADS = {0, 1, 5, 7, 11}

def add(B, v, witness=0):
    while v:
        p = v & -v
        if p not in B:
            B[p] = v, witness
            return None
        x, w = B[p]
        v ^= x
        witness ^= w
    return witness

def rem(B, v):
    r = 0
    while v:
        p = v & -v
        if p in B:
            v ^= B[p][0]
        else:
            r |= p
            v ^= p
    return r

def solve(B, v):
    w = 0
    while v:
        p = v & -v
        if p not in B:
            return None
        x, c = B[p]
        v ^= x
        w ^= c
    return w

def basis(vectors):
    B = {}
    for v in vectors:
        add(B, v)
    return B

def bit_indices(v):
    while v:
        p = v & -v
        yield p.bit_length() - 1
        v ^= p

SEL = [sum((1 << x) | (1 << (x + N)) for x in range(N)
           if (x >> j) & 1) for j in range(11)]

def parse_kmb(b):
    width = struct.unpack_from("<I", b, 20)[0]
    cols = {}
    p = 104
    while p < len(b):
        k, n = struct.unpack_from("<QQ", b, p)
        p += 16
        if k:
            cols[k] = b[p:p+n]
        p += n
    assert p == len(b)
    offsets = [0] * 12
    def pop(k):
        v = struct.unpack_from("<I", cols[k], offsets[k])[0]
        offsets[k] += 4
        return v
    ops = []
    for o in cols[1]:
        base = o & 127
        arity = (base >> 4) & 3
        operands = [[], [7], [5, 6], [2, 3, 4]][arity]
        args = tuple(pop(k) for k in operands)
        slot = pop(9) if o & 128 else pop(8) if base == 80 else -1
        ops.append((o, args, slot))
    return width, ops

def endpoints(words):
    e = [[0] * 35]
    for k in range(15):
        e.append([sum(1 << x for x in range(N)
                      if (int(words[x, 5*k + j//7]) >> (j%7)) & 1)
                  for j in range(35)])
    return e

def trace_bank(k, data, e):
    width, ops = parse_kmb(data)
    initial = SEL + [a | (b << N) for a, b in zip(e[k], e[k+1])] + [0]*(width-46)
    s = initial[:]
    dep = [0]*width
    prod, debts, slots = [], [], {}
    used, unconditional = 0, 0
    global_basis = basis([MASK] + s)
    dependent = []
    direct = repeats = linear_hmr = 0
    seen = set()
    for pos, (o, a, slot) in enumerate(ops):
        t = o & 127
        if t == 49:
            p, q, r = a
            x, y = s[p], s[q]
            v = x & y
            used |= dep[p] | dep[q]
            if not rem(basis([MASK] + s[:r] + s[r+1:]), v):
                direct += 1
            if v in seen:
                repeats += 1
            seen.add(v)
            if add(global_basis, v) is not None:
                dependent.append(pos)
            dep[r] ^= 1 << len(prod)
            prod.append((x, y, v, pos))
            s[r] ^= v
        elif t == 33:
            p, q = a
            s[q] ^= s[p]
            dep[q] ^= dep[p]
        elif t == 17:
            s[a[0]] ^= MASK
        elif t == 34:
            p, q = a
            s[p], s[q] = s[q], s[p]
            dep[p], dep[q] = dep[q], dep[p]
        elif t == 80:
            p = a[0]
            used |= dep[p]
            if not rem(basis([MASK] + s[:p] + s[p+1:]), s[p]):
                linear_hmr += 1
            slots[slot] = len(debts)
            debts.append(s[p])
            s[p] = dep[p] = 0
        elif t in (0, 16, 32):
            v = MASK if t == 0 else s[a[0]] if t == 16 else s[a[0]] & s[a[1]]
            for p in a:
                used |= dep[p]
            if o & 128:
                debts[slots[slot]] ^= v
            else:
                unconditional ^= v
        else:
            raise ValueError(f"unsupported gate {o} at {pos}")
    expected = SEL + [b | (a << N) for a,b in zip(e[k],e[k+1])] + [0]*(width-46)
    assert s == expected, (k, "value/address/workspace mismatch")
    assert not unconditional and not any(debts), (k, "phase mismatch")
    terminal, cache = [], []
    for i, p in enumerate(prod):
        if (used >> i) & 1:
            cache.append(p)
        else:
            m = sum(1 << j for j in range(35) if (dep[j+11] >> i) & 1)
            if m:
                terminal.append((*p, m))
    delta = [s[j+11] ^ initial[j+11] for j in range(35)]
    residual = delta[:]
    for _,_,v,_,m in terminal:
        for j in bit_indices(m):
            residual[j] ^= v
    # Require tags to be invariant under every terminal fanout, not merely
    # under the net output delta.
    E, inv = {}, []
    for j in range(35):
        v = delta[j] | sum(1 << (2*N+i) for i,p in enumerate(terminal)
                           if (p[4] >> j) & 1)
        w = add(E, v, 1 << j)
        if w is not None:
            inv.append(w)
    tags = []
    for c in inv:
        v = 0
        for j in bit_indices(c):
            v ^= initial[11+j]
        tags.append(v)
    B0 = basis([MASK] + SEL + tags)
    need = [v for p in terminal for v in p[:2]] + residual
    Bneed = dict(B0)
    for v in need:
        add(Bneed, v)
    Bcache = dict(B0)
    for p in cache:
        add(Bcache, p[2])
    assert all(not rem(Bcache,v) for v in need)
    Bterm = basis([MASK]+initial+[p[2] for p in cache])
    old_rank = len(Bterm)
    for p in terminal:
        add(Bterm,p[2])
    out = dict(bank=k, paid=len(prod), hmr=len(debts), width=width,
               instructions=len(ops), direct_affine=direct,
               repeated_product=repeats, linear_hmr=linear_hmr,
               historical_dependent_positions=dependent, terminal=len(terminal),
               terminal_rank_mod_cache=len(Bterm)-old_rank,
               cache=len(cache), tag_count=len(inv),
               needed_rank=len(Bneed)-len(B0))
    return out, terminal, cache, prod, tags

def terminal_triangle_search(terminal, cache, products, tags):
    B, V = {}, []
    for v in [MASK]+SEL+tags+[p[2] for p in cache]:
        if add(B, v, 1 << len(V)) is None:
            V.append(v)
    lookup = {p[4]:i for i,p in enumerate(terminal)}
    triangles = []
    for i,j in itertools.combinations(range(len(terminal)),2):
        h = lookup.get(terminal[i][4]^terminal[j][4])
        if h is not None and h > j:
            triangles.append((i,j,h))
    targets = {}
    for tr in triangles:
        for i,j in itertools.combinations(tr,2):
            targets[i,j] = rem(B,terminal[i][2]^terminal[j][2])
    def norm(v):
        return v ^ MASK if v & 1 else v
    left = {norm(v) for v in V+[v for p in products for v in p[:2]]+
            [a^b for a,b in itertools.combinations(SEL,2)]}
    left = sorted(v for v in left if v and not rem(B,v))
    hits = {}
    for a in left:
        C = {}
        for j,v in enumerate(V):
            add(C,rem(B,a&v),1<<j)
        for ij,t in targets.items():
            if ij in hits:
                continue
            w = solve(C,t)
            if w is not None:
                b = 0
                for j in bit_indices(w):
                    b ^= V[j]
                i,j = ij
                h = terminal[i][2]^terminal[j][2]^(a&b)
                assert not rem(B,h)
                hits[ij] = (a,b,h)
    return dict(triangles=len(triangles), targets=len(targets),
                left_factors=len(left), tests=len(left)*len(targets),
                solved=len(hits), three_to_two=sum(
                    sum(tuple(sorted((i,k))) in hits and tuple(sorted((j,k))) in hits
                        for k,i,j in (tr,(tr[1],tr[2],tr[0]),(tr[2],tr[0],tr[1])))
                    for tr in triangles))

def complete_nested(columns):
    # Each tuple is (known prefix length, observed column).
    # Descending care is essential: earlier unspecified suffixes are
    # invisible in all later equations.
    full = []
    for care, v in sorted(columns, key=lambda x:-x[0]):
        mask = (1<<care)-1
        B = basis([a&mask for a in full])
        if rem(B,v):
            full.append(v)
    return len(full)

def high_frame(k, words, lo, seed=None):
    hi = [i for i in range(11) if i not in lo]
    unpack = lambda x, bits:sum(((x>>b)&1)<<j for j,b in enumerate(bits))
    cells = {}
    before = [0]*N if k == 0 else [sum(int(words[x,5*(k-1)+j])<<(7*j)
                                     for j in range(5)) for x in range(N)]
    after = [sum(int(words[x,5*k+j])<<(7*j) for j in range(5)) for x in range(N)]
    for x in range(N):
        cells.setdefault(unpack(x,hi),{})[unpack(x,lo)] = x
    assert all(set(c)==set(range(len(c))) for c in cells.values())
    ref = max(cells.values(),key=len)
    # Tie order matches insertion order in the address scan.
    delta = [a^b for a,b in zip(before,after)]
    # Invariant word masks that are also constant on each low fiber.
    constraints = list(delta)
    constraints += [before[x]^before[c[0]] for c in cells.values() for x in c.values()]
    # Nullspace of row masks using column dependency.
    T,tags={},[]
    for j in range(35):
        v=sum(1<<i for i,c in enumerate(constraints) if (c>>j)&1)
        w=add(T,v,1<<j)
        if w is not None:
            tags.append(w)
    free_rows = 1+len(hi)+len(tags)
    free_cols = []
    cols = []
    for y,c in cells.items():
        base = 1 | (y<<1)
        for j,t in enumerate(tags):
            base |= ((before[c[0]]&t).bit_count()&1)<<(1+len(hi)+j)
        free_cols.append(base)
        nrows=free_rows
        if seed is not None:
            a,b=seed
            for group in (a,b):
                for d in range(2,len(group)+1):
                    for ss in itertools.combinations(group,d):
                        m=sum(1<<i for i in ss)
                        base |= int((y&m)==m)<<nrows
                        nrows+=1
        base |= delta[c[0]]<<nrows
        nrows+=35
        for x in range(1,len(c)):
            mixed=delta[c[x]]^delta[c[0]]^delta[ref[x]]^delta[ref[0]]
            base |= mixed<<nrows
            nrows+=35
        cols.append((nrows,base))
    return complete_nested(cols)-len(basis(free_cols))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("candidate_zip")
    p.add_argument("--triangles",action="store_true")
    p.add_argument("--frames",action="store_true")
    args=p.parse_args()
    raw=open(args.candidate_zip,"rb").read()
    blob=hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
    z=zipfile.ZipFile(io.BytesIO(raw))
    words=np.load(io.BytesIO(z.read("dfthcsos/submission.npz")),allow_pickle=False)["angle_words"]
    assert words.shape==(N,75)
    e=endpoints(words)
    report={"input_git_blob":blob,"banks":[]}
    for k in range(15):
        a,t,c,p,tags=trace_bank(k,z.read(f"dfthcsos/angle_k_{k}.kmb"),e)
        if args.triangles and k not in HEADS:
            a["triangle_search"]=terminal_triangle_search(t,c,p,tags)
        report["banks"].append(a)
    if args.frames:
        report["frames"]={}
        for k in sorted(HEADS):
            rows=[]
            for d in (2,3,4):
                for lo in itertools.combinations(range(11),d):
                    rows.append((high_frame(k,words,lo),lo))
            report["frames"][k]={"old":high_frame(k,words,(4,5,6)),
                "alternative":high_frame(k,words,(4,5,8)),
                "best":{str(d):min((r,l) for r,l in rows if len(l)==d) for d in (2,3,4)}}
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    main()
