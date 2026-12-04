#!/usr/bin/env python3
"""Research port: C45 care-set completion coupled to high-product generation.

The recorded experiments ran in a BigInt implementation against the pinned
candidate.zip. This Python port is provided for reproducibility; its execution
against the actual archive is not claimed. No native KMB emitter, submission,
Lean, KickMix, or official evaluator is invoked.
"""
import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path
import numpy as np
from audit import add, rem, solve, basis, bit_indices

N = 1219
CARE = (1 << 195) - 1
FULL = (1 << 256) - 1
BLOB = "9297ba76e9c5312806ac3d2a4c853e0d5b23fb75"

class RNG:
    def __init__(self, seed):
        self.state = seed & 0xffffffff
    def get(self):
        self.state = (1664525*self.state + 1013904223) & 0xffffffff
        return self.state
    def choose(self, a):
        return a[self.get() % len(a)]
    def shuffle(self, a):
        for i in range(len(a)-1, 0, -1):
            j = self.get() % (i+1)
            a[i], a[j] = a[j], a[i]
        return a

def table(words):
    return [[0]*N] + [[sum(int(words[a, 5*k+j]) << (7*j)
                           for j in range(5)) for a in range(N)]
                       for k in range(15)]

def setup(tables, k):
    before, after = tables[k:k+2]
    delta = [a ^ b for a,b in zip(before,after)]
    ob, D = [], {}
    for j in range(35):
        v = sum(((x >> j)&1) << i for i,x in enumerate(delta))
        if add(D,v) is None:
            ob.append(j)
    constraints = delta[:]
    for y in range(256):
        for x in range(1,5):
            if 256*x+y < N:
                constraints.append(before[256*x+y]^before[y])
    T, tags = {}, []
    for j in range(35):
        v = sum(((x >> j)&1) << i for i,x in enumerate(constraints))
        w = add(T,v,1<<j)
        if w is not None:
            tags.append(w)
    free = [FULL]
    free += [sum(((y>>j)&1)<<y for y in range(256)) for j in range(8)]
    free += [sum(((before[y]&t).bit_count()&1)<<y for y in range(256))
             for t in tags]
    h, q = [], []
    for j in ob:
        hs = [0]*4
        d0 = 0
        for y in range(256):
            d0 |= ((delta[y]>>j)&1)<<y
            for x in range(1,5):
                a = 256*x+y
                if a<N:
                    hs[x-1] |= (((delta[a]^delta[y]^delta[256*x]^delta[0])>>j)&1)<<y
        h.append(hs)
        q.append(d0^(hs[0]&hs[1])^(hs[2]&hs[3]))
    return free,h,q,delta,ob,tags

def verify_values(h,q,delta,ob):
    errors = 0
    for i,j in enumerate(ob):
        for y in range(256):
            a = [(v>>y)&1 for v in h[i]]
            p = (q[i]>>y)&1
            for x in range(5):
                if 256*x+y>=N:
                    break
                low = ((delta[256*x]^delta[0])>>j)&1
                v = p^low^((int(x==1)^a[1])&(int(x==2)^a[0]))
                v ^= (int(x==3)^a[3])&(int(x==4)^a[2])
                errors += int(v != ((delta[256*x+y]>>j)&1))
    return errors

def fixed_search(st, seed, budget):
    free,h,q,delta,ob,tags = st
    high = [v for hs,qi in zip(h,q) for v in [*hs,qi]]
    G,B = [],{}
    for v in free:
        if add(B,v) is None:
            G.append(v)
    initial = len(G)
    target = len(basis(G+high))-initial
    rng = RNG(seed)
    paid = over = rounds = tests = seed_tests = 0
    while True:
        A = basis(G+high)
        if len(A)==len(B):
            break
        snap = G[:]
        kernels,pairs,progress = [],{},0
        for i,a in enumerate(snap):
            R = {}
            for j,b in enumerate(snap):
                p = a&b
                qr = rem(A,p)
                tests += 1
                if qr and i<j:
                    ent = pairs.setdefault(qr,{"p":p,"uses":0})
                    ent["uses"] += 1
                w = add(R,qr,p)
                if w is not None and w and add(B,w) is None:
                    G.append(w)
                    paid += 1
                    progress += 1
            kernels.append(R)
        rounds += 1
        if progress:
            continue
        if over>=budget or not pairs:
            break
        entries = [{"q":qr,**v,"tie":rng.get()} for qr,v in pairs.items()]
        entries.sort(key=lambda c:(-c["uses"],c["tie"]))
        pool = entries[:24]+[rng.choose(entries) for _ in range(24)]
        for _ in range(24):
            a,b = rng.choose(snap),rng.choose(snap)^rng.choose(snap)
            p = a&b
            qr = rem(A,p)
            if qr:
                pool.append(dict(q=qr,p=p,uses=0,tie=rng.get()))
        best = None
        for c in pool:
            Q = dict(B)
            add(Q,c["p"])
            hits = gain = 0
            for R in kernels:
                p = solve(R,c["q"])
                if p is not None:
                    hits += 1
                    gain += int(add(Q,p) is None)
            seed_tests += 1
            score = (gain,hits,-c["tie"])
            if best is None or score>best[0]:
                best = score,c
        p = best[1]["p"]
        assert add(B,p) is None
        G.append(p)
        paid += 1
        over += 1
    return dict(seed=seed,rank=target,initial=initial,over=over,
                paid=paid,gain=paid-over,missing=len(basis(G+high))-len(B),
                rounds=rounds,tests=tests,seedTests=seed_tests,
                errors=verify_values(h,q,delta,ob))

def joint_search(st, seed, budget):
    free,h,q,delta,ob,tags = st
    m = len(ob)
    assert m==30, "This port's joint search is for the rank-30 head banks."
    C, cols, G, V, VC, seq = {},[],[],{},{},[]
    rng = RNG(seed)
    def col(base,kind=-1,idx=-1):
        assert add(C,base&CARE,1<<len(cols)) is None, "care restriction dependence"
        cols.append((base,kind,idx))
    for a in free:
        if add(VC,a&CARE) is None:
            assert add(V,a) is None
            G.append(a)
            col(a)
    initial = len(G)
    for hs in h:
        for a in hs[:3]:
            col(a)
    for i in range(m):
        col(h[i][3],0,i)
        col(q[i],1,i)
    target_rank = len(C)-initial
    H3 = [sum(((hs[2]>>(195+u))&1)<<i for i,hs in enumerate(h))
          for u in range(61)]
    systems = [{} for _ in range(61)]
    over = gain = rounds = tests = seed_tests = feasibility = rejected = 0
    def compatible(p,commit=True):
        w = solve(C,p&CARE)
        assert w is not None
        base = A = B = 0
        for i in bit_indices(w):
            v,kind,j = cols[i]
            base ^= v
            if kind==0:
                A ^= 1<<j
            elif kind==1:
                B ^= 1<<j
        pending = []
        for u,S in enumerate(systems):
            v = A^(B&H3[u])
            b = ((p^base)>>(195+u))&1
            while v:
                bit = v&-v
                if bit not in S:
                    pending.append((u,bit,v,b))
                    break
                row,rhs = S[bit]
                v ^= row
                b ^= rhs
            if not v and b:
                return False
        if commit:
            for u,bit,v,b in pending:
                systems[u][bit] = v,b
        return True
    def take(a,b):
        nonlocal gain,feasibility,rejected
        p = a&b
        if not rem(VC,p&CARE):
            return False
        assert not rem(C,p&CARE)
        feasibility += 1
        if not compatible(p):
            rejected += 1
            return False
        assert add(VC,p&CARE) is None and add(V,p) is None
        G.append(p)
        seq.append((a,b,p,False))
        gain += 1
        return True
    while len(C)>len(VC):
        snap = rng.shuffle(G[:])
        kernels,pairs,progress = [],{},0
        for i,a in enumerate(snap):
            R,K = {},[]
            for j,b in enumerate(snap):
                p = a&b
                qr = rem(C,p&CARE)
                tests += 1
                if qr and i<j:
                    ent = pairs.setdefault(qr,dict(a=a,b=b,p=p,uses=0))
                    ent["uses"] += 1
                w = add(R,qr,b)
                if w is not None:
                    K.append(w)
                    progress += int(take(a,w))
            if len(K)>1:
                for _ in range(min(24,2*len(K))):
                    progress += int(take(a,rng.choose(K)^rng.choose(K)))
            kernels.append((a,R))
        rounds += 1
        if progress:
            continue
        if over>=budget or not pairs:
            break
        entries = [{"q":qr,**v,"tie":rng.get()} for qr,v in pairs.items()]
        entries.sort(key=lambda c:(-c["uses"],c["tie"]))
        pool = entries[:24]+[rng.choose(entries) for _ in range(24)]
        for _ in range(24):
            a,b = rng.choose(snap),rng.choose(snap)^rng.choose(snap)
            p = a&b
            qr = rem(C,p&CARE)
            if qr:
                pool.append(dict(q=qr,a=a,b=b,p=p,uses=0,tie=rng.get()))
        best = None
        for c in pool:
            Q = dict(VC)
            add(Q,c["p"]&CARE)
            hits = rg = 0
            for a,R in kernels:
                b = solve(R,c["q"])
                if b is not None:
                    hits += 1
                    rg += int(add(Q,(a&b)&CARE) is None)
            seed_tests += 1
            score = (rg,hits,-c["tie"])
            if best is None or score>best[0]:
                best = score,c
        c = best[1]
        p = c["p"]
        assert rem(C,p&CARE)
        col(p)
        assert add(VC,p&CARE) is None and add(V,p) is None
        G.append(p)
        seq.append((c["a"],c["b"],p,True))
        over += 1
    z = [0]*m
    for u,S in enumerate(systems):
        x = 0
        for bit,(row,rhs) in sorted(S.items(),reverse=True):
            if ((row&x).bit_count()&1)!=rhs:
                x ^= bit
        for i in bit_indices(x):
            z[i] |= 1<<(195+u)
    full = [v if kind<0 else v^z[i] if kind==0 else v^(h[i][2]&z[i])
            for v,kind,i in cols]
    F = basis(full)
    W = basis(full[:len(full)-over])
    bad = sum(bool(rem(F,p)) for p in G)
    gen = basis(free)
    bad_gen = 0
    for a,b,p,_ in seq:
        bad_gen += int(bool(rem(gen,a) or rem(gen,b) or (a&b)!=p))
        bad_gen += int(add(gen,p) is not None)
    hh = [hs[:3]+[hs[3]^z[i]] for i,hs in enumerate(h)]
    qq = [v^(h[i][2]&z[i]) for i,v in enumerate(q)]
    errors = verify_values(hh,qq,delta,ob)
    ranks = [len(S) for S in systems]
    report = dict(seed=seed,initial=initial,targetRank=target_rank,over=over,
                  gain=gain,paid=len(seq),missing=len(C)-len(VC),
                  fullRank=len(F),targetFullRank=len(W),generatedRank=len(gen),
                  completionEquations=sum(ranks),completionMin=min(ranks),
                  completionMax=max(ranks),bad=bad,badGen=bad_gen,errors=errors,
                  rounds=rounds,tests=tests,seedTests=seed_tests,
                  feasTests=feasibility,rejected=rejected)
    assert not (bad or bad_gen or errors)
    cert = {"free":[hex(v) for v in free],
            "generated":[dict(a=hex(a),b=hex(b),p=hex(p),extra=e)
                         for a,b,p,e in seq],
            "missing_cell_completion":[hex(v) for v in z],
            "completed_targets":[hex(v) for v in full[:len(full)-over]]}
    return report,cert

def main():
    p = argparse.ArgumentParser()
    p.add_argument("candidate_zip")
    p.add_argument("--bank",type=int,default=5,choices=[1,5,7,11])
    p.add_argument("--seeds",type=int,nargs="+",default=[1,17,12345])
    p.add_argument("--budget",type=int,default=22)
    p.add_argument("--mode",choices=["fixed","joint","both"],default="both")
    p.add_argument("--cert-dir",type=Path)
    args = p.parse_args()
    raw = Path(args.candidate_zip).read_bytes()
    blob = hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\0"+raw).hexdigest()
    assert blob==BLOB, (blob,BLOB)
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        words = np.load(io.BytesIO(z.read("dfthcsos/submission.npz")),
                        allow_pickle=False)["angle_words"]
    assert words.shape==(N,75)
    st = setup(table(words),args.bank)
    print(json.dumps({"blob":blob,"bank":args.bank,
                      "outputRank":len(st[4]),"tags":len(st[5])}))
    for seed in args.seeds:
        if args.mode in ("fixed","both"):
            print(json.dumps({"mode":"fixed",**fixed_search(st,seed,args.budget)}))
        if args.mode in ("joint","both"):
            report,cert = joint_search(st,seed,args.budget)
            print(json.dumps({"mode":"joint",**report}))
            if args.cert_dir:
                args.cert_dir.mkdir(parents=True,exist_ok=True)
                (args.cert_dir/f"bank{args.bank}_seed{seed}.json").write_text(
                    json.dumps({"report":report,**cert},indent=2)+"\n")
if __name__=="__main__":
    main()
