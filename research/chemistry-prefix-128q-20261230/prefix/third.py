"""Last minimal dependency at Bank 11, third independent XOR."""
from collections import defaultdict
from itertools import combinations
import json
from pathlib import Path
import sys
import numpy as np
from free import (basis, closure, cycles, image, parse, put, rectangle, rows,
                  sha, slice_test, span, split, xor)
from next import axes, combined_mask


def projectors(low):
    nonzero = sorted(set(span(basis(w ^ ((w & 1)*255) for w in low))) - {0})
    out = []
    for x,y in combinations(nonzero,2):
        if y < (x^y):
            # Zero-first-column labels are encoded as even integers.
            out.append(tuple(min(j,j^x,j^y,j^x^y) for j in range(256)))
    assert len(out)==35
    return out


def compatible(patterns, P, R, u, v, pi, target, high):
    # For each row list all possible residuals, requiring the same projected offset.
    possible = []
    for m,p,r in zip(patterns,P,R):
        a,b = p^u,r^v
        q = m ^ (a&b)
        candidates=[t for t in (q,q^a,q^b,q^a^b) if pi[t]==target]
        assert candidates
        possible.append(candidates)
    # Each coordinate, where fixed, must be a restriction of the high space.
    for j in range(1,8):
        mask = val = 0
        for i,opts in enumerate(possible):
            if all((q^opts[0])>>j&1 == 0 for q in opts):
                mask |= 1<<i
                val |= ((opts[0]>>j)&1)<<i
        piv={}
        for z in high:
            put(piv,z&mask)
        if put(piv,val)[0]:
            return False
    return True


def additive(patterns, P, R, proj, high, counts=None):
    classes = defaultdict(set)
    for m,p,r in zip(patterns,P,R):
        classes[p,r].add(m)
    data = []
    for (p,r),group in classes.items():
        center = next(iter(group))
        data.append((p,r,center,basis(m^center for m in group)))
    data.sort(key=lambda v:-len(v[3]))
    if len(data[0][3])>4:
        return False
    all_low=set(range(0,256,2))
    for pi in proj:
        U,V = all_low,all_low
        records = []
        for p,r,center,diffs in data:
            b = basis(pi[d] for d in diffs)
            if len(b)>2:
                break
            if len(b)==2:
                H = set(span(b))
                U = {u for u in U if pi[p^u] in H}
                V = {v for v in V if pi[r^v] in H}
                if not U or not V:
                    break
            records.append((p,r,center,b))
        else:
            for u in U:
                for v in V:
                    offset = None
                    for p,r,center,b in records:
                        z,t = p^u,r^v
                        A = {0,pi[z],pi[t],pi[z]^pi[t]}
                        if not all(j in A for j in b):
                            break
                        coset = {pi[center^(z&t)]^a for a in A}
                        offset = coset if offset is None else offset & coset
                        if not offset:
                            break
                    else:
                        if counts is not None:
                            counts["low_pairs"] += 1
                            counts["offset_cases"] += len(offset)
                        if any(compatible(patterns,P,R,u,v,pi,target,high) for target in offset):
                            return True
    return False


def inspect(I, masks, mats, grid, K):
    def matrix(J):
        return [xor(mats[i][j] for i in J) for j in range(7)]
    def pat(mat):
        return [0]+rows([0]+mat,len(grid)-1)

    low = basis(image(a,grid[0]) for a in K)
    high = basis(image(a,[r[0] for r in grid]) for a in K)
    proj = projectors(low)
    prior = [matrix(v) for v in masks]
    labels = [pat(q) for q in prior]
    zero = [0]*len(grid)
    results=[]
    for r in range(2,len(I)+1,2):
        for J in combinations(I,r):
            if list(J) in masks:
                continue
            M = matrix(J)
            patterns = pat(M)
            hits = []
            for j, p in enumerate(labels):
                if j and additive(patterns,p,zero,proj,high):
                    hits.append(f"add-{j}")
                if combined_mask(patterns,p) and slice_test(patterns,span(basis(low+p)),basis(high+[m<<1 for m in prior[j]])):
                    hits.append(f"combined-{j}")
                by=defaultdict(set)
                for y,x in zip(p,patterns):
                    by[y].add(x)
                gg=sorted(by.items(),key=lambda kv: -len(kv[1]))
                if any(all(axes(v,t^label) for label,v in gg)for t in range(0,256,2)):
                    hits.append(f"independent-{j}")
            if additive(patterns,labels[0],labels[1],proj,high):
                hits.append('both')
            if hits:
                results.append([J,hits])
    return results

if __name__ == "__main__":
    root=Path(sys.argv[1])
    npz=root/"submission.npz"
    record = json.loads(Path(__file__).with_name("record.json").read_text())
    prior = json.loads(Path(__file__).with_name("second.json").read_text())
    case, = [r for r in prior if r["remaining"]]
    assert case["bank"] == 11 and case["first"] == [57,72]
    assert [v["mask"] for v in case["remaining"]] == [[51,57],[51,72]]
    assert all(v["additive"] and not (v["independent"] or v["combined"])
               for v in case["remaining"])
    assert sha(npz) == record["submission_sha256"]
    assert sha(root/"angle_k_11.kmb") == record["banks"][-1]["sha256"]
    words=np.load(npz,allow_pickle=False)["angle_words"]
    _,F,G=parse(root/"angle_k_11.kmb",words,11)
    U0,_=split(F[:47])
    U,_=split(F)
    X,Y,_=zip(*G)
    P=[a&b for a,b,_ in G]
    grid=rectangle(U,11)
    mats=[cycles(grid,q) for q in P]
    T=basis([*U0,*X,*Y])
    K,_=closure(U0,T+P)
    low = basis(image(a,grid[0]) for a in K)
    high = basis(image(a,[r[0] for r in grid]) for a in K)
    proj = projectors(low)
    def pat(I):
        columns = [xor(mats[i][j] for i in I) for j in range(7)]
        return [0]+rows([0]+columns,len(grid)-1)
    masks = [case["first"]]+[v["mask"] for v in case["remaining"]]
    records = []
    zero = [0]*len(grid)
    for J in masks[1:]:
        for controls in ([],masks[0]):
            counts = dict(low_pairs=0,offset_cases=0)
            kept = additive(pat(J),pat(controls),zero,proj,high,counts)
            records.append(dict(candidate=J,prior=controls,**counts,survived=kept))
            assert not kept
    out = inspect(case["indices"],masks,mats,grid,K)
    assert not out
    print(json.dumps(dict(bank=11,indices=case["indices"],planes=len(proj),
                          high_dimension=len(high),second_check=records,
                          third_masks=124,third_survivors=out),indent=2))
