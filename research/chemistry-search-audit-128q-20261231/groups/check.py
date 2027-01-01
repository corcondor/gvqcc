"""Address changes only. No cost or chemical accuracy is inferred."""
from collections import Counter
from itertools import permutations, product
import json

N = 1219
FIRST = 76


def group(x):
    return (x - FIRST) // 127


def table(columns):
    """Images of the low-to-high unit vectors, extended by XOR."""
    a = [0]
    for c in columns:
        a += [v ^ c for v in a]
    return a


def check_map(columns):
    v = table(columns)
    assert len(columns) == 11 and len(set(v)) == 2048
    assert sorted(v[:FIRST]) == list(range(FIRST))
    assert sorted(v[:N]) == list(range(N))
    return tuple(x for x in range(FIRST, N) if group(v[x]) != group(x))


def old_masks():
    affine = set()
    for c in range(128, 2048, 128):
        if (c & 1216).bit_count() % 2:
            continue
        for m in range(1, 64):
            a = tuple(m if (c >> j) & 1 else 0 for j in range(7, 11))
            assert a[3] == a[0]
            affine.add(a[:3])
    new_cx = {(0, 1 << j, 0) for j in range(6)}
    new_cx |= {(0, 0, 1 << j) for j in range(6)}
    new_cx |= {(0, 1, 1), (0, 2, 1), (0, 1, 2)}
    assert (len(affine), len(new_cx), len(affine & new_cx)) == (441, 15, 13)
    return affine, new_cx


def full_pointwise():
    # Permutations of upper blocks preserving 0..8 and fixing 9.
    upper = []
    for j, k in permutations(range(2, 8), 2):
        b = table([1, j, k, 8])
        if len(set(b)) == 16:
            upper.append(b)
    assert len(upper) == 24 and upper[0] == list(range(16))
    assert all(sum(b[x] != x for x in range(1, 9)) >= 4 for b in upper[1:])
    assert all(sum(table([i,j,k,i])[1:9]) >= 4 for i,j,k in product(range(2),repeat=3) if i or j or k)
    return dict(including_identity=len(upper)*128**3, other_upper_min_bound=4*68,
                upper_identity_bit6_min_bound=4*106)


def shears():
    old, newer = old_masks()
    # In upper block u the two-body group boundary is at 76-u in a 128-row block.
    # With the high bit of the low part fixed, only its last half can cross.
    diff = {u: [tuple(128*u+64+i for i in range(64)
                      if (i < 12-u) != ((i ^ m) < 12-u))
                for m in range(64)] for u in range(1, 9)}
    ids = {u: {v:k for k,v in enumerate(diff[u])} for u in (1,3,5)}
    assert all(len(x)==64 for x in ids.values())
    seen = set()
    counts = Counter()
    top = {}
    for a,b,c in product(range(64),repeat=3):
        if not (a or b or c):
            continue
        A = table([a,b,c,a])
        assert A[9] == 0
        rank = len(set(A)).bit_length()-1
        assert ((a,b,c) in old) == (rank == 1)
        # Derive a unique signature using only changed-membership sets, not A itself.
        key = tuple(ids[u][diff[u][A[u]]] for u in (1,3,5))
        assert key not in seen
        seen.add(key)
        changes = sum(len(diff[u][A[u]]) for u in range(1,9))
        counts[rank,changes] += 1
        if rank not in top or top[rank][0]>changes:
            top[rank]=(changes,[])
        if top[rank][0]==changes:
            moved = sum((diff[u][A[u]] for u in range(1,9)),())
            cols = [1<<i for i in range(7)] + [128^a,256^b,512^c,1024^a]
            assert check_map(cols) == moved
            top[rank][1].append(dict(masks=[a,b,c], addresses=moved, seen_before=(a,b,c) in old|newer))
    sections = []
    for r in (1,2,3):
        best,winners = top[r]
        sections.append(dict(rank=r,count=sum(v for (k,_),v in counts.items() if k==r),
                             minimum=best,n_best=len(winners),known_best=sum(w['seen_before'] for w in winners),
                             examples=winners))
    assert [z['count'] for z in sections] == [441,27342,234360]
    assert len(seen)==64**3-1
    return dict(nonidentity=len(seen), distinct_memberships=len(seen), affine=len(old),
                later=len(newer),union=len(old|newer),unseen=len(seen)-len(old|newer),
                by_rank=sections), {t["addresses"] for t in top[1][1]}


def setwise(old):
    # Enumerate all induced boundary actions with <=4 changed rows.
    # See README_ja.md for the reduction of the full affine group to this set.
    reps = {}
    for e1,e2 in permutations((1,2,3),2):
      for e4,e8 in permutations(range(4,16),2):
        if e4^e8 < 4:
            continue
        p = table([e1,e2,e4,e8])
        assert len(set(p)) == 16
        w = p[3]^3
        change = {u:[tuple(128*u+64+i for i in range(16)
                       if (i<12-u) != ((p[i]^z)<12-u))
                   for z in range(16)] for u in range(1,9)}
        for offset in range(4):
            v = p[12]^12^offset
            assert {p[i]^v for i in range(12)} == set(range(12))
            assert {p[i]^w for i in range(3)} == set(range(3))
            for x,y in product(range(16),repeat=2):
                partial = sum(len(change[u][z]) for u,z in ((1,x),(2,x^y^v),(3,y),(8,x^v^w)))
                if partial > 4:
                    continue
                for z in range(16):
                    shifts = [v,x,x^y^v,y,x^z^v,z,y^z^v,x^y^z,x^v^w,w]
                    if partial+sum(len(change[u][shifts[u]]) for u in (4,5,6,7)) > 4:
                        continue
                    moved = sum((change[u][shifts[u]] for u in range(1,9)),())
                    if not moved:
                        continue
                    cols = [e1,e2,e4,e8,16,32,64^v,128^v^x,256^x^y,512^x^z,1024^w^x]
                    assert check_map(cols) == moved
                    assert len(moved)==4
                    reps.setdefault(moved, cols)
    assert len(reps)==14 and old < set(reps)
    return dict(minimum_positive=4,distinct_minimal_memberships=len(reps),
                new=[dict(addresses=m, columns=reps[m]) for m in sorted(set(reps)-old)])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run Python without -O')
    result, old = shears()
    print(json.dumps(dict(shears=result,pointwise=full_pointwise(),setwise=setwise(old)), indent=2))
