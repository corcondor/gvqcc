"""Check mixed-product lower bounds by flattening the high index.

Expected layout: this file sits in a subdirectory directly below the directory
containing drop.py, or pass its directory on PYTHONPATH. The 15 KMB and NPZ
are external inputs; no network access is needed. No new circuit is produced.
"""
from pathlib import Path
import sys
import json
import argparse
import subprocess
from collections import defaultdict, Counter
from math import comb

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from drop import read, add, ids, app

def basis(values):
    b = {}
    for i, v in enumerate(values):
        add(b, v, 1 << i)
    return b

def divide(b, x):
    """Linear projection onto nonpivot columns, plus coordinates in b."""
    r = q = 0
    while x:
        i = x.bit_length()
        if i in b:
            y, z = b[i]
            x ^= y
            q ^= z
        else:
            t = 1 << (i - 1)
            x ^= t
            r ^= t
    return r, q

def kernel(values):
    b = {}
    for j, v in enumerate(values):
        x, y = add(b, v, 1 << j)
        if not x:
            yield y

def tensor(p, s):
    return sum((p << (12 * i)) for i in ids(s))

def col(w, x):
    return sum(((w >> (16 * y + x)) & 1) << y for y in range(76))

def high(w):
    return col(w, 0) ^ ((w & 1) * ((1 << 76) - 1))

def mixed(folder, k):
    v, steps, xy, controls, lin = read(folder, k)
    nh = max(z.bit_length() for pair in xy for z in pair) - 47
    assert 0 <= nh < len(controls)
    result = [w for j,w in enumerate(lin[11:46]) if j % 7 != 6]
    mask = (1 << 1219) - 1
    assert all((w >> 1219) == (w & mask) for pair in controls for w in pair)
    # An ordinary column has a constant difference from column 0 for
    # both inputs to every product. Obtain the split from the data.
    lookup = {w: high(w) for pair in controls for w in pair}
    ordinary = [x for x in range(16) if all(
        (col(w,x) ^ (((w >> x) & 1) * ((1 << 76) - 1))) == a
        for w, a in lookup.items())]
    assert len(ordinary) == 13 and ordinary[0] == 0
    def low(w):
        return sum((((w >> x) ^ w) & 1) << i
                   for i,x in enumerate(ordinary[1:]))
    groups = []
    low_out = []
    masks = []
    for i, (a,b) in enumerate(controls):
        x,y = lookup[a],lookup[b]
        p,q = low(a),low(b)
        if p == q:
            y ^= x
            q = 0
        pairs = [(h,l) for h,l in ((y,p),(x,q)) if h and l]
        if not pairs:
            continue
        assert i >= nh
        assert len(basis([h for h,l in pairs])) == len(pairs)
        s = sum(((v >> (47+i)) & 1) << j for j,v in enumerate(result))
        assert s
        groups.append([h for h,l in pairs])
        masks.append(s)
        low_out.extend(tensor(l,s) for h,l in pairs)
    return ordinary, groups, low_out, masks

def flat(groups, low_out, masks):
    m, d = len(groups), len(low_out)
    U = basis(low_out)
    assert len(U) == d and d in (2*m-2,2*m-3)
    C = [v for v,q in basis(masks).values()]
    rem = [[divide(U, tensor(1 << i, s))[0] for s in C] for i in range(12)]
    # Enumerate every low mask. For a fixed p the condition p x s in U
    # is a linear system on the output direction s.
    by_s = defaultdict(list)
    z = [0] * len(C)
    for j in range(1,4096):
        p = j ^ (j >> 1)
        b = (j & -j).bit_length()-1
        z = [a ^ b0 for a,b0 in zip(z,rem[b])]
        ker = list(kernel(z))
        for i in range(1,1 << len(ker)):
            s = app(C,app(ker,i))
            by_s[s].append(p)
    paired = [tensor(p,s) for s,A in by_s.items() if len(A)>1 for p in A]
    P = basis(paired)
    c = d-len(P)
    assert 1 <= c <= 3 and c > 2*m-2-d
    layers = Counter()
    if d == 2*m-3:
        # Build a coordinate map with P first, U/P second, and exterior
        # coordinates last. All vectors in U/P use at most three bits.
        B = {}
        for t in paired:
            add(B,t,0)
        next_bit = 1
        for t in low_out:
            if add(B,t,next_bit)[0]:
                next_bit <<= 1
        assert next_bit == 1 << c
        # For each exterior syndrome, accumulate all attainable residues
        # modulo P. Store a bit set of the at most 8 distinct residues.
        orbits = defaultdict(int)
        for s in by_s:
            columns = [divide(B,tensor(1 << i,s)) for i in range(12)]
            a = r = 0
            for j in range(1,4096):
                b = (j & -j).bit_length()-1
                y,t = columns[b]
                a ^= y
                r ^= t
                if a:
                    orbits[a] |= 1 << r
        for residues, n in Counter(orbits.values()).items():
            first = (residues & -residues).bit_length()-1
            rank = len(basis([r ^ first for r in ids(residues)]))
            layers[rank] += n
            if rank >= c:
                raise ValueError(('unresolved outside syndrome', residues))
    return dict(n=m, rank=d, paired_rank=len(P), quotient=c,
                rank_one=sum(map(len,by_s.values())),
                outside_ranks=dict(sorted(layers.items())))

def hi(groups):
    # Project 75 high coordinates to 64. Independence after projection
    # suffices. A collision after projection would be inconclusive.
    rows = [str(len(groups))]
    counts = []
    for a in groups:
        values = [app(a,j) >> 1 & ((1<<64)-1) for j in range(1,1<<len(a))]
        rows.append(' '.join(map(str,[len(values),*values])))
        counts.append(len(values))
    result = subprocess.run([str(Path(__file__).with_name('check_eight').resolve())],
        input='\n'.join(rows)+'\n', text=True, capture_output=True, check=True)
    # Independent count of the retained sums by size and residue.
    dp = [[0]*8 for _ in range(5)]
    dp[0][0] = 1
    for a in groups:
        for j in range(4,0,-1):
            for i in range(1,1<<len(a)):
                low = (app(a,i)>>1)&7
                for r in range(8):
                    dp[j][r^low] += dp[j-1][r]
    totals = [row[0] for row in dp]
    assert int(result.stdout) == sum(totals)
    return dict(counts=totals,
                subsets=sum(comb(len(groups),j) for j in range(1,9)))

def main():
    if not __debug__:
        raise SystemExit('Assertions required')
    p=argparse.ArgumentParser()
    p.add_argument('folder',type=Path)
    p.add_argument('--banks',type=int,nargs='+',default=[2,3,4,6,8,9,10,12,13,14])
    args=p.parse_args()
    out=[]
    for k in args.banks:
        cols,groups,T,S=mixed(args.folder,k)
        r=flat(groups,T,S)
        out.append(dict(bank=k,ordinary=cols,**r,**hi(groups)))
        print('bank',k,r,file=sys.stderr,flush=True)
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    main()
