"""A direction circuit and one independent element."""
from next import (axes, combined_mask, parallel, defaultdict, basis, span,
                  image, rows, cycles, rectangle, split, parse, closure, sha,
                  slice_test, xor, combinations, Path, sys, np, json)
from third import additive, projectors


def test(I, z, X, Y, mats, grid, T, U0, K, S):
    assert len(basis(S[i] for i in [*I,z])) == len(I)
    keep = set(range(len(mats))) - set(I) - {z}
    assert len(basis(U0 + [v for i in keep for v in (X[i],Y[i])])) == len(T)
    low = basis(image(a,grid[0]) for a in K)
    high = basis(image(a,[g[0] for g in grid]) for a in K)
    proj = projectors(low)
    A = mats[z]
    p0 = [0]+rows([0]+A, len(grid)-1)
    hv = basis(high+[m << 1 for m in A])
    low2 = span(basis(low+p0))
    L = basis(v >> 1 for v in p0)
    zero = [0]*len(grid)
    assert len(basis(A)) == 2
    remaining = []
    for r in range(2,len(I)+1,2):
        for J in combinations(I,r):
            for mask in (J,(*J,z)):
                M = [xor(mats[i][j] for i in mask) for j in range(7)]
                patterns = [0]+rows([0]+M,len(grid)-1)
                groups = defaultdict(set)
                for value,label in zip(patterns,p0):
                    groups[label].add(value)
                hits = []
                if len(basis(high+[m<<1 for m in M])) <= len(high)+2:
                    if additive(patterns,zero,zero,proj,high):
                        hits.append("bare")
                if parallel(M,A,high,low,hv,L,patterns,p0,groups):
                    if additive(patterns,p0,zero,proj,high):
                        hits.append("additive")
                gg = sorted(groups.items(), key=lambda kv: -len(kv[1]))
                if max(map(len,groups.values()))<=16 and any(
                        all((t != label or len(v) <= 5) and axes(v,t^label) for label,v in gg) for t in range(0,256,2)):
                    hits.append("independent")
                if len(set(patterns))<=64 and combined_mask(patterns,p0) and slice_test(patterns,low2,hv):
                    hits.append("combined")
                if len(set(patterns))<=16 and combined_mask(patterns,zero) and slice_test(patterns,span(low),high):
                    hits.append("only_h")
                if hits:
                    remaining.append((mask,hits))
    return remaining

if __name__=="__main__":
    root=Path(sys.argv[1])
    old=json.loads(Path(__file__).with_name("record.json").read_text())
    npz=root/"submission.npz"
    assert sha(npz)==old["submission_sha256"]
    words=np.load(npz,allow_pickle=False)["angle_words"]
    rec=old["banks"][-1]
    assert rec["bank"]==11
    path=root/"angle_k_11.kmb"
    assert rec["sha256"]==sha(path)
    _,F,G=parse(path,words,11)
    U0,_=split(F[:47])
    U,_=split(F)
    X,Y,S=zip(*G)
    P=[a&b for a,b,_ in G]
    grid=rectangle(U,11)
    mats=[cycles(grid,q) for q in P]
    T=basis([*U0,*X,*Y])
    K,_=closure(U0,T+P)
    I,=[I for I in rec["excluded"] if len(I)==6]
    out=[]
    for z in range(len(X)):
        if z in I:
            continue
        a=test(I,z,X,Y,mats,grid,T,U0,K,S)
        if a:
            out.append([z,a])
        print(z,a,file=sys.stderr)
    print(json.dumps(dict(bank=11,circuit=I,additional=len(X)-len(I),remaining=out),indent=2))
