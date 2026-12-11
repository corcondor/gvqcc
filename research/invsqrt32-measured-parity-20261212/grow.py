from forced import *
from itertools import combinations
import ctypes as ct
def grow(p,n,limit=5,trials=300,keep=3,seed=123):
    so=ct.CDLL('./libgrow.so')
    res=np.zeros((keep,len(p)),np.int32)
    cnt=so.grow(ct.c_void_p(p.ctypes.data),len(p),ct.c_void_p(n.ctypes.data),len(n),limit,seed,trials,ct.c_void_p(res.ctypes.data),keep)
    print('group results',len(p),cnt,flush=True)
    return res[:max(cnt,0)]

def space(p):
    b = int(p[0])
    vv = [int(q) ^ b for q in p[1:]]
    basis = [1 << i for i in range(36) if i not in [18, 19, 20]]
    for v in vv:
        acc = [q for q in basis if (q & v).bit_count() & 1]
        if not acc:
            continue
        pivot = acc[0]
        basis = [q if q not in acc else q ^ pivot for q in basis if q != pivot]
    return basis


def plane(p, o):
    b = int(p[0])
    a = space(p)
    sig = np.zeros(len(o), dtype=np.uint32)
    for i, q in enumerate(a):
        sig |= (np.bitwise_count((o ^ b) & q) & 1).astype(np.uint32) << i
    if sig.min() == 0:
        return None
    return [(v, 1 ^ ((v & b).bit_count() & 1)) for v in a]


def shrink(forms, O):
    """Quotient by absent syndromes of Hamming weight at most four."""
    sig = np.zeros(len(O), np.uint32)
    for j, (v, inv) in enumerate(forms):
        sig |= ((np.bitwise_count(O & v) & 1) ^ (inv ^ 1)).astype(np.uint32) << j
    while True:
        if len(forms) < 26:
            occ = np.zeros(1 << len(forms), np.uint8)
            occ[sig] = 1
            found = next(
                (
                    q
                    for i in range(1, 5)
                    for q in combinations(range(len(forms)), i)
                    if not occ[sum(1 << b for b in q)]
                ),
                None,
            )
        else:
            found = next(
                ((j,) for j in range(len(forms)) if not np.any(sig == 1 << j)), None
            )
        if not found:
            break
        p = found[0]
        bot = (sig >> p) & 1
        for j in found[1:]:
            sig ^= bot << j
            forms[j] = (forms[j][0] ^ forms[p][0], forms[j][1] ^ forms[p][1] ^ 1)
        sig = (sig & ((1 << p) - 1)) | ((sig >> (p + 1)) << p)
        forms.pop(p)
    return forms



err,tol=t,t
F=B[:,:-1]
k=k[:-1]
def lp(c, base=r, init=None, niter=60):
    """Maximize uniform margin while adding violating constraints."""
    if init is None:
        init = np.union1d(
            np.arange(0, len(err), 1205), np.argsort(tol - abs(base))[:500]
        )
    I = init
    for step in range(niter):
        mat = F[I].astype(float)
        if c is not None:
            mat = np.c_[mat, c[I]]
        C = np.c_[np.vstack([mat, -mat]), np.ones(len(I) * 2)]
        rhs = np.r_[tol[I] - base[I], tol[I] + base[I]]
        t = linprog(
            -np.eye(1, C.shape[1], C.shape[1] - 1)[0],
            C,
            rhs,
            bounds=(-1e4, 1e4),
            method="highs",
        )
        if not t.success:
            raise RuntimeError(t.message)
        h = t.x[:-1]
        m = t.x[-1]
        e = base + F @ h[: len(k)].astype(np.float32)
        if c is not None:
            e += c * h[-1]
        margins = tol - abs(e)
        if margins.min() > m - 1e-3:
            return m, h, I, e
        failed = np.flatnonzero(margins < m - 1e-3)
        if len(failed) > 500:
            failed = failed[np.argpartition(margins[failed], 500)[:500]]
        I = np.union1d(I, failed)
    return m, h, I, e


def refine(words,p,n,groups):
    blocks=[]
    for i in range(max(groups)+1):
        targets=p[groups==i]
        banned=np.r_[n,p[groups!=i]]
        block=shrink(plane(targets,banned),banned)
        blocks.append(block)
    pred=A[:,27].copy()
    for block in blocks:
        flag=np.ones(len(t),np.uint8)
        for v,inv in block:
            flag &= (np.bitwise_count(words & v)&1)^inv
        pred ^= flag
    return blocks,pred
def inputs():
    s=list(map(json.loads,open('runs/sparse.jsonl')))
    for m in sorted({q['m'] for q in s}):
        yield min((q for q in s if q['m']==m),key=lambda q:q['n'])
    yield dict(h=start.tolist(),m=.02,seed=-1)
def solve(q,words,num=5,trials=400,keep=1):
    m=q['m']; h=np.array(q['h'])
    a,b=masks(h,m-.0018)
    p,n=words[a],words[b]
    print('m',m,flush=True)
    for j,g in enumerate(grow(p,n,num,trials,keep)):
        blocks,pred=refine(words,p,n,g)
        assert np.all(pred[a]!=A[a,27]) and np.all(pred[b]==A[b,27])
        mm,h,I,e=lp(pred)
        print(m,[len(u) for u in blocks],mm,flush=True)
        plan=dict(weights=h.tolist(),blocks=blocks,margin=mm,source=q,groups=g.tolist(),forced=int(a.sum()),banned=int(b.sum()))
        Path(f'runs/fit_{m}_{j}.json').write_text(json.dumps(plan))
if __name__=='__main__':
    words=words32() & np.uint64((1<<36)-1-(1<<20))
    for q in inputs():
        if q['m']<=.1:solve(q,words)
