import sys, os, random, time, subprocess
from pathlib import Path

from inner import *
from adapt import augment
import json, itertools
SCR = Path(__file__).resolve().parent
TARGET_EXE=str(SCR/'target_step_omp')
SOLVE_S2=str(SCR/'s4')
N1219=1219
BANK = int(sys.argv[1]) if len(sys.argv) > 1 else 7
SEED_START = int(sys.argv[2]) if len(sys.argv) > 2 else 1
t0 = time.time()
N = 1219; MALL = (1 << N) - 1
wk = getwords(BANK); wp = getwords(BANK - 1)
dk = [wk[i] ^ wp[i] for i in range(35)]
data30 = [dk[i] for i in range(35) if i % 7 < 6]
tags = [wk[i*7 + 5] ^ wk[i*7 + 6] for i in range(5)]

a_bits = [sum(((a >> b) & 1) << a for a in range(N)) for b in range(11)]
B_hi = [MALL, a_bits[0], a_bits[1], a_bits[2], a_bits[3], a_bits[7]] + tags
p1_mask=888
lin_p1 = 0
for i in range(len(B_hi)):
    if (p1_mask >> i) & 1: lin_p1 ^= B_hi[i]
p1_1219 = a_bits[10] & lin_p1
p2_1219 = p1_1219 & a_bits[5]
p3_1219 = p1_1219 & a_bits[6]

rm = {}
for a in range(N):
    hi = a & ~((1 << 4) | (1 << 5) | (1 << 6))
    v1 = (p1_1219 >> a) & 1
    v2 = (p2_1219 >> a) & 1
    v3 = (p3_1219 >> a) & 1
    lo = ((a >> 4) & 1) | ((((a >> 5) & 1) ^ v2) << 1) | ((((a >> 6) & 1) ^ v3) << 2)
    rm.setdefault((hi, v1, v2, v3), {})[lo] = a

sorted_items = sorted(rm.items(), key=lambda it: ({8: 0, 4: 1, 2: 2, 1: 3}[len(it[1])], it[0]))
rows = [d for _, d in sorted_items]
nr = len(rows)
n_f8, n_s4, n_s2, n_s1 = 134, 10, 52, 3
assert (sum(len(d)==8 for d in rows), sum(len(d)==4 for d in rows), sum(len(d)==2 for d in rows), sum(len(d)==1 for d in rows)) == (n_f8, n_s4, n_s2, n_s1)
# Complete the first 4-point row with zero differences in missing cells.
n_f8+=1
n_s4-=1
rng=random.Random(SEED_START)
def log(*a):print('bank',BANK,round(time.time()-t0,2),*a,flush=True)
cache=SCR/f'run{BANK}.{SEED_START}'
cache.mkdir(exist_ok=True)

M_f8 = []
for r in range(n_f8):
    d = rows[r]; row210 = 0
    for j in range(30):
        v0 = (data30[j] >> d[0]) & 1
        for lo in range(1, 8):
            if (((data30[j] >> d.get(lo,d[0])) & 1) ^ v0):
                row210 |= (1 << (7*j + (lo - 1)))
    M_f8.append(row210)
diffs = [r ^ M_f8[0] for r in M_f8[1:]]
V_perp = orth(diffs, 210)

def solve_gf2(A_rows, b_bits, n_vars):
    piv = {}
    for row, rhs in zip(A_rows, b_bits):
        r = row; y = rhs
        while r:
            bl = r.bit_length()
            if bl in piv: pr, py = piv[bl]; r ^= pr; y ^= py
            else: piv[bl] = (r, y); break
        else:
            if y: return None, None
    rref = {}
    for c in sorted(piv.keys()):
        r, y = piv[c]
        for c2 in list(rref.keys()):
            if (r >> (c2 - 1)) & 1:
                r2, y2 = rref[c2]; r ^= r2; y ^= y2
        rref[c] = (r, y)
    x0 = 0
    for c, (r, y) in rref.items():
        if y: x0 |= (1 << (c - 1))
    piv_set = {c - 1 for c in rref.keys()}
    nulls = []
    for f in range(n_vars):
        if f in piv_set: continue
        v = 1 << f
        for c, (r, _) in rref.items():
            if (r >> f) & 1: v |= (1 << (c - 1))
        nulls.append(v)
    return x0, nulls

def to_rows(v1219, m_rows): return sum((((v1219 >> rows[r][0]) & 1) << r) for r in range(m_rows))
fix14_1219 = [MALL, a_bits[0], a_bits[1], a_bits[2], a_bits[3], a_bits[7], a_bits[8], a_bits[9], a_bits[10]] + tags
fix14_f8 = [to_rows(v, n_f8) for v in fix14_1219]
fix14_144 = [to_rows(v, n_f8 + n_s4) for v in fix14_1219]
fix14_199 = [to_rows(v, nr) for v in fix14_1219]

def eval_vec(xv, hu_f8, hv_f8, coeff_H_f8):
    hu = sum((((hu_f8[i] & xv).bit_count() & 1) << i) for i in range(94))
    hv = sum((((hv_f8[i] & xv).bit_count() & 1) << i) for i in range(94))
    cH = sum((((coeff_H_f8[j] & xv).bit_count() & 1) << j) for j in range(30))
    return hu, hv, cH

def call_solve_s2(U_free, hv_K_list, cH_K_list, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms, max_trials=4000000, seed=1, many=False):
    hu0, hv0, cH0 = eval_vec(x0, hu_f8, hv_f8, coeff_H_f8)
    U_eval = [eval_vec(u, hu_f8, hv_f8, coeff_H_f8) for u in U_free]
    nU = len(U_free); nK = len(hv_K_list)
    M64 = (1 << 64) - 1
    lines = [f"{nU} {nK} {max_trials} {seed:x}"]
    lines.append(f"{tgt0:x} {hu0 & M64:x} {hu0 >> 64:x} {hv0 & M64:x} {hv0 >> 64:x} {cH0:x}")
    lines.append(" ".join(f"{t:x}" for t in tms))
    for hu, hv, cH in U_eval:
        lines.append(f"{hu & M64:x} {hu >> 64:x} {hv & M64:x} {hv >> 64:x} {cH:x}")
    for hv, cH in zip(hv_K_list, cH_K_list):
        lines.append(f"{hv & M64:x} {hv >> 64:x} {cH:x}")
    p = subprocess.run([str(SCR/"s2all") if many else SOLVE_S2], input=("\n".join(lines) + "\n").encode(), capture_output=True)
    if p.returncode != 0: return None
    if many:return [tuple(int(x,16)for x in row.split()) for row in p.stdout.decode().splitlines()]
    m_hex, cm_hex = p.stdout.decode().strip().split()
    return int(m_hex, 16), int(cm_hex, 16)
def call_target_step(U_vecs, P_checks, Q_checks, n_bits, max_trials=5000000, seed=42, pair=False):
    d = len(U_vecs); m = len(P_checks); q = len(Q_checks)
    assert m <= 128 and q <= 64 and d <= 128
    piP = [sum((((p >> b) & 1) << pi) for pi, p in enumerate(P_checks)) for b in range(n_bits)]
    piQ = [sum((((qc >> b) & 1) << qi) for qi, qc in enumerate(Q_checks)) for b in range(n_bits)]
    M64 = (1 << 64) - 1
    lines = [f"{d} {m} {max_trials} {seed:x}"]
    for i in range(d):
        lines.append(" ".join(f"{apply(piP, U_vecs[i] & U_vecs[j]) & M64:x} {apply(piP, U_vecs[i] & U_vecs[j]) >> 64:x}" for j in range(d)))
    for i in range(d):
        lines.append(" ".join(f"{apply(piQ, U_vecs[i] & U_vecs[j]):x}" for j in range(d)))
    p = subprocess.run([str(SCR/"collision") if pair else TARGET_EXE], input=("\n".join(lines) + "\n").encode(), capture_output=True)
    if p.returncode != 0: return None
    out_s = p.stdout.decode().strip()
    if not out_s: return None
    toks = out_s.split()
    if len(toks) < 4: return None
    if pair:return tuple(int(x,16)for x in toks)
    return (int(toks[0], 16) | (int(toks[1], 16) << 64)), (int(toks[2], 16) | (int(toks[3], 16) << 64))
lo_mon = [[lo&1, (lo>>1)&1, (lo>>2)&1, (lo&1)&((lo>>1)&1), (lo&1)&((lo>>2)&1), ((lo>>1)&1)&((lo>>2)&1), (lo&1)&((lo>>1)&1)&((lo>>2)&1)] for lo in range(1, 8)]
B7 = {}
for j in range(7): add(B7, sum(lo_mon[i][j]<<i for i in range(7)), 1<<j)
def pt2L7(pt7): return red(B7, pt7)[1]


def tensor(u,t):return sum(u<<(7*j) for j in ids(t))
def variants(original):
    yield original
    # Vary the last four pairs inside the 98-dimensional all-high subspace.
    P=orth([tensor(w,t) for u,v,t in original for w in (u,v)],210)
    pairs=[]
    for u,v in itertools.combinations([8,16,24,32,64,96,40,48,56,72,80,88,104,112,120],2):
        if v>(u^v):continue
        K=orth([sum(((p>>(7*j)&w).bit_count()%2)<<j for j in range(30)) for p in P for w in (u,v)],30)
        if K:pairs.append((u,v,K))
    pairs=pairs*4
    for _ in range(100):
        chosen=list(original[:90])
        B=bs([tensor(w,t) for u,v,t in chosen for w in (u,v)])
        rng.shuffle(pairs)
        for u,v,K in pairs:
            for _ in range(4):
                t=apply(K,rng.randrange(1,1<<len(K)))
                x,y=tensor(u,t),tensor(v,t)
                if all(red(B,z)[0] for z in [x,y,x^y]):
                    add(B,x);add(B,y);chosen.append((u,v,t));break
            if len(chosen)==94:yield chosen;break
def growth_checkpoint(load_parent=True):
    growth, mixed, masks = json.loads((cache/('parent.json' if load_parent else 'grow.json')).read_text())
    return growth, mixed, {int(r): x for r,x in masks.items()}

def inputs():
    if (cache/'parent.json').exists():
        yield growth_checkpoint()[1];return
    paths=sorted((SCR.parent/'p22').glob(f'bank{BANK}.json'))+sorted((SCR.parent/'p22').glob(f'bank{BANK}_*.json'))
    assert paths, BANK
    for p in paths:
        yield from variants(json.loads(p.read_text())['gates'])
for attempt,gates in enumerate(inputs()):
    B_W={}
    for i,(pu,pv,t) in enumerate(gates):
        for side,pt in enumerate([pu,pv]):
            assert add(B_W,tensor(pt,t),1<<(2*i+side))[0]
    assert len(B_W)==188
    C_lo = 0
    for pu, pv, t in gates:
        and_uv = pu & pv
        if and_uv: C_lo ^= sum((and_uv << (7*j)) for j in ids(t))
    coeff_L = M_f8[0] ^ C_lo
    hu_f8 = [0] * 94; hv_f8 = [0] * 94
    for r in range(n_f8):
        rem, mask = red(B_W, M_f8[r] ^ coeff_L ^ C_lo)
        assert rem == 0
        for i in range(94):
            if (mask >> (2*i)) & 1: hv_f8[i] |= (1 << r)
            if (mask >> (2*i + 1)) & 1: hu_f8[i] |= (1 << r)
    coeff_H_f8 = [0] * 30
    for r in range(n_f8):
        a0 = rows[r][0]
        val = sum((((data30[j] >> a0) & 1) << j) for j in range(30))
        for i in range(94):
            if ((hu_f8[i] >> r) & 1) and ((hv_f8[i] >> r) & 1): val ^= gates[i][2]
        for j in range(30):
            if (val >> j) & 1: coeff_H_f8[j] |= (1 << r)


    S_hu = fix14_f8 + hu_f8
    K_hv135 = orth(S_hu, n_f8)
    E_lo = {lo: [XX(hu_f8[i] for i, (pu, pv, t) in enumerate(gates) if ((t >> j) & 1) and ((pv >> (lo - 1)) & 1)) for j in range(30)] for lo in [1, 2, 3]}
    tms = [g[2] for g in gates]
    hv_K135 = [sum((((hv_f8[i] & e).bit_count() & 1) << i) for i in range(94)) for e in K_hv135]
    cH_K135 = [sum((((coeff_H_f8[j] & e).bit_count() & 1) << j) for j in range(30)) for e in K_hv135]
    x_s4 = {}; s4_ok = True
    for r in range(n_f8, n_f8 + n_s4):
        d = rows[r]; a0 = d[0]
        A = list(fix14_f8); b = [((v >> a0) & 1) for v in fix14_1219]
        for lo in [1, 2, 3]:
            for j in range(30):
                A.append(E_lo[lo][j])
                b.append(((data30[j] >> d[lo]) & 1) ^ ((data30[j] >> a0) & 1) ^ ((coeff_L >> (7*j + lo - 1)) & 1))
        x0, nulls = solve_gf2(A, b, n_f8)
        if x0 is None: s4_ok = False; break
        Bk = bs(K_hv135); U_free = []
        for nv in nulls:
            if red(Bk, nv)[0] != 0: add(Bk, nv); U_free.append(nv)
        tgt0 = sum((((data30[j] >> a0) & 1) << j) for j in range(30))
        res = call_solve_s2(U_free, hv_K135, cH_K135, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms, max_trials=1<<18, seed=1000+r)
        if res is None: s4_ok = False; break
        m, cm = res; xs = x0
        for bi in ids(m): xs ^= U_free[bi]
        for ei in ids(cm): xs ^= K_hv135[ei]
        x_s4[r] = xs
    if not s4_ok:
        if attempt%10==0:log("S4",attempt,len(x_s4),len(K_hv135))
        continue

    if (cache/"parent.json").exists():x_s4=growth_checkpoint()[2]
    log('S4 solved',attempt,len(K_hv135))
    break
else:raise ValueError('need alternative gate sets')
def ext144(v_f8):
    v = v_f8
    for r in range(n_f8, n_f8 + n_s4):
        if (v_f8 & x_s4[r]).bit_count() & 1: v |= (1 << r)
    return v

H_144 = [ext144(1 << i) for i in range(n_f8)]
hu_144 = [ext144(hu_f8[i]) for i in range(94)]
hv_144 = [ext144(hv_f8[i]) for i in range(94)]
E1_144 = [ext144(E_lo[1][j]) for j in range(30)]

def simple(U,U199):
    """All basic nonzero quadratic products over the 14 known directions,
    modulo the linear span. Keep those whose restriction belongs to H144.
    """
    d=len(U)
    lim=(1<<d)-1
    high={}
    B=bs(U199)
    prods={}
    Q=orth(H_144,144)
    for i in range(1,d):
        for j in range(1,d):
            high[i,j]=sum(((u&U[i]&U[j]).bit_count()%2)<<k for k,u in enumerate(Q))
    cols=[0]*d
    for t in range(1,1<<(d-1)):
        a=(t^(t>>1))<<1
        j=(t&-t).bit_length()
        for i in range(1,d):cols[i]^=high[i,j]
        ker=null(cols[1:]);W=[0]
        if len(ker)>16:raise ValueError(len(ker))
        for z in ker:W.extend([w^(z<<1) for w in W])
        x=apply(U199,a)
        for b in W[1:]:
            if a>=b or b>=a^b:continue
            p=x&apply(U199,b)
            v=red(B,p)[0]
            if v:prods[v]=(a,b)
    return prods
def stats(U,G):
 prods=simple(U,G)
 W=[p & ((1<<144)-1) for p in prods]
 print('dim',len(U),len(W),rank(U+W)-len(U),rank(G+list(prods))-len(G))
 return prods
if __name__=='__main__':
 U=fix14_144; G=fix14_199
 prods=stats(U,G)
 found={}
 W=[p & ((1<<144)-1) for p in prods]
 B={i:(v,0)for i,(v,z) in bs(U+W).items()};BB=bs(U+W)
 for a,b in prods.values():
    x=apply(G,a)&apply(G,b)
    k=rank([red(B,z&x)[0] for z in U])
    if k not in found:found[k]=(a,b)
 print(found)
 for k,(a,b) in sorted(found.items()):
    x=apply(G,a)&apply(G,b);print(k,a,b,end=' ')
    stats(U+[x&((1<<144)-1)],G+[x])
