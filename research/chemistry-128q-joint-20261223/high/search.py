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
assert tags == [wp[i*7 + 5] ^ wp[i*7 + 6] for i in range(5)]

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
rng=random.Random(SEED_START)
def log(*a):print('bank',BANK,round(time.time()-t0,2),*a,flush=True)
cache=SCR/f'h89b{BANK}.{SEED_START}'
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
    for _ in range(2400):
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
def growth_checkpoint():
    growth, mixed, masks = json.loads((cache/'grow.json').read_text())
    return growth, mixed, {int(r): x for r,x in masks.items()}

def inputs():
    if (cache/'grow.json').exists():
        yield growth_checkpoint()[1];return
    for path in [SCR/f'run{BANK}.1'/'grow.json',SCR/f'S4_{BANK}.json']:
        if path.exists():
            yield json.loads(path.read_text())[1];return
    paths=sorted((SCR/'p22').glob(f'bank{BANK}.json'))+sorted((SCR/'p22').glob(f'bank{BANK}_*.json'))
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

    if (cache/"grow.json").exists():x_s4=growth_checkpoint()[2]
    log('S4 solved',attempt,len(K_hv135))
    (SCR/f'S4_{BANK}.json').write_text(json.dumps([attempt,gates,x_s4]))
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

def find_chain_link(cur_144, cur_199, tail_set, n_iters=75):
    """Look for the next quadratic relation supported on a small tail."""
    prods_144 = []; prods_199 = []; Bp = bs(cur_144)
    for i in range(len(cur_144)):
        for j in range(i):
            v144 = cur_144[i] & cur_144[j]
            if red(Bp, v144)[0]: add(Bp, v144); prods_144.append(v144); prods_199.append(cur_199[i] & cur_199[j])
    B_t = dict(B_H144_z); Q_f8 = []; Q_199 = []
    B_ex = bs(U_f8_loc + [v & M135 for v in cur_144])
    for idx, v in enumerate(prods_144):
        r, cm = red(B_t, v, 1 << idx, add=True)
        if r == 0:
            vf = apply(prods_144, cm) & M135
            if red(B_ex, vf)[0]: add(B_ex, vf); Q_f8.append(vf); Q_199.append(apply(prods_199, cm))
    B_both = {}; deps = []
    for idx, v in enumerate(cols_rem):
        r, cm = red(B_both, v, 1 << idx, add=True)
        if r == 0: deps.append(cm)
    for qi, vf in enumerate(Q_f8):
        r, cm = red(B_both, vf, 1 << (len(cols_rem) + qi), add=True)
        if r == 0: deps.append(cm)
    outside_idx = [i for i, g in enumerate(rem_gates) if g not in tail_set]
    inside_idx = [i for i, g in enumerate(rem_gates) if g in tail_set]
    out_mask = sum((3 << (17 + 2 * i)) for i in outside_idx)
    def out_gw(cm):
        m = (cm & out_mask) >> 17
        return ((m | (m >> 1)) & M_EV).bit_count()
    best_add = 99; best_cands = {}
    for it in range(n_iters):
        p1 = list(outside_idx); rng.shuffle(p1); p2 = list(inside_idx); rng.shuffle(p2)
        arr = deps[:]; piv = 0
        for gi in p1 + p2:
            for side in (0, 1):
                if piv == len(arr): break
                bit = 1 << (17 + 2 * gi + side)
                fnd = next((r for r in range(piv, len(arr)) if arr[r] & bit), -1)
                if fnd != -1:
                    arr[piv], arr[fnd] = arr[fnd], arr[piv]; pv = arr[piv]
                    for r in range(len(arr)):
                        if r != piv and (arr[r] & bit): arr[r] ^= pv
                    piv += 1
        for i in range(len(arr)):
            vi = arr[i]
            if (vi >> len(cols_rem)) != 0:
                aw = out_gw(vi)
                if aw <= best_add + 2: best_cands[vi >> len(cols_rem)] = (aw, vi)
                if aw < best_add: best_add = aw
            for j in range(i + 1, len(arr)):
                vij = vi ^ arr[j]
                if (vij >> len(cols_rem)) == 0: continue
                aw = out_gw(vij)
                if aw <= best_add + 2: best_cands[vij >> len(cols_rem)] = (aw, vij)
                if aw < best_add: best_add = aw
    out = []
    for aw, cm in sorted(best_cands.values(), key=lambda x: x[0])[:8]:
        qm = cm >> len(cols_rem)
        vf = apply(Q_f8, qm); v199 = apply(Q_199, qm)
        gs = {rem_gates[b >> 1] for b in ids((cm >> 17) & ((1 << (2 * len(rem_gates))) - 1))}
        out.append((aw, vf, v199 & M144, v199, gs))
    return out

M135=(1<<n_f8)-1; M144=(1<<144)-1
def sparse_first():
    """Sample a quadratic suffix direction before choosing the first gates.
    Such a direction must retain its representation after the first gates.
    """
    global rem_gates, M_EV, B_H144_z, cols_rem,U_f8_loc
    rem_gates=list(range(94))
    cols_rem = list(fix14_f8) + [1 << 136, (1 << 137) | (1 << 134), (1 << 138) | (1 << 135)]
    for g in rem_gates:
        cols_rem.append(hu_f8[g] | (pt2L7(gates[g][0]) << 136))
        cols_rem.append(hv_f8[g] | (pt2L7(gates[g][1]) << 136))
    M_EV = sum(1 << (2 * i) for i in range(len(rem_gates)))
    B_H144_z = {}
    for v in H_144:add(B_H144_z, v, 0)
    U_f8_loc = fix14_f8
    return find_chain_link(list(fix14_144),list(fix14_199),set(),70)
def simple():
    """All basic nonzero quadratic products over the 14 known directions,
    modulo the linear span. Keep those whose restriction belongs to H144.
    """
    U=fix14_144
    U199=fix14_199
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
        if len(ker)>14:raise ValueError(len(ker))
        for z in ker:W.extend([w^(z<<1) for w in W])
        x=apply(U199,a)
        for b in W[1:]:
            if a>=b or b>=a^b:continue
            p=x&apply(U199,b)
            v=red(B,p)[0]
            if v:prods[v]=(a,b)
    return prods
def decompose(targets,k):
    """Try k distinct surviving quadratic columns for any given target."""
    lines=[f'{len(V)} {len(targets)} {k}']+[f'{v:x}' for v in enc]+[f'{v:x}'for v in targets]
    r=subprocess.run([SCR/'decomp'],input=('\n'.join(lines)+'\n').encode(),capture_output=True)
    if r.returncode==1:return None
    r.check_returncode()
    it,*zz=map(int,r.stdout.split())
    z=[i-1 for i in zz if i]
    assert XX(enc[i] for i in z)==targets[it]
    return it,z
def find_sparse(skip,inside,zn):
    """Small-weight relations of the first 31 controls modulo base quadratics."""
    B0={i:(v,0)for i,(v,_)in Bplus.items()}
    rem=sorted(set(range(94))-skip-inside)
    outmask=sum(1<<(2*j) for j in rem)
    best=len(rem);tok=0
    for it in range(zn):
        rng.shuffle(rem);B=B0.copy();dep=[]
        for i in sorted(inside)+rem:
            for h,x in enumerate((hu_144[i],hv_144[i])):
                r,c=add(B,x,1<<(2*i+h))
                if r:continue
                for m in [0]+dep:
                    z=c^m
                    if not z:continue
                    n=((z|(z>>1))&outmask).bit_count()
                    if n and n<best:
                        best=n;tok=z
                dep.append(c)
    gs={j//2 for j in ids(tok)}
    r=XX((hu_144[g//2],hv_144[g//2])[g%2]for g in ids(tok))
    t=red(Bplus,r)
    assert t[0]==0
    return gs,t[1]>>14
def blocks(ii):
    v0,s0=link[3],link[4]
    f1,q1=find_sparse(s0,set(),20)
    f2,q2=find_sparse(s0,f1,8)
    first=f1|f2
    log('double ISD',len(f1),len(f2-f1),len(s0),len(first))
    if len(first)>31:return
    if rank([q1,q2,linkbits])<3:return
    more=sorted(set(range(94))-s0-first)
    rng.shuffle(more)
    first=sorted(first)+more[:31-len(first)]
    selected=origin.copy()
    for q in [q1,q2]:
        sub=[0]
        for z in selected[:8]:sub+=[v^enc[z]for v in sub]
        for z in KPLUS:sub+=[v^z for v in sub]
        rng.shuffle(sub)
        targets=[u^q for u in sub]
        if q==q2 and len(selected)>=8:
            # Focus on a small number of target cosets for three-term search.
            groups=[targets[j:j+32] for j in range(0,min(160,len(targets)),32)]
            found=next((r for a in groups if (r:=decompose(a,3))),None)
            if not found:return
        else:
            found=(decompose(targets[:32],3)) or decompose(targets[:4],4)
        if not found:return
        selected.extend(found[1])
    if len(selected)>11:return
    F=[v for g in first for v in (hu_144[g],hv_144[g])]
    choices=[prods[V[z]]for z in selected]
    uf=fix14_144+[(apply(fix14_144,a)&apply(fix14_144,b))for a,b in choices]
    if rank(uf+E1_144)!=len(uf)+30 or rank(uf+F)!=len(uf)+60:return
    log('decomposed',len(choices),'T',rank(uf+F))
    return choices,first,next(x for x in more if x not in first)
base0=cache/'links.json'
prior=SCR/f'd88b{BANK}.{SEED_START}'/'links.json'
if not base0.exists() and prior.exists():base0.write_bytes(prior.read_bytes())
if not base0.exists():
    prods=simple();V=list(prods)
    rng.shuffle(V)
    Qbasis={}
    chosen=[]
    for v in V:
        if add(Qbasis,v,1<<len(Qbasis))[0]:chosen.append(v)
    Bplus=bs(fix14_144+[x&M144 for x in chosen])
    log('projected',len(V),len(Qbasis),len(Bplus))
    assert len(Bplus)==49
    enc=[red(Qbasis,v)[1]for v in V]
    if len(Qbasis)>64:raise ValueError
    proto=sparse_first()
    link=list(proto[0]); linkbits=red(Qbasis,red(bs(fix14_199),link[3])[0])[1]
    _,origin=decompose([linkbits],3) or decompose([linkbits],4)
    log('anchor',len(link[-1]),len(origin))
    base0.write_text(json.dumps([list(link[:-1])+[sorted(link[-1])],linkbits,origin,V,enc,prods,chosen]))
else:
    link,linkbits,origin,V,enc,prods,chosen=json.loads(base0.read_text())
    link[-1]=set(link[-1])
    prods={int(k):v for k,v in prods.items()}
    Bplus=bs(fix14_144+[x&M144 for x in chosen])
KPLUS=[z>>14 for z in null(fix14_144+[x&M144 for x in chosen])]
def build():
    """Reach U70 through U25 and three pairs with one new dimension per pair.

    P is the annihilator of the current target. The high bits in the
    collision solver enforce membership in the 135-dimensional row space.
    """
    rng.seed(SEED_START*199+1219*BANK)
    for trial in range(100):
        log("building",trial)
        U=list(fix14_144);G=[]
        def extend(a,b):
            p=apply(U,a)&apply(U,b)
            assert rank(U+E1_144+[p])==len(U)+31
            U.append(p);G.append((a,b,p))
        temp=blocks(trial)
        if not temp:continue
        forced,first,head=temp
        for a,b in forced:extend(a,b)
        while len(U)<25:
            extend(*call_target_step(U,orth(H_144,144),orth(U+E1_144,144)[:60],144,500000,rng.getrandbits(48)))
        
        F=[v for g in first for v in (hu_144[g],hv_144[g])]
        F.append(hu_144[head])
        if rank(U+F)!=86:continue
        while rank(U+F)<89:
            P=orth(U+F,144)
            res=call_target_step(U,P+[0]*(64-len(P))+orth(H_144,144),orth(U+E1_144,144)[:60],144,18000000,rng.getrandbits(48),True)
            if res is None:break
            a,b,c,d=res
            extend(a,b);extend(c,d)
            log('pair',len(U),rank(U+F))
        if rank(U+F)!=89:continue
        assert rank(U+F+H_144)==134
        P=orth(U+F,144)
        while len(U)<70:
            d=len(U)
            res=call_target_step(U,P,orth(U+E1_144,144)[:60],144,max(1000000,1<<max(0,58-d)),rng.getrandbits(48))
            if not res:log("miss",d);break
            extend(*res)
            if d<38 or d%10==9:log("growth",len(U))
        if len(U)==70:return U,G,first,head
    raise ValueError('growth')
ck=cache/'grow.json'
if not ck.exists():ck.write_text(json.dumps([build(),gates,x_s4]))
(U144,U144_gates,first_gates,head),gg,xx=growth_checkpoint()
assert gg==[list(g) for g in gates] and xx==x_s4

order=[i for i in range(94) if i not in first_gates and i!=head]+[head]+first_gates
gates,hu_f8,hv_f8,hu_144,hv_144,tms=[[A[i]for i in order]for A in (gates,hu_f8,hv_f8,hu_144,hv_144,tms)]
first_gates=list(range(63,94))
min_m0=31
rem_gates=list(range(62))
fix17_g = list(fix14_f8) + [1 << 136, (1 << 137) | (1 << 134), (1 << 138) | (1 << 135)]
t2 = time.time()
M135 = (1 << n_f8) - 1; M144 = (1 << (n_f8 + n_s4)) - 1
U_use = list(fix14_199)
for a, b, _ in U144_gates: U_use.append(apply(U_use, a) & apply(U_use, b))
U_f8_loc = [v & M135 for v in U_use]
assert rank(U_f8_loc + E_lo[1]) == len(U_use) + 30
p1_199 = to_rows(p1_1219, nr); p2_199 = to_rows(p2_1219, nr); p3_199 = to_rows(p3_1219, nr)

cols_rem = list(fix17_g)
for g in rem_gates:
    cols_rem.append(hu_f8[g] | (pt2L7(gates[g][0]) << 136))
    cols_rem.append(hv_f8[g] | (pt2L7(gates[g][1]) << 136))
M_EV = sum(1 << (2 * i) for i in range(len(rem_gates)))
B_H144_z = {}
for v in H_144: add(B_H144_z, v, 0)

link[-1]={order.index(j) for j in link[-1]}
assert not link[-1].intersection(first_gates)
assert rank(U_use+[link[3]])==len(U_use)
c0 = [link]
best_triples = []
for aw0, v0f, v0_144, v0_199, gs0 in c0[:5]:
    c1 = find_chain_link(list(fix14_144) + [v0_144], list(fix14_199) + [v0_199], gs0, 240)
    for aw1, v1f, v1_144, v1_199, gs1 in c1[:8]:
        t01 = gs0 | gs1
        if len(t01) > 36: continue
        c2 = find_chain_link(list(fix14_144) + [v0_144, v1_144], list(fix14_199) + [v0_199, v1_199], t01, 150)
        for aw2, v2f, v2_144, v2_199, gs2 in c2[:8]:
            t012 = t01 | gs2
            if len(t012) <= 38:
                best_triples.append((len(t012), v0f, v0_199, v1f, v1_199, v2f, v2_199, t012))
best_triples.sort(key=lambda x: x[0])
print(f"tail triples |t012| = {[x[0] for x in best_triples[:15]]} (total<=37: {len(best_triples)}, t={time.time()-t2:.2f}s)", flush=True)
assert best_triples, "No 3-link triple with |t012| <= 37!"

rem_gates=list(range(63));M_EV=sum(1<<(2*i)for i in range(63))
def lift1219(v199):
    out = 0
    for r in range(nr):
        if (v199 >> r) & 1:
            for a in rows[r].values(): out |= (1 << a)
    return out

p2_12, p3_12 = lift1219(p2_199), lift1219(p3_199)
x_12, y_12, z_12 = addresses[4], addresses[5] ^ p2_12, addresses[6] ^ p3_12
L7_12 = [x_12, y_12, z_12, x_12 & y_12, x_12 & z_12, y_12 & z_12, x_12 & y_12 & z_12]
fix17_12 = [lift1219(v) for v in fix14_199] + [addresses[4], addresses[5], addresses[6]]
final_out = [a | (b << N1219) for i, (a, b) in enumerate(zip(word(BANK), word(BANK - 1))) if i % 7 < 6]


rng=random.Random(BANK+SEED_START)
for idx2, (lt012, v0f, v0_199, v1f, v1_199, v2f, v2_199, t012) in enumerate(best_triples[:40]):
    saved=cache/f'suffix{idx2}.json'
    if idx2<int(os.getenv("IDX","0")):continue
    if saved.exists():
        values,old,v0_199,v1_199,v2_199,tail=json.loads(saved.read_text())
        sols={int(k):row for k,row in values.items()}
        xp={int(k):x for k,x in old.items()}
        t012=set(tail)
    else:
        K_hv_s2 = orth(U_f8_loc + hu_f8 + [v0f, v1f, v2f], n_f8)
        hv_K_s2 = [sum((((hv_f8[i] & e).bit_count() & 1) << i) for i in range(94)) for e in K_hv_s2]
        cH_K_s2 = [sum((((coeff_H_f8[j] & e).bit_count() & 1) << j) for j in range(30)) for e in K_hv_s2]
        sols={}; xp = dict(x_s4); ok = True
        for r in range(n_f8 + n_s4, nr):
            d = rows[r]; a0 = d[0]
            A = list(U_f8_loc) + [v0f, v1f, v2f]
            b = [((v >> r) & 1) for v in U_use] + [(v0_199 >> r) & 1, (v1_199 >> r) & 1, (v2_199 >> r) & 1]
            if len(d) == 2:
                for j in range(30):
                    A.append(E_lo[1][j])
                    b.append(((data30[j] >> d[1]) & 1) ^ ((data30[j] >> a0) & 1) ^ ((coeff_L >> (7 * j)) & 1))
            x0, nulls = solve_gf2(A, b, n_f8)
            if x0 is None: ok = False; break
            Bk = bs(K_hv_s2); U_free = []
            for nv in nulls:
                if red(Bk, nv)[0] != 0: add(Bk, nv); U_free.append(nv)
            tgt0 = sum((((data30[j] >> a0) & 1) << j) for j in range(30))
            res = call_solve_s2(U_free, hv_K_s2, cH_K_s2, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms, max_trials=1 << 25, seed=9000 + 100 * idx2 + r,many=True)
            if not res:
                print(f"  cand {idx2} (|t012|={lt012}, nU={len(U_free)}, nK={len(K_hv_s2)}) missed row {r}", flush=True)
                ok = False; break

            sols[r]=[x0^apply(U_free,m)^apply(K_hv_s2,cm) for m,cm in res]
            xp[r]=sols[r][0]
            if r%10==4:log('interpolation',r,len(res))
        if not ok:continue
        saved.write_text(json.dumps([sols,xp,v0_199,v1_199,v2_199,sorted(t012)]))
    TT=[v&M144 for v in U_use]+[v for i in first_gates for v in(hu_144[i],hv_144[i])]
    TT.append(hu_144[62])
    U_ext,G_ext,xp=augment(U_use,U144_gates,TT,144,xp,sols,max_steps=300)
    log('adaptive lift',len(U_ext))
    if len(U_ext)==72:break
else:raise ValueError("No compatible triple with two extra products. Try a new seed.")
from rebuild import preparekill
def ext199_loc(v_f8):
    v = v_f8
    for rp in range(n_f8, nr):
        if (v_f8 & xp[rp]).bit_count() & 1: v |= (1 << rp)
    return v
H_199_c = [ext199_loc(1 << rf) for rf in range(n_f8)] + [p1_199, p2_199, p3_199]
hu_199_c = [ext199_loc(hu_f8[i]) for i in range(94)]; hv_199_c = [ext199_loc(hv_f8[i]) for i in range(94)]
coeff_H_199_c = [ext199_loc(coeff_H_f8[j]) for j in range(30)]
um_c12 = []; vm_c12 = []
for i, (pu, pv, tm) in enumerate(gates):
    u = lift1219(hu_199_c[i]); mu = pt2L7(pu)
    for b in range(7):
        if (mu >> b) & 1: u ^= L7_12[b]
    v = lift1219(hv_199_c[i]); mv = pt2L7(pv)
    for b in range(7):
        if (mv >> b) & 1: v ^= L7_12[b]
    um_c12.append(u); vm_c12.append(v)
H_nop1_c = [v for v in H_199_c if v != p1_199]
BG_c = {}
for v in fix17_12 + [lift1219(vh) for vh in H_nop1_c] + L7_12:
    if red(BG_c, v)[0]: add(BG_c, v, 1 << len(BG_c))
to_gc = lambda v: red(BG_c, v)[1]
fix17_gc = [to_gc(v) for v in fix17_12]
um_gc = [to_gc(v) for v in um_c12]; vm_gc = [to_gc(v) for v in vm_c12]
cols_gc = list(fix17_gc) + [v for g in rem_gates for v in (um_gc[g], vm_gc[g])]
BH_c = {}
for v in H_nop1_c: add(BH_c, v, 0)


def recover(cur):
    B0=BH_c.copy();sp=bs(cur);H=[];prod=[]
    for i,a in enumerate(cur):
        for b in cur[:i]:
            z=a&b
            r,c=add(B0,z,1<<len(prod));prod.append(z)
            if not r:
                x=apply(prod,c)
                if add(sp,x)[0]:H.append(x)
    return H,null(cols_gc+[to_gc(lift1219(h))for h in H])
def controls(I):return [v for g in I for v in (um_gc[g],vm_gc[g])]
def relations(prefix,gs,limit):
    B={i:(v,0)for i,(v,_)in bs(prefix).items()}
    R=[]
    for g in gs:
        for j,v in enumerate((um_gc[g],vm_gc[g])):
            r,c=add(B,v,1<<(2*g+j))
            if not r:R.append(c)
    out=[];m=0
    for i in range(1,1<<min(22,len(R))):
        m^=R[(i&-i).bit_length()-1]
        w=(m|(m>>1))&M_EV
        if w.bit_count()<=limit:out.append((w.bit_count(),w))
    return [[i//2 for i in ids(w)]for _,w in sorted(set(out))]
def ways(H,R,prev,gs):
    """The new protected direction must survive the already executed groups."""
    rows={g:[sum(((v>>(17+2*g+j))&1)<<k for k,v in enumerate(R))for j in (0,1)]for g in prev+gs}
    for last in gs:
        mask=[x for g in prev+gs if g!=last for x in rows[g]]
        for t in orth(mask,len(R)):
            z=apply(R,t)>>len(cols_gc)
            if z:yield [g for g in gs if g!=last]+[last],apply(H,z)
def schedule():
    """Find two early dependencies, then test peak rank and final closure."""
    C=fix17_gc+[to_gc(lift1219(ext199_loc(x&M135)))for x in TT]+[to_gc(lift1219(x))for x in (p2_199,p3_199)]+[to_gc(x)for x in L7_12]
    assert rank(C)==98 and len(BG_c)==143 and rank(C+controls([62]))==99
    out=sorted(set(rem_gates)-t012-{62});cur=fix14_199+[v0_199,v1_199,v2_199]
    H,R=recover(cur)
    one=relations(C+controls([62]),out,21)
    log("suffix",len(out),len(H),len(R),len(one),[len(g)for g in one[:5]])
    for gs in one:
        for G,v in list(ways(H,R,[62],gs))[:30]:
            log("stage 1",G)
            H2,R2=recover(cur+[v])
            other=sorted(set(out)-set(G))
            two=relations(C+controls([62]+G),other,23-len(G))
            for ks in two[:90]:
                for K,w in list(ways(H2,R2,[62]+G,ks))[:30]:
                    prot=[lift1219(v),lift1219(w)]
                    rest=sorted(set(other)-set(K))
                    for _ in range(5):
                        rng.shuffle(rest)
                        order=[62]+G+K+rest+sorted(t012)
                        A=C.copy();peak=98
                        for j,g in enumerate(order[:24]):
                            remaining=fix17_gc+controls(order[j:])+[to_gc(x)for x in prot]
                            A.extend(controls([g]))
                            peak=max(peak,rank(A)+rank(remaining)-143)
                        if peak>99 or rank(A)!=143:continue
                        top=fix17_12+[z for g in order[-40:] for z in (um_c12[g],vm_c12[g])]+prot
                        if rank(top)!=99:continue
                        vv=[z|(z<<1219)for z in top]
                        try:Y,sol=preparekill(vv[:17]+final_out+vv[17:],47)
                        except AssertionError:continue
                        log('protected',G,K,'peak',peak,'kill',len(sol))
                        return first_gates+order,prot
    raise ValueError("no schedule")
ord_full,protect=schedule()
n_tail_keep=40
H_199,hu_199,hv_199,coeff_H_199=H_199_c,hu_199_c,hv_199_c,coeff_H_199_c
U_199,U144_gates=U_ext,G_ext
dimH=rank(H_199)
assert dimH==137 and len(U_ext)==72


for r in range(nr):
    for lo, a in rows[r].items():
        got = sum((((coeff_H_199[j] >> r) & 1) << j) for j in range(30))
        if lo > 0:
            for j in range(30):
                if (coeff_L >> (7 * j + lo - 1)) & 1: got ^= (1 << j)
        for i, (pu, pv, t) in enumerate(gates):
            u = ((hu_199[i] >> r) & 1) ^ (0 if lo == 0 else ((pu >> (lo - 1)) & 1))
            v = ((hv_199[i] >> r) & 1) ^ (0 if lo == 0 else ((pv >> (lo - 1)) & 1))
            if u & v: got ^= t
        want = sum((((data30[j] >> a) & 1) << j) for j in range(30))
        assert got == want
print("All 1,219 x 30 output differences agree.", flush=True)

U_tot = U_199 + [p1_199, p2_199, p3_199]
first_199 = [v for i in first_gates for v in (hu_199[i], hv_199[i])]
print(f"rk(U_tot)={rank(U_tot)}, rk(T92 = U_tot + first_{min_m0})={rank(U_tot + first_199 + [hu_199[62]])} (<=92 with p1)", flush=True)

out_json=cache/'schedule.json'
D=dict(
    bank=BANK, rows=rows, nr=nr, n_f8=n_f8, k_q=0, dimH=dimH,
    gates=gates, coeff_L=coeff_L, hu_199=hu_199, hv_199=hv_199, coeff_H_199=coeff_H_199,
    H_199=H_199, U81_199=U_199, U144_gates=U144_gates,
    p1_199=p1_199, p2_199=p2_199, p3_199=p3_199,
    fix14_199=fix14_199, first_gates=first_gates, ord_full=ord_full, min_m0=min_m0, p1_mask=p1_mask,
    n_tail_keep=n_tail_keep, protect=protect, partial=hu_199[62],
)
out_json.write_text(json.dumps(D,separators=(",",":"))+"\n")
print(f"SAVED schedule {out_json} in {time.time()-t0:.2f}s", flush=True)