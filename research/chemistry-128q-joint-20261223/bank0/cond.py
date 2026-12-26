import sys, os, hashlib, time, subprocess, json
from pathlib import Path

from rebuild import NativeKMB, Op, preparekill, bits, lin, reduce as red_r, span, redx, one, cx, cz, transpose, word, addresses, M as M1219, N as N1219, check as check_kmb
from inner import bs, add, red, orth, apply, rank, ids

SCR=Path(__file__).resolve().parent
BANK=int(sys.argv[1])
SOURCE=Path(sys.argv[2]) if len(sys.argv)>2 else SCR/f'run{BANK}.1'/'schedule.json'
OUT_KMB=Path(sys.argv[3]) if len(sys.argv)>3 else SOURCE.parent/f'angle_k_{BANK}.kmb'

regrow='--regrow' in sys.argv[4:]
if regrow:
    sys.path.insert(0,str(SCR.parent/'products'))
    from renew import extend,next_pair
t0 = time.time()
D = json.loads(SOURCE.read_text())
assert D['bank']==BANK
replay='stage3' in D
fixed_stream='stream' in D
pending=iter(D['stream'])
D['rows']=[{int(k):int(v) for k,v in d.items()} for d in D['rows']]
OUT_KMB.parent.mkdir(parents=True,exist_ok=True)

rows = D['rows']; nr = D['nr']; dimH = D['dimH']
gates = D['gates']; coeff_L = D['coeff_L']
hu_199 = D['hu_199']; hv_199 = D['hv_199']; coeff_H_199 = D['coeff_H_199']
H_199 = D['H_199']; U_199 = D['U81_199']; U144_gates = D['U144_gates']
p1_199 = D['p1_199']; p2_199 = D['p2_199']; p3_199 = D['p3_199']
fix14_199 = D['fix14_199']; ord_full = D['ord_full']; min_m0 = D['min_m0']; p1_mask = D['p1_mask']
first_gates = ord_full[:min_m0]

print(f"Loaded {SOURCE}: Bank {BANK}, nr={nr}, dimH={dimH}, min_m0={min_m0}, unconditional baseline = 232 @ 128Q", flush=True)

def lift1219(v199):
    out = 0
    for r in range(nr):
        if (v199 >> r) & 1:
            for a in rows[r].values(): out |= (1 << a)
    return out

p1_1219 = lift1219(p1_199); p2_1219 = lift1219(p2_199); p3_1219 = lift1219(p3_199)
x_1219 = addresses[4]; y_1219 = addresses[5] ^ p2_1219; z_1219 = addresses[6] ^ p3_1219
L7_1219 = [x_1219, y_1219, z_1219, x_1219 & y_1219, x_1219 & z_1219, y_1219 & z_1219, x_1219 & y_1219 & z_1219]

lo_mon = [[lo&1, (lo>>1)&1, (lo>>2)&1, (lo&1)&((lo>>1)&1), (lo&1)&((lo>>2)&1), ((lo>>1)&1)&((lo>>2)&1), (lo&1)&((lo>>1)&1)&((lo>>2)&1)] for lo in range(1, 8)]
B7 = {}
for j in range(7): add(B7, sum(lo_mon[i][j]<<i for i in range(7)), 1<<j)
def pt7_to_L7(pt7): return red(B7, pt7)[1]

# Build mixed 1219-bit controls u_mix, v_mix for all 94 gates
u_mix = []; v_mix = []
for i, (pu, pv, tm) in enumerate(gates):
    u = lift1219(hu_199[i]); mu = pt7_to_L7(pu)
    for b in range(7):
        if (mu >> b) & 1: u ^= L7_1219[b]
    v = lift1219(hv_199[i]); mv = pt7_to_L7(pv)
    for b in range(7):
        if (mv >> b) & 1: v ^= L7_1219[b]
    u_mix.append(u); v_mix.append(v)


assert BANK==0 and replay
assert fixed_stream
L_H=list(U_199)+[p1_199,p2_199,p3_199]
if regrow:extend(D,L_H,first_gates,BANK)
pre_p_ops=[]
for vx,vy in D['stage3']:
    B=bs(L_H)
    assert not red(B,vx)[0] and not red(B,vy)[0] and red(B,vx&vy)[0]
    L_H.append(vx&vy)
    pre_p_ops.append((vx,vy,vx&vy))
actual = bs(L_H)
L_H=list(U_199)+[p1_199,p2_199,p3_199]
for i in first_gates:
    for v in (hu_199[i],hv_199[i]):
        if red(bs(L_H),v)[0]:L_H.append(v)
assert len(L_H)==90
assert len(actual)==90 and all(not red(actual,v)[0]for v in L_H)
A_H=list(L_H)
fix14_1219 = [lift1219(v) for v in fix14_199]
fix17_1219 = fix14_1219 + [addresses[4], addresses[5], addresses[6]]
# Basis of G_145 (145 dims = 138 H + 7 L7) for fast projection and intersection!
# Put H_199 (138 dims) in bits 0..137 and L7 (7 dims) in bits 138..144
# H_199 has p1, p2, p3, and L7 = [x, y, z, xy, xz, yz, xyz] is linearly independent of H_199!
H_basis_199 = []
BH199 = {}
for v in H_199:
    if red(BH199, v)[0]: add(BH199, v, 1 << len(H_basis_199)); H_basis_199.append(v)
assert len(H_basis_199) == 138
BG145 = {}
for idx, v in enumerate([lift1219(vh) for vh in H_basis_199] + L7_1219):
    assert red(BG145, v)[0] != 0
    add(BG145, v, 1 << idx)
assert len(BG145) == 145

def to_g(v1219):
    rem, c = red(BG145, v1219)
    assert rem == 0
    return c
def from_g_H(c145):
    # Requires c145 >> 138 == 0! Returns 199-row H vector!
    assert (c145 >> 138) == 0
    return apply(H_basis_199, c145)
def from_g_1219(c145):
    v = lift1219(apply(H_basis_199, c145 & ((1 << 138) - 1)))
    for b in range(7):
        if (c145 >> (138 + b)) & 1: v ^= L7_1219[b]
    return v

def intersect_g(S1, S2):
    return orth(orth(S1, 145) + orth(S2, 145), 145)

fix17_g = [to_g(v) for v in fix17_1219]
um_g = [to_g(v) for v in u_mix]; vm_g = [to_g(v) for v in v_mix]

# Helper: extract all pure-H vectors inside span(L_G) (i.e. bits 138..144 == 0)!
def pure_H_of_LG(LG_list):
    # Find combinations of LG_list whose top 7 bits (138..144) are 0!
    B_top = {}; res_199 = []
    for idx, c in enumerate(LG_list):
        top = c >> 138
        if top == 0:
            res_199.append(from_g_H(c))
        else:
            r, cm = red(B_top, top, 1 << idx, add=True)
            if r == 0:
                comb = apply(LG_list, cm)
                res_199.append(from_g_H(comb))
    return res_199


# Xor the low bit of each persistent pair into its high bit at both ends.
# Tag wires in the accumulator cannot be used as address-only controls.
# Keep physical addresses at positions 1..11 at all times.
fix12 = fix17_1219[:9]+fix17_1219[14:]
fix12_g = [to_g(x) for x in fix12]
tags=fix17_1219[9:14]
recipes=[(0,1),(0,2),(1,2),(0,3),(1,3)]
assert tags==[addresses[i]&addresses[j]for i,j in recipes]
tag_g=[to_g(t) for t in tags]
L7g=[to_g(t) for t in L7_1219]
p1g=to_g(p1_1219)
p2g=to_g(p2_1219)
p3g=to_g(p3_1219)
cut=94-D['n_tail_keep']
hi0=fix12_g+[to_g(lift1219(v)) for v in L_H]
controls=lambda gs:[w for i in gs for w in (um_g[i],vm_g[i])]
K=fix12_g+[p1g,p2g,p3g]
G0=hi0+L7g[3:]
# Lift the exact intersection with ALL pre-restoration controls.
# To require only high coordinates here we quotient the low monomials out.
need0=K+L7g[3:]+controls(ord_full[:cut])
shared=intersect_g(hi0,need0)
import itertools
def complete(X,Y):
    B=bs(X);return X+[t for t in Y if add(B,t)[0]]
base=complete(fix12_g,K+shared)
for recover_indices in itertools.combinations(range(5),D.get('n_restore',4)):
    gone=[tag_g[i] for i in recover_indices]
    if len(bs(base+gone))==len(base)+len(gone):break
else:raise ValueError('the tag subspace has no linear complement')
keep=complete(base+gone,hi0)
keep=base+keep[len(base)+len(gone):]
assert len(keep)+len(gone)==len(bs(hi0))
L_G=keep+L7g[3:]
assert len(bs(L_G))==len(L_G)
stream_events=[]
peak_G=max(len(L_H)+3,len(L_G))
print('First cut',len(L_G),'shared',len(shared),'omit',recover_indices,flush=True)
# Execute first min_m0 gates!
BLG = bs(L_G)
for gi in ord_full[:min_m0]:
    assert red(BLG, um_g[gi])[0] == 0 and red(BLG, vm_g[gi])[0] == 0
    stream_events.append(('m', gi))

N_TAIL_KEEP = D.get('n_tail_keep', 40)
def do_retire(rem_list):
    global L_G

    if len(rem_list)<N_TAIL_KEEP:return
    need=list(fix17_g)+[p1g]+[to_g(w)for w in D['protect']] + controls(rem_list)
    new_LG=complete(fix12_g,intersect_g(L_G,need))
    # Delay optional retirements while two product destinations remain free.
    while len(rem_list)>N_TAIL_KEEP and len(new_LG)<min(92,len(L_G)):
        z=next(w for w in L_G if red(bs(new_LG),w)[0])
        new_LG.append(z)
    assert len(new_LG)+len(gone)==len(bs(new_LG+gone))
    if len(new_LG)<len(L_G):
        stream_events.append(('r',list(new_LG)))
        L_G=new_LG
do_retire(ord_full[min_m0:])
print(f"After first {min_m0} m-gates & retire: len(L_G)={len(L_G)} (Q={len(L_G)+34})", flush=True)

for idx_k in range(min_m0, 94):

    if idx_k==cut:
        assert len(A_H)==dimH
        for i in recover_indices:
            a,b=recipes[i]
            stream_events.append(('extra',addresses[a],addresses[b]))
            L_G.append(tag_g[i])
        # Recovery used only in phase correction is delayed past the last mixed gate.
        peak_G=max(peak_G,len(L_G))
        assert peak_G<=94
    gi = ord_full[idx_k]
    BLG = bs(L_G)
    add_g = []
    BT_g = dict(BLG)
    for v in (um_g[gi], vm_g[gi]):
        if red(BT_g, v)[0]: add(BT_g, v); add_g.append(v)
    if add_g:
        Target_G = list(L_G) + add_g
        assert len(Target_G) <= 94, f"Exceeded 94 at idx_k={idx_k}: len(L_G)={len(L_G)}, add={len(add_g)}"
        # Pure-H part of Target_G (all 199-row vectors in span(Target_G) cap H)!
        Target_H_199 = pure_H_of_LG(Target_G)
        P_tgt = orth(Target_H_199, nr)
        before=len(L_G)
        prescribed=complete(A_H,Target_H_199)[len(A_H):]
        assert len(prescribed)==len(add_g)
        while len(L_G) < len(Target_G):
            LH_cur = pure_H_of_LG(L_G)
            # Ensure new vector is NOT in A_H!
            vx,vy=next(pending)
            if regrow:
                assert (vx,vy)==next_pair(0,idx_k,len(L_G)-before,LH_cur,Target_H_199,A_H)
            vp=vx&vy
            assert not red(bs(LH_cur),vx)[0] and not red(bs(LH_cur),vy)[0]
            assert red(bs(A_H), vp)[0] != 0
            cg = to_g(lift1219(vp))
            assert red(bs(L_G), cg)[0] != 0 and red(bs(Target_G), cg)[0] == 0
            L_G.append(cg); A_H.append(vp)
            peak_G = max(peak_G, len(L_G))
            stream_events.append(('p', vx, vy, vp))
        L_G=L_G[:before]+[to_g(lift1219(va))for va in prescribed]
    # Verify both controls of gi are now in L_G!
    BLG = bs(L_G)
    assert red(BLG, um_g[gi])[0] == 0 and red(BLG, vm_g[gi])[0] == 0
    stream_events.append(('m', gi))
    do_retire(ord_full[idx_k + 1:])
    if (idx_k - min_m0) % 10 == 0 or idx_k == 93:
        print(f"  done={idx_k+1:2d}/94: len(L_G)={len(L_G):2d}, peak_G={peak_G} (Q={peak_G+34}), len(A_H)={len(A_H)}/{dimH}", flush=True)


assert len(A_H)==dimH
peak_G=max(peak_G,len(L_G))
assert peak_G<=94
print('computed cut',peak_G,'end width',len(L_G),'gates',len(A_H),flush=True)
t_kmb=NativeKMB.blank(128)
w_out = [11 + i + (i // 6) for i in range(30)]

persistent=[17,24,31,38,45]
fixed_q=[None,*range(4),*range(7,11),4,5,6,*range(46,51)]
tags_ops=[cx(p-1,p)for p in persistent]
O=tags_ops[:]
for i,(a,b) in enumerate(recipes):
    O.extend([Op(49,(a,b,46+i)),cx(46+i,persistent[i])])
A_all_1219 = list(fix17_1219)
for i in range(14, len(U_199)): A_all_1219.append(lift1219(U_199[i]))
A_all_1219 += [p1_1219, p2_1219, p3_1219]
for _, _, vp in pre_p_ops: A_all_1219.append(lift1219(vp))
A_all_1219 += [L7_1219[3], L7_1219[4], L7_1219[5], L7_1219[6]]
for ev in stream_events:
    if ev[0] == 'p': A_all_1219.append(lift1219(ev[3]))

B_A = span(A_all_1219)[0]
target_lin_30 = []
for j in range(30):
    v = lift1219(coeff_H_199[j])
    mL7 = pt7_to_L7((coeff_L >> (7 * j)) & 0x7f)
    for b in range(7):
        if (mL7 >> b) & 1: v ^= L7_1219[b]
    target_lin_30.append(v)

C_bcast = transpose([redx(B_A, v) for v in target_lin_30], len(A_all_1219))
W_q=fixed_q+list(range(51,46+peak_G-12))
print(f"Emitting KMB: peak_G={peak_G}, qubits={max(W_q[1:])+1}, total_A={len(A_all_1219)}", flush=True)

def broadcast(p, u):
    for j in bits(u): O.append(cx(p, w_out[j]))

def mult(L_q, x, y, tgt, Z=0):
    a = one(x & ~1); assert a >= 1
    style = (y >> a) & 1
    v = y ^ (x if style else 0)
    b = one(v & ~1)
    assert b >= 1 and a != b
    Z0 = []
    for z, i in [(x, a), (v, b)]:
        for j in bits(z ^ (1 << i)): Z0.append(cx(L_q[j], L_q[i]))
    if style: Z0.append(cx(L_q[a], L_q[b]))
    if Z:
        Z0.extend(cx(tgt, w_out[i]) for i in bits(Z) if w_out[i] != tgt)
    O.extend(Z0); O.append(Op(49, (L_q[a], L_q[b], tgt))); O.extend(reversed(Z0))

def change(Y, W_loc, n):
    R = Y[:]; ops = []
    assert all(v == (1 << i) for i, v in enumerate(R[:n]))
    def row(i, j): R[j] ^= R[i]; ops.append(cx(W_loc[i], W_loc[j]))
    for i in range(n, len(Y)):
        if not ((R[i] >> i) & 1):
            row(next(j for j in range(i + 1, len(Y)) if (R[j] >> i) & 1), i)
        for j in range(n, len(Y)):
            if i != j and ((R[j] >> i) & 1): row(i, j)
    for i in range(n, len(Y)):
        for j in bits(R[i] ^ (1 << i)): O.append(cx(W_loc[j], W_loc[i]))
    O.extend(reversed(ops))

def sparse_prefix(Y,n):
    """Use old wire coordinates as pivots for the intersection basis.

    Exactly r=len(Y)-n coordinates are discarded. The reduced row of
    each survivor changes at most r old coordinates, regardless of the
    density of the abstract high/low coordinate transformation.
    """
    B=bs(Y[:n])
    assert len(B)==n
    rows={}
    for i in sorted(B):
        mask=B[i][0]
        for j,z in rows.items():
            if mask>>j&1:
                mask^=z
        rows[i]=mask
    spare=[j for j in range(len(Y)) if j not in rows]
    overflow=iter([z for j,z in rows.items() if j>=n])
    head=[rows[i] if i in rows else next(overflow) for i in range(n)]
    assert head[:12]==[1<<j for j in range(12)]
    assert max(x.bit_count() for x in head)<=1+len(spare)
    return head+[1<<j for j in spare]

sparse=D.get('sparse',True)
def retire(Y, R_vals, n, f_q):
    if sparse and f_q is W_q:
        Y=sparse_prefix(Y,n)
    U_vals = [lin(R_vals, z) for z in Y]
    V_mat, sol = preparekill(U_vals, n)
    change([lin(Y, d) for d in V_mat], f_q, 12)
    for i, z in reversed(list(enumerate(sol))):
        O.append(Op(80, (f_q[n + i],), 0))
        for a, b in z: O.append(cz(f_q[a], f_q[b]))
    return U_vals[:n]


L_cur=fix12+tags
for i,x in enumerate(fix17_1219):broadcast(W_q[L_cur.index(x)],C_bcast[i])
pos = 17
def push(x_mask, y_mask):
    global pos
    assert (lin(L_cur, x_mask) & lin(L_cur, y_mask)) == A_all_1219[pos], f"push mismatch at pos={pos}"
    mult(W_q, x_mask, y_mask, W_q[len(L_cur)])
    broadcast(W_q[len(L_cur)], C_bcast[pos])
    L_cur.append(A_all_1219[pos])
    pos += 1

# 1. Push U144_gates
for a, b, _ in U144_gates:
    BL_c = span(L_cur)[0]
    push(redx(BL_c, lift1219(apply(U_199, a))), redx(BL_c, lift1219(apply(U_199, b))))

# 2. Push p1, p2, p3
B_hi_1219 = [M1219, addresses[0], addresses[1], addresses[2], addresses[3], addresses[7]] + [word(BANK)[i]^word(BANK)[i-1] for i in range(6,35,7)]
lin_p1_1219 = 0
for i in range(len(B_hi_1219)):
    if (p1_mask >> i) & 1: lin_p1_1219 ^= B_hi_1219[i]
BL_c = span(L_cur)[0]; push(redx(BL_c, addresses[10]), redx(BL_c, lin_p1_1219))
BL_c = span(L_cur)[0]; push(redx(BL_c, p1_1219), redx(BL_c, addresses[5]))
BL_c = span(L_cur)[0]; push(redx(BL_c, p1_1219), redx(BL_c, addresses[6]))

# 3. Push pre_p_ops (grow to T90)
for vx, vy, vp in pre_p_ops:
    BL_c = span(L_cur)[0]
    push(redx(BL_c, lift1219(vx)), redx(BL_c, lift1219(vy)))


def keep_g(vs):
    BL=span(L_cur)[0]
    vals=[from_g_1219(v)for v in vs]
    assert vals[:12]==fix12
    Y=[redx(BL,x)for x in vals]
    compat=bs(Y)
    for i in range(len(L_cur)):
        if add(compat,1<<i)[0]:Y.append(1<<i)
    assert len(Y)==len(L_cur)
    return retire(Y,L_cur,len(vals),W_q)
L_cur=keep_g(keep)
# 5. Push 4 L7 gates (89 -> 93 live coordinates)
for va, vb in [(x_1219, y_1219), (x_1219, z_1219), (y_1219, z_1219), (L7_1219[3], z_1219)]:
    BL_c = span(L_cur)[0]
    push(redx(BL_c, va), redx(BL_c, vb))

# 6. Execute stream_events!
for ev in stream_events:
    if ev[0] == 'p':
        _, vx, vy, vp = ev
        BL_c = span(L_cur)[0]
        push(redx(BL_c, lift1219(vx)), redx(BL_c, lift1219(vy)))
    elif ev[0] == 'm':
        _, gi = ev
        tm = gates[gi][2]
        BL_c = span(L_cur)[0]
        mult(W_q, redx(BL_c, u_mix[gi]), redx(BL_c, v_mix[gi]), w_out[one(tm)], tm)

    elif ev[0]=='r':
        L_cur=keep_g(ev[1])
    elif ev[0]=='extra':
        _,vx,vy=ev
        BL=span(L_cur)[0]
        mult(W_q,redx(BL,vx),redx(BL,vy),W_q[len(L_cur)])
        L_cur.append(vx&vy)
assert pos==len(A_all_1219)
from greedy import greedy
F=fix12+tags+[p1_1219]
V=complete(F,L_cur)
assert len(V)==len(L_cur)==93
U=F+[p2_1219]+V[18:]
assert U[17]&U[10]==U[18]
R,rec,marks=greedy(U,19,18,D.get('hmrseed',0),first_mask=D.get('first_mask',0))
for j,recipe in enumerate(rec,19):
    assert (j in marks)==any(18 in t for t in recipe)
Y=[redx(span(L_cur)[0],lin(U,t)) for j,t in enumerate(R) if j!=18]
change(Y,W_q,12)
W=W_q[:18]+[W_q[len(L_cur)]]+W_q[18:len(L_cur)]
assert len(set(W))==94
print('Optional product',W[17],W[10],W[18],'marked HMRs',marks,flush=True)
start=len(O)
O.append(Op(49,(W[17],W[10],W[18])))
ins=[]
for j in range(len(U)-1,18,-1):
    O.append(Op(80,(W[j],),0))
    if j in marks:ins.append(len(O))
    O.extend(cz(W[a],W[b]) for a,b in rec[j-19])
O.append(Op(80,(W[18],),0))
guard=len(O)
O.append(cz(W[17],W[10]))
retire([1<<i for i in range(18)],F,12,W_q[:18])
O.extend(tags_ops)
t_kmb.ops = O
hdr = list(t_kmb.header); hdr[1] = max(W_q[1:]) + 1; t_kmb.header = tuple(hdr)
raw = t_kmb.to_bytes()
r_chk = NativeKMB.parse(raw)
assert r_chk.to_bytes() == raw
check_kmb(BANK, r_chk)
assert peak_G<=94 and len(A_H)==138
assert sum(o.raw==49 for o in O)==227+len(gone)+1
# Lower the terminal optional product to first-use control.
import kickmix as km
import tempfile
with tempfile.TemporaryDirectory() as folder:
    tmp=Path(folder)/'conditional.kmb'
    tmp.write_bytes(raw)
    lines=str(km.Circuit.from_file(str(tmp))).splitlines()
    prefix=lines[:len(lines)-len(O)]
    ops=lines[len(prefix):]
    assert all(x.split()[0] in ('REGISTER','APPEND_TO_REGISTER')for x in prefix)
    assert ops[start]==f'CCX q{W[17]} q{W[10]} q{W[18]}'
    assert ops[guard]==f'CZ q{W[17]} q{W[10]} if b0'
    prog=prefix[:]
    if D.get('direct_phase'):
        # Fuse every occurrence p2*w in the one marked recipe.
        # The virtual p2 never needs a physical wire in this part.
        assert len(ins)==len(marks)==1
        j=marks[0]
        pairs=rec[j-19]
        parity=0
        for a,b in pairs:
            if 18 in (a,b):
                parity^=1<<(b if a==18 else a)
        factors=list(bits(parity))
        assert factors and not set(factors)&{0,17,10,18}
        target=W[factors[0]]
        mix=[f'CX q{W[i]} q{target}' for i in factors[1:]]
        assert ops[guard-1]==f'HMR q{W[18]} b0'
        for i,op in enumerate(ops):
            if i in (start,guard-1,guard):continue
            if i==ins[0]:
                prog.extend(mix)
                prog.append(f'CCZ q{W[17]} q{W[10]} q{target} if b0')
                prog.extend(reversed(mix))
            if ins[0]<=i<ins[0]+len(pairs) and 18 in pairs[i-ins[0]]:continue
            prog.append(op)
        print('direct conditional CCZ', W[17], W[10], [W[i]for i in factors])
    else:
        for i,op in enumerate(ops):
            if i==start:
                prog.append('BIT_INVERT b1')
                continue
            if i in ins:
                assert ops[i-1].startswith('HMR ')
                prog.extend(['PUSH_CONDITION if b1',ops[start]+' if b0','BIT_INVERT b1 if b0','POP_CONDITION'])
            if i==guard:
                prog.extend(['BIT_INVERT b1','PUSH_CONDITION if b1',op,'POP_CONDITION'])
            else:
                prog.append(op)
    C=km.Circuit('\n'.join(prog)+'\n')
    assert C.num_qubits==128 and C.num_bits==(1 if D.get('direct_phase') else 2)
    C.to_file(str(tmp),format="kmb")
    assert C==km.Circuit.from_file(str(tmp),format="kmb")
    raw=tmp.read_bytes()
if 'hmr_marks' in D:
    assert D['hmr_marks']==marks and D['optional_wire']==W[18]
D.update(hmr_marks=marks,optional_wire=W[18])
digest=hashlib.sha256(raw).hexdigest()
if fixed_stream:assert next(pending,None) is None
if 'sha256' in D:
    assert replay and digest==D['sha256']
else:
    D.update(sparse=sparse,stage3=[(a,b)for a,b,_ in pre_p_ops],stream=[(e[1],e[2]) for e in stream_events if e[0]=='p'],sha256=digest)
    OUT_KMB.with_suffix('.json').write_text(json.dumps(D,separators=(',',':'))+'\n')
OUT_KMB.write_bytes(raw)
print('Verified',OUT_KMB,digest,len(C),C.reaction_depth(),flush=True)
