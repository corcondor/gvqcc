"""Replay PR702 H131 with a low-weight pivot order for retirement CXs."""
import kickmix as km
from prune import compact
import sys, os, hashlib, time, subprocess, json
from pathlib import Path

from rebuild import NativeKMB, Op, preparekill, bits, lin, reduce as red_r, span, redx, one, cx, cz, transpose, word, addresses, M as M1219, N as N1219, check as check_kmb
from inner import bs, add, red, orth, apply, rank, ids

SCR=Path(__file__).resolve().parent
plan_suffix='--plan' in sys.argv
if plan_suffix:sys.argv.remove('--plan')
BANK=int(sys.argv[1])
SOURCE=Path(sys.argv[2])
OUT_KMB=Path(sys.argv[3]) if len(sys.argv)>3 else SOURCE.parent/f'angle_k_{BANK}.kmb'
t0=time.time()
D=json.loads(SOURCE.read_text())
assert 'stage3' in D and 'stream' in D and not plan_suffix
assert D['bank']==BANK and BANK>0
replay='stage3' in D
fixed_stream='stream' in D
if fixed_stream:pending=iter(D['stream'])
D['rows']=[{int(k):int(v) for k,v in d.items()} for d in D['rows']]
OUT_KMB.parent.mkdir(parents=True,exist_ok=True)

rows = D['rows']; nr = D['nr']; dimH = D['dimH']
gates = D['gates']; coeff_L = D['coeff_L']
hu_199 = D['hu_199']; hv_199 = D['hv_199']; coeff_H_199 = D['coeff_H_199']
H_199 = D['H_199']; U_199 = D['U81_199']; U144_gates = D['U144_gates']
p1_199 = D['p1_199']; p2_199 = D['p2_199']; p3_199 = D['p3_199']
fix14_199 = D['fix14_199']; ord_full = D['ord_full']; min_m0 = D['min_m0']; p1_mask = D['p1_mask']
first_gates = ord_full[:min_m0]

nm=len(gates)
ng=dimH+7
total=dimH-14+4+nm
assert sorted(ord_full)==list(range(nm))
assert rank(H_199)==dimH and len(U144_gates)+14==len(U_199)
print(f"Bank {BANK} rows={nr} H={dimH} mixed={nm} paid={total}",flush=True)
def complete(X,Y):
    B=bs(X)
    return list(X)+[v for v in Y if add(B,v)[0]]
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

fix14_1219=[lift1219(v)for v in fix14_199]
fix17_1219=fix14_1219+addresses[4:7]
assert fix14_1219==[M1219]+addresses[:4]+addresses[7:]+[word(BANK)[i]^word(BANK)[i-1]for i in range(6,35,7)]
assert p2_1219==p1_1219&addresses[5] and p3_1219==p1_1219&addresses[6]
if D.get('control_cube'):
    lin_p1_1219=M1219^(fix14_1219[9]&addresses[2])
elif 'p1_fix14_mask' in D or nr==211:
    lin_p1_1219=apply(fix14_1219,D.get('p1_fix14_mask',p1_mask))
else:
    lin_p1_1219=apply(fix14_1219[:6]+fix14_1219[9:],p1_mask)
assert p1_1219 in (addresses[10], addresses[10] ^ lift1219(U_199[-1])) if D.get('p1_is_a10') else p1_1219==(addresses[10]&lin_p1_1219)
h_words=word(BANK)
h_before=word(BANK-1)
linear=[]
for j,target in enumerate([v^w for i,(v,w)in enumerate(zip(h_words,h_before)) if i%7!=6]):
    v=lift1219(coeff_H_199[j])^apply(L7_1219,pt7_to_L7(coeff_L>>(7*j)&127))
    linear.append(v)
    for i,(u,w,t) in enumerate(gates):
        if t>>j&1:v^=u_mix[i]&v_mix[i]
    assert v==target,('output error',j)
first_cols=[v for i in first_gates for v in (hu_199[i],hv_199[i])]
first_cols+=D.get('partial_controls',[D.get('partial',hu_199[ord_full[min_m0]])])
L_H=list(U_199)+([p2_199,p3_199] if D.get('p1_is_a10') else [p1_199,p2_199,p3_199])
T=complete(L_H,first_cols)
pre_p_ops=[]
print('T',len(T),'initial',len(L_H),flush=True)
if not plan_suffix:
    if replay:prev=iter(D['stage3'])
    while len(L_H)<len(T):
        a,b=next(prev)
        assert not red(bs(L_H),a)[0] and not red(bs(L_H),b)[0]
        assert not red(bs(T),a&b)[0] and red(bs(L_H),a&b)[0]
        pre_p_ops.append((a,b,a&b))
        L_H.append(a&b)
    if replay:assert next(prev,None) is None
    else:OUT_KMB.with_suffix('.stage3.json').write_text(json.dumps(dict(D,stage3=[(a,b)for a,b,_ in pre_p_ops])))
L_H=list(T)
A_H=list(T)
H_basis_199=complete([],H_199)
B_G=bs([lift1219(v)for v in H_basis_199]+L7_1219)
assert len(B_G)==ng
def to_g(x):return redx(B_G,x)
def from_g_1219(c):
    return lift1219(apply(H_basis_199,c&((1<<dimH)-1)))^apply(L7_1219,c>>dimH)
def pure_H_of_LG(LG):
    B={}; Y=[]
    for i,v in enumerate(LG):
        z,m=add(B,v>>dimH,1<<i)
        if not z:Y.append(apply(H_basis_199,apply(LG,m)))
    return Y
def intersect(X,Y,n):
    return orth(orth(X,n)+orth(Y,n),n)
keep_p1=D.get('keep_p1',False)
protected=list(D.get('protect',[]))
if keep_p1 and not D.get('retire_p1_in_stream') and p1_1219 not in protected:
    protected.append(p1_1219)
assert keep_p1 or p1_1219 not in protected
H_initial=H_199 if keep_p1 else [v for v in H_199 if v!=p1_199]
L_H_initial=intersect(L_H,H_initial,nr)
assert len(L_H_initial)==len(T)-int(not keep_p1)
DLY=D.get('low_defer', [3,4] if D.get('defer_noxyxz',False) else ([3] if D.get('defer_noxy',False) else []))
midlen=D.get('n_mid_noxyxz',D.get('n_mid_noxy',0))
end_mid=min_m0+midlen
early=[i for i in [3,4,5,6] if i not in DLY]
low={3:(0,1),4:(0,2),5:(1,2)}
low[6]=next((j,k) for j,k in [(5,0),(3,2),(4,1)] if j in early)
fix17_g=list(map(to_g,fix17_1219))
um_g=list(map(to_g,u_mix));vm_g=list(map(to_g,v_mix))
L7g=list(map(to_g,L7_1219))
L_G=complete(fix17_g,[L7g[i]for i in early]+[to_g(lift1219(x))for x in L_H_initial])
peak_G=max(len(T)+3,len(L_G))
assert peak_G<=99
stream_events=[]
def phase_check(old,new):
    U=complete(new,old)
    assert len(U)==len(old) and rank(U)==len(U)
    preparekill([from_g_1219(x)for x in U],len(new))
def do_retire(k):
    global L_G
    if nm-k<D.get('n_tail_keep',0):return
    need=fix17_g+[to_g(w)for w in protected]+[v for i in ord_full[k:] for v in (um_g[i],vm_g[i])]
    if k<=end_mid:need+=[L7g[t] for i in DLY for t in low[i]]
    nextL=complete(fix17_g,intersect(L_G,need,ng))
    if len(nextL)<len(L_G):
        if plan_suffix:phase_check(L_G,nextL)
        stream_events.append(('r',list(nextL)))
        L_G=nextL
for pos,gi in enumerate(ord_full):
    if pos==end_mid:
        for i in DLY:
            assert red(bs(L_G),L7g[i])[0]
            for t in low[i]:assert not red(bs(L_G),L7g[t])[0]
            L_G.append(L7g[i]);stream_events.append(('low',i))
        peak_G=max(peak_G,len(L_G))
        assert len(L_G)<=99,('deferred peak',pos,len(L_G))
    target=complete(L_G,[um_g[gi],vm_g[gi]])
    assert len(target)<=99,('peak',pos,gi,len(target))
    if len(target)>len(L_G):
        assert pos>=min_m0,('defer violated',pos,gi)
        targetH=pure_H_of_LG(target)
        U=pure_H_of_LG(L_G)
        req=len(target)-len(L_G)
        assert len(targetH)==len(U)+req,('lost low projection',pos,gi,len(targetH)-len(U),req)
        assert rank(A_H+targetH)==len(A_H)+req,('regeneration',pos,gi)
        if plan_suffix:
            A_H=complete(A_H,targetH)
        else:
            for i in range(req):
                vx,vy=next(pending) if fixed_stream else new_product(U,targetH,A_H)
                vp=vx&vy
                assert not red(bs(U),vx)[0] and not red(bs(U),vy)[0]
                assert red(bs(A_H),vp)[0] and not red(bs(targetH),vp)[0]
                A_H.append(vp);U.append(vp)
                stream_events.append(('p',vx,vy,vp))
        L_G=target
    peak_G=max(peak_G,len(L_G))
    stream_events.append(('m',gi))
    if pos+1>=min_m0:do_retire(pos+1)
    if pos+1 in (min_m0,end_mid,nm-D.get('n_tail_keep',0),nm):
        print('cut',pos+1,len(L_G),len(A_H),peak_G,flush=True)
assert len(A_H)==dimH,('incomplete H',len(A_H),dimH)
if plan_suffix:
    vals=[from_g_1219(x)for x in L_G]
    V=[x|(x<<N1219)for x in vals]
    F=[a|(b<<N1219)for i,(a,b)in enumerate(zip(h_words,h_before))if i%7<6]
    preparekill(V[:17]+F+V[17:],47)
    print('All cuts and phase closures checked, synthesis still required.')
    sys.exit(0)
# STEP 3: EMIT REAL .KMB AND VERIFY WITH rebuild.check (BOTH DIRECTIONS + ALL HMR PHASES)
t_kmb=NativeKMB.blank(128)
w_out = [11 + i + (i // 6) for i in range(30)]
fixed_q = [None, *range(4), *range(7, 11), 17, 24, 31, 38, 45, 4, 5, 6]
tags_ops = [cx(p - 1, p) for p in fixed_q[9:14]]
O = tags_ops[:]


A_all_1219=fix17_1219+[lift1219(v)for v in U_199[14:]]+([p2_1219,p3_1219] if D.get('p1_is_a10') else [p1_1219,p2_1219,p3_1219])
A_all_1219.extend(lift1219(v)for _,_,v in pre_p_ops)
A_all_1219.extend(L7_1219[i]for i in early)
for ev in stream_events:
    if ev[0]=='p':A_all_1219.append(lift1219(ev[3]))
    if ev[0]=='low':A_all_1219.append(L7_1219[ev[1]])
assert rank(A_all_1219)==len(A_all_1219)==ng
B_A=span(A_all_1219)[0]
target_lin_30=linear
C_bcast = transpose([redx(B_A, v) for v in target_lin_30], len(A_all_1219))
W_q = fixed_q + list(range(46, 46 + peak_G - 17))
print(f"Emitting KMB: peak_G={peak_G}, qubits={max(W_q[1:])+1}, total_A={len(A_all_1219)}", flush=True)

def broadcast(p, u):
    for j in bits(u): O.append(cx(p, w_out[j]))

def mult(L_q, x, y, tgt, Z=0):
    a=x.bit_length()-1; assert a >= 1
    style = (y >> a) & 1
    v = y ^ (x if style else 0)
    b=v.bit_length()-1
    assert b >= 1 and a != b
    Z0 = []
    for z, i in [(x, a), (v, b)]:
        for j in bits(z ^ (1 << i)): Z0.append(cx(L_q[j], L_q[i]))
    if style: Z0.append(cx(L_q[a], L_q[b]))
    if Z:
        Z0.extend(cx(tgt, w_out[i]) for i in bits(Z) if w_out[i] != tgt)
    O.extend(Z0); O.append(Op(49, (L_q[a], L_q[b], tgt))); O.extend(reversed(Z0))

def change(Y,W_loc,n):
    # At a retirement boundary the survivor rows are sparse. Eliminate
    # sparse rows first. Only the few outgoing rows need dense factors.
    m=len(Y)
    R=Y[:]
    if m==n:return
    ops=[]
    def row(i,j):
        R[j]^=R[i]
        ops.append(cx(W_loc[i],W_loc[j]))
    assert R[:n]==[1<<i for i in range(n)]
    left=set(range(n,m))
    while left:
        c,r=min(((i,j)for j in left for i in bits(R[j])if i in left),
                key=lambda ij: (R[ij[1]].bit_count(),ij[0]!=ij[1],ij[0],ij[1]))
        if c!=r:
            row(r,c);row(c,r);row(r,c)
        for j in range(n,m):
            if j!=c and R[j]>>c&1:row(c,j)
        left.remove(c)
    for i in range(n,m):
        for j in bits(R[i]^(1<<i)):
            assert j<n
            ops.append(cx(W_loc[j],W_loc[i]))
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
    assert head[:17]==[1<<j for j in range(17)]
    assert max(x.bit_count() for x in head)<=1+len(spare)
    return head+[1<<j for j in spare]

sparse=D.get('sparse',True)
def retire(Y, R_vals, n, f_q):
    if sparse and f_q is W_q:
        Y=sparse_prefix(Y,n)
    U_vals = [lin(R_vals, z) for z in Y]
    V_mat, sol = preparekill(U_vals, n)
    change([lin(Y, d) for d in V_mat], f_q, 47 if n == 47 and f_q != W_q else 17)
    for i, z in reversed(list(enumerate(sol))):
        O.append(Op(80, (f_q[n + i],), 0))
        for a, b in z: O.append(cz(f_q[a], f_q[b]))
    return U_vals[:n]

L_cur = list(fix17_1219)
for i in range(17): broadcast(W_q[i], C_bcast[i])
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
if not D.get('p1_is_a10'):
    BL_c = span(L_cur)[0]; push(redx(BL_c, addresses[10]), redx(BL_c, lin_p1_1219))
BL_c = span(L_cur)[0]; push(redx(BL_c, p1_1219), redx(BL_c, addresses[5]))
BL_c = span(L_cur)[0]; push(redx(BL_c, p1_1219), redx(BL_c, addresses[6]))

# 3. Push pre_p_ops (grow to the initial cut)
for vx, vy, vp in pre_p_ops:
    BL_c = span(L_cur)[0]
    push(redx(BL_c, lift1219(vx)), redx(BL_c, lift1219(vy)))

# 4. Optionally retire p1 before generating low monomials.
if not keep_p1:
    BL_c = span(L_cur)[0]
    Y = [1 << i for i in range(17)]; kept_v = list(L_cur[:17]); BK = span(kept_v)[0]
    for vh in L_H_initial:
        v1219 = lift1219(vh)
        if red_r(BK, v1219)[0]:
            Y.append(redx(BL_c, v1219)); kept_v.append(v1219); BK = span(kept_v)[0]
    n_keep = len(Y)
    assert n_keep == len(L_cur) - 1, (n_keep, len(L_cur))
    for i in range(len(L_cur)):
        if red_r(BK, L_cur[i])[0]:
            Y.append(1 << i); kept_v.append(L_cur[i]); BK = span(kept_v)[0]
    L_cur = retire(Y, L_cur, n_keep, W_q)


def low_push(i):
    a,b=low[i]
    B=span(L_cur)[0]
    push(redx(B,L7_1219[a]),redx(B,L7_1219[b]))
for i in early:low_push(i)
for ev in stream_events:
    if ev[0]=='low':low_push(ev[1])
    elif ev[0]=='p':
        _, vx, vy, vp = ev
        BL_c = span(L_cur)[0]
        push(redx(BL_c, lift1219(vx)), redx(BL_c, lift1219(vy)))
    elif ev[0] == 'm':
        _, gi = ev
        tm = gates[gi][2]
        BL_c = span(L_cur)[0]
        mult(W_q, redx(BL_c, u_mix[gi]), redx(BL_c, v_mix[gi]), w_out[one(tm)], tm)
    elif ev[0] == 'r':
        _, keep_g_list = ev
        BL_c = span(L_cur)[0]
        Y = [1 << i for i in range(17)]; kept_v = list(L_cur[:17]); BK = span(kept_v)[0]
        for cg in keep_g_list:
            v1219 = from_g_1219(cg)
            if red_r(BK, v1219)[0]:
                Y.append(redx(BL_c, v1219)); kept_v.append(v1219); BK = span(kept_v)[0]
        n_keep = len(Y)
        for i in range(len(L_cur)):
            if red_r(BK, L_cur[i])[0]:
                Y.append(1 << i); kept_v.append(L_cur[i]); BK = span(kept_v)[0]
        assert len(Y) == len(L_cur)
        L_cur = retire(Y, L_cur, n_keep, W_q)

# 7. Final retire (n = 47 using output wires, exact same as rebuild.py!)
V_fin = [v | (v << N1219) for v in L_cur]
final_out = [a | (b << N1219) for i, (a, b) in enumerate(zip(word(BANK), word(BANK - 1))) if i % 7 < 6]
R_fin = V_fin[:17] + final_out + V_fin[17:]
retire([1 << i for i in range(len(R_fin))], R_fin, 47, W_q[:17] + w_out + W_q[17:len(L_cur)])
O.extend(tags_ops)
t_kmb.ops = O
hdr = list(t_kmb.header); hdr[1] = max(W_q[1:]) + 1; t_kmb.header = tuple(hdr)
raw = t_kmb.to_bytes()
r_chk = NativeKMB.parse(raw)
assert r_chk.to_bytes() == raw
check_kmb(BANK, r_chk)
assert peak_G<=99 and len(A_H)==dimH and pos==ng
assert sum(o.raw==49 for o in O)==total
digest=hashlib.sha256(raw).hexdigest()
if fixed_stream:assert next(pending,None) is None
OUT_KMB.write_bytes(raw)
compact(km.Circuit.from_file(str(OUT_KMB),format='kmb')).to_file(str(OUT_KMB),format='kmb')
bank=NativeKMB.read(OUT_KMB)
check_kmb(BANK,bank)
expected = {
    1: 'd5eda7c3444748da2a0f1fb53ab8d3418b1a59f1482805b0e5d0b918ef2443d8',
    5: '3cf369d395e88a38e4c102ead98ae955544372e5fe28babb1d2a10498676e283',
    7: '056e02fc82248370f7e3f97d5d5c7ead450be1559f3e4d44a50e064d935ef1c3',
    11: 'ea4c409dd0c8a17eafec3b59b263d4bd9efa949b400c3ab6a21e97518f481abc',
}
sha = hashlib.sha256(OUT_KMB.read_bytes()).hexdigest()
pass
print(bank.stats(),sha)
