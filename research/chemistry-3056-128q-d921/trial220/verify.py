"""Conditional feasibility test for the Bank 0 tail.
Copy in the specified missing basis directions after verifying the real prefix.
Do not export any circuit or claim a score."""
import hashlib, json, sys
from pathlib import Path
import kickmix as km
from prune import compact

from rebuild import NativeKMB, Op, preparekill, bits, lin, reduce as red_r, span, redx, one, cx, cz, transpose, word, addresses, M as M1219, N as N1219, check as check_kmb
from inner import bs, add, red, orth, apply, rank, ids

SCR=Path(__file__).resolve().parent
BANK=0
SOURCE=Path(sys.argv[1])

D=json.loads(SOURCE.read_text())
pending=iter(D['stream'])
D['rows']=[{int(k):int(v) for k,v in d.items()} for d in D['rows']]


rows = D['rows']; nr = D['nr']; dimH = D['dimH']
gates = D['gates']; coeff_L = D['coeff_L']
hu_199 = D['hu_199']; hv_199 = D['hv_199']; coeff_H_199 = D['coeff_H_199']
H_199 = D['H_199']; U_199 = D['U81_199']; U144_gates = D['U144_gates']
p1_199 = D['p1_199']; p2_199 = D['p2_199']; p3_199 = D['p3_199']
fix14_199 = D['fix14_199']; ord_full = D['ord_full']; min_m0 = D['min_m0']; p1_mask = D['p1_mask']
first_gates = ord_full[:min_m0]

print(f"Loaded {SOURCE}: Bank {BANK}, nr={nr}, dimH={dimH}, min_m0={min_m0}, zero tags restored, protected p2 @ 128Q", flush=True)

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



L_H=list(U_199)+([p2_199,p3_199] if D.get('p1_is_a10') else [p1_199,p2_199,p3_199])

pre_p_ops=[]
for vx,vy in D['stage3']:
    B=bs(L_H)
    assert not red(B,vx)[0] and not red(B,vy)[0] and red(B,vx&vy)[0]
    L_H.append(vx&vy)
    pre_p_ops.append((vx,vy,vx&vy))
print("GENERATED",len(L_H),"MISSING",len(D["missing"]))
assert len(L_H)+len(D["missing"])==87
assert sorted(t for row in rows for t in row.values())==list(range(1219))
assert sorted(ord_full)==list(range(94)) and len(D["stream"])==44 and not D['n_restore']
L_H.extend(D["missing"])
actual = bs(L_H)
L_H=list(U_199)+([p2_199,p3_199] if D.get('p1_is_a10') else [p1_199,p2_199,p3_199])
for i in first_gates:
    for v in (hu_199[i],hv_199[i]):
        if red(bs(L_H),v)[0]:L_H.append(v)
for v in D.get('partial_controls',[]):
    if red(bs(L_H),v)[0]:L_H.append(v)
assert len(actual)==len(L_H) and all(not red(actual,v)[0]for v in L_H)
A_H=list(L_H)
fix14_1219 = [lift1219(v) for v in fix14_199]
fix17_1219 = fix14_1219 + [addresses[4], addresses[5], addresses[6]]
# Basis of G = H + seven low monomials.
# Store H in the low dimH bits, followed by the seven low components.
# H_199 has p1, p2, p3, and L7 = [x, y, z, xy, xz, yz, xyz] is linearly independent of H_199!
H_basis_199 = []
BH199 = {}
for v in H_199:
    if red(BH199, v)[0]: add(BH199, v, 1 << len(H_basis_199)); H_basis_199.append(v)
assert len(H_basis_199) == dimH
BG145 = {}
for idx, v in enumerate([lift1219(vh) for vh in H_basis_199] + L7_1219):
    assert red(BG145, v)[0] != 0
    add(BG145, v, 1 << idx)
assert len(BG145) == (dimH+7)

def to_g(v1219):
    rem, c = red(BG145, v1219)
    assert rem == 0
    return c
def from_g_H(c145):
    # Requires c145 >> dimH == 0! Returns row H vector!
    assert (c145 >> dimH) == 0
    return apply(H_basis_199, c145)
def from_g_1219(c145):
    v = lift1219(apply(H_basis_199, c145 & ((1 << dimH) - 1)))
    for b in range(7):
        if (c145 >> (dimH + b)) & 1: v ^= L7_1219[b]
    return v

def intersect_g(S1, S2):
    return orth(orth(S1, (dimH+7)) + orth(S2, (dimH+7)), (dimH+7))

fix17_g = [to_g(v) for v in fix17_1219]
um_g = [to_g(v) for v in u_mix]; vm_g = [to_g(v) for v in v_mix]

# Helper: extract all pure-H vectors inside span(L_G) (i.e. bits dimH..dimH+6 == 0)!
def pure_H_of_LG(LG_list):
    # Find combinations of LG_list whose top 7 bits (dimH..dimH+6) are 0!
    B_top = {}; res_199 = []
    for idx, c in enumerate(LG_list):
        top = c >> dimH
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
m=D['omit']
termfix=fix12_g+[apply(tag_g,v)for v in orth(m if isinstance(m,list)else [m],5)]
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
    need=list(termfix)+[to_g(w)for w in D['protect']]+controls(rem_list)
    new_LG=complete(fix12_g,intersect_g(L_G,need))
    # Keep two free destinations for the next product pair.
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
        for i in recover_indices:
            a,b=recipes[i]
            stream_events.append(('extra',addresses[a],addresses[b]))
            L_G.append(tag_g[i])
        # The last high direction is independent of the first 56 mixed products.
        # Retire middle controls before generating it inside the terminal space.
        while len(A_H)<dimH:
            U = pure_H_of_LG(L_G)
            target=complete(L_G,termfix+[to_g(w) for w in D['protect']]+controls(ord_full[cut:]))
            assert len(target)==len(termfix)+1+2*len(ord_full[cut:])
            vx,vy=next(pending)
            assert not red(bs(U),vx)[0] and not red(bs(U),vy)[0]
            vp=vx&vy
            assert red(bs(A_H),vp)[0] and not red(bs(pure_H_of_LG(target)),vp)[0]
            L_G.append(to_g(lift1219(vp)))
            A_H.append(vp)
            stream_events.append(('p',vx,vy,vp))
            peak_G=max(peak_G,len(L_G))
        assert len(A_H)==dimH
        # Both recovered tags are now live in the terminal space.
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
        # Pure-H part of Target_G (all row vectors in span(Target_G) cap H)!
        Target_H_199 = pure_H_of_LG(Target_G)
        P_tgt = orth(Target_H_199, nr)
        before=len(L_G)
        prescribed=complete(A_H,Target_H_199)[len(A_H):]
        if len(prescribed)!=len(add_g): print('MISMATCH', 'idx_k=', idx_k, 'gi=', gi, 'len(L_G)=', len(L_G), 'len(A_H)=', len(A_H), 'len(add_g)=', len(add_g), 'len(prescribed)=', len(prescribed), 'cut=', cut, flush=True); assert len(prescribed)==len(add_g)
        while len(L_G) < len(Target_G):
            LH_cur = pure_H_of_LG(L_G)
            # Ensure new vector is NOT in A_H!
            vx,vy=next(pending)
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
assert next(pending,None) is None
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
A_all_1219 += ([p2_1219, p3_1219] if D.get('p1_is_a10') else [p1_1219, p2_1219, p3_1219])
for _, _, vp in pre_p_ops: A_all_1219.append(lift1219(vp))
A_all_1219.extend(lift1219(x) for x in D["missing"])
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
print(f"Conditional dimensions: peak_G={peak_G}, qubits={max(W_q[1:])+1}, total_A={len(A_all_1219)}", flush=True)

def broadcast(p, u):
    for j in bits(u): O.append(cx(p, w_out[j]))

def mult(L_q,x,y,tgt,Z=0,live=None):
    # Build each of the three nonzero column types only once.
    # If both single-row pivots exist, a common parity can be sent
    # by a pair of conjugate row additions through one of the pivots.
    A=x&~y; B=y&~x; C=x&y
    if B<=1 and A>1:
        A,B=B,A
        x,y=y,x
    assert B>1
    a=(A if A>1 else C).bit_length()-1
    b=B.bit_length()-1
    assert a!=b and a>=1
    Z0=[]
    def acc(i,j):Z0.append(cx(L_q[i],L_q[j]))
    if A>1:
        if C.bit_count()>1:
            acc(a,b)
            for j in bits(C):acc(j,a)
            acc(a,b)
        else:
            for j in bits(C):acc(j,a);acc(j,b)
        for j in bits(A^(1<<a)):acc(j,a)
    else:
        for j in bits(C^(1<<a)):acc(j,a)
        acc(a,b)
        if A:acc(0,a)
    for j in bits(B^(1<<b)):acc(j,b)
    freeze=(a<12 or b<12 or live is None)
    if not freeze:
        O.extend(Z0)
        index={q:i for i,q in enumerate(L_q)}
        for op in Z0:
            if op.raw==17:live[index[op.wires[0]]]^=live[0]
            else:
                i,j=map(index.get,op.wires)
                live[j]^=live[i]
        Z0=[]
    if Z:Z0.extend(cx(tgt,w_out[i]) for i in bits(Z) if w_out[i]!=tgt)
    O.extend(Z0);O.append(Op(49,(L_q[a],L_q[b],tgt)));O.extend(reversed(Z0))

def block_change(Y,W_loc):
    """CNOT factorization of a dense affine map. Subtract rows with
    equal signatures before each column block, first in the forward
    triangularization and then on its transpose. Defer constants to X.
    """
    m=len(Y)
    assert Y[0]==1
    def triangulate(A,b):
        ops=[]
        def row(i,j): A[j]^=A[i];ops.append((i,j))
        for begin in range(1,m,b):
            end=min(begin+b,m)
            mask=(1<<end)-(1<<begin)
            reps={}
            for r in range(begin,m):
                sig=A[r]&mask
                if not sig:continue
                if sig in reps:row(reps[sig],r)
                else:reps[sig]=r
            for i in range(begin,end):
                if not A[i]>>i&1:
                    row(next(j for j in range(i+1,m)if A[j]>>i&1),i)
                for j in range(i+1,m):
                    if A[j]>>i&1:row(i,j)
        return ops
    def candidate(b):
        A=[y&~1 for y in Y]
        lower=triangulate(A,b)
        upper=triangulate(transpose(A,m),b)
        return [(v,u)for u,v in upper]+lower[::-1]
    best=min((candidate(b)for b in range(2,8)),key=len)
    O.extend(cx(W_loc[i],W_loc[j]) for i,j in best)
    O.extend(cx(None,W_loc[i]) for i in range(1,m) if Y[i]&1)

def change(Y,W_loc,n):
    if len(Y)-n>30 and sum(y.bit_count()for y in Y)>1000:return block_change(Y,W_loc)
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
    assert head[:12]==[1<<j for j in range(12)]
    assert max(x.bit_count() for x in head)<=1+len(spare)
    return head+[1<<j for j in spare]

sparse=D.get('sparse',True)
def sparse_phases(V,sol,n):
    """Change basis among the last exposed rows of a triangular erasure.

    An unreferenced outgoing coordinate can be modified by another
    outgoing coordinate and the corresponding phase equations XORed.
    Such a change preserves every earlier dependency. Use the shorter
    equation as a basis vector. No CCX or HMR is added.
    """
    from itertools import combinations
    m=len(V)
    dep={k for pairs in sol for pair in pairs for k in pair if k>=n}
    start=max(dep, default=n-1)+1
    def flatten(q):return sum(1<<(i*m+j) for i,j in q)
    A=list(map(flatten,sol))
    def unflatten(x):return [divmod(j,m) for j in bits(x)]
    # Earlier relations can also be used, since every dependency in
    # a leaf equation survives until the last leaf is measured.
    for step in range(3):
        order=range(start,m)
        for i in order:
            opts=[j for j in range(n,m) if j!=i]
            x=A[i-n]; w=x.bit_count()
            best=(w,())
            for j in opts:
                y=x^A[j-n]
                if y.bit_count()<best[0]:best=(y.bit_count(),(j,))
            for j,k in combinations(opts,2):
                y=x^A[j-n]^A[k-n]
                if y.bit_count()<best[0]:best=(y.bit_count(),(j,k))
            for j in best[1]:
                V[i]^=V[j]
                A[i-n]^=A[j-n]
    for i in range(start,m):sol[i-n]=unflatten(A[i-n])

def retire(Y, R_vals, n, f_q):
    if sparse and f_q is W_q:
        Y=sparse_prefix(Y,n)
    U_vals = [lin(R_vals, z) for z in Y]
    V_mat, sol = preparekill(U_vals, n)
    # Sparse cuts discard only one or two coordinates. Defer the linear
    # part of an outgoing coordinate to conditional Zs on the survivors.
    # Keep any row referenced by a later quadratic relation unchanged.
    if len(Y)-n > 3:sparse_phases(V_mat,sol,n)
    if len(Y)-n <= 3:
        mask=(1<<n)-1
        used={k for pairs in sol for pair in pairs for k in pair}
        for j,pairs in enumerate(sol):
            if j+n in used:continue
            m=V_mat[n+j]&mask
            V_mat[n+j]^=m
            pairs.extend((u,u) for u in bits(m))
    change([lin(Y, d) for d in V_mat], f_q, 12)
    for i, z in reversed(list(enumerate(sol))):
        O.append(Op(80, (f_q[n + i],), 0))
        for a, b in z: O.append(cz(f_q[a], f_q[b]))
    return U_vals[:n]


def delayed_suf(L,W):
    """Execute each gate before the last use of its controls modulo F.

    F is the maximal subspace here reachable by triangular quadratic
    closure from the address wires. R contains two remaining coordinates.
    The target after erasure has to be evaluated with both live sets of
    accumulator values, including the still-unwritten mixed products.
    """
    import terminal7 as terminal
    Y,_,start,_,flags=terminal.decompose(L,p1_1219,*addresses[4:7])
    assert flags==[2,3]
    F=[apply(L,i) for i in Y[:start]]
    R=[apply(L,i) for i in Y[start:]]
    B=bs(F+R)
    def coords(x): return redx(B,x)>>len(F)
    def weight(gi):return coords(u_mix[gi])|coords(v_mix[gi])
    tail=ord_full[cut:]
    groups=[[i for i in tail if weight(i)&1],[i for i in tail if weight(i)==2],[i for i in tail if not weight(i)]]
    if "late_pair" in D:
        wanted=D["late_pair"]
        assert len(set(wanted))==2 and set(wanted)<=set(groups[2])
        groups[1]+= [i for i in groups[2] if i not in wanted]
        groups[2]=wanted
    assert sum(map(len,groups))==len(tail)
    block_change(Y, W)
    wk=word(0)
    def erase_pending(U,gs,target):
        """Synthesize an exact phase from linear and pairwise terms.

        At this cut the forward words are W xor pending products and
        reverse words are the pending products. The high bit of each
        word is stored XORed with its neighbor. Bit 0 in the logical
        wire basis denotes one, and square terms denote single Zs.
        """
        n=len(U)
        pending=wk.copy()
        for j in range(6,35,7):pending[j]^=pending[j-1]
        for gi in gs:
            for j in bits(gates[gi][2]):
                pending[j+j//6]^=u_mix[gi]&v_mix[gi]
        outputs=[x^(x^w)<<1219 for x,w in zip(pending,wk)]
        for j in range(6,35,7):outputs[j]^=wk[j-1]<<1219
        A=[x|x<<1219 for x in U]+outputs
        q=W[:n]+list(range(11,46))
        Q={};pairs=[]
        goal=target|target<<1219
        for i,a in enumerate(A):
            for j,b in enumerate(A[:i+1]):
                if add(Q,a&b,1<<len(pairs))[0]:pairs.append((i,j))
            r,c=red(Q,goal)
            if not r:break
        assert not r
        print('pending',len(gs),'dimQ',len(Q),'correction_terms',c.bit_count())
        O.append(Op(80,(W[n],),0))
        for j in bits(c):
            a,b=pairs[j]
            O.append(cz(q[a],q[b]))
    A=F+R
    for k,group in enumerate(groups):
        BL=span(A)[0]
        for gi in group:
            tm=gates[gi][2]
            mult(W,redx(BL,u_mix[gi]),redx(BL,v_mix[gi]),w_out[one(tm)],tm)
        if k==0:
            change2=len(A)-2
            O.extend([cx(W[change2],W[change2+1]),cx(W[change2+1],W[change2]),cx(W[change2],W[change2+1])])
            A[-2:]=A[-2:][::-1]
        if k<2:
            target=A.pop()
            erase_pending(A,sum(groups[k+1:],[]),target)
    retire([1<<j for j in range(len(A))],A,12,W)
L_cur=fix12+tags
for i,x in enumerate(fix17_1219):broadcast(W_q[L_cur.index(x)],C_bcast[i])
pos = 17
def push(x_mask, y_mask):
    global pos
    assert (lin(L_cur, x_mask) & lin(L_cur, y_mask)) == A_all_1219[pos], f"push mismatch at pos={pos}"
    mult(W_q, x_mask, y_mask, W_q[len(L_cur)],live=L_cur)
    broadcast(W_q[len(L_cur)], C_bcast[pos])
    L_cur.append(A_all_1219[pos])
    pos += 1

# 1. Push U144_gates
for a, b, _ in U144_gates:
    BL_c = span(L_cur)[0]
    push(redx(BL_c, lift1219(apply(U_199, a))), redx(BL_c, lift1219(apply(U_199, b))))

# 2. Push p1, p2, p3
if not D.get('p1_is_a10'):
    lin_p1_1219 = (M1219^(tags[0]&addresses[2])) if 'control_cube' in D else apply(fix14_1219,D['p1_fix14_mask'])
    BL_c = span(L_cur)[0]; push(redx(BL_c, addresses[10]), redx(BL_c, lin_p1_1219))
BL_c = span(L_cur)[0]; push(redx(BL_c, p1_1219), redx(BL_c, addresses[5]))
BL_c = span(L_cur)[0]; push(redx(BL_c, p1_1219), redx(BL_c, addresses[6]))

# 3. Push pre_p_ops (grow to T89)
for vx, vy, vp in pre_p_ops:
    BL_c = span(L_cur)[0]
    push(redx(BL_c, lift1219(vx)), redx(BL_c, lift1219(vy)))


# Only the listed missing basis vectors are assumed.
for x in D["missing"]:
    assert lift1219(x) == A_all_1219[pos]
    L_cur.append(lift1219(x));pos+=1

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
L_cur=keep_g(complete(fix12_g,hi0))
L_cur=keep_g(keep)
# 5. Push the four nonlinear low products (90 to 94 live coordinates).
for va, vb in [(x_1219, y_1219), (x_1219, z_1219), (y_1219, z_1219), (L7_1219[3], z_1219)]:
    BL_c = span(L_cur)[0]
    push(redx(BL_c, va), redx(BL_c, vb))

# 6. Execute stream_events!
remaining=94
for ev in stream_events:
    if ev[0] == 'p':
        _, vx, vy, vp = ev
        BL_c = span(L_cur)[0]
        push(redx(BL_c, lift1219(vx)), redx(BL_c, lift1219(vy)))
    elif ev[0] == 'm':
        _, gi = ev
        remaining-=1
        if remaining<94-cut:continue
        tm = gates[gi][2]
        BL_c = span(L_cur)[0]
        mult(W_q, redx(BL_c, u_mix[gi]), redx(BL_c, v_mix[gi]), w_out[one(tm)], tm,live=L_cur)

    elif ev[0]=='r':
        L_cur=keep_g(ev[1])
    elif ev[0]=='extra':
        _,vx,vy=ev
        BL=span(L_cur)[0]
        mult(W_q,redx(BL,vx),redx(BL,vy),W_q[len(L_cur)])
        L_cur.append(vx&vy)
assert pos==len(A_all_1219)
print('tail size',len(L_cur))
delayed_suf(L_cur,W_q)

from inner import XX
out0=word(0)
assert [out0[i]^out0[i-1] for i in [6,13,20,27,34]]==tags
for j in range(30):
    assert target_lin_30[j]^XX(u_mix[i]&v_mix[i] for i in range(94) if gates[i][2]>>j&1)==out0[j+j//6]
print('CONDITIONAL PASS, no circuit exported')
