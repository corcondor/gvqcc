"""Construct the 94-product seed over 132 complete and 4 half rows."""
from init513 import *
from rebuild import preparekill,span,reduce as red_r
cache=SCR/(os.getenv("RUN","run_")+str(BANK))
cache.mkdir(exist_ok=True)
seed=cache/'seed.json'
if not seed.exists():
    src=SCR.parent/'seed513'/'less'/('bank'+str(BANK)+'.json')
    seed.write_bytes(src.read_bytes())
D=json.loads(seed.read_text())
assert D['bank']==BANK and D['fix14_211']==fix14_211
gates,coeff_L,hu_f8,hv_f8,coeff_H_f8=[D[key]for key in ('gates','coeff_L','hu_f8','hv_f8','coeff_H_f8')]
x_s4={int(k):v for k,v in D['x_s4'].items()}
SOLVE_S2=str(SCR/'s94')
n_136=136
M132=(1<<132)-1
first_gates=list(range(32))
rem_gates=list(range(33,94))
E_lo={1:[XX(hu_f8[i] for i,(pu,pv,t) in enumerate(gates) if t>>j&1 and pv&1) for j in range(30)]}
tms=[g[2]for g in gates]
um_g=[hu_f8[i]|(pt2L7(p)<<134)for i,(p,q,t)in enumerate(gates)]
vm_g=[hv_f8[i]|(pt2L7(q)<<134)for i,(p,q,t)in enumerate(gates)]
fix17_g=fix14_f8+[1<<134,(1<<135)|(1<<132),(1<<136)|(1<<133)]
p1_211,p2_211,p3_211=[to_rows(u,nr)for u in (p1_1219,p2_1219,p3_1219)]
assert all(pt2L7(u)&8==0 for p,q,t in gates[:36] for u in [p,q])
assert all(pt2L7(p)&8==0 for p,q,t in gates)
assert nr==211 and len(gates)==94
def call_solve_s2(U_free, hv_K_list, cH_K_list, x0, tgt0, hu_f8, hv_f8, coeff_H_f8, tms, max_trials=1<<24, seed=1):
    hu0, hv0, cH0 = eval_vec(x0, hu_f8, hv_f8, coeff_H_f8)
    U_eval = [eval_vec(u, hu_f8, hv_f8, coeff_H_f8) for u in U_free]
    M64 = (1 << 64) - 1
    lines = [f"{len(U_free)} {len(hv_K_list)} {max_trials} {seed:x}"]
    lines.append(f"{tgt0:x} {hu0 & M64:x} {hu0 >> 64:x} {hv0 & M64:x} {hv0 >> 64:x} {cH0:x}")
    lines.append(" ".join(f"{t:x}" for t in tms))
    for hu, hv, cH in U_eval: lines.append(f"{hu & M64:x} {hu >> 64:x} {hv & M64:x} {hv >> 64:x} {cH:x}")
    for hv, cH in zip(hv_K_list, cH_K_list): lines.append(f"{hv & M64:x} {hv >> 64:x} {cH:x}")
    p = subprocess.run([SOLVE_S2], input=("\n".join(lines) + "\n").encode(), capture_output=True)
    if p.returncode != 0: return None
    m_hex, cm_hex = p.stdout.decode().strip().split()
    return int(m_hex, 16), int(cm_hex, 16)

def call_target_step(U_vecs, P_checks, Q_checks, n_bits, max_trials=5000000, seed=42,pair=False):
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
    p = subprocess.run([str(SCR/'collision') if pair else str(SCR/'boot') if (d<=41 and m<=64) else str(SCR/'target_step_base')], input=("\n".join(lines) + "\n").encode(), capture_output=True)
    if p.returncode != 0: return None
    out_s = p.stdout.decode().strip()
    if not out_s: return None
    toks = out_s.split()
    if len(toks) < 4: return None
    if pair:return tuple(int(x,16)for x in toks)
    return (int(toks[0], 16) | (int(toks[1], 16) << 64)), (int(toks[2], 16) | (int(toks[3], 16) << 64))

def build_rref(base):
    B = bs(base); rref = {}
    for p in sorted(B.keys()):
        v = B[p][0]
        for p2 in list(rref.keys()):
            if (v >> p2) & 1: v ^= rref[p2]
        rref[p] = v
    rl = sorted(rref.items(), reverse=True)
    def canon(v):
        for p, pv in rl:
            if (v >> p) & 1: v ^= pv
        return v
    return canon
def ext136(v_f8):
    v = v_f8
    for r in range(n_f8, n_f8 + n_s4):
        if (v_f8 & x_s4[r]).bit_count() & 1: v |= (1 << r)
    return v

H_136 = [ext136(1 << i) for i in range(n_f8)]
hu_136 = [ext136(hu_f8[i]) for i in range(94)]
hv_136 = [ext136(hv_f8[i]) for i in range(94)]
E1_136 = [ext136(E_lo[1][j]) for j in range(30)]
first_vecs_136 = [v for i in first_gates for v in (hu_136[i], hv_136[i])]+[hu_136[32]]
BH136={v: (w,0) for v,(w,_) in bs(H_136).items()}
cols_rem = list(fix17_g) + [v for g in rem_gates for v in (um_g[g], vm_g[g])]
M_EV = sum(1 << (2 * i) for i in range(len(rem_gates)))
log('seed',D['sd'],D['sh'],len(first_vecs_136),rank(cols_rem),rank(fix14_136+first_vecs_136))
assert len(first_vecs_136)==65
P_H136=orth(H_136,136)
assert len(P_H136)==4
piP=[sum((((p>>b)&1)<<i)for i,p in enumerate(P_H136))for b in range(136)]
