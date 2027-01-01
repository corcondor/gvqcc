"""Finalize our FIRST-EVER 79-gate Fat-Bank Head: Bank 8 = 198 PAID (w858000, solved in 308.1s!)!
1. Adds off=shifts[0], match=[] to w858000.json -> fluid.resolve -> exact replay -> checklight -> emit -> exact28!
2. Audits exact overlap of w858000's cT_8=6 edits with Bank 9's existing z91141_f_56_000_741901.json (preserved=56)!
"""
import os, sys, json, hashlib, tempfile, zipfile, io
from pathlib import Path
import numpy as np

os.environ.update(OMP_NUM_THREADS='1', MKL_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', PYTHONDONTWRITEBYTECODE='1')
ROOT = Path(r'C:\Users\81808\.openclaw\gvqcc\c3000')
SCRATCH = Path(r'C:\Users\81808\.t3\userdata\providers\antigravity\ac0a3dfd6dddb20962cecff6ee5fe65e19d3923be20e52c5ab52ff877f7e4c32\antigravity-acp\brain\fd75388f-7807-48a5-93f5-dfd5281bf246\scratch')
WORK = SCRATCH / 'fat79_ex558_e853502'
EX_END = ROOT / 'ex558' / 'end'

sys.path.insert(0, str(EX_END))
import ten
ten.D = WORK
os.chdir(WORK)
from ten import *
import binding, both, fluid
from finish import label_basis

zf = zipfile.ZipFile(ROOT / 'releases/Chemistry_3008_B13_192_B14_191_128Q.zip')
npz0 = np.load(io.BytesIO(zf.read('submission.npz')))
EDGES = npz0['tree_edges'].astype(int)
W_BASE = npz0['angle_words'].astype(np.uint8)
W_i = W_BASE.astype(int)

live = np.zeros((1219, 76), bool); live[:, 0] = True
dead8 = np.zeros((1219, 5), bool)
for j, (u, v) in enumerate(EDGES):
    if 40 <= j < 45: dead8[:, j - 40] = ~live[:, u]
    live[:, v] = live[:, u] & (W_i[:, j] % 64 != 0)
    live[:, u] &= W_i[:, j] % 64 != 32
DEAD8 = [sum(63 << (6 * s) for s in range(5) if dead8[a, s]) for a in range(1219)]

ord9 = json.loads((ROOT / 'a54/ordinary9.json').read_bytes())
S9_rows = [v for v, _ in bs([g[4] for g in ord9['gates']]).values()]
S9_BS = bs(S9_rows)

def ortho_bits(rows, n):
    A = bs(rows); K = []
    for i in range(n):
        if i in A: continue
        x = 1 << i
        for j in sorted(A):
            if dot(A[j][0], x): x |= 1 << j
        K.append(x)
    return K

S9_ORTH = ortho_bits(S9_rows, 30)
_cs_cache = {}
def coordspace8_pureS9(i):
    if i in _cs_cache: return _cs_cache[i]
    a = 16 * i + cT
    W_m = DEAD8[a] if a >= 76 else 0
    if not W_m: res = [1 << j for j in range(24)]
    else:
        cons = []
        for b in range(30):
            if not ((W_m >> b) & 1):
                cv = sum(((s >> b) & 1) << j for j, s in enumerate(S))
                if cv: cons.append(cv)
        for w in S9_ORTH:
            cv = sum(dot(w, s) << j for j, s in enumerate(S))
            if cv: cons.append(cv)
        res = sorted(v for v, _ in bs(cons).values())
    _cs_cache[i] = res
    return res

orig_roll = binding.Frame.roll
def project_roll(self, r, i, tail_shift=0):
    t, e = orig_roll(self, r, i, tail_shift)
    return t, (e if any(dot(z0, e) for z0 in coordspace8_pureS9(i)) else 0)

binding.Frame.roll = project_roll
dest = 'w858000'
d = json.loads((WORK / f'{dest}.json').read_bytes())
d['off'] = d['shifts'][0]
d['match'] = []
(WORK / f'{dest}.json').write_text(json.dumps(d))

ok_res = fluid.resolve(dest)
assert ok_res, 'fluid.resolve returned False!'
doc_f = json.loads((WORK / f'{dest}f.json').read_bytes())
f_sel = activate(doc_f['d0'], doc_f['A'], doc_f['B'], doc_f.get('pre'))

extra_edits = {}
for i_s, opts_i in doc_f['choices'].items():
    i_r = int(i_s); assert len(opts_i) == 1
    r_u, h_u = opts_i[0]
    t_m, e_m = orig_roll(f_sel, r_u, i_r, apply(doc_f['shifts'], h_u))
    if e_m:
        dv = apply(S, e_m); pos = 16 * i_r + cT
        assert pos >= 76 and not (dv & ~DEAD8[pos]), f'Non-dead edit at {pos}!'
        assert red(S9_BS, dv)[0] == 0, f'Non-S9 edit at {pos}!'
        extra_edits[pos] = dv

print(f'[w858000] Exact pure-S9 cT_8=6 edits ({len(extra_edits)} rows): { {pos//16: hex(dv) for pos, dv in sorted(extra_edits.items())} }', flush=True)

W_FINAL = W_BASE.copy()
for pos, dv in extra_edits.items():
    for j in range(5):
        x = (dv >> (6 * j)) & 63
        W_FINAL[pos, 40 + j] ^= x ^ ((x & 32) << 1)

np.save(WORK / f'{dest}_angles_b8_198.npy', W_FINAL)
(WORK / f'{dest}_cT6_edits.json').write_text(json.dumps({str(kk): vv for kk, vv in extra_edits.items()}, indent=2))

# Exact replay on W_FINAL with orig_roll!
Wi = W_FINAL.astype(int)
Y_fin = [sum(((int(Wi[a, 40 + j]) ^ int(Wi[a, 35 + j])) & 63) << (6 * j) for j in range(5)) for a in range(1219)]
Y[:] = Y_fin
import model as m_mod, finish as fin_mod
m_mod.Y[:] = Y_fin
fin_mod.Y[:] = Y_fin
fin_mod.delta = lambda kk: tr(Y_fin, 30)
binding.Y[:] = Y_fin
binding.Frame.roll = orig_roll

doc_f['base'] = alternate
f_fin = activate(doc_f['d0'], doc_f['A'], doc_f['B'], doc_f.get('pre'))
with tempfile.TemporaryDirectory(dir=WORK) as tdir:
    local = Path(tdir) / 'table.json'
    local.write_text(json.dumps(doc_f))
    rec = fit.recover(str(WORK / f'{dest}f.log'), str(local), str(Path(tdir) / 'prefix.json'))

e = Emit(rec)
tags = rec['labels']
t = [sum((h >> j & 1) << i for i, h in tags.items()) for j in range(6)]
g = [0] * 4 + [sum(1 << i for i in grp) for grp in doc_f['parts']]
assert apply(t, 15) == C
vs = [e.bit(x, cT) ^ e.bit(y, cB) for x, y in zip(t, g)]
assert rank(vs) == 6
plan = label_basis(t[:4], e.T, 15)
print(f'[w858000 replay] T rank={rank(e.T)} plan={bool(plan)}', flush=True)
if plan:
    e.addplan(dict(masks=t[:4], plan=plan, shifts=doc_f['shifts'][:4]), cT)
    for j, (a, p_w, w_w) in enumerate(doc_f['fullwires']):
        b = w_w & C; u = (w_w >> 76) & 1; x = (w_w >> 77) & 1
        right = (w_w >> 78) & ((1 << (4 + j)) - 1); off = w_w >> (82 + j)
        L0 = e.lift(a) ^ apply(vs, p_w)
        R0 = e.lift(b) ^ (mx(cA) if u else 0) ^ (mx(cB) if x else 0) ^ apply(vs, right)
        out = vs[4 + j] ^ apply(vs, off)
        assert (L0 & R0) == out and e.push(L0, R0) == out
        e.encode(vs[4 + j]); e.shift(vs[4 + j], doc_f['shifts'][4 + j])
else:
    seen = {15}
    def applymask(p0): return apply(vs, p0)
    def choose(left):
        B_w = e.ws; n_w = len(B_w)
        try: e.encode(left)
        except AssertionError: return False
        base_w = bs([left & x for x in B_w] + B_w)
        for i0 in range(1, 64):
            if i0 in seen: continue
            res, msk = red(base_w, applymask(i0))
            if res: continue
            yy = msk & ((1 << n_w) - 1); w0 = msk >> n_w
            v0 = e.push(left, apply(B_w, yy))
            assert (v0 ^ apply(B_w, w0)) == applymask(i0)
            e.encode(applymask(i0))
            seen.update([i0 ^ q for q in seen]); seen.add(i0)
            return True
        return False
    while len(seen) < 63:
        cands_l = [applymask(j) for j in sorted(seen)]
        for _, (a_w, p_w, r_w) in enumerate(doc_f['fullwires']):
            b_w = r_w & C
            for v_w in (e.lift(a_w), e.lift(b_w) ^ (mx(cA) if (r_w >> 76) & 1 else 0) ^ (mx(cB) if (r_w >> 77) & 1 else 0)):
                for j in sorted(seen): cands_l.append(v_w ^ applymask(j))
        good_in = C ^ f_fin.A
        H_in = [q & good_in for q in f_fin.P]
        h0_in = bs(H_in); v0_in = null(H_in)
        if len(v0_in) <= 11:
            for idx in range(1, 16):
                if idx in seen: continue
                r0, q0 = red(h0_in, apply(t, idx) & good_in)
                if r0: continue
                for jj in range(1 << len(v0_in)):
                    a_c = apply(f_fin.P, q0 ^ apply(v0_in, jj))
                    for k1 in sorted(seen) + [0]: cands_l.append(e.lift(a_c) ^ applymask(k1))
        for lst in doc_f['pool']:
            for _, a_c, _ in lst:
                for j in sorted(seen) + [0]: cands_l.append(e.lift(a_c) ^ applymask(j))
        tested = set(); ok_step = False
        for l_w in cands_l:
            if l_w in tested or (l_w ^ M) in tested: continue
            tested.add(l_w)
            if choose(l_w): ok_step = True; break
        assert ok_step, f'fix198 stalled at {len(seen)}'
    for i0 in range(6): e.encode(vs[i0]); e.shift(vs[i0], doc_f['shifts'][i0])

assert len(e.G) == 79
cert_p = WORK / f'{dest}_b8_198.json'
e.cert(str(cert_p), True)

sys.path.insert(0, str(ROOT / 'light2'))
sys.path.insert(0, str(ROOT / 'a95'))
sys.path.insert(0, str(ROOT / 'src/work28'))
import checklight, exact28
from replay import compiler
from best import emit
f_comp = compiler(cert_p)
import inner
assert f_comp.BANK == 8 and f_comp.PAID == 198 and f_comp.WIDTH <= 128
checklight.words = W_FINAL.copy()
rep = checklight.validate(cert_p, 8, 198)
inner.words = W_FINAL.copy()
ops = emit(f_comp, f_comp.CERT, False)
kmb = cert_p.with_suffix('.kmb')
depth = f_comp.verify(ops, kmb)
q_ver = exact28.verify_bank(kmb, W_FINAL.tobytes(), 8)
assert int(q_ver['paid']) == 198 and q_ver['transitions'] == 2438
meta = dict(bank=8, paid=198, width=f_comp.WIDTH, check=rep, replay=q_ver,
            cT6_edits={str(kk): vv for kk, vv in extra_edits.items()},
            instructions=len(ops), depth=int(depth),
            angle_sha256=hashlib.sha256(W_FINAL.tobytes()).hexdigest(),
            kmb_sha256=hashlib.sha256(kmb.read_bytes()).hexdigest())
cert_p.with_suffix('.verified.json').write_text(json.dumps(meta, indent=2) + '\n')
print(f'========== HISTORIC FIRST 79-GATE FAT-BANK HEAD!! EXACT28 VERIFIED BANK 8 = 198 PAID (125/126Q): {kmb} ==========', flush=True)
print(json.dumps(meta, indent=2), flush=True)

# Audit exact overlap with Bank 9's existing z91141_f_56_000_741901.json (preserved=56)!
b9_p = json.loads((ROOT / 'aff9/z91141_f_56_000_741901.json').read_bytes())
b9_sub = b9_p['subset']
ed_rows = sorted(pos // 16 for pos in extra_edits)
hit_pres = [r for r in ed_rows if (b9_sub >> r) & 1]
miss_pres = [r for r in ed_rows if not ((b9_sub >> r) & 1)]
print(f'[Bank 9 impact] Edited cB_9=6 rows ({len(ed_rows)}): {ed_rows}', flush=True)
print(f'[Bank 9 impact] Hit z91141_f_56 preserved ({len(hit_pres)}): {hit_pres} | ALREADY outside preserved ({len(miss_pres)}): {miss_pres} | remaining preserved={b9_sub.bit_count() - len(hit_pres)}', flush=True)
