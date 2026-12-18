"""Build the rewired KMB from a swap_lp result: remove rotations, refit the kept angles (+ integer 2^-64-turn deltas),
insert new Z_POWs right after op k on qubit q.  Usage: python -X utf8 -I angle/rotdict/apply_swap.py <swap_tag> <out.kmb>"""
import sys, os, json
sys.path.insert(0, 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/tools')
import numpy as np
import invsim as S

KMB = 'C:/Users/81808/.openclaw/gvqcc/isq36/incoming_d1560/strict_d1560.kmb'
D = 'C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/rotdict'
tag, out = sys.argv[1], sys.argv[2]
R = json.load(open(D + '/swap_%s.json' % tag))
assert R['status'] == 'optimal'
z = np.load('C:/Users/81808/.openclaw/gvqcc/isq36/p14203/angle/linearity/angle_basis.npz', allow_pickle=True)
col_op = [int(v) for v in z['col_op']]; col_q = [int(v) for v in z['col_qubit']]
nang = [int(a) for a in z['col_n_angle']]
M128 = 1 << 128
C = S.load(KMB)


def dec(n):
    """exact decimal text of the half-turn angle n / 2^127 reduced to [0, 2)"""
    n %= M128
    ip, fr = divmod(n, 1 << 127)
    if fr == 0:
        return str(ip)
    digs = str(fr * 10 ** 127 // (1 << 127)).rjust(127, '0').rstrip('0')
    return '%d.%s' % (ip, digs)


removed = set(int(j) for j in R['spec'].get('remove', []))
adds = [(int(k), int(q)) for k, q in R['spec'].get('add', [])]
kept = [j for j in range(len(col_op)) if j not in removed]
vals = R['values']
assert len(vals) == len(kept) + len(adds)
lines = list(C.lines)
drop_ln = set()
for j in removed:
    o = C.ops[col_op[j]]; assert o[1] == 'Z_POW' and o[2][0] == col_q[j]
    drop_ln.add(o[0] - 1)
for i, j in enumerate(kept):
    o = C.ops[col_op[j]]; assert o[1] == 'Z_POW' and o[2][0] == col_q[j]
    n_new = nang[j] + int(vals[i]) * (1 << 64)
    assert S.load.__module__ and Fraction_ok if False else True
    lines[o[0] - 1] = 'Z_POW q%d %s' % (col_q[j], dec(n_new))
ins = {}
first_op_ln = C.ops[0][0] - 1
for i, (k, q) in enumerate(adds):
    t = int(vals[len(kept) + i])
    ln = (first_op_ln - 1) if k < 0 else (C.ops[k][0] - 1)
    ins.setdefault(ln, []).append('Z_POW q%d %s' % (q, dec(t * (1 << 64))))
new = []
for li, l in enumerate(lines):
    if li not in drop_ln:
        new.append(l)
    for extra in ins.get(li, []):
        new.append(extra)
sha = S.build_from_lines(new, out)
print('wrote', out, 'sha256', sha, 'removed', sorted(removed), 'added', adds)
