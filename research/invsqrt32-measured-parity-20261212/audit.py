"""Exhaustive local audit of a triples.py KMB, independent of the emitter.

python audit.py parent.kmb runs/plan.json runs/best.kmb runs/audit.json

Each bit of a Python integer represents one valid x, starting at x=1.
For the unchanged parent prefix, propagate data as Boolean polynomials in
the classical controls. Treat each new version of a classical bit as an
independent variable. This overapproximates the possible histories and
suffices to prove that the data used here is deterministic. Only data is
needed since all phase operations outside the edit survive unchanged except
for the prescribed retuning, deletion and insertion of arbitrary rotations.

For an HMR of v with outcome b, clear the target and add b*v to the sign
exponent over GF(2). Fork on the selector outcome m. In either branch every
other fresh outcome affects signs only, so the exponent is exactly affine in
these variables. Check the constant term and every coefficient for all x.
This checks the local modification. Numerical accuracy of the angle plan
and correctness of the original parent are separate checks.
"""
import hashlib
import json
import sys
from fractions import Fraction as F
from pathlib import Path

import kickmix as km
import numpy as np

N = 3_133_452
ONES = (1 << N) - 1
GRID = 1 << 75  # per full turn
PARENT = 'f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4'
DATA = {'X':1, 'CX':2, 'CCX':3, 'SWAP':2, 'CSWAP':3}
SIGN = {'Z':1, 'CZ':2, 'CCZ':3}


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def wires(args, count):
    require(len(args) == count and all(s.startswith('q') for s in args), args)
    ids = [int(x[1:]) for x in args]
    require(len(set(ids)) == count and min(ids) >= 0 and max(ids) < 36, args)
    return ids


def split(line):
    raw, sep, coin = line.partition(' if ')
    op, *args = raw.split()
    return op, args, coin if sep else None


def xor(a, b):
    if not a:
        return b
    if not b:
        return a
    res = a.copy()
    for k, v in b.items():
        t = res.get(k, 0) ^ v
        if t:
            res[k] = t
        else:
            res.pop(k, None)
    return res


def mul(a, b):
    res = {}
    for i, v in a.items():
        for j, w in b.items():
            key = i | j  # Boolean indeterminates are idempotent.
            res[key] = res.get(key, 0) ^ (v & w)
    return {k:v for k, v in res.items() if v}


def prefix(src):
    require(src[:23] == [f'APPEND_TO_REGISTER q{i} r0' for i in range(22)]
            + ['REGISTER r0 "x"'], 'register layout')
    x = np.arange(1, N+1, dtype=np.uint32)
    q = [{0:int.from_bytes(np.packbits((x >> i) & 1, bitorder='little'), 'little')}
         for i in range(22)] + [{} for _ in range(14)]
    labels, saved = {}, {}
    depth = masked = 0
    for i in range(23, 11665):
        if i in (11528, 11664):
            require(depth == 0, 'unexpected surrounding condition')
            require(all(all(k == 0 for k in data) for data in q),
                    f'nonconstant classical dependence at {i}')
            saved[i] = [v.get(0, 0) for v in q]
        if i == 11664:
            break
        op, args, coin = split(src[i])
        if op == 'PUSH_CONDITION':
            depth += 1
        elif op == 'POP_CONDITION':
            depth -= 1
            require(depth >= 0, src[i])
        elif op in ('BIT_INVERT', 'HMR'):
            labels[args[-1]] = 1 << i
            if op == 'HMR':
                require(depth == 0 and coin is None, src[i])
                q[wires(args[:-1], 1)[0]] = {}
        elif op in DATA:
            require(depth == 0, src[i])
            ids = wires(args, DATA[op])
            scale = {labels.setdefault(coin, 1 << i): ONES} if coin else {0: ONES}
            masked += int(bool(coin))
            if op.endswith('SWAP'):
                a,b = ids[-2:]
                delta = xor(q[a], q[b])
                if op == 'CSWAP':
                    delta = mul(q[ids[0]], delta)
                if coin:
                    delta = mul(scale, delta)
                q[a],q[b] = xor(q[a],delta), xor(q[b],delta)
            else:
                v = scale if len(ids) == 1 else q[ids[0]]
                if len(ids) == 3:
                    v = mul(v,q[ids[1]])
                if coin and len(ids) > 1:
                    v = mul(v,scale)
                q[ids[-1]] = xor(q[ids[-1]],v)
        else:
            require(op in (*SIGN, 'NEG', 'Z_POW'), src[i])
            if op == 'Z_POW' and F(args[1]).denominator > 4:
                require(depth == 0 and not coin and
                        all(k == 0 for k in q[wires(args[:1],1)[0]]),
                        f'nondeterministic rotation at {i}')
    return saved[11528], saved[11664], masked


def apply(q, op, args):
    ids = wires(args, DATA[op])
    if op.endswith('SWAP'):
        a,b = ids[-2:]
        v = q[a] ^ q[b]
        if op == 'CSWAP':
            v &= q[ids[0]]
        q[a] ^= v
        q[b] ^= v
    else:
        v = ONES
        for a in ids[:-1]:
            v &= q[a]
        q[ids[-1]] ^= v


def shifted(src, q):
    # Neither q20 nor b529 is used in the crossed gates. Simulate both
    # orders as an additional check of the state and of b529's coefficient.
    before, after = q.copy(), q.copy()
    early_sign, before[20] = before[20], 0
    for line in src[11664:11710]:
        op, args, cond = split(line)
        require(op in DATA and not cond and 'q20' not in args, line)
        apply(before, op, args)
        apply(after, op, args)
    late_sign, after[20] = after[20], 0
    require(early_sign == late_sign == (1 << 1023) - 1, 'b529 sign coefficient')
    require(before == after, 'shifted HMR data')
    require([i for i,s in enumerate(src) if 'b529' in s.split()] == [11710,11712,29105],
            'unexpected classical use')
    return early_sign.bit_count()


def goal(q, blocks):
    """Direct affine parity evaluation without pivoting or borrowed bits."""
    v = q[31]
    counts = []
    for block in blocks:
        term = ONES
        for mask, inv in block:
            require(0 < mask < 1 << 36 and mask & (7 << 18) == 0 and inv in (0,1),
                    'invalid parity form')
            p = ONES if inv else 0
            while mask:
                bit = mask & -mask
                p ^= q[bit.bit_length()-1]
                mask ^= bit
            term &= p
        counts.append(term.bit_count())
        v ^= term
    return v, counts


def check_angle(line, wire, turns):
    op, args, coin = split(line)
    require(op == 'Z_POW' and coin is None and len(args) == 2 and args[0] == wire, line)
    actual = F(args[1]) / 2
    require(actual % 1 == F(round(turns * GRID), GRID) % 1, 'angle mismatch ' + line)
    require(F(args[1]).denominator > 4, 'unexpected special angle')


def extract(src, dst, weights):
    """Check the entire serialized gate stream outside the new selector."""
    require(len(weights) == 32 and src[11710] == 'HMR q20 b529', 'gate layout')
    cursor = k = 0
    for i,line in enumerate(src[:11664]):
        if i in (10983, 11528):
            continue
        op, args, coin = split(line)
        if op == 'Z_POW' and not coin and F(args[1]).denominator > 4:
            check_angle(dst[cursor], args[0], F(args[1])/2 + F(str(weights[k]))/10**12)
            k += 1
        else:
            require(dst[cursor] == line, f'changed prefix at {i}')
        cursor += 1
    require(k == 31 and dst[cursor:cursor+2] == [src[11710], 'X q31'], 'selector entry')
    tail = ['X q31'] + src[11664:11710] + src[11711:]
    require(dst[-len(tail):] == tail, 'changed suffix')
    net = dst[cursor+2:-len(tail)]
    rotations = [i for i,line in enumerate(net) if line.startswith('Z_POW ')]
    require(len(rotations) == 1, 'expected a single merged rotation')
    pos = rotations[0]
    check_angle(net[pos], 'q18', F(str(weights[-1]))/10**12)
    op, args, coin = split(net[pos+1])
    require(op == 'HMR' and args[0] == 'q18' and not coin, 'selector outcome')
    m = args[-1]
    old = {s for line in src for s in line.split() if s.startswith('b')}
    used = set()
    for line in net:
        op, args, coin = split(line)
        if coin:
            require(coin in used, 'read before fresh HMR ' + line)
        if op == 'HMR':
            require(len(args)==2 and args[1].startswith('b') and args[1] not in (old | used),
                    'invalid outcome ' + line)
            used.add(args[1])
    return net, m, len(used)


def branch(net, initial, goal_value, m, value):
    q = initial.copy()
    signs = {None:0}  # None labels the constant coefficient.
    measured = set()
    gate = False
    z_count = 0
    for line in net:
        op, args, coin = split(line)
        if op == 'PUSH_CONDITION':
            require(not args and not gate and coin == m and m in measured, line)
            gate = True
            continue
        if op == 'POP_CONDITION':
            require(not args and gate and coin is None, line)
            gate = False
            continue
        if gate and value == 0:
            continue
        if coin is not None:
            require(op in SIGN and coin in measured, line)
        if op in DATA:
            apply(q, op, args)
            continue
        if op == 'Z_POW':
            require(q[18] == goal_value, 'incorrect selector on x=' +
                    str(((q[18] ^ goal_value) & -(q[18] ^ goal_value)).bit_length()))
            z_count += 1
            continue
        if op == 'HMR':
            t, = wires(args[:1], 1)
            coin = args[1]
            measured.add(coin)
            v,q[t] = q[t],0
        elif op in SIGN:
            v = ONES
            for a in wires(args, SIGN[op]):
                v &= q[a]
        else:
            raise ValueError('unsupported selector gate ' + line)
        if coin == m:
            if value == 0:
                continue
            coin = None
        signs[coin] = signs.get(coin, 0) ^ v
    require(not gate and m in measured and z_count == 1, 'bad measurement branch')
    require(q == initial, 'selector left modified data')
    for label, v in signs.items():
        require(v == 0, f'residual sign for {label} on x={(v & -v).bit_length()}')
    return dict(m=value, active_hmr=len(measured), free_coins=len(measured)-1,
                nonzero_sign_coefficients=0, residual_sign_inputs=0,
                selector_mismatches=0, unrestored_wires=0)


def audit(parent, plan_file, candidate):
    require(digest(parent) == PARENT, 'wrong parent')
    src, dst = [str(km.Circuit.from_file(str(p))).splitlines() for p in (parent,candidate)]
    plan = json.loads(Path(plan_file).read_text())
    blocks = plan['blocks']
    net, m, num_fresh = extract(src, dst, plan['weights'])
    at_rotation, at_shift, masked = prefix(src)
    q20_ones = shifted(src, at_shift)
    require(at_rotation[18:20] == [0,0], 'q18 or q19 not clear')
    at_shift[31] ^= ONES
    require(at_shift == at_rotation, 'q31 complement does not align parent cuts')
    at_shift[20] = 0  # HMR q20 b529, already checked in both orders.
    target, counts = goal(at_rotation, blocks)
    branches = [branch(net, at_shift, target, m, v) for v in (0,1)]
    return dict(status='PASS', scope='local KMB rewrite, all x and measurement branches',
                parent_sha256=PARENT, circuit_sha256=digest(candidate), plan_sha256=digest(plan_file),
                x_min=1, x_max=N, parent_conditional_data_gates=masked,
                parent_data_coin_independent_at_both_cuts=True, aligned_by_complement='q31',
                shifted_hmr='q20 b529', crossed_disjoint_gates=46,
                shifted_sign_coefficient_ones=q20_ones, shifted_sign_mismatches=0,
                shifted_data_mismatches=0, verified_arbitrary_angles=32,
                merged_angle_wire='q18', block_sizes=list(map(len,blocks)),
                blocks_using_q31=sum(any((v>>31)&1 for v,_ in b) for b in blocks),
                active_inputs_per_block=counts, flipped_inputs=(target ^ at_rotation[31]).bit_count(),
                selector_ones=target.bit_count(),
                selector_little_bit_sha256=hashlib.sha256(target.to_bytes((N+7)//8,'little')).hexdigest(),
                fresh_hmr=num_fresh, selector_outcome=m, branches=branches)


if __name__ == '__main__':
    if len(sys.argv) != 5:
        raise SystemExit('usage: python audit.py parent.kmb plan.json candidate.kmb audit.json')
    result = audit(*sys.argv[1:4])
    report = json.dumps(result, indent=2)
    Path(sys.argv[4]).write_text(report + '\n')
    print(report)
