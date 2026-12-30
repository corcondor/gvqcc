"""Full-history ANGLE verification with packed values of multilinear coefficients."""
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import argparse
import io
import json

import kickmix as km
import numpy as np

N = 1219
MASK = (1 << N) - 1
KEYS = ('U', 'W', 'H2_I', 'H1_I', 'Hsym_lower', 'tree_edges')
REGS = {'selection': list(range(11))}
REGS.update({f'word_{i}': list(range(11+7*i, 18+7*i)) for i in range(5)})


def require(ok, label):
    if not ok:
        raise ValueError(label)


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def read(folder):
    files = [folder/f'angle_k_{k}.kmb' for k in range(15)]
    npz = folder/'submission.npz'
    require(set(folder.iterdir()) == {*files, npz}, 'expected 15 banks and one NPZ')
    digest = sha256()
    circuits = []
    for path in files:
        c = km.Circuit.from_file(str(path))
        require(46 <= c.num_qubits <= 128, f'width at {path.name}')
        require({r: [x.id for x in v] for r, v in c.register_data.items()} == REGS,
                f'unexpected register layout at {path.name}')
        buf = io.BytesIO()
        c.to_file(buf, format='kmb')
        require(buf.getvalue() == path.read_bytes(), f'noncanonical file at {path.name}')
        digest.update(buf.getvalue())
        circuits.append(c)
    with ZipFile(npz) as z:
        require(len(z.namelist()) == len(set(z.namelist())), 'duplicate NPZ entry')
        for key in KEYS:
            digest.update(z.read(key+'.npy'))
    with np.load(npz, allow_pickle=False) as data:
        if 'angle_words' in data:
            w = data['angle_words']
        else:
            # One trial only specifies a target. Every history is verified below.
            from dfthcsos.scoreinfra.circuits import recover_words_from_circuits
            w, _, _ = recover_words_from_circuits(
                circuits, num_vectors=N, num_angles=75, shots_per_address=1, seed=0)
    require(w.shape == (N, 75) and w.dtype.kind in 'iu' and w.min() >= 0 and w.max() < 128,
            'incorrect angle table shape, type or range')
    w = w.astype('uint8')
    identity = dict(submission_sha256=digest.hexdigest(), table_sha256=sha256(w.tobytes()).hexdigest(),
                    npz_sha256=sha(npz), bank_hashes=list(map(sha, files)))
    return circuits, w, identity


def flat(x):
    return {0: x} if x else {}


def plus(a, b):
    if not a or not b:
        return a or b
    if len(b) > len(a):
        a, b = b, a
    d = a.copy()
    for key, val in b.items():
        v = d.get(key, 0) ^ val
        if v:
            d[key] = v
        else:
            d.pop(key, None)
    return d


def union(polynomials):
    mask = 0
    for poly in polynomials:
        for v in poly.values():
            mask |= v
    return mask


def lanes(v, bit):
    return int.from_bytes(np.packbits((v >> bit) & 1, bitorder='little').tobytes(), 'little')


def bank(c, k, words, all_words):
    # Lanes enumerate addresses plus either direction or a five-bit tag.
    # Every other Boolean variable appears in a multilinear monomial mask.
    size = N * (32 if all_words else 2)
    lane = (1 << size) - 1
    one = flat(lane)
    copy_mask = lane // MASK

    def var(j):
        return {1 << j: lane}

    def times(a, b):
        if not a or not b:
            return {}
        if a == one or a is b:
            return b
        if b == one:
            return a
        d = {}
        for i, u in a.items():
            for j, v in b.items():
                key = i | j
                d[key] = d.get(key, 0) ^ (u & v)
        return {key: value for key, value in d.items() if value}

    old = words[:, 5*(k-1):5*k] if k else np.zeros((N, 5), dtype='uint8')
    new = words[:, 5*k:5*(k+1)]
    q = [flat(lanes(np.arange(N), i)*copy_mask) for i in range(11)]
    for j in range(5):
        if all_words:
            q.extend(var(6*j+i) for i in range(6))
            parity = lanes(old[:, j], 6) ^ lanes(old[:, j], 5)
            tag = sum(MASK << (t*N) for t in range(32) if t >> j & 1)
            q.append(plus(q[-1], flat((parity * copy_mask) ^ tag)))
        else:
            q.extend(flat(lanes(old[:, j], i) | (lanes(new[:, j], i) << N)) for i in range(7))
    q.extend({} for _ in range(c.num_qubits-46))
    initial = q.copy()
    goal = q.copy()
    for j in range(35):
        goal[11+j] = plus(q[11+j], flat(lanes(old[:, j//7] ^ new[:, j//7], j%7)*copy_mask))

    b = [{} for _ in range(c.num_bits)]
    phase = {}
    scope = [one]
    coins = 0
    paid = 0
    offset = 30 if all_words else 0
    for line in str(c).splitlines():
        op, *a = line.split()
        if op in ('REGISTER', 'APPEND_TO_REGISTER'):
            continue
        en = scope[-1]
        if 'if' in a:
            require(a[-2] == 'if', line)
            en = times(en, b[int(a[-1][1:])])
            a = a[:-2]
        if op == 'PUSH_CONDITION':
            scope.append(en)
            continue
        if op == 'POP_CONDITION':
            require(len(scope) > 1, line)
            scope.pop()
            continue
        args = [int(t[1:]) for t in a]
        if op in ('CCX', 'CCZ', 'CSWAP'):
            # These receipts compare against both measured scores exactly.
            # Reject history-dependent costs instead of equating means to shots.
            require(not en or en == one, 'nonconstant paid gate: '+line)
            paid += int(bool(en))
        if op == 'HMR':
            i, j = args
            coin = var(offset+coins)
            coins += 1
            phase = plus(phase, times(times(en, q[i]), coin))
            b[j] = plus(b[j], times(en, plus(b[j], coin)))
            q[i] = plus(q[i], times(en, q[i]))
        elif op == 'BIT_INVERT':
            j, = args
            b[j] = plus(b[j], en)
        elif op in ('X', 'CX', 'CCX', 'Z', 'CZ', 'CCZ', 'NEG'):
            diag = op in ('Z', 'CZ', 'CCZ', 'NEG')
            gate = en
            for i in args if diag else args[:-1]:
                gate = times(gate, q[i])
            if diag:
                phase = plus(phase, gate)
            else:
                q[args[-1]] = plus(q[args[-1]], gate)
        elif op in ('SWAP', 'CSWAP'):
            i, j = args[-2:]
            if op == 'CSWAP':
                en = times(en, q[args[0]])
            v = times(en, plus(q[i], q[j]))
            q[i] = plus(q[i], v)
            q[j] = plus(q[j], v)
        else:
            raise ValueError(f'unsupported instruction: {line}')
    require(scope == [one], 'unclosed conditional scope')
    diff = [plus(x, y) for x, y in zip(q, goal)]
    data = union(diff[:46])
    work = union(diff[46:])
    sign = union([phase])
    bad = data | work | sign
    row = dict(bank=k, hmr=coins, paid=str(paid), width=c.num_qubits, ops=len(c),
               depth=c.reaction_depth(), transitions=2*N)
    witness = None
    if bad:
        # Isolate one nonzero coefficient by setting a minimal monomial to 1.
        support = data or work or sign
        j = (support & -support).bit_length()-1
        m = min((i for p in diff+[phase] for i, u in p.items() if u >> j & 1),
                key=int.bit_count)
        def at(p):
            return sum((v >> j) & 1 for key, v in p.items() if key & m == key) & 1
        def sample(z):
            return [sum(at(z[11+7*r+s]) << s for s in range(7)) for r in range(5)]
        witness = dict(address=j%N, initial=sample(initial), expected=sample(goal),
                       actual=sample(q), mismatched_qubits=[i for i,v in enumerate(diff) if at(v)],
                       phase=at(phase), hmr_ones=[i for i in range(coins) if m >> (offset+i) & 1])
        require(witness['mismatched_qubits'] or witness['phase'], 'invalid witness')
    if not all_words:
        require(not bad, f'bank {k} failed: {witness}')
        return row
    return dict(bank=k, hmr=coins, paid=str(paid),
                valid_addresses_per_tag_shift=[N - ((bad >> (j*N)) & MASK).bit_count()
                                               for j in range(32)],
                data_failing_lanes=data.bit_count(), workspace_failing_lanes=work.bit_count(),
                phase_failing_lanes=sign.bit_count(), example=witness)


def verify(folder, full=False, parent=None):
    circuits, w, ident = read(folder)
    if parent:
        _, baseline, ref = read(parent)
        require(np.array_equal(w, baseline), 'table differs from parent')
        ident['reference_sha256'] = ref['submission_sha256']
    rows = [bank(c, k, w, full) for k, c in enumerate(circuits)]
    require(read(folder)[2]['submission_sha256'] == ident['submission_sha256'] and
            sha(folder/'submission.npz') == ident['npz_sha256'], 'files changed')
    for row, h in zip(rows, ident.pop('bank_hashes')):
        row['sha256'] = h
    if full:
        return dict(status='FAIL' if any(r['example'] for r in rows) else 'PASS',
                    **ident, all_histories=True, arbitrary_input_bits=35, banks=rows)
    cost = sum(int(r['paid']) for r in rows)
    return dict(status='PASS', **ident, angles_toffoli_per_pass=str(cost), decimal_paid=float(cost),
                max_angle_width=max(r['width'] for r in rows), num_ops=sum(r['ops'] for r in rows),
                reaction_depth=sum(r['depth'] for r in rows), hmr_per_pass=sum(r['hmr'] for r in rows),
                transitions=2*N*len(rows), all_histories=True, banks=rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('folder', type=Path)
    parser.add_argument('--reference', type=Path, help='require the same angle table')
    parser.add_argument('--all-words', action='store_true')
    args = parser.parse_args()
    print(json.dumps(verify(args.folder, args.all_words, args.reference), indent=2))
