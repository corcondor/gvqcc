"""Bounded classical storage for batched single-outcome phase corrections."""
from collections import defaultdict
from batch import km, clusters, ones, trans

CAP = 78


def route(sets):
    # Each edge carries the XOR of the two adjacent guard values.
    pool = sorted(v for v in sets if v.bit_count() > 1)
    t = 0
    edges = []
    while pool:
        i = min(range(len(pool)), key=lambda j: (pool[j] ^ t).bit_count())
        v = pool[i]
        pool[i] = pool[-1]
        pool.pop()
        edges.append((v, v ^ t))
        t = v
    return edges


def factor(edges, n):
    # Column j is a vertical bitset of route edges that use measurement j.
    cols = [0] * n
    for i, (_, d) in enumerate(edges):
        for j in ones(d):
            cols[j] |= 1 << i
    pairs = []
    while len(cols) < CAP - 1:
        best, pair = 3, None
        for i, u in enumerate(cols):
            if u.bit_count() <= best:
                continue
            for j in range(i):
                h = (cols[j] & u).bit_count()
                if h > best:
                    pair = j, i
                    best = h
        if pair is None:
            break
        a, b = pair
        common = cols[a] & cols[b]
        cols[a] ^= common
        cols[b] ^= common
        cols.append(common)
        pairs.append(pair)
    rows = [0] * len(edges)
    for j, v in enumerate(cols):
        for i in ones(v):
            rows[i] |= 1 << j
    return pairs, rows


def compile_group(g, dirty=0):
    n = len(g)
    if n >= CAP:
        return [], dirty
    lines = [f'HMR q{q} b{j}' for j, (q, _) in enumerate(g)]
    def xor(src, dst):
        lines.append(f'BIT_INVERT b{dst} if b{src}')
    sets = defaultdict(list)
    for uv, v in sorted(trans(g).items()):
        sets[v].append(uv)
    def emit(v, bit):
        for a,b in sets[v]:
            gate = 'NEG' if a == 128 else f'Z q{a}' if b == 128 else f'CZ q{a} q{b}'
            lines.append(f'{gate} if b{bit}')
    for v in sets:
        if v.bit_count() == 1:
            emit(v, v.bit_length() - 1)
    edges = route(sets)
    pairs, rows = factor(edges, n)
    acc = n + len(pairs)
    end = acc + bool(edges)
    for j in range(n, min(end, dirty)):
        xor(j, j)
    for dst, (a,b) in enumerate(pairs, n):
        xor(a, dst)
        xor(b, dst)
    for (v,_),d in zip(edges, rows):
        for bit in ones(d):
            xor(bit, acc)
        emit(v, acc)
    return lines, max(end, dirty)


def optimize(c):
    """Require phase uses of the most recent outcome only, then reuse b0 upward."""
    s = str(c).splitlines()
    bit = None
    for line in s:
        op, *a = line.split()
        if op == 'HMR' and len(a) == 2: bit = a[-1]
        elif op in ('Z','CZ','NEG') and a[-2:] == ['if',bit]: pass
        elif op in ('X','CX','CCX','REGISTER','APPEND_TO_REGISTER') and 'if' not in a: pass
        else: return c
    if c.num_qubits > 128 or c.num_bits > CAP:
        return c
    out, end, dirty = [], 0, 0
    def unchanged(stop):
        nonlocal dirty
        for l in s[end:stop]:
            if l.startswith('HMR '):
                dirty = max(dirty, int(l.split()[-1][1:]) + 1)
            out.append(l)
    for lo, hi, g in clusters(s):
        if not 2 <= len(g) < CAP:
            continue
        unchanged(lo)
        new, nxt = compile_group(g, dirty)
        if new and len(new) < hi-lo:
            out.extend(new)
            dirty = nxt
        else:
            end = lo
            unchanged(hi)
        end = hi
    unchanged(len(s))
    result = km.Circuit('\n'.join(out))
    assert result.num_bits <= CAP
    return result


if __name__ == '__main__':
    import sys
    from pathlib import Path
    src = Path(sys.argv[1])
    total = 0
    for i in range(15):
        c = km.Circuit.from_file(str(src/f'angle_k_{i}.kmb'))
        t = optimize(c)
        total += len(t)
        print(i, len(c), len(t), t.num_bits, t.reaction_depth(), flush=True)
    print('total', total)
