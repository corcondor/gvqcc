"""Adaptive 34Q intercept correction. Invoke install(emitter, plan) before build.

C0 changes the phase in exact multiples of 2**(s-40) turns.
The fitted table and a serialized compiled plan suffice for regeneration.
"""
import json
import random
from functools import lru_cache
from hashlib import sha256
from math import ceil, isqrt
from pathlib import Path

import numpy as np

from audit34 import replay, N
from oracle import Gates


@lru_cache(maxsize=1)
def _reference():
    # Integer bit lengths avoid log rounding at powers of two.
    norm = np.arange(1, N+1, dtype=np.int64)
    for e in range(22):
        x = norm[(1 << e)-1:(2 << e)-1]
        x[:] = ((x << (21-e)) & 0x1fffff) | ((e&1) << 21) | ((10-(e>>1)) << 22)
    chart = (norm >> 15) & 127
    order = np.argsort(chart, kind="stable")
    bound = np.r_[0, np.cumsum(np.bincount(chart))]
    y = np.empty(N, dtype=np.uint64)
    t = np.empty(N, dtype=np.int64)
    for i in range(1, N+1):
        r = isqrt((1 << 130) // i)
        y[i-1] = ((r+1)//2) & ((1 << 64)-1)
        t[i-1] = r >> 25
    return norm, chart, order, bound, y, t


@lru_cache(maxsize=1)
def _phase(path, digest):
    return replay(path)[0]


def weight(a, b):
    u = a ^ b
    d = u ^ (u << 3)
    return sum(bool(d >> z & 7) for z in range(0, 33, 3))


def correct(table, base_kmb, margin_ps, limit=10):
    """Return a repaired table and plan. margin_ps uses 1e-12 turns."""
    if isinstance(table, (str, Path)):
        table = json.loads(Path(table).read_text())
    original = np.asarray(table, dtype=np.int64)
    assert original.shape == (128, 4)
    table = original.tolist()
    path = Path(base_kmb)
    digest = sha256(path.read_bytes()).hexdigest()
    phase = _phase(path, digest)
    norm, chart, order, bound, y, t = _reference()
    r = (phase - y).view(np.int64)
    s = norm >> 22
    margin = float(margin_ps)
    if margin < 0:
        raise ValueError("negative margin")
    unit = (1 << 24) << s
    reserve = max(1, ceil(margin * 1e-12 * 2**64))
    lo = (reserve - t - r + unit - 1) // unit
    hi = (t - reserve - r) // unit
    trees = {}
    for j in range(128):
        u = order[bound[j]:bound[j + 1]]
        c = table[j][0]
        lo[u] = np.maximum(lo[u], -c)
        hi[u] = np.minimum(hi[u], (1 << 30)-1-c)
        if np.any(lo[u] > hi[u]):
            raise ValueError(f"Chart {j} includes a row outside the C0 range")
        L, H = int(lo[u].max()), int(hi[u].min())
        if L <= H:
            table[j][0] += int(np.clip(0, L, H))
            continue
        # Inputs whose allowed intervals contain [a,b] need no explicit search.
        a, b = int(hi[u].min()), int(lo[u].max())
        assert a < b
        q = u[(lo[u] > a) | (hi[u] < b)]
        lower, upper, key = lo[q], hi[q], norm[q]
        leaves = []

        def tree(idx, path):
            left, right, word = lower[idx], upper[idx], key[idx]
            L, H = int(left.max()), int(right.min())
            if L <= H:
                leaves.append((path, max(L, a), min(H, b)))
                return
            if len(path) >= limit:
                raise ValueError("Tree exceeded the requested depth")
            best = None
            for bit in [*range(15), 22, 23, 24, 25]:
                flag = (word >> bit & 1) != 0
                if flag.all() or not flag.any():
                    continue
                gaps = []
                count = 0
                for mask in (~flag, flag):
                    low, high = left[mask], right[mask]
                    gap = max(0, int(low.max() - high.min()))
                    gaps.append(gap)
                    if gap:
                        count += int(np.sum((low > high.min()) | (high < low.max())))
                # Minimize the number of conflicting children, their total gap,
                # then the number of active bounds. No optimality claim.
                rank = (sum(g > 0 for g in gaps), sum(gaps), count, max(gaps), -bit)
                if best is None or rank < best[0]:
                    best = (rank, bit, flag)
            if best is None:
                raise ValueError("No remaining bit resolves this conflict")
            _, bit, flag = best
            tree(idx[~flag], path + [(bit, 0)])
            tree(idx[flag], path + [(bit, 1)])

        tree(np.arange(len(q)), [])
        trees[j] = leaves
    branches = {}
    for j, leaves in trees.items():
        c = table[j][0]
        choices = [(p, [v for v in range(c+L, c+H+1) if 0 <= v < 1 << 30])
                   for p, L, H in leaves]
        if any(not vals for p, vals in choices):
            raise ValueError((j, c))

        def entry(base):
            return [(p, min(vals, key=lambda a: (weight(a, base), abs(base - a))))
                    for p, vals in choices]

        bases = {a for p, vals in choices for a in vals}
        base = min(bases, key=lambda b: (sum(weight(a,b) for p,a in entry(b)), abs(c-b), b))
        branches[j] = entry(base)
        table[j][0] = base
    offset = (np.asarray(table)[:, 0] - original[:, 0])[chart]
    for j, leaves in branches.items():
        u = order[bound[j]:bound[j + 1]]
        count = np.zeros(len(u), dtype=int)
        for path, c in leaves:
            mask = sum(1 << bit for bit, _ in path)
            value = sum(val << bit for bit, val in path)
            take = (norm[u] & mask) == value
            offset[u[take]] = c - original[j,0]
            count[take] += 1
        assert np.all(count == 1)
    final = r + offset * unit
    assert int((t-np.abs(final)).min()) >= reserve
    bad = np.abs(r) > t
    stats = dict(
        inputs=N, violations_before=int(bad.sum()),
        violating_charts_before=np.unique(chart[bad]).tolist(),
        max_ratio_before=float((np.abs(r)/t).max()),
        max_ratio_after=float((np.abs(final)/t).max()),
        min_margin_turns_after=int((t-np.abs(final)).min()) / 2**64,
        chart_count=len(branches),
        leaf_count=sum(map(len, branches.values())),
        depth=max((len(p) for leaves in branches.values() for p,v in leaves), default=0),
        changed_inputs=int(np.count_nonzero(offset)),
        expected_phase_sha256=sha256((phase+(offset*unit).view(np.uint64)).astype("<u8").tobytes()).hexdigest(),
    )
    return table, dict(base_sha256=digest, target_margin_1e12=margin, table=table,
                       trees=branches, summary=stats)


def _mcx(g, controls, target, work):
    """Reversible AND with a borrowed wire when no clean scratch remains."""
    if len(controls) == 1:
        g.cx(controls[0], target)
    elif len(controls) == 2:
        g.ccx(*controls, target)
    elif work:
        k = len(controls)//2
        start = g.mark()
        _mcx(g, controls[:k], work[0], work[1:])
        end = g.mark()
        _mcx(g, [work[0]]+controls[k:], target, work[1:])
        g.undo(start, end)
    else:
        k = (len(controls)+1)//2
        tmp = next(i for i in range(34) if i not in controls and i != target)
        for _ in range(2):
            _mcx(g, controls[:k], tmp, [])
            _mcx(g, [tmp]+controls[k:], target, [])


def emit_sparse(g, outs, program):
    """Merge common literal prefixes on five reusable clean wires."""
    work = list(range(26, 31))

    def toggle(ctrl, x, mask):
        # One arbitrary target acts as a reversible fanout pivot.
        dst = [q for j, q in enumerate(outs) if mask >> j & 1]
        assert dst
        for q in dst[1:]:
            g.cx(dst[0], q)
        if ctrl is None:
            g.cx(x, dst[0])
        else:
            g.ccx(ctrl, x, dst[0])
        for q in dst[1:]:
            g.cx(dst[0], q)

    def chain(src, free, reverse=False):
        # On cleanup, rebuild the intermediate flags and HMR-erase the root.
        prev = src[0]
        rec = []
        for q, z in zip(src[1:], free):
            rec.append((prev, q, z))
            prev = z
        assert len(rec) == len(src) - 1
        for t in rec[:-1]:
            g.ccx(*t)
        (g.erase if reverse else g.ccx)(*rec[-1])
        for t in reversed(rec[:-1]):
            g.erase(*t)
        return prev

    def visit(ctrl, free, paths):
        if not paths:
            return
        items = {}
        for p, m in paths:
            items.setdefault(p[0], []).append((p[1:], m))
        for (b, v), tail in items.items():
            if not v:
                g.x(b)
            rest = [(p, m) for p, m in tail if p]
            val = 0
            for p, m in tail:
                if not p:
                    val ^= m
            if val:
                toggle(ctrl, b, val)
            if rest:
                if ctrl is None:
                    visit(b, free, rest)
                else:
                    assert free
                    g.ccx(ctrl, b, free[0])
                    visit(free[0], free[1:], rest)
                    g.erase(ctrl, b, free[0])
            if not v:
                g.x(b)

    def cascade(paths, ctrl=None, free=work):
        # Cut long paths at a shared prefix and release intermediate flags.
        groups = {}
        for p, m in paths:
            groups.setdefault(p[0], []).append((p, m))
        for first, group in groups.items():
            depth = max((len(p) for p, m in group))
            if depth <= len(free) + 1 + int(ctrl is None):
                visit(ctrl, free, group)
                continue
            if not free:
                raise ValueError
            common = 1
            while common < min((len(p) for p, m in group)) - 1 and len({p[common] for p, m in group}) == 1:
                common += 1
            if common >= 2 and (ctrl is not None or common >= 3):
                cut = min(len(free) + int(ctrl is None), common)
                # Release just enough temporary ANDs to fit the suffix.
                # Each extra compressed control adds one recomputation.
                if len(group) == 1:
                    cut = min(cut, depth - len(free))
                if cut + int(ctrl is not None) < 3:
                    raise ValueError
                prefix = group[0][0][:cut]
                negative = [b for b, v in prefix if not v]
                for b in negative:
                    g.x(b)
                src = ([ctrl] if ctrl is not None else []) + [b for b, v in prefix]
                z = chain(src, free)
                cascade([(p[cut:], m) for p, m in group], z, [q for q in free if q != z])
                chain(src, free, True)
                for b in reversed(negative):
                    g.x(b)
            elif len(free) >= 4:
                b, v = first
                if not v:
                    g.x(b)
                rest = []
                for p, m in group:
                    if len(p) == 1:
                        toggle(ctrl, b, m)
                    else:
                        rest.append((p[1:], m))
                if ctrl is None:
                    cascade(rest, b, free)
                else:
                    g.ccx(ctrl, b, free[0])
                    cascade(rest, free[0], free[1:])
                    g.erase(ctrl, b, free[0])
                if not v:
                    g.x(b)
            else:
                cut = min(len(free), min((len(p) for p, m in group)) - 1)
                if cut <= 1:
                    raise ValueError
                subs = {}
                for p, m in group:
                    subs.setdefault(p[:cut], []).append((p[cut:], m))
                for prefix, rec in subs.items():
                    negative = [b for b, v in prefix if not v]
                    for b in negative:
                        g.x(b)
                    src = [ctrl] + [b for b, v in prefix]
                    z = chain(src, free)
                    cascade(rec, z, [q for q in free if q != z])
                    chain(src, free, True)
                    for b in reversed(negative):
                        g.x(b)
    cascade(program)

def compile_tree(g, outs, trees, tab, shift):
    words = []

    # The loader holds the previous slice. For each slice compute the XOR
    # difference between consecutive 3-bit words, including the final erase.
    def diff(n):
        return (n ^ n << 3) >> shift & 7
    for j, branches in trees.items():
        root = diff(tab[j][0])
        vals = [(tuple(map(tuple, p)), diff(v) ^ root) for p, v in branches]

        def extract(vs):
            if len(vs) == 1:
                assert not vs[0][0]
                return (vs[0][1], [])
            bit = vs[0][0][0][0]
            result = []
            for s in [0, 1]:
                h = [(p[1:], m) for p, m in vs if p[0] == (bit, s)]
                u, v = extract(h)
                result.append((u, v, s))
            base = min((r[0] for r in result), key=lambda u: (sum((u != m for p, m in vs)), int(bool(u)), u))
            out = []
            for u, v, s in result:
                if u != base:
                    v = v + [((), u ^ base)]
                out.extend([(((bit, s),) + p, m) for p, m in v])
            return (base, out)
        base, vs = extract(vals)
        if base:
            vs.append(((), base))
        for p, m in vs:
            if m:
                words.append((j, p, m))
    if not words:
        return
    order = list(range(7))
    order.sort(key=lambda b: (min(sum((j >> b & 1 for j, p, m in words)), sum((1 - (j >> b & 1) for j, p, m in words))), -b))
    rng = random.Random(700 + shift)
    best = None
    # Search chart-bit order and position of the residual predicates.
    for trial in range(100):
        perm = list(range(7))
        if trial == 0:
            perm = order
        else:
            rng.shuffle(perm)
        pos = 7 if trial < 45 else rng.randrange(8)
        program = []
        for j, p, m in words:
            q = tuple(((15 + b, j >> b & 1) for b in perm))
            program.append((q[:pos] + p + q[pos:], m))
        v = Gates()
        v.rows = []
        v.bit = g.bit
        try:
            emit_sparse(v, outs, program)
        except ValueError:
            continue
        cost = (sum((s.startswith('CCX') for s in v.rows)), len(v.rows))
        if best is None or cost < best[0]:
            best = (cost, v)
    if best is None:
        # A long branch may exhaust the prefix-sharing implementation.
        # Single-path fallback uses independent control splits.
        v = Gates()
        v.rows = []
        v.bit = g.bit
        for path, mask in program:
            negative = [b for b, val in path if not val]
            for b in negative:
                v.x(b)
            dst = [q for j, q in enumerate(outs) if (mask >> j) & 1]
            for q in dst[1:]:
                v.cx(dst[0], q)
            _mcx(v, [b for b, val in path], dst[0], list(range(26, 31)))
            for q in dst[1:]:
                v.cx(dst[0], q)
            for b in negative:
                v.x(b)
        best = None, v
    g.rows.extend(best[1].rows)
    g.bit = best[1].bit

def install(module, plan):
    """Apply each XOR delta to C0, including transition to the first L slice."""
    table = plan["table"]
    trees = {int(j): rows for j, rows in plan["trees"].items()}
    original = module.load
    shift = 0

    def load(g, addr, outs, tbl, *args, **kwargs):
        nonlocal shift
        try:
            original(g, addr, outs, tbl, *args, **kwargs)
            assert len(addr) == 7
            assert list(outs) == [31,32,33] or (shift == 30 and list(outs) == [32,33])
            compile_tree(g, [31,32,33], trees, table, shift)
            shift += 3
        except BaseException:
            module.load = original
            raise
        if shift == 33:
            module.load = original

    module.load = load
    return original
