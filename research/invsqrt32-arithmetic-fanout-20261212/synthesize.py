"""Adaptive quantum synthesis using pure AND flags and measurement erasure.
Original builder Syed Asad Ali. Derived from temporal-guard/build.py.
"""

import build as B
from build import cc, factor, prepare


class Save(B.Accumulate):
    def flag(self, ctrl, t, free):
        # Produce conjunction in fresh t, restoring all helpers.
        k = len(ctrl)
        if k == 2:
            return [cc(*ctrl, t)]
        if k == 3:
            return self.triple(*ctrl, free[0], t)
        if k == 4 and len(free) == 1:
            a, b, c, d = ctrl
            u = free[0]
            return (
                self.triple(a, b, c, t, u)
                + [cc(u, d, t)]
                + self.erase_triple(u, a, b, c)
            )
        assert k in (4, 5, 6) and len(free) == 2
        a, b = free
        h = (k + 1) // 2
        return (
            self.flag(ctrl[:h], a, [t, b])
            + self.flag(ctrl[h:], b, [t])
            + [cc(a, b, t)]
            + self.clean(ctrl[h:], b, [a])
            + self.clean(ctrl[:h], a, [b])
        )

    def clean(self, ctrl, t, free):
        k = len(ctrl)
        if k == 2:
            return self.erase(t, *ctrl)
        if k == 3:
            return self.erase_triple(t, *ctrl)
        assert k in (4, 5, 6)
        m = self.fresh()
        ops = [f"HMR q{t} b{m}", f"PUSH_CONDITION if b{m}"]
        if k == 4:
            a, b, c, d = ctrl
            ops += [cc(a, b, t), f"CCZ q{t} q{c} q{d}"] + self.erase(t, a, b)
        else:
            u = free[0]
            left, right, j = ctrl[: (k // 2)], ctrl[(k // 2) : -1], ctrl[-1]
            ops += self.flag(left, t, [u]) + self.flag(right, u, [])
            ops += (
                [f"CCZ q{t} q{u} q{j}"]
                + self.clean(right, u, [])
                + self.clean(left, t, [u])
            )
        return ops + ["POP_CONDITION"]

    def first(self, forms):
        pre, ctrl = prepare(forms)
        n = len(ctrl)
        assert 6 <= n <= 10
        p = {6: 4, 7: 4, 8: 5, 9: 5, 10: 6}[n]
        left, right = ctrl[:p], ctrl[p:]
        self.ops += (
            pre
            + self.flag(left, 19, [18, 20])
            + self.flag(right, 20, [18])
            + [cc(19, 20, 18)]
        )
        self.ops += self.clean(right, 20, []) + self.clean(left, 19, [20]) + pre[::-1]

    def sign(self, forms):
        n = len(forms)
        if n not in (9, 10, 11, 12):
            return super().sign(forms)
        pre, c = prepare(forms)
        h, k = {9: (4, 3), 10: (5, 3), 11: (5, 4), 12: (6, 4)}[n]
        a, b, d = c[:h], c[h : h + k], c[h + k :]
        self.ops += (
            pre
            + self.flag(a, 18, [19, 20])
            + self.flag(b, 19, [20])
            + self.flag(d, 20, [])
        )
        self.ops += (
            ["CCZ q18 q19 q20"]
            + self.clean(d, 20, [])
            + self.clean(b, 19, [20])
            + self.clean(a, 18, [19, 20])
            + pre[::-1]
        )

    def generate(self, blocks):
        forms = sorted(map(factor, blocks), key=len)
        self.first(forms[0])
        if self.variant != "folded":
            proj = Projection(self.spec, forms[0])
            self.ops += proj.write(self.variant == "shared")
        self.ops += ["CX q32 q18"]
        for j, row in enumerate(forms[1:], 1):
            self.add(row, j == len(forms) - 1)
        self.ops += [f"PUSH_CONDITION if b{self.m}", "Z q32"]
        if self.variant != "folded":
            self.ops += proj.sign()
        for row in forms[:-1]:
            self.sign(row)
        self.ops += ["POP_CONDITION"]
        return self.ops


A = (2, 6, 10, 14, 35)
X = (4, 8, 12, 23, 22)
R = (3, 7, 11, 26, 34)
Y = (5, 9, 13, 30, 27)


def cx(a, b):
    return f"CX q{a} q{b}"


class Projection:
    """Split the five t-controlled updates across the first predicate."""

    def __init__(self, spec, first):
        d, l, inv = map(spec.__getitem__, ("direction", "linear", "constant"))
        assert (
            0 < d < 32 and 0 < l < 32 and (d & l).bit_count() % 2 == 1 and inv in (0, 1)
        )
        self.D = [i for i in range(5) if d >> i & 1]
        self.L = [i for i in range(5) if l >> i & 1]
        delta = sum(1 << A[i] for i in self.D)
        assert all((v & delta).bit_count() % 2 == 0 for v, _ in first)
        self.inv = inv
        self.k = k = min(set(self.D) & set(self.L))
        self.mix = [cx(X[i], X[k]) for i in self.L if i != k]

    def before(self):
        # (I+d l^T)x belongs to ker(l); omit coordinate k.
        k = self.k
        pre = self.mix + [cx(X[k], X[i]) for i in self.D if i != k]
        ops = pre[:]
        for i in range(5):
            if i == k:
                continue
            fan = [cx(A[i], A[k])] if i in self.L else []
            ops += fan + [cc(33, X[i], A[i])] + fan
        return ops + pre[::-1]

    def write(self, shared):
        # q18 already contains H1. Cancel its contribution at every arithmetic sink.
        fan = [cx(18, A[i]) for i in self.D] if shared else []
        pre = self.mix + ([f"X q{X[self.k]}"] if self.inv else [])
        ops = fan + pre + [cc(33, X[self.k], 18)] + pre[::-1] + fan
        if self.inv and shared:
            ops += [cx(33, A[i]) for i in self.D]
        return ops

    def sign(self):
        return [f"CZ q33 q{X[i]}" for i in self.L] + (["Z q33"] if self.inv else [])


def emit(parent, plan, dest, mode="shared"):
    assert mode in ("shared", "separate", "folded")

    class Net(Save):
        spec = plan["sharing"]

    old, old_corridor = B.Accumulate, B.corridor

    def split_window(src):
        _, end = old_corridor(src)
        first = min(map(factor, plan["blocks"]), key=len)
        start = [src[11710], "CSWAP q32 q25 q31"]
        start += [f"CSWAP q32 q{a} q{r}" for a, r in zip(A, R)]
        start += (
            [cx(32, 33)] + [cc(33, y, r) for y, r in zip(Y, R)] + [cx(32, 33), "X q31"]
        )
        return start + Projection(plan["sharing"], first).before(), end

    try:
        B.Accumulate = Net
        if mode == "shared":
            B.corridor = split_window
        return B.emit(parent, plan, dest, mode)
    finally:
        B.Accumulate, B.corridor = old, old_corridor


if __name__ == "__main__":
    import json
    import sys
    from pathlib import Path

    print(
        json.dumps(
            emit(sys.argv[1], json.loads(Path(sys.argv[2]).read_text()), *sys.argv[3:]),
            indent=2,
        )
    )
