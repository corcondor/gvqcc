"""Original builder Syed Asad Ali (NOTICE). New temporal selector for f5d4cad3.
Derived from #685, measured-parity/triples.py. Binary output requires Kickmix 1.0.0.
"""

import hashlib
import json
import sys
from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction as F
from pathlib import Path

getcontext().prec = 150
SHA = "f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4"


def cc(a, b, t):
    return f"CCX q{a} q{b} q{t}"


def conj(ctrl, t, w):
    assert ctrl
    if len(ctrl) == 1:
        return [f"CX q{ctrl[0]} q{t}"]
    if len(ctrl) == 2:
        return [cc(*ctrl, t)]
    a, b = ctrl[:2]
    return [cc(a, b, w), f"X q{a}", f"X q{b}"] + conj(ctrl[2:], a, b) + [cc(w, a, t)]


def factor(block):
    # A row (v,u) means v.x = u XOR 1. Quotient by x25=x31.
    eq = (1 << 25) | (1 << 31)
    basis = {}
    # Verify independence before projecting q25=q31, so a one-dimensional
    # drop really certifies the guard. Check the affine sign below.
    orig = {}
    for v, u in block:
        a = v
        while a and a.bit_length() in orig:
            a ^= orig[a.bit_length()]
        assert a
        orig[a.bit_length()] = a
        assert not (v >> 18 & 7)
        if v >> 25 & 1:
            v ^= eq
        c = u ^ 1
        while v:
            i = v.bit_length() - 1
            if i not in basis:
                basis[i] = (v, c)
                break
            w, b = basis[i]
            v ^= w
            c ^= b
        if not v:
            assert c == 0
    assert len(basis) == len(block) - 1
    return [[v, b ^ 1] for v, b in basis.values()]


def prepare(forms, preserve=True):
    rows = [r[:] for r in forms]
    pre, ctrl = [], []
    for j, (v, u) in enumerate(rows):
        # Keep q25 and q31 live even inside the last conjunction.
        k = next(
            i
            for i in range(36)
            if v >> i & 1 and i not in ctrl and (not preserve or i not in (25, 31))
        )
        for z in range(j + 1, len(rows)):
            if rows[z][0] >> k & 1:
                rows[z][0] ^= v ^ (1 << k)
                rows[z][1] ^= u
        pre.extend(f"CX q{i} q{k}" for i in range(36) if i != k and v >> i & 1)
        if u:
            pre.append(f"X q{k}")
        ctrl.append(k)
    return pre, ctrl


class Accumulate:
    def __init__(self, variant="temporal"):
        self.variant = variant
        self.shared = variant != "unfactored"
        self.coin = 2146
        self.ops = []

    def fresh(self):
        self.coin += 1
        return self.coin - 1

    def erase(self, t, a, b):
        i = self.fresh()
        return [f"HMR q{t} b{i}", f"CZ q{a} q{b} if b{i}"]

    def triple(self, a, b, c, scratch, t):
        return [cc(a, b, scratch), cc(scratch, c, t)] + self.erase(scratch, a, b)

    def erase_triple(self, t, a, b, c):
        i = self.fresh()
        return [f"HMR q{t} b{i}", f"CCZ q{a} q{b} q{c} if b{i}"]

    def add(self, forms, last):
        pre, ctrl = prepare(forms, self.shared)
        a, b, c, d, e = ctrl[:5]
        h = [f"X q{a}", f"X q{d}", f"X q{e}"] + conj(ctrl[5:], d, e) + [cc(20, d, a)]
        self.ops += (
            pre + self.triple(a, b, c, 20, 19) + [cc(d, e, 20)] + h + [cc(19, a, 18)]
        )
        if last:
            self.m = self.fresh()
            # q25 -> E. q18 = old b XOR late b XOR H. q31 -> b XOR E H.
            mid = ["CX q31 q25", "X q25", cc(25, 18, 31)]
            if not self.shared:
                mid = []
            self.ops += (
                mid
                + ["PHASE"]
                + mid[::-1]
                + [f"HMR q18 b{self.m}", f"CZ q19 q{a} if b{self.m}"]
            )
        self.ops += (
            h[::-1] + self.erase(20, d, e) + self.erase_triple(19, a, b, c) + pre[::-1]
        )

    def sign(self, forms):
        pre, ctrl = prepare(forms, self.shared)
        if len(ctrl) < 9:
            assert 6 <= len(ctrl) <= 8
            start = []
            end = []
            r = 0
            for j, t in enumerate((18, 19, 20)):
                if j < len(ctrl) - 6:
                    args = ctrl[r : r + 3]
                    start += self.triple(*args, 20, t)
                    end += self.erase_triple(t, *args)
                    r += 3
                else:
                    args = ctrl[r : r + 2]
                    start += [cc(*args, t)]
                    end += self.erase(t, *args)
                    r += 2
            self.ops += pre + start + ["CCZ q18 q19 q20"] + end + pre[::-1]
            return
        a, b, c, d, e, f, g, h = ctrl[:8]
        tmp = [f"X q{d}", f"X q{g}", f"X q{h}"] + conj(ctrl[8:], g, h) + [cc(20, g, d)]
        self.ops += (
            pre
            + self.triple(a, b, c, 20, 18)
            + self.triple(d, e, f, 20, 19)
            + [cc(g, h, 20)]
        )
        self.ops += tmp + [f"CCZ q18 q19 q{d}"] + tmp[::-1]
        self.ops += (
            self.erase(20, g, h)
            + self.erase_triple(19, d, e, f)
            + self.erase_triple(18, a, b, c)
            + pre[::-1]
        )

    def generate(self, blocks):
        forms = sorted(map(factor, blocks) if self.shared else blocks, key=len)
        self.ops = {
            "temporal": ["CX q31 q18"],
            "folded": ["CX q32 q18"],
            "unfactored": [],
        }[self.variant]
        for j, row in enumerate(forms):
            self.add(row, j == len(forms) - 1)
        # Remaining sign of the two temporal taps: sigma * (1 + q25 + q31).
        self.ops += [f"PUSH_CONDITION if b{self.m}"]
        if not self.shared:
            self.ops += ["Z q31"]
        self.ops += ["Z q32"]
        if self.variant != "folded":
            self.ops += (
                ["CZ q32 q31", "CZ q32 q25"]
                if not self.shared
                else ["CZ q32 q25", "CZ q32 q31"]
            )
        for row in forms[:-1]:
            self.sign(row)
        self.ops += ["POP_CONDITION"]
        return self.ops


def corridor(src):
    # Delay both writes to q25/q31. The other five lanes use disjoint data.
    assert src[11710] == "HMR q20 b529" and all(
        "q20" not in g.split() for g in src[11664:11710]
    )
    assert src[11665] == "CSWAP q32 q25 q31"
    early = [src[11710], "X q31", "CX q31 q18", "X q31"]
    early += [
        s
        for i, s in enumerate(src[11664:11697], 11664)
        if i not in (11666, 11667, 11684, 11685)
    ]
    early += ["X q33", "X q31"]
    late = (
        ["X q31", "X q33"]
        + src[11666:11668]
        + ["CX q32 q33"]
        + src[11684:11686]
        + ["CX q32 q33"]
        + src[11697:11710]
    )
    return early, late


def emit(parent, plan, dest, variant="temporal"):
    import kickmix as km

    assert hashlib.sha256(Path(parent).read_bytes()).hexdigest() == SHA
    src = str(km.Circuit.from_file(str(parent))).splitlines()
    assert src[10983].startswith("Z_POW q25 ") and src[11528].startswith("Z_POW q31 ")
    net = Accumulate(variant)
    gates = net.generate(plan["blocks"])
    start, end = corridor(src)
    if variant in ("folded", "separate"):
        start = start[:1] + start[4:]
    w = plan["weights"][:]
    theta = D(str(w.pop())) / D(10**12)
    rows = []
    for n, row in enumerate(src):
        if n == 10983 or 11664 < n <= 11710:
            continue
        if (
            row.startswith("Z_POW")
            and " if " not in row
            and F(row.split()[-1]).denominator > 4
        ):
            angle = (
                theta
                if n == 11528
                else D(row.split()[-1]) / 2 + D(str(w.pop(0))) / D(10**12)
            )
            wire = "q18" if n == 11528 and not net.shared else row.split()[1]
            row = f"Z_POW {wire} {D(round(angle * (1 << 75))) / D(1 << 74):f}"
        if n == 11528:
            phase = row
            continue
        if n == 11664:
            rows += start + [phase if g == "PHASE" else g for g in gates] + end
        else:
            rows.append(row)
    assert not w
    c = km.Circuit("\n".join(rows) + "\n")
    c.to_file(str(dest), format="kmb")
    return dict(
        sha256=hashlib.sha256(Path(dest).read_bytes()).hexdigest(),
        ops=len(c),
        width=c.num_qubits,
        sizes=list(
            map(len, map(factor, plan["blocks"]) if net.shared else plan["blocks"])
        ),
        outcome=net.m,
        variant=variant,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            emit(
                sys.argv[1],
                json.loads(Path(sys.argv[2]).read_text()),
                sys.argv[3],
                *sys.argv[4:],
            ),
            indent=2,
        )
    )
