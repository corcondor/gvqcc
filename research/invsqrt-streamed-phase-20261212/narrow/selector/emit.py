"""Build the modified circuits credited in NOTICE. Only the pinned parent is supported."""

import hashlib
import json
import sys
from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction as F
from pathlib import Path

import kickmix as km

getcontext().prec = 150


def cc(a, b, t):
    return f"CCX q{a} q{b} q{t}"


def conj(ctrl, t, w):
    if len(ctrl) == 1:
        return [f"CX q{ctrl[0]} q{t}"]
    if len(ctrl) == 2:
        return [cc(*ctrl, t)]
    a, b = ctrl[:2]
    return [cc(a, b, w), f"X q{a}", f"X q{b}"] + conj(ctrl[2:], a, b) + [cc(w, a, t)]


coin = 2146


def mcx(ctrl, t=31, phase=False):
    global coin
    a, b, c, d = ctrl[:4]
    # q18 and q19 are clean controls. If both are set, a,b,c,d are all set.
    # On this branch negated c,d can serve as a clean target and workspace.
    # Preserve a,b directly as controls for the two HMR erase steps.
    seq = (
        [cc(a, b, 18), cc(c, d, 19), f"X q{a}", f"X q{c}", f"X q{d}"]
        + conj(ctrl[4:], c, d)
        + [cc(19, c, a)]
    )
    out = (
        seq
        + [cc(18, a, t)]
        + (["PHASE", cc(18, a, t)] if phase else [])
        + seq[2:][::-1]
    )
    out += [
        f"HMR q19 b{coin}",
        f"CZ q{c} q{d} if b{coin}",
        f"HMR q18 b{coin + 1}",
        f"CZ q{a} q{b} if b{coin + 1}",
    ]
    coin += 2
    return out


def gadget(block, phase=False, baseline=False):
    pre = []
    ctrl = []
    for j, (v, inv) in enumerate(block):
        k = next(i for i in range(36) if (v >> i) & 1 and i not in ctrl)
        for z in range(j + 1, len(block)):
            if block[z][0] >> k & 1:
                block[z][0] ^= v ^ (1 << k)
                block[z][1] ^= inv
        for i in range(36):
            if i == k:
                continue
            if v >> i & 1:
                pre.append(f"CX q{i} q{k}")
        if inv:
            pre.append(f"X q{k}")
        ctrl.append(k)
    assert len(set(ctrl)) == len(ctrl)
    return (
        pre + (baseline_mcx(ctrl) if baseline else mcx(ctrl, phase=phase)) + pre[::-1]
    )


ORIGINAL = "f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4"


def parent_lines(parent):
    assert hashlib.sha256(Path(parent).read_bytes()).hexdigest() == ORIGINAL
    lines = str(km.Circuit.from_file(str(parent))).splitlines()
    assert lines[10983].startswith("Z_POW q25 ") and lines[11528].startswith(
        "Z_POW q31 "
    )
    return lines


def baseline_mcx(ctrl):
    a, b = ctrl[:2]
    seq = [cc(a, b, 18), f"X q{a}", f"X q{b}"] + conj(ctrl[2:], a, b)
    return seq + [cc(18, a, 31)] + seq[::-1]


def patch(parent, file, dest, variant):
    global coin
    coin = 2146
    q = json.loads(Path(file).read_text())
    blocks = q["blocks"]
    assert all(
        (v & ((1 << 18) | (1 << 19) | (1 << 20) | (1 << 31))) == 0
        for block in blocks
        for v, inv in block
    )
    if variant == "plain":
        pre = [
            op
            for block in blocks
            for op in gadget([r[:] for r in block], baseline=True)
        ]
        P = pre + ["PHASE"] + pre[::-1]
    elif variant == "hmr":
        P = [op for block in blocks for op in gadget([r[:] for r in block])] + ["PHASE"]
        P += [op for block in blocks[::-1] for op in gadget([r[:] for r in block])]
    elif variant == "fused":
        P = [op for block in blocks[:-1] for op in gadget([r[:] for r in block])]
        P += gadget([r[:] for r in blocks[-1]], phase=True)
        P += [op for block in blocks[-2::-1] for op in gadget([r[:] for r in block])]
    else:
        raise ValueError(variant)
    h = q["weights"][:]
    w = h.pop()
    out = []
    for i, l in enumerate(parent_lines(parent), 1):
        l = l.strip()
        if i == 10984:
            continue
        if (
            l.startswith("Z_POW")
            and " if " not in l
            and F(l.split()[-1]).denominator > 4
        ):
            v = (
                D(str(w)) / D(10**12)
                if i == 11529
                else D(l.split()[-1]) / 2 + D(str(h.pop(0))) / D(10**12)
            )
            l = f"Z_POW {l.split()[1]} {format(D(round(v * (1 << 75))) / D(1 << 74), 'f')}"
        if i == 11529:
            out += [l if r == "PHASE" else r for r in P]
        else:
            out.append(l)
    assert not h
    c = km.Circuit("\n".join(out) + "\n")
    c.to_file(dest, format="kmb")
    print(
        "ops", len(c), "extra", len(P) - 1, "ccx", sum(i.startswith("CCX") for i in P)
    )


if __name__ == "__main__":
    patch(*sys.argv[1:])
