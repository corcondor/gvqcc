"""Read the two hash-pinned InvSqrt parents and replay a bounded suffix."""

from dataclasses import dataclass
from functools import reduce
from hashlib import sha256
from pathlib import Path
from operator import and_, or_
import sys

import kickmix
import numpy as np

HERE = Path(__file__).resolve().parent
PATH_DIR = HERE.parent / "invsqrt36-conditional-arithmetic-20261212"
MERGE_DIR = HERE.parent / "invsqrt36-measurement-bases-20261212"
sys.path.insert(0, str(MERGE_DIR))
from probe import DOMAIN, Gate, add, parse, solve, unpack  # noqa: E402

PATH_SHA = "48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4"
MERGE_SHA = "9ecdd13be756350146d2cdfab4092775179b9fe8488ead063d64031e3c2534f0"
PAID = {"CCX", "CCZ", "CSWAP"}
HEADER = 23

# The bounds span the end of the preceding row and the three succeeding rows.
ENTRY = 19265
EXIT = 20235
ROW_ENDS = (19596, 19813, 20067, 20235)


def tape(file, required_sha):
    assert sha256(file.read_bytes()).hexdigest() == required_sha, file
    src = str(kickmix.Circuit.from_file(str(file))).splitlines()
    return src[:HEADER], src[HEADER:]


def parents(path=PATH_DIR / "path36.kmb", merged=MERGE_DIR / "merged36.kmb"):
    header, first = tape(path, PATH_SHA)
    second_header, second = tape(merged, MERGE_SHA)
    assert header == second_header
    shift = second.index("HMR q7 b1986") - first.index("HMR q7 b1986")
    assert shift == -2519
    assert first[15690:] == second[15690 + shift:]
    return header, first, second, shift


def sample(n=8192, seed=171):
    rng = np.random.default_rng(seed)
    return np.unique(np.r_[np.arange(1, 257), rng.integers(1, DOMAIN + 1, n)])


def domain():
    return np.arange(1, DOMAIN + 1, dtype=np.uint32)


def column(bits):
    return int.from_bytes(np.packbits(bits, bitorder="little"), "little")


@dataclass
class State:
    q: list
    bits: dict
    stack: list
    phase: int = 0

    @classmethod
    def initial(cls, xs):
        return cls([column((xs >> i) & 1) for i in range(22)] + [0] * 14, {}, [True])

    def copy(self):
        return State(self.q.copy(), self.bits.copy(), self.stack.copy(), self.phase)

    def active(self, gate):
        return self.stack[-1] and (gate.condition is None or self.bits.get(gate.condition, False))

    def step(self, gate, full, coins, fault=0, track_phase=True):
        op, w = gate.op, gate.wires
        active = self.active(gate)
        q = self.q
        if op == "PUSH_CONDITION":
            self.stack.append(active)
        elif op == "POP_CONDITION":
            self.stack.pop()
        elif not active or op == "NOP":
            return
        elif op == "HMR":
            m = bool(coins.get(gate.bit, False))
            if track_phase and m:
                self.phase ^= q[w[0]]
            q[w[0]] = 0
            self.bits[gate.bit] = m
        elif op == "BIT_INVERT":
            self.bits[gate.bit] = not self.bits.get(gate.bit, False)
        elif op in ("BIT_STORE0", "BIT_STORE1"):
            self.bits[gate.bit] = op == "BIT_STORE1"
        elif op in {"X", "CX", "CCX"}:
            q[w[-1]] ^= reduce(and_, (q[i] for i in w[:-1]), full) ^ fault
        elif op in ("SWAP", "CSWAP"):
            a, b = w[-2:]
            difference = q[a] ^ q[b]
            if op == "CSWAP":
                difference &= q[w[0]]
            q[a] ^= difference
            q[b] ^= difference
        elif track_phase:
            if op in {"NEG", "Z", "CZ", "CCZ"}:
                self.phase ^= reduce(and_, (q[i] for i in w), full)
            else:
                assert op != "Z_POW", "Choose a phase-free prefix before tracking signs"


def replay(gates, xs, cuts, coins=None):
    coins = coins or {}
    state = State.initial(xs)
    full = (1 << len(xs)) - 1
    result = {}
    stop = max(cuts)
    for pc, g in enumerate(gates):
        if pc in cuts:
            result[pc] = state.copy()
        if pc == stop:
            break
        state.step(g, full, coins, track_phase=False)
    return result


def run(gates, start, stop, state, full, coins=None, faults=None):
    coins = coins or {}
    faults = faults or {}
    state = state.copy()
    for pc in range(start, stop):
        state.step(gates[pc], full, coins, fault=faults.get(pc, 0))
    return state


def mismatch(a, b):
    return reduce(or_, (x ^ y for x, y in zip(a.q, b.q, strict=True)), 0)


def affine_basis(values, full, excluded=()):
    basis = {}
    add(basis, full, 1)
    for i, value in enumerate(values):
        if i not in excluded:
            add(basis, value, (2 << i))
    return basis


def paid_window(circuit, rows, start, stop):
    # Only the import path changes. BDD arithmetic is the published checker.
    sys.path.insert(0, str(PATH_DIR))
    from inv_guard import audit
    from native_kmb import NativeKMB

    bdd, guards, _, _, _ = audit(NativeKMB.read(str(circuit)))
    return [(pc, rows[pc], bdd.prob(guards[pc])) for pc in range(start, stop)
            if rows[pc].split()[0] in PAID]
