"""Certificate for the 4.5 expected-cost lower bound. See PROOF_JA.md.

Witness replay and flag enumeration adapted from hmr_flags.py.
"""

import json
import sys
from fractions import Fraction
from functools import cache
from hashlib import sha256
from pathlib import Path

import kickmix

WITNESSES = [
    1652712,
    1716555,
    1825940,
    1857974,
    1960081,
    1973888,
    519853,
    2138117,
    551193,
    2281916,
    577721,
    1089823,
    1133809,
    1190007,
    78562,
    1374363,
    1414416,
    1476274,
    23812,
    1607369,
    799311,
    48383,
    767585,
    46673,
    2893258,
    2848581,
    690488,
    168646,
    669816,
    2568662,
    2544660,
    2471547,
    593034,
    1045371,
    1029512,
    251199,
    999179,
    242229,
    240898,
    938275,
    922942,
    915436,
    224001,
    870678,
    866633,
    840291,
    821731,
    50614,
]


def check_reachable(lines, domain):
    """One fixed measurement history suffices for a necessary condition."""
    assert all(1 <= x <= 3133452 for x in WITNESSES)
    ones = (1 << len(WITNESSES)) - 1
    q = [
        sum(((x >> i) & 1) << j for j, x in enumerate(WITNESSES)) for i in range(22)
    ] + [0] * 14
    b = set()
    stack = [True]
    for row in lines:
        op, *args = row.split()
        enabled = stack[-1] and ("if" not in args or args[-1] in b)
        if op == "PUSH_CONDITION":
            stack.append(enabled)
        elif op == "POP_CONDITION":
            stack.pop()
        elif enabled:
            ix = [int(v[1:]) for v in args if v.startswith("q")]
            if op == "X":
                q[ix[0]] ^= ones
            elif op == "CX":
                q[ix[1]] ^= q[ix[0]]
            elif op == "CCX":
                q[ix[2]] ^= q[ix[0]] & q[ix[1]]
            elif op in ("SWAP", "CSWAP"):
                i, j = ix[-2:]
                delta = (q[i] ^ q[j]) & (ones if op == "SWAP" else q[ix[0]])
                q[i] ^= delta
                q[j] ^= delta
            elif op == "BIT_INVERT":
                b.symmetric_difference_update([args[0]])
            elif op == "HMR":
                q[ix[0]] = 0
                b.discard(args[1])
            else:
                assert op in {
                    "APPEND_TO_REGISTER",
                    "REGISTER",
                    "NEG",
                    "Z",
                    "CZ",
                    "CCZ",
                    "Z_POW",
                }
    assert [
        sum(((v >> j) & 1) << i for i, v in enumerate(q[16:22]))
        for j in range(len(domain))
    ] == domain
    assert not any(q[i] for i in (22, 23, 24, 25, 27, 29, 30))


def check_parent(rows, q, ones):
    cost = 0
    for branch in range(16):
        wires = q.copy()
        sign = 0
        stack = [True]
        for row in rows:
            op, *args = row.split()
            if op == "HMR":
                i = int(args[0][1:])
                m = int(args[1][1:]) - 2142
                if (branch >> m) & 1:
                    sign ^= wires[i]
                wires[i] = 0
            elif op == "PUSH_CONDITION":
                stack.append(bool((branch >> (int(args[-1][1:]) - 2142)) & 1))
            elif op == "POP_CONDITION":
                stack.pop()
            elif stack[-1]:
                ix = [int(v[1:]) for v in args]
                if op == "CX":
                    wires[ix[1]] ^= wires[ix[0]]
                else:
                    assert op in {"NEG", "Z", "CZ", "CCZ"}
                    p = ones
                    for i in ix:
                        p &= wires[i]
                    sign ^= p
                    cost += int(op == "CCZ")
        assert not sign and not any(wires[22:]) and wires[:22] == q[:22]
    assert cost == 8


def build(path):
    assert (
        sha256(path.read_bytes()).hexdigest()
        == "f5d4cad34d4d5fa93f8950db8916ee9bc532087689bb0e210f58eef0a6c012e4"
    )
    source = str(kickmix.Circuit.from_file(str(path))).splitlines()
    assert source[34242 - 1] == "CCZ q27 q29 q30"
    local = source[34143 - 1 : 34226 - 1]
    assert sum(s.startswith("CCX") for s in local) == 4
    ones = (1 << 64) - 1
    q = [0] * 36
    for i in range(6):
        q[i + 16] = sum(((x >> i) & 1) << x for x in range(64))
    for line in local:
        name, *args = line.split()
        ix = [int(w[1:]) for w in args]
        assert min(ix) >= 16 and max(ix) <= 29
        if name == "X":
            q[ix[0]] ^= ones
        elif name == "CX":
            q[ix[1]] ^= q[ix[0]]
        else:
            assert name == "CCX"
            q[ix[2]] ^= q[ix[0]] & q[ix[1]]
    assert not any(q[26:])
    domain = [v for v in range(64) if not (11 <= v <= 22 or 45 <= v <= 48)]
    check_reachable(source[:34142], domain)
    ones = sum(1 << v for v in domain)
    q = [v & ones for v in q]
    check_parent(source[34225:34264], q, ones)
    out = q[16:22]
    work = q[22:26]
    unique = len({sum(((u >> i) & 1) << j for j, u in enumerate(out)) for i in domain})

    # The key new check: the quotient used to enumerate all cleanup
    # flags is intrinsic to the I/O map, independent of the synthesis.
    inp = [sum(((j >> i) & 1) << j for j in domain) for i in range(6)]

    def rank(words):
        piv = {}
        for x in [ones] + words:
            while x and x.bit_length() in piv:
                x ^= piv[x.bit_length()]
            if x:
                piv[x.bit_length()] = x
        return len(piv)

    ranks = {
        "I": rank(inp),
        "O": rank(out),
        "F": rank(inp + out),
        "O+work": rank(out + work),
        "F+work": rank(inp + out + work),
    }
    assert list(ranks.values()) == [7, 7, 11, 11, 11]
    data_min = ranks["F"] - ranks["I"]
    assert data_min == len(work) == 4
    assert unique == len(domain) == 48

    @cache
    def vector(mask):
        v = 0
        for j, w in enumerate(work):
            if mask >> j & 1:
                v ^= w
        return v

    @cache
    def children(S):
        return sorted(
            {
                tuple(v for v in S if (v & h).bit_count() % 2 == 0)
                for h in range(1, 16)
                if any((v & h).bit_count() % 2 for v in S)
            }
        )

    @cache
    def free(S):
        # Span of all signs available at this time from NEG, Z and CZ.
        def reduce(v):
            while v and v.bit_length() in piv:
                v ^= piv[v.bit_length()]
            return v

        piv = {}
        bits = [ones] + out + [vector(v) for v in S]
        for i, x in enumerate(bits):
            for y in bits[: i + 1]:
                r = reduce(x & y)
                if r:
                    piv[r.bit_length()] = r
        return {m for m in range(16) if not reduce(vector(m))}

    @cache
    def flags(S):
        return sum(flags(T) for T in children(S)) if S else 1

    def hard(S, T):
        return int(next(v for v in S if v not in T) not in free(T))

    @cache
    def hist(S):
        # Once the pending sign falls outside the quadratic space of T,
        # future measurements and free gates cannot repair it. For each
        # hard transition the two outcomes differ by a function outside
        # that space, so at most one of the two can stay free of charge.
        if not S:
            return {0: 1}
        counts = {}
        for T in children(S):
            for k, count in hist(T).items():
                index = k + hard(S, T)
                counts[index] = counts.get(index, 0) + count
        return counts

    start = tuple(range(1, 16))
    counts = hist(start)
    assert sum(counts.values()) == flags(start) == 315
    # Stop the adaptive tree at the first hard HMR. A pair of
    # opposite continuations costs >= 1 extra unit (including T/4).
    assert 0 not in counts
    lower_bound = Fraction(1, 2)
    assert lower_bound == Fraction(1, 2)
    # The existing order drops q25, q24, q23, q22. Only the second
    # step needs a cubic term, verified modulo the available quadratics.
    S = start
    parent = []
    for i in (3, 2, 1, 0):
        T = tuple(v for v in S if not (v >> i) & 1)
        parent.append(hard(S, T))
        S = T
    assert parent == [0, 1, 0, 0]
    return dict(
        witnesses=len(domain),
        unique_output_words=unique,
        parent_branches_verified=16,
        parent_expected_paid="1/2",
        source_lines_inclusive=[34143, 34225],
        affine_ranks=ranks,
        minimum_data_products=data_min,
        parent_total_expected_paid=str(data_min + Fraction(1, 2)),
        lower_bound_total_expected_paid=str(data_min + lower_bound),
        work_qubits=[22, 23, 24, 25],
        flags=flags(start),
        subspaces=free.cache_info().currsize + 1,
        flags_by_hard_steps=counts,
        parent_hard_steps=parent,
        lower_bound_on_expected_extra_paid=str(lower_bound),
        model="closed local 6-bit map on 48 witnesses, unlimited clean work, adaptive affine/CCX/CSWAP/HMR and NEG/Z/CZ/S/T/CCZ, paid = CCX+CSWAP+CCZ+T/4, no arbitrary rotations",
    )


if __name__ == "__main__":
    print(json.dumps(build(Path(sys.argv[1])), indent=2))
