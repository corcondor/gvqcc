#!/usr/bin/env python3
"""Audit the raw-syndrome/Cartier boundary and the independently loaded phase KMB."""

from argparse import ArgumentParser
from dataclasses import dataclass
from hashlib import sha256
import json
from math import gcd
from pathlib import Path
from random import Random
import struct

from cartier_tail_kmb import build_tail, native_check, verify_every_outcome
from streamed_cyclic_phase import (
    EXP, N, W, bitdual, dot, inv, mask_coeff, mul, power, tr,
)

MASK_KINDS = ("uniform", "zero", "all_ones", "unit_bit", "order_13", "linear_s1")
SUPPORT_KINDS = ("general", "one_mod_13_class", "primitive", "outside_first_33")


def moments(support, length=70):
    s = [0] * length
    for pos, magnitude in support:
        x = EXP[pos]
        term = mul(magnitude, x)
        for i in range(length):
            s[i] ^= term
            term = mul(term, x)
    return s


def echelon(rows, columns):
    """Reduced row echelon form over the repository's polynomial basis."""
    rows = [r[:] for r in rows]
    pivots = []
    for col in range(columns):
        rank = len(pivots)
        pivot = next((i for i in range(rank, len(rows)) if rows[i][col]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        row = rows[rank]
        scale = inv(row[col])
        for j in range(col, len(row)):
            row[j] = mul(row[j], scale)
        for i, r in enumerate(rows):
            if i != rank and r[col]:
                coefficient = r[col]
                for j in range(col, len(r)):
                    r[j] ^= mul(coefficient, row[j])
        pivots.append(col)
    return rows, pivots


def denominator(raw):
    """Solve a single consistent degree-35 annihilator system; free variables are zero."""
    if len(raw) != 2*W:
        raise ValueError("Expected exactly 70 raw moments")
    system = [[raw[W+i-j] for j in range(1, W+1)] + [raw[W+i]] for i in range(W)]
    reduced, pivots = echelon(system, W)
    if any(row[-1] for row in reduced[len(pivots):]):
        raise ValueError("Inconsistent annihilator system")
    d = [1] + [0] * W
    for i, col in enumerate(pivots):
        d[col+1] = reduced[i][-1]
    assert expand(d, raw[:W]) == raw
    return d, len(pivots)


def expand(d, initial):
    raw = initial[:]
    for i in range(W, 2*W):
        raw.append(dot(d[1:], raw[i-W:i][::-1]))
    return raw


def prefix(d, s, c):
    """Fixed bit order 4094 LSB-first; C stores spectrum in increasing order."""
    p = [dot(d[:j+1], s[:j+1][::-1]) for j in range(W)]
    size = N
    u = [0] * size
    for j, v in enumerate(p):
        if v:
            for i in range(size-j):
                u[i+j] ^= mul(c[N-1-i], v)
    for _ in range(7):
        b = (size-1) % 2
        half = [0] * ((size-1)//2 + 1)
        for i, a in enumerate(u):
            if a:
                for j in range(b ^ (i % 2), min(len(d), size-i), 2):
                    half[(i+j)//2] ^= mul(a, d[j])
        u = [power(a, 2048) for a in half]
        size = len(u)
    assert len(u) == 32
    return u


def prefix_rows(d, c):
    """Rows A of U^128 = A(D,C) * s, via the fused public adjoint kernel."""
    kernel = c[::-1]
    for i in range(7):
        stride = 1 << i
        after = kernel[:]
        for j in range(1, len(d)):
            offset = stride*j
            coefficient = power(d[j], stride)
            if coefficient:
                for k in range(offset, N):
                    after[k] ^= mul(coefficient, kernel[k-offset])
        kernel = after
    # [z^(128*i+126)] C(rev) D^127 * trunc_35(D*S).
    return [
        [dot(d[:W-j], [kernel[q-k] for k in range(j, W)]) for j in range(W)]
        for q in range(126, N, 128)
    ]


@dataclass
class Frontier:
    d: list[int]
    u: list[int]
    history: list[int]


def encode(raw, c):
    d, weight = denominator(raw)
    rows = prefix_rows(d, c)
    _, pivots = echelon(rows, W)
    free = sorted(set(range(W)) - set(pivots))
    u = [power(dot(row, raw[:W]), 32) for row in rows]
    assert u == prefix(d, raw[:W], c)
    return Frontier(d, u, [raw[i] for i in free]), weight, rows


def restore(frontier, c):
    rows = prefix_rows(frontier.d, c)
    augmented = [row + [power(u, 128)] for row, u in zip(rows, frontier.u)]
    reduced, pivots = echelon(augmented, W)
    free = sorted(set(range(W)) - set(pivots))
    if len(free) != len(frontier.history) or any(row[-1] for row in reduced[len(pivots):]):
        raise ValueError("Frontier is missing recovery data or has inconsistent coordinates")
    s = [0] * W
    for i, value in zip(free, frontier.history):
        s[i] = value
    for i, col in enumerate(pivots):
        row = reduced[i]
        s[col] = row[-1] ^ dot(row[:W], s)
    return expand(frontier.d, s)


def inverse_series(d, length):
    g = [1]
    for i in range(1, length):
        g.append(dot(d[1:i+1], g[::-1]))
    return g


def quotient_trace(d, u):
    """Independent coefficient oracle: ordinary long recurrence for 1/D."""
    return tr(dot(u, inverse_series(d, len(u))[::-1]))


def adjoint_phase(d, rows, raw):
    """Contract with the initial syndrome, without ever forming U."""
    readout = [power(v, 128) for v in inverse_series(d, len(rows))[::-1]]
    linear_form = [dot(list(column), readout) for column in zip(*rows)]
    return tr(dot(raw[:W], linear_form))


def direct_phase(support, mask):
    return sum((mask[pos] & amp).bit_count() for pos, amp in support) & 1


def make_masks(rng):
    pivot = {j for j in range(N) if j % (N//13) == 0}
    uniform = [rng.randrange(4096) for _ in range(N)]
    return [
        uniform,
        [0] * N,
        [4095] * N,
        [2048 if pos == 89 else 0 for pos in range(N)],
        [rng.randrange(4096) if pos in pivot else 0 for pos in range(N)],
        [bitdual(mul(71, EXP[pos])) for pos in range(N)],
    ]


def mask_orbits(dft, masks):
    """Check an exact-order Möbius split for public masks, independent of decoding."""
    primes = (3, 5, 7, 13)
    divisors = [d for d in range(1, N+1) if N % d == 0]

    def moebius(n):
        parity = 1
        for p in primes:
            if n % (p*p) == 0:
                return 0
            if n % p == 0:
                parity = -parity
        return parity

    values = [0] * len(masks)
    for mi, mask in enumerate(masks):
        rows = {
            d: dft[mi] if d == N else mask_coeff([
                v if i % (N//d) == 0 else 0 for i, v in enumerate(mask)
            ])
            for d in divisors
        }
        for d in divisors:
            cf = [0] * d
            for e in divisors:
                if d % e == 0 and moebius(d//e):
                    for j in range(d):
                        cf[j] ^= rows[e][j]
            expect = mask_coeff([
                word if N//gcd(i, N) == d else 0 for i, word in enumerate(mask)
            ])
            assert all(expect[j] == cf[j % d] for j in range(N))
            values[mi] += 1
    return values


def counterexamples(dft):
    positions = list(range(35))
    a = [(p, 1) for p in positions]
    b = a[:]
    b[0] = (0, 1 ^ mul(9, inv(EXP[0])))
    b[1] = (1, 1 ^ mul(9, inv(EXP[1])))
    assert all(v for _, v in b)
    s, t = moments(a), moments(b)
    d, w = denominator(s)
    assert w == 35 and denominator(t) == (d, w) and s != t
    linear_mask = dft[MASK_KINDS.index("linear_s1")]
    assert prefix(d, s, linear_mask) == prefix(d, t, linear_mask)
    assert linear_mask[0] == 71 and not any(linear_mask[1:])
    k = next(i for i in range(70) if s[i] != t[i])

    # Barycentric weights for 36 distinct points. The first 35 moments
    # vanish on their difference, and the next moment is one.
    nodes = EXP[:36]
    magnitudes = []
    for i, x in enumerate(nodes):
        product = x
        for j, y in enumerate(nodes):
            if j != i:
                product = mul(product, x ^ y)
        magnitudes.append(inv(product))
    left = list(enumerate(magnitudes[:18]))
    right = list(enumerate(magnitudes[18:], start=18))
    ls, rs = moments(left), moments(right)
    assert ls[:35] == rs[:35] and ls[35] ^ rs[35] == 1
    unit = [0] * N
    unit[0] = magnitudes[0] & -magnitudes[0]
    assert direct_phase(left, unit) == 1 and direct_phase(right, unit) == 0


    # A rank-one frontier can also occur on a phase outside the raw linear span.
    mask71 = [bitdual(mul(71, power(x, 71))) for x in EXP[:N]]
    c71 = mask_coeff(mask71)
    assert c71[70] == 71 and sum(bool(c) for c in c71) == 1
    b71 = a[:]
    for i in (0, 1):
        b71[i] = (i, 1 ^ mul(9, inv(power(EXP[i], 71))))
    t71 = moments(b71)
    assert all(v for _, v in b71) and s[0] != t71[0] and denominator(t71) == (d, 35)
    assert prefix(d, s, c71) == prefix(d, t71, c71)
    assert len(echelon(prefix_rows(d, c71), W)[1]) == 1

    # A synthetic fixed rank-35 denominator with a rank-32 uniform-mask frontier.
    rows = prefix_rows(d, dft[0])
    reduced, pivots = echelon(rows, W)
    assert len(pivots) == 32
    free = sorted(set(range(W)) - set(pivots))
    delta = [int(i == free[0]) for i in range(W)]
    for i, col in enumerate(pivots):
        delta[col] = reduced[i][free[0]]
    # Translate delta from moment coordinates to magnitudes on the same support.
    vm = [[power(x, j+1) for x in EXP[:35]] + [delta[j]] for j in range(W)]
    v, vp = echelon(vm, W)
    assert vp == list(range(W))
    scale = next(s for s in range(1,4096) if all(mul(s, r[-1]) != 1 for r in v))
    b32 = [(i, 1 ^ mul(scale, r[-1])) for i, r in enumerate(v)]
    t32 = moments(b32)
    assert s != t32 and denominator(t32) == (d, 35)
    assert prefix(d, s, dft[0]) == prefix(d, t32, dft[0])
    return {
        "same_denominator_35_same_frontier_rank_one": {
            "mask": "M[pos] = bitdual(71*x_pos)", "rank": 1,
            "support_a": a, "support_b": b, "differing_raw_one_based": k+1,
            "raw_a_word": s[k], "raw_b_word": t[k],
        },
        "same_frontier_nonlinear_s71_mask": {
            "mask": "M[pos] = bitdual(71*x_pos^71)", "rank": 1,
            "support_a": a, "support_b": b71, "raw_a_s1": s[0], "raw_b_s1": t71[0],
        },
        "same_denominator_35_same_frontier_rank_32": {
            "mask": "uniform panel mask (seed in receipt)", "rank": 32,
            "support_a": a, "support_b": b32, "history_indices_zero_based": free,
        },
        "same_first_35_different_public_phase": {
            "support_a": left, "support_b": right, "mask_pos0": unit[0],
            "weight_a": 18, "weight_b": 18, "s36_xor": 1, "phase_a": 1, "phase_b": 0,
        },
    }


def check_bridge(raw, coeff, weight, expected_phase):
    frontier, rank, rows = encode(raw, coeff)
    assert rank == weight and restore(frontier, coeff) == raw
    assert quotient_trace(frontier.d, frontier.u) == adjoint_phase(frontier.d, rows, raw) == expected_phase
    return frontier


def inputs_digest(shots, phase, masks):
    sha = sha256()
    for row, p, mask in zip(shots, phase, masks):
        sha.update(struct.pack("<4166H", *row, p, *mask))
    return sha.hexdigest()


def audit(out):
    rng = Random(0x678889)
    masks = make_masks(rng)
    dft = [mask_coeff(mask) for mask in masks]
    witnesses = counterexamples(dft)
    # Probe the order-filter identity for the order-13 mask on all 24 divisors.
    order_mask = MASK_KINDS.index("order_13")
    order_checks = mask_orbits([dft[order_mask]], [masks[order_mask]])[0]
    pools = [
        list(range(N)),
        [i for i in range(N) if i % 13 == 7],
        [i for i in range(N) if gcd(i, N) == 1],
        list(range(33, N)),
    ]
    cases, shots, phases, panel_masks = [], [], [], []
    for w in range(36):
        for kind, pool in enumerate(pools):
            support = [(pos, rng.randrange(1, 4096)) for pos in rng.sample(pool, w)]
            mi = (w + kind) % len(masks)
            mask, coeff = masks[mi], dft[mi]
            raw = moments(support)
            want = direct_phase(support, mask)
            frontier = check_bridge(raw, coeff, w, want)
            # The 3 history words here are sentinels when actual CPU history needs >=4 words.
            h = frontier.history if len(frontier.history) <= 3 else []
            shots.append(frontier.d[1:] + frontier.u + h + [rng.randrange(4096) for _ in range(3-len(h))])
            panel_masks.append(mask)
            phases.append(want)
            cases.append(dict(weight=w, support_kind=SUPPORT_KINDS[kind], mask_kind=MASK_KINDS[mi],
                              annihilator_rank=w, frontier_rank=W-len(frontier.history),
                              history_words=len(frontier.history), phase=want))

    # Replay the rank-one nonlinear mask on the two raw collision cases as well.
    witness = witnesses["same_frontier_nonlinear_s71_mask"]
    mask71 = [bitdual(mul(71, power(x, 71))) for x in EXP[:N]]
    coeff71 = [0] * N
    coeff71[70] = 71
    for field in ("support_a", "support_b"):
        support = witness[field]
        raw = moments(support)
        want = direct_phase(support, mask71)
        frontier = check_bridge(raw, coeff71, 35, want)
        shots.append(frontier.d[1:] + frontier.u + frontier.history[:3])
        phases.append(want)
        panel_masks.append(mask71)

    # The two old counterexamples are locked test inputs, never synthesis inputs.
    legacy_file = Path(__file__).with_name("cartier_legacy_inputs.json")
    legacy = []
    for item in json.loads(legacy_file.read_text(encoding="utf-8"))["old_physical_witnesses_used_as_inputs_only"]:
        mask = list(struct.unpack("<4095H", bytes.fromhex(item["mask_uint16_le_hex"])))
        want = item["expected_phase"]
        frontier = check_bridge(item["syndromes"], mask_coeff(mask), item["weight"], want)
        marker = frontier.history[:3]
        shots.append(frontier.d[1:] + frontier.u + marker + [0]*(3-len(marker)))
        phases.append(want)
        panel_masks.append(mask)
        legacy.append(dict(label=item["label"], weight=item["weight"], phase=want,
                           history_words=len(frontier.history)))

    # Test the physical phase interface beyond any valid raw-syndrome promise.
    for _ in range(16):
        words = [rng.randrange(4096) for _ in range(70)]
        shots.append(words)
        phases.append(quotient_trace([1] + words[:35], words[35:67]))
        panel_masks.append(masks[0])
    tape = build_tail()
    symbolic_phase, reset_events = verify_every_outcome(tape, shots)
    assert symbolic_phase == phases
    result = {
        "scope": "Research only. The raw-to-frontier and inverse are CPU arithmetic. The KMB is the phase tail only.",
        "study_input_head": "66c4f8332dc9dbd6e0100e381f0907176a6dec72",
        "main_agents_commit": "bfc7788a332228aba1127385816d20a42eb28abf",
        "seed": "0x678889",
        "cpu_raw": {"cases": cases, "phase_errors": 0, "raw_restore_errors": 0, "rank_errors": 0,
                    "additional_rank_one_nonlinear_cases": 2,
                    "legacy_counterexamples": legacy,
                    "adjoint_and_independent_prefix_checks": len(cases) + 2 + len(legacy), "public_order_13_exact_divisor_checks": order_checks},
        "counterexamples": witnesses,
        "tail_input_sha256_u16le": inputs_digest(shots, phases, panel_masks),
        "tail_symbolic": {"cases": len(shots), "independent_hmr_bits_per_case": reset_events,
                          "phase_coefficient_checks": len(shots)*reset_events, "errors": 0},
        "tail_native": native_check(tape, shots, phases, panel_masks, out),
        "official_salts": {"default": None, "notebook-verification": None},
    }
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="directory for the KMB and JSON receipt")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    receipt = audit(args.out)
    (args.out / "cartier_abi_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"cpu_cases": len(receipt["cpu_raw"]["cases"]),
                      "tail": receipt["tail_native"], "symbolic": receipt["tail_symbolic"]}, indent=2))
