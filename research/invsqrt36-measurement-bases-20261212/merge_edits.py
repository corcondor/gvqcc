"""Compose two published, disjoint InvSqrt rewrites and check their shared interface."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import pi
from pathlib import Path
import sys

import kickmix

RANK = "777e33487aec0e91d9a4c5e4bc1aeddebe2a255f9c38ffbc0118fab89ae9ddd3"
PATH = "48e30e72178d166d3a662956fb46dec0eb086d5088522e5af3f97bcaf712fbc4"
GUARDED = "51585df1968c3f706b4731dbd702b230e3eb3d5dab9652f50090d57529a6685d"
HEAD = 23
ORIGIN = 9235
RANK_END = 15536
GUARDED_END = 13017
PATH_FIRST_EDIT = 15690


def read(path, digest):
    assert sha256(path.read_bytes()).hexdigest() == digest, path
    lines = str(kickmix.Circuit.from_file(str(path))).splitlines()
    return lines[:HEAD], lines[HEAD:]


def windows():
    """The 14 original carry intervals and the q7 retirement policy."""
    yield 9235, 9522, 9235, 9344
    for i in range(13):
        lo = 9547 + 325 * i
        replacement = 9369 + 140 * i
        yield lo, lo + 298, replacement, replacement + 113
    yield 15361, RANK_END, 12778, GUARDED_END


def prove(old, new):
    from sym import N, ONE, State

    state = State()
    i = j = 0
    receipts = []
    for a, b, c, d in windows():
        common = old[i:a]
        assert common == new[j:c]
        state.apply(common)
        lhs, rhs = state.fork(), state.fork()
        lhs.apply(old[a:b], edited=True)
        rhs.apply(new[c:d], edited=True)
        assert lhs.q == rhs.q
        assert lhs.sign == rhs.sign
        assert lhs.rot == rhs.rot == []
        assert lhs.stack == rhs.stack == [ONE]
        assert len(lhs.hmr) == len(set(lhs.hmr)) and len(rhs.hmr) == len(set(rhs.hmr))
        changed = {k for k in lhs.bits.keys() | rhs.bits.keys() if lhs.bits.get(k) != rhs.bits.get(k)}
        suffix = set(" ".join(old[b:] + new[d:]).split())
        assert not changed.intersection(suffix)
        assert all(not any(isinstance(k, str) and k.startswith("coin_") for k in monomial)
                   for monomial in lhs.sign)
        receipts.append(dict(path36=[a, b], merged=[c, d], dead_classical_bits=len(changed),
                             original_hmr=len(lhs.hmr), merged_hmr=len(rhs.hmr)))
        state.apply(old[a:b])
        i, j = b, d
    assert old[i:] == new[j:]
    return dict(inputs=N, all_measurement_outcomes_symbolic=True,
                wire_mismatches=0, sign_mismatches=0, rotation_mismatches=0,
                changed_classical_bits_read_later=0, windows=receipts)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("rank", type=Path)
    cli.add_argument("path", type=Path)
    cli.add_argument("guarded", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("receipt", type=Path)
    cli.add_argument("--toolchain", type=Path, default=Path(__file__).resolve().parent / "../invsqrt36-conditional-arithmetic-20261212")
    cli.add_argument("--skip-proof", action="store_true")
    a = cli.parse_args()
    sys.path.insert(0, str(a.toolchain.resolve()))
    from expected import count
    from verify_submission_invsqrt import rotation_t_count

    base_head, rank = read(a.rank, RANK)
    path_head, path = read(a.path, PATH)
    guarded_head, guarded = read(a.guarded, GUARDED)
    assert base_head == path_head == guarded_head
    assert rank[:ORIGIN] == guarded[:ORIGIN]
    assert rank[RANK_END:] == guarded[GUARDED_END:]
    assert rank[:PATH_FIRST_EDIT] == path[:PATH_FIRST_EDIT]
    new = path[:ORIGIN] + guarded[ORIGIN:GUARDED_END] + path[RANK_END:]
    assert [line for line in new if line.startswith("Z_POW ")] == [
        line for line in path if line.startswith("Z_POW ")]
    assert not a.output.exists() or a.output.resolve() not in [
        a.rank.resolve(), a.path.resolve(), a.guarded.resolve()]
    kickmix.Circuit("\n".join(path_head + new) + "\n").to_file(str(a.output), format="kmb")
    emitted = kickmix.Circuit.from_file(str(a.output))
    assert str(emitted).splitlines() == path_head + new
    stats = count(str(a.output))
    reference = count(str(a.path))
    assert stats["qubits"] == 36 and stats["mean_rot"] == 33 and stats["mean_T"] == 5.5
    assert Fraction(stats["mean_paid"]) == Fraction(reference["mean_paid"]) - Fraction(1, 8)
    # Keep the public parent's verified rotation synthesis budget fixed.
    parent_json = json.loads((a.toolchain / "default64.json").read_text())
    assert parent_json["circuit_sha256"] == PATH
    eps = parent_json["rotation_eps"]
    assert 0 < eps < pi
    stats.update(reaction_depth=emitted.reaction_depth(), rotation_eps=eps,
                 expected_cost=36 * (stats["paid_plus_T_over_4"] + 33 * rotation_t_count(eps) / 4))
    result = dict(sources=dict(rank=RANK, path=PATH, guarded=GUARDED), stats=stats)
    print(json.dumps(result), flush=True)
    if not a.skip_proof:
        result["proof"] = prove(path, new)
    a.receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    if not a.skip_proof:
        print("PASS: 15 window interfaces, all inputs and symbolic measurements")


if __name__ == "__main__":
    main()
