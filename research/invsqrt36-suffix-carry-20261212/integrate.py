"""Compose the two suffix windows with the previously verified guarded prefix."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import re
import sys

import kickmix

from circuit import MERGE_DIR, PATH_DIR, parents, tape

JOINED_SHA = "0c15b642020cc378b8af79d10605028a8e52d1e2c6d1530275a7b1a5d02f2718"
FIRST, LAST = 19596, 21505
GROWTH = 220


def token_ids(rows):
    return {int(i) for i in re.findall(r"\bb(\d+)\b", "\n".join(rows))}


def disjoint_bits(path, strict, joined):
    """Use fresh classical indices if the two independent edits added the same one."""
    older = token_ids(path)
    guarded = token_ids(strict)
    new = token_ids(joined)
    shared = sorted((guarded - older) & (new - older))
    last = max(older | guarded | new)
    rename = {i: last + k for k, i in enumerate(shared, start=1)}
    if rename:
        return [re.sub(r"\bb(\d+)\b", lambda m: f"b{rename.get(int(m[1]), int(m[1]))}", row)
                for row in joined], rename
    return joined, rename


def proof(parent, candidate, start, stop, new_stop):
    from sym import N, State

    head = State()
    head.apply(parent[:start])
    old, new = head.fork(), head.fork()
    old.apply(parent[start:stop], edited=True)
    new.apply(candidate[start:new_stop], edited=True)
    assert len(old.hmr) == len(set(old.hmr)) and len(new.hmr) == len(set(new.hmr))
    assert old.q == new.q and old.sign == new.sign and old.rot == new.rot
    assert old.stack == new.stack
    changed = {b for b in old.bits.keys() | new.bits.keys() if old.bits.get(b) != new.bits.get(b)}
    assert not changed.intersection(" ".join(parent[stop:] + candidate[new_stop:]).split())
    return dict(inputs=N, all_measurements_symbolic=True, input_and_auxiliary_bits_equal=True,
                phase_equal=True, rotations_equal=True, dead_classical_differences=sorted(changed),
                parent_window=[start, stop], candidate_window=[start, new_stop],
                parent_hmr_labels=len(old.hmr), candidate_hmr_labels=len(new.hmr))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("joined", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("receipt", type=Path)
    cli.add_argument("--proof-only", action="store_true")
    cli.add_argument("--compose-only", action="store_true")
    args = cli.parse_args()

    header, path, strict, shift = parents()
    other_header, joined = tape(args.joined, JOINED_SHA)
    assert header == other_header
    assert joined[:FIRST] == path[:FIRST]
    assert joined[LAST + GROWTH:] == path[LAST:]
    assert joined[20324:21546] == path[20116:21338]
    tail, names = disjoint_bits(path, strict, joined)
    start, stop = FIRST + shift, LAST + shift
    new_stop = stop + GROWTH
    candidate = strict[:start] + tail[FIRST:LAST + GROWTH] + strict[stop:]

    assert candidate[new_stop:] == strict[stop:]
    assert [r for r in candidate if r.startswith("Z_POW ")] == [
        r for r in strict if r.startswith("Z_POW ")]
    if not args.proof_only:
        kickmix.Circuit("\n".join(header + candidate) + "\n").to_file(str(args.output), format="kmb")
    actual = kickmix.Circuit.from_file(str(args.output))
    assert str(actual).splitlines() == header + candidate

    sys.path.insert(0, str(PATH_DIR))
    from expected import count
    from verify_submission_invsqrt import rotation_t_count
    stats = count(str(args.output))
    strict_count = count(str(MERGE_DIR / "merged36.kmb"))
    assert stats["qubits"] == 36 and stats["mean_rot"] == 33 and stats["mean_T"] == 5.5
    assert Fraction(stats["mean_paid"]) == Fraction(strict_count["mean_paid"]) - 1
    assert Fraction(stats["ccx"]) == Fraction(strict_count["ccx"]) - 1
    assert Fraction(stats["ccz"]) == Fraction(strict_count["ccz"])
    assert Fraction(stats["cswap"]) == Fraction(strict_count["cswap"])
    eps = json.loads((MERGE_DIR / "receipts/default64.json").read_text())["rotation_eps"]
    stats.update(expected_cost=36*(stats["paid_plus_T_over_4"] + 33*rotation_t_count(eps)/4),
                 reaction_depth=actual.reaction_depth(), rotation_eps=eps)
    result = dict(joined_input_sha256=JOINED_SHA, classical_renaming=names,
                  strict_parent=strict_count, candidate=stats, splice_at_strict_parent=start)
    print(json.dumps(result), flush=True)
    if not args.compose_only:
        result["symbolic"] = proof(strict, candidate, start, stop, new_stop)
        print("PASS: all inputs and all symbolic outcomes", flush=True)
    args.receipt.write_bytes((json.dumps(result, indent=2) + "\n").encode("utf-8"))


if __name__ == "__main__":
    main()
