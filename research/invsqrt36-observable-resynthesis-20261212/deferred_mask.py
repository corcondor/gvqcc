"""Search for the b1403 phase using quadratic functions at later data cuts."""

import argparse
import json
from pathlib import Path
import random
import sys

from affine_screen import PARENT, PARENT_SHA, enclosing_blocks
from circuit import PATH_DIR, State, add, parse, sample, solve, tape

MEASURE = 13549
AFTER = 13567
WIDTH = 36


def phase_recipe(rows, cuts, xs, histories):
    gates = list(map(parse, rows))
    bits = sorted({g.bit for g in gates if g.op == "HMR"})
    rng = random.Random(1403)
    coins = [{}] + [{bit: bool(rng.getrandbits(1)) for bit in bits} for _ in range(histories - 1)]
    full = (1 << len(xs)) - 1
    supermask = (1 << (len(xs) * histories)) - 1
    states = [State.initial(xs) for _ in coins]
    expressions = [(AFTER, ())]
    space = {}
    add(space, supermask, 1)
    target = 0
    previous = None
    admitted = 0
    for pc, gate in enumerate(gates[:max(cuts)+1]):
        if pc in cuts or pc == MEASURE:
            columns = [
                sum(state.q[i] << (len(xs)*j) for j, state in enumerate(states))
                for i in range(WIDTH)
            ]
            if pc == MEASURE:
                f = (supermask ^ columns[6]) & (supermask ^ columns[5]) & (
                    supermask ^ columns[10]) & columns[26] & (supermask ^ columns[24])
                assert columns[23] == f
                target = f
            else:
                changed = list(range(WIDTH)) if previous is None else [
                    i for i in range(WIDTH) if columns[i] != previous[i]]
                admitted += 1
                for i in changed:
                    column = columns[i]
                    if add(space, column, 1 << len(expressions)):
                        expressions.append((pc, (i,)))
                    for j in range(WIDTH):
                        if i == j or (j < i and j in changed):
                            continue
                        if add(space, column & columns[j], 1 << len(expressions)):
                            expressions.append((pc, (i, j)))
                previous = columns
                mask = solve(space, target)
                if mask is not None:
                    return ([expr for j, expr in enumerate(expressions) if mask >> j & 1],
                            len(space), admitted, target.bit_count())
        if MEASURE < pc < AFTER:
            continue
        for state, m in zip(states, coins, strict=True):
            state.step(gate, full, m, track_phase=False)
    return None, len(space), admitted, target.bit_count()


def command(wires):
    return ["NEG", "Z", "CZ", "CCZ"][len(wires)] + "".join(f" q{i}" for i in wires) + " if b1403"


def verify_recipe(rows, recipe):
    sys.path.insert(0, str(PATH_DIR))
    from sym import State, add as xor, mul
    edits = {}
    for pc, wires in recipe:
        edits.setdefault(pc, []).append(command(wires))
    cap = max(edits)
    old = State()
    old.apply(rows[:MEASURE])
    new = old.fork()
    old.apply(rows[MEASURE:AFTER], edited=True)
    new.apply([rows[MEASURE]], edited=True)
    changed = {key for key in old.bits.keys() | new.bits.keys()
               if old.bits.get(key) != new.bits.get(key)}
    tail_bits = set(" ".join(rows[AFTER:]).split())
    assert changed.isdisjoint(tail_bits)
    assert old.q == new.q and old.stack == new.stack and old.rot == new.rot
    head = AFTER
    expected = xor(old.sign, new.sign)
    actual = {}
    for pc, operations in sorted(edits.items()):
        new.apply(rows[head:pc])
        guard = new.bits["b1403"]
        for row in operations:
            _, *names = row.split(" if ")[0].split()
            value = guard
            for name in names:
                value = mul(value, new.q[int(name[1:])])
            actual = xor(actual, value)
        head = pc
    if expected != actual:
        diff = xor(expected, actual)
        term = min(diff, key=len)
        v = diff[term]
        return False, {"x": (v & -v).bit_length(), "coins": sorted(map(str, term))}
    return True, {pc: operations for pc, operations in sorted(edits.items())}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt", type=Path, required=True)
    cli.add_argument("--inputs", type=int, default=12000)
    cli.add_argument("--histories", type=int, default=4)
    cli.add_argument("--end", type=int, default=19762)
    args = cli.parse_args()
    _, rows = tape(PARENT, PARENT_SHA)
    assert rows[MEASURE] == "HMR q23 b1403"
    assert rows[MEASURE + 1] == "PUSH_CONDITION if b1403" and rows[AFTER - 1] == "POP_CONDITION"
    cuts = {AFTER}
    for a, b in enclosing_blocks(rows):
        if a < AFTER or b > args.end:
            continue
        if any(rows[i].split()[0] in {"CCX", "CSWAP"} for i in range(a, b)):
            cuts.add(b)
    xs = sample(args.inputs, seed=91894)
    recipe, rank, reached, nonzero = phase_recipe(rows, cuts, xs, args.histories)
    result = {"parent_sha256": PARENT_SHA, "measurement_pc": MEASURE,
              "sample_inputs": len(xs), "histories": args.histories,
              "candidate_cuts": len(cuts), "used_cuts": reached, "panel_rank": rank,
              "phase_nonzero_in_panel": nonzero,
              "terms": len(recipe) if recipe is not None else None, "recipe": recipe}
    print({key: value for key, value in result.items() if key != "recipe"}, flush=True)
    if recipe is not None:
        result["exact"], data = verify_recipe(rows, recipe)
        result["proof_details"] = data
        print("All-input equivalence:", result["exact"], flush=True)
        if not result["exact"]:
            result.pop("recipe")
    args.receipt.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
