"""Move a paid cubic phase to quadratic phases at subsequent affine cuts."""

import argparse
from itertools import combinations
import json
from pathlib import Path
import random
import re
import sys

from affine_screen import PARENT, PARENT_SHA, enclosing_blocks
from circuit import PATH_DIR, State, add, parse, sample, solve, tape
from controlled_linear import indices


def capture(gates, points, xs, seeds):
    full = (1 << len(xs))-1
    history = [State.initial(xs) for _ in seeds]
    bits = sorted({g.bit for g in gates if g.op == "HMR"})
    coins = []
    for seed in seeds:
        randomizer = random.Random(seed)
        coins.append({b: bool(randomizer.getrandbits(1)) for b in bits})
    result = {}
    stop = max(points)
    for i, gate in enumerate(gates[:stop+1]):
        if i in points:
            result[i] = [(state.q.copy(), state.active(gate), state.stack[-1]) for state in history]
        if i != stop:
            for state, m in zip(history, coins, strict=True):
                state.step(gate, full, m, track_phase=False)
    return result


def solve_phase(base, xs, gate, cut, choice, max_terms):
    histories = [i for i, (_, active, _) in enumerate(base[cut]) if active]
    if not histories:
        return None, 0, 0
    full = (1 << (len(xs) * len(histories)))-1

    def concat(words):
        return sum(v << (len(xs)*j) for j, v in enumerate(words))

    # target at the CCZ's actual gate, conditional on its original guard.
    a,b,c = gate.wires
    desired = concat((base[cut][i][0][a] & base[cut][i][0][b] & base[cut][i][0][c])
                     for i in histories)
    space = {}
    terms = []
    seen = set()
    for pc in choice:
        here = [j for j in histories if base[pc][j][2]]
        if not here:
            continue
        columns = [concat(base[pc][j][0][i] if j in here else 0 for j in histories) for i in range(36)]
        context = concat(((1 << len(xs))-1) if j in here else 0 for j in histories)
        candidates = [((), context)] + [((i,), value) for i, value in enumerate(columns)]
        candidates += [((i, j), columns[i] & columns[j]) for i,j in combinations(range(36),2)]
        for wires, value in candidates:
            if value not in seen:
                seen.add(value)
                if add(space, value, 1 << len(terms)):
                    terms.append((pc, wires))
        answer = solve(space, desired)
        if answer is not None:
            used = [terms[k] for k in indices(answer)]
            if len(used) <= max_terms:
                return used, len(space), len(histories)
    return None, len(space), len(histories)


def exact(rows, pc, recipe, bit):
    sys.path.insert(0, str(PATH_DIR))
    from sym import State, add as xor, mul
    depth = sum((r.startswith("PUSH_CONDITION") - r.startswith("POP_CONDITION")) for r in rows[:pc])
    _, sep, condition = rows[pc].partition(" if ")
    capture_guard = f"BIT_INVERT {bit}{sep}{condition}"
    before = State()
    before.apply(rows[:pc]+[capture_guard]+["POP_CONDITION"]*depth)
    enabled = before.bits[bit]
    target = enabled
    for wire in parse(rows[pc]).wires:
        target = mul(target, before.q[wire])
    phase = {}
    expression = {}
    assert all("b1000000" not in r.split() for r in rows)
    for cut, wires in recipe:
        expression.setdefault(cut, []).append(wires)
    source = rows.copy()
    source[pc] = capture_guard
    for cut, terms in sorted(expression.items()):
        depth = sum((r.startswith("PUSH_CONDITION") - r.startswith("POP_CONDITION")) for r in rows[:cut])
        captured = State()
        captured.apply(source[:cut]+["BIT_INVERT b1000000"]+["POP_CONDITION"]*depth)
        assert captured.bits[bit] == enabled
        effective = mul(enabled, captured.bits["b1000000"])
        for wires in terms:
            value = effective
            for wire in wires:
                value = mul(value, captured.q[wire])
            phase = xor(phase, value)
    delta = xor(target, phase)
    if delta:
        term = min(delta, key=len)
        values = delta[term]
        return None, {"x": (values & -values).bit_length(), "coins": sorted(map(str, term))}
    return {
        "gate": pc,
        "guard_capture": capture_guard,
        "insertions": {cut: [("NEG", "Z", "CZ")[len(w)] +
                             "".join(f" q{i}" for i in w) + f" if {bit}" for w in terms]
                       for cut, terms in sorted(expression.items())},
    }, None


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--receipt", type=Path, required=True)
    cli.add_argument("--inputs", type=int, default=4096)
    cli.add_argument("--histories", type=int, default=12)
    cli.add_argument("--horizon", type=int, default=12)
    cli.add_argument("--max-terms", type=int, default=80)
    cli.add_argument("--inside", action="store_true", help="include temporary signals in active blocks")
    args = cli.parse_args()
    _, rows = tape(PARENT, PARENT_SHA)
    gates = list(map(parse, rows))
    cuts = []
    indices_all = [i for i, gate in enumerate(gates) if gate.op == "CCZ"]
    for a,b in enclosing_blocks(rows):
        if b < len(rows) and (any(gates[i].op in {"CCX","CSWAP","CCZ","HMR"} for i in range(a,b))):
            cuts.append(b)
    if args.inside:
        cuts = sorted(set(cuts) | {i+1 for i,g in enumerate(gates[:-1])
                                  if g.op in {"CCX","CSWAP","CCZ","HMR"}})
    planned = {i: [cut for cut in cuts if cut > i][:args.horizon] for i in indices_all}
    xs = sample(args.inputs, seed=26004)
    stop = {i for cuts in planned.values() for i in cuts}
    base = capture(gates, stop | set(indices_all), xs, range(args.histories))
    pmax = 1 + max(int(b) for row in rows for b in re.findall(r"\bb(\d+)\b", row))
    receipt = []
    for pc in indices_all:
        result, rank, histories = solve_phase(base, xs, gates[pc], pc,
                                              planned[pc], args.max_terms)
        row = {"gate": pc, "parent": rows[pc], "sample_histories_enabled": histories,
               "sample_basis_rank": rank}
        if result is not None:
            row["sample_terms"] = len(result)
            row["accepted"], row["counterexample"] = exact(rows, pc, result, f"b{pmax+pc}")
            print(pc, "terms:", len(result), "exact:", row["accepted"] is not None, flush=True)
        receipt.append(row)
    args.receipt.write_text(json.dumps(receipt, indent=2)+"\n", encoding="utf-8", newline="\n")
    print("CCZs:", len(receipt), "passes:", sum(row.get("accepted") is not None for row in receipt),
          flush=True)


if __name__ == "__main__":
    main()
