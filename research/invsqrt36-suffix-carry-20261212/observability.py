"""Pull endpoint restoration and phase constraints back to two or three carry ports."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from circuit import PATH_DIR, ROW_ENDS, mismatch, parents, parse, replay, sample, domain

PREVIOUS = 19417
LOW_CUTS = (PREVIOUS, *ROW_ENDS)
PHASE_COINS = (76, 77, 78, 79, 80, 81, 82, 83, 84, 85, 86, 87, 88, 89, 90, 91, 92, 93,
               94, 95, 96, 97, 98, 99, 100, 101, 102, 103, 104, 105,
               1608, 1609, 1610, 1611, 1612, 1613, 1614, 1615, 1616, 1617,
               1966, 1967, 1975, 1986, 1987, 2000, 2001, 2009, 2011)


def all_carries(rows):
    ports = []
    scope = 0
    for pc, row in enumerate(rows[:ROW_ENDS[-1]]):
        if row.startswith("PUSH_CONDITION"):
            scope += 1
        elif row == "POP_CONDITION":
            scope -= 1
        elif pc >= PREVIOUS and scope == 0 and row.startswith("CCX ") and " if " not in row:
            ports.append(pc)
    return ports


def controls_before(gates, start, end, state, full, coins, forced):
    """Evaluate a suffix predicate with the chosen products supplied as variables."""
    q = state.copy()
    for pc in range(start, end):
        g = gates[pc]
        if pc in forced:
            assert g.op == "CCX" and q.active(g), pc
            q.q[g.wires[-1]] ^= forced[pc]
        else:
            q.step(g, full, coins)
    return q


def case_masks(gates, ports, start, end, before, ref, full, coins):
    data, sign = [], []
    for choices in range(1 << len(ports)):
        forced = {p: full if choices >> j & 1 else 0 for j, p in enumerate(ports)}
        value = controls_before(gates, start, end, before, full, coins, forced)
        assert value.stack == ref.stack and value.bits == ref.bits
        data.append(full ^ mismatch(value, ref))
        sign.append(full ^ (value.phase ^ ref.phase))
    return data, sign


def examine(data, phase, full):
    """Report each forced word's support and what parities of the ports are pinned."""
    patterns = Counter()
    for support in range(1, 1 << len(data)):
        match = full
        for w, equal in enumerate(data):
            match &= equal if support >> w & 1 else (full ^ equal)
            if not match:
                break
        if match:
            patterns[f"0x{support:x}"] = match.bit_count()

    parities = []
    width = len(data)
    for parity in range(1, width):
        can0 = can1 = 0
        for value, match in enumerate(data):
            if (value & parity).bit_count() & 1:
                can1 |= match
            else:
                can0 |= match
        only0 = (can0 & (full ^ can1)).bit_count()
        only1 = (can1 & (full ^ can0)).bit_count()
        parities.append(dict(mask=parity, forced_zero=only0, forced_one=only1))
    summed_out = []
    for j in range((width - 1).bit_length()):
        for fixed in (0, 1):
            allowed = 0
            allowed_sign = 0
            for value, match in enumerate(data):
                if value >> j & 1 == fixed:
                    allowed |= match
                    allowed_sign |= match & phase[value]
            summed_out.append(dict(port=j, value=fixed, data_possible=allowed.bit_count(),
                                   signed_possible=allowed_sign.bit_count()))
    signed = [(d & p).bit_count() for d, p in zip(data, phase, strict=True)]
    return dict(data_words=patterns, data_parities=parities, fixed_bits=summed_out,
                signed_counts=signed)


def sample_groups(rows):
    ports = all_carries(rows)
    # Consecutive products within the rows, plus aligned heads of successive rows.
    pairs = list(zip(ports, ports[1:]))
    triples = list(zip(ports, ports[1:], ports[2:]))
    stages = [tuple(p for p in ports if a <= p < b) for a,b in zip(LOW_CUTS, LOW_CUTS[1:])]
    for left, right in zip(stages, stages[1:]):
        for a, b in zip(left[:4], right[:4]):
            pairs.append((a, b))
    return list(dict.fromkeys([*pairs, *triples]))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("receipt", type=Path)
    cli.add_argument("--ports", type=int, nargs="+")
    cli.add_argument("--full-domain", action="store_true")
    cli.add_argument("--by-coins", action="store_true")
    a = cli.parse_args()
    _, rows, _, _ = parents()
    gates = list(map(parse, rows))
    panel = domain() if a.full_domain else sample(3072)
    full = (1 << len(panel)) - 1
    groups = [tuple(a.ports)] if a.ports else sample_groups(rows)
    assert all(len(group) in (2,3) and sorted(group)==list(group) for group in groups)
    positions = {group[0] for group in groups}
    output = []
    choices = [None, *PHASE_COINS] if a.by_coins else [None]
    for coin in choices:
        coins = {} if coin is None else {coin: True}
        frames = replay(gates, panel, positions, coins)
        for ports in groups:
            lo, hi = ports[0], ROW_ENDS[-1]
            prior = frames[lo]
            ref = controls_before(gates, lo, hi, prior, full, coins, {})
            q, phase = case_masks(gates, ports, lo, hi, prior, ref, full, coins)
            output.append(dict(ports=ports, raw_coin=coin, **examine(q, phase, full)))
    result = dict(inputs=len(panel), end=ROW_ENDS[-1], groups=output)
    a.receipt.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"{len(groups)} groups on {len(panel)} inputs, {len(choices)} histories")


if __name__ == "__main__":
    main()
