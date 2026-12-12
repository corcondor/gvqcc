"""Route the best one-AND head proxy after the nonlinear five-window loan."""

from pathlib import Path
import json
import re
import sys

from gauge import EMPTY, START, END, ENCODE, inputs
from head_factor import value

LAST = 17429


def before_head(parent, windows):
    replacement = list(ENCODE)
    previous = START
    for begin, end, rows in windows(parent):
        if begin < START or end > END:
            continue
        replacement.extend(parent[previous:begin])
        replacement.extend(re.sub(r"\bq36\b", "q10", row) for row in rows)
        previous = end
    replacement.extend(parent[previous:END])
    return replacement


def affine(mask, wire):
    ops = []
    if mask & 1:
        ops.append(f"X q{wire}")
    for i in range(36):
        if mask >> (i + 1) & 1:
            assert i != wire
            ops.append(f"CX q{i} q{wire}")
    return ops


def proxy_ops(a, b, l, controls):
    u, v = controls
    assert all(not ((m >> (w + 1)) & 1)
               for m in (a, b, l) for w in (*controls, 10))
    setup = affine(a, u) + affine(b, v)
    return setup + [f"CCX q{u} q{v} q10"] + setup[::-1] + affine(l, 10)


def main():
    path = Path(sys.argv[1])
    output = Path(sys.argv[2])
    sys.path.insert(0, str(path / "longadder"))
    from long import EARLY, SHA, windows, kickmix, sym
    rows = str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
    source = json.loads((output / "head_factor.json").read_text())
    group = source["effective_q33"]
    candidates = zip(group["witnesses"], group["exact_mismatches"])
    a, b, l = min((entry for entry, mismatches in candidates if not mismatches),
                  key=lambda v: (2 * v[0].bit_count() + 2 * v[1].bit_count() + v[2].bit_count(), v))
    old = sym.State()
    old.apply(rows[:START])
    raw = inputs(old)
    gauge_delta = (raw[2] ^ raw[5] ^ raw[31]) & raw[10]
    child = old.fork()
    prefix = before_head(rows, windows)
    child.apply(prefix, edited=True)
    free = [q for q, v in enumerate(child.q) if not v and q != 10]
    controls = tuple(free[:2])
    assert len(controls) == 2
    data = [sym.ALL, *inputs(child)]
    wanted_proxy = value(data, l) ^ (value(data, a) & value(data, b))
    changed = proxy_ops(a, b, l, controls)
    child.apply(changed + rows[END:LAST], edited=True)
    old.apply(rows[START:LAST], edited=True)
    canon = inputs(old)
    actual = inputs(child)
    assert actual[33] == (canon[33] ^ gauge_delta)
    assert actual[10] == wanted_proxy
    mismatches = {
        i: (x ^ y).bit_count() for i, (x, y) in enumerate(zip(canon, actual)) if x != y
    }
    assert set(mismatches) == {10, 33}
    difference = sym.add(old.sign, child.sign)
    debt = [
        {"coin_key": [repr(v) for v in c], "nonzero_inputs": word.bit_count()}
        for c, word in difference.items()
    ]
    later = set(re.findall(r"\bb\d+\b", "\n".join(rows[LAST:])))
    assert all(child.bits.get(k) == old.bits.get(k) for k in later)
    replacement = prefix + changed + rows[END:LAST]
    (output / "gauge_head.ops").write_text("\n".join(replacement) + "\n", encoding="utf-8", newline="\n")
    receipt = {
        "parent_sha256": SHA, "replace_parent_span": [START, LAST],
        "inputs": sym.N, "all_measurements": True,
        "data_only_differences": mismatches, "phase_difference_terms": debt,
        "phase_fully_cleared": not debt, "live_suffix_classical_bits_match": True,
        "new_and_factors_and_affine": [a, b, l], "proxy_controls": controls, "proxy_ops": changed,
        "selected_factor_popcount_cost": 2*a.bit_count()+2*b.bit_count()+l.bit_count(),
        "net_paid_before_remaining_restoration_and_phase": -1,
        "full_competition_circuit": False,
    }
    (output / "gauge_head.json").write_text(json.dumps(receipt, indent=2) + "\n",
                                           encoding="utf-8", newline="\n")
    print(receipt, flush=True)


if __name__ == "__main__":
    main()
