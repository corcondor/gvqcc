"""Verify the selector rewrite independently on all inputs and HMR branches.

python audit_selector.py parent.kmb selector.kmb
Both inputs must share the prefix and the suffix. Uses the State polynomial
simulator from audit_rare4.py. Extra HMR outcomes in the old implementation
are symbolic and must cancel exactly.
"""

import hashlib
import json
import sys
from pathlib import Path

import kickmix
from audit_rare4 import N, State, check, scalar


def audit(parent, child):
    p, c = [str(kickmix.Circuit.from_file(f)).splitlines() for f in (parent, child)]
    check(
        p[:23]
        == [f"APPEND_TO_REGISTER q{k} r0" for k in range(22)] + ['REGISTER r0 "x"'],
        "initial layout",
    )
    i = p.index("CZ q32 q33 if b1712") + 1
    j = p.index("HMR q18 b501", i)
    k = c.index("HMR q18 b501", i)
    check(c[:i] == p[:i] and c[k:] == p[j:], "unexpected external edits")
    old = State()
    old.apply(p[23:i])
    mask255, mask63 = (1 << 255) - 1, (1 << 63) - 1
    check(old.q[18] == old.q[20] == {}, "q18 or q20 not clean")
    check(old.q[19] == scalar(mask255), "q19 not x in [1,255]")
    entry = old.q.copy()
    new = old.fork()
    old_mid, new_mid = p.index("HMR q18 b474", i), c.index("HMR q18 b474", i)
    old.apply(p[i:old_mid], True)
    new.apply(c[i:new_mid], True)
    for state in (old, new):
        check(state.q[19] == {}, "q19 not retired")
        check(state.q[20] == scalar(mask63), "selector predicate not x in [1,63]")
        check(
            all(v == entry[n] for n, v in enumerate(state.q) if n not in {18, 19, 20}),
            "selector changed another wire",
        )
        check(all(not m for m in state.q[18]), "q18 depends on measurement")
    support = [state.q[18].get(frozenset(), 0).bit_count() for state in (old, new)]
    old.apply(p[old_mid:j], True)
    new.apply(c[new_mid:k], True)
    check(old.q == new.q, "release of temporary wires changed the data")
    check(old.q[18] == scalar(mask255 ^ mask63), "q18 not x in [64,255]")
    check(old.rot == new.rot, "changed rotations")
    check(old.sign == new.sign, "residual sign polynomial differs")
    check(
        [key for key in old.hmr if key not in {"b472", "b1713"}] == new.hmr,
        "unexpected HMR sequence",
    )
    check(len(set(old.hmr)) == len(old.hmr), "repeated outcomes in comparison interval")
    check(
        all(
            old.bits.get(key, {}) == new.bits.get(key, {})
            for key in (set(old.bits) | set(new.bits)) - {"b472", "b1713"}
        ),
        "different live classical bits",
    )
    check(
        not any(set(row.split()) & {"b472", "b1713"} for row in c[k:]),
        "deleted outcome used later",
    )
    return dict(
        status="PASS",
        inputs=N,
        all_classical_histories=True,
        parent_sha256=hashlib.sha256(Path(parent).read_bytes()).hexdigest(),
        child_sha256=hashlib.sha256(Path(child).read_bytes()).hexdigest(),
        entry_clean_wires=[18, 20],
        entry_q19_range=[1, 255],
        original_q18_support=support[0],
        rewritten_q18_support=support[1],
        selector_q20_range=[1, 63],
        late_q18_range=[64, 255],
        unchanged_rotations=len(old.rot),
        identical_live_wires=True,
        removed_HMR_outcomes=["b472", "b1713"],
        residual_sign_coefficients=0,
    )


if __name__ == "__main__":
    print(json.dumps(audit(*sys.argv[1:]), indent=2))
