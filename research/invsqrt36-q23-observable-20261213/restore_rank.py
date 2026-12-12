"""Rank the two missing physical outputs after each of the 66 routed masked proxies."""
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import sys
import numpy as np

from gauge import END, START, append_basis, inputs, sampled_state
from head_factor import value
from route_gauge_head import before_head

def run(root, factor_file):
    sys.path.insert(0, str(root / "longadder"))
    from long import EARLY, SHA, sym, windows, kickmix
    assert sha256(EARLY.read_bytes()).hexdigest() == SHA
    rows = str(kickmix.Circuit.from_file(str(EARLY))).splitlines()[23:]
    rng = np.random.default_rng(17110)
    xs = np.r_[np.arange(1, 2049, dtype=np.uint32),
               rng.choice(np.arange(2049, sym.N + 1, dtype=np.uint32), 6144, False)]
    sym.N = len(xs)
    sym.ALL = (1 << sym.N) - 1
    sym.ONE = {frozenset(): sym.ALL}
    opening = sampled_state(sym, xs)
    opening.apply(rows[:START])
    v = inputs(opening)
    t, a = v[10], v[2] ^ v[5] ^ v[31]
    wanted = (t, a & t)
    encoded = opening.fork()
    encoded.apply(before_head(rows, windows))
    raw = [sym.ALL, *inputs(encoded)]
    w = json.loads(factor_file.read_text(encoding="utf-8"))["effective_q33"]
    assert len(w["witnesses"]) == 66 and all(n == 0 for n in w["exact_mismatches"])
    histogram = {17389: Counter(), 17429: Counter()}
    for x, y, z in w["witnesses"]:
        b = encoded.fork()
        proxy = value(raw,z) ^ (value(raw,x) & value(raw,y))
        b.q[10] = sym.scalar(proxy)
        lo = END
        for cut in histogram:
            b.apply(rows[lo:cut])
            lo = cut
            S = {}
            for f in [sym.ALL, *inputs(b)]:
                append_basis(S,f)
            d = len(S)
            for x in wanted:
                append_basis(S,x)
            histogram[cut][len(S)-d] += 1
    assert all(histogram[x] == {2: 66} for x in histogram)
    return {"parent_sha256": SHA,"sample":len(xs),"fixed_survivor_quotient_ranks":histogram,
            "data_and_lower_bound_on_fixed_late_restore":2,"phase_cleanup_included":False}

def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("upstream",type=Path)
    p.add_argument("factors",type=Path)
    p.add_argument("output",type=Path)
    a = p.parse_args()
    info = run(a.upstream,a.factors)
    a.output.write_text(json.dumps(info,indent=2)+"\n",encoding="utf-8",newline="\n")
    print(info,flush=True)

if __name__ == "__main__":
    main()
