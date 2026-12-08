"""Replay the independently generated GVQCC W34/W35 inputs on two actual KMB files.

Requires numpy 2.x, native kickmix 1.0.0, and uncompressed KMB files.
By default replay the first shared W35 batch used in the saved run.

python replay_matched.py d35-A.kmb d35-B.kmb --output paired.json
python replay_matched.py proj-A.kmb proj-B.kmb --batches 16 --weights 34 35 --output paired-extra.json
"""
import argparse
import gc
import hashlib
import json
from pathlib import Path

import kickmix as km
import numpy as np


ORIGINAL_PROJECTED = "47ccab249282521ff05dff9ca781e8cc4deb909dca51ebb025c78378f62ea96e"
REVERSED_PROJECTED = "9415432cf7bec6a2da8f4b734dce2f73cac6993391055df41c4d0fe6b66c4e15"
ORIGINAL_D35 = "d5ede4446f77330ee5306a26193a44b2dc65662d7234126e2ab2b16a32aceca9"
REVERSED_D35 = "f63cd3a6285d828b880d72c9cae7959c1e8832d0de7adee5779f158aa81f3aab"
PAIRS = {(ORIGINAL_PROJECTED, REVERSED_PROJECTED), (ORIGINAL_D35, REVERSED_D35)}


def tables():
    exp = np.empty(4095, dtype="i8")
    log = np.zeros(4096, dtype="i8")
    v = 1
    for i in range(4095):
        exp[i] = v
        log[v] = i
        v <<= 1
        if v & 4096:
            v ^= 0x1053
    assert v == 1 and len(set(exp)) == 4095
    return exp, log


def ordinary(weight, batch, exp, log):
    n = 256
    source_seed = 202612099911 + 2 * batch + weight - 34
    coin = 202612099995 + 2 * batch + weight - 34
    rng = np.random.default_rng(source_seed)
    pos = np.array([rng.choice(4095, weight, replace=False) for _ in range(n)])
    amp = rng.integers(1, 4096, (n, weight), dtype=np.uint16)
    exponent = (np.arange(1, 71)[None, :, None] * pos[:, None, :] + log[amp][:, None, :]) % 4095
    syndrome = np.bitwise_xor.reduce(exp[exponent], axis=2).astype("<u2")
    mask = rng.integers(0, 4096, (n, 4095), dtype=np.uint16)
    marked = amp & np.take_along_axis(mask, pos, axis=1)
    truth = np.bitwise_xor.reduce(np.bitwise_count(marked) & 1, axis=1)
    digest = hashlib.sha256(syndrome.tobytes() + mask.astype("<u2").tobytes() + truth.astype("u1").tobytes()).hexdigest()
    return source_seed, coin, syndrome, mask, truth, digest


def bits(words):
    words = np.asarray(words)
    n, cols = words.shape
    result = np.empty((cols, 12, n), dtype=bool)
    for bit in range(12):
        np.bitwise_and(words.T, 1 << bit, out=result[:, bit], casting="unsafe")
    return result.reshape(cols * 12, n)


def run_one(path, weights, batches):
    with path.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    circuit = km.Circuit.from_file(str(path), format="kmb")
    assert circuit.num_qubits == 889
    sq = km.array([km.q(i) for i in range(840)])
    aq = km.array([km.q(i) for i in range(840, 889)])
    mb = km.array([km.b(i) for i in range(49140)])
    exp, log = tables()
    rows = {}
    for g in range(batches):
        for w in weights:
            source_seed, coin, sy, mask, truth, digest = ordinary(w, g, exp, log)
            s, m = bits(sy), bits(mask)
            sim = km.Simulator(len(sy), seed=coin, counting_operations=True)
            sim.use_same_registers_as(circuit)
            sim.write_across_shots(sq, s)
            for i in range(0, len(mb), 512):
                sim.write_across_shots(mb[i:i+512], m[i:i+512])
            sim.do(circuit)
            public = np.zeros(len(sy), dtype=bool)
            for i in range(0, len(mb), 512):
                seen = sim.read_across_shots(mb[i:i+512])
                public |= (seen != m[i:i+512]).any(axis=0)
            mismatches = {
                "syndrome": (sim.read_across_shots(sq) != s).any(axis=0),
                "work": sim.read_across_shots(aq).any(axis=0),
                "public": public,
                "phase": sim.read_phase_flipped_across_shots() != truth,
            }
            rows[f"w{w}-{g:02}"] = {
                "data_seed": source_seed, "coin": coin, "shots": len(sy),
                "input_truth_sha256": digest,
                "errors": {k: np.flatnonzero(v).tolist() for k, v in mismatches.items()},
                "paid_total": sum(sim.operation_statistics(i).num_toffoli_like for i in range(len(sy))),
            }
            del sim
            gc.collect()
    return sha, rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("parent", type=Path)
    p.add_argument("child", type=Path)
    p.add_argument("--weights", nargs="+", type=int, choices=[34, 35], default=[35])
    p.add_argument("--batches", type=int, default=1)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    if a.batches < 1:
        p.error("--batches must be positive")
    pa, old = run_one(a.parent, a.weights, a.batches)
    ch, new = run_one(a.child, a.weights, a.batches)
    if (pa, ch) not in PAIRS:
        raise ValueError("unexpected circuit pair")
    comparison = {}
    for name, before in old.items():
        after = new[name]
        assert (before["input_truth_sha256"], before["coin"]) == (after["input_truth_sha256"], after["coin"])
        b = set().union(*before["errors"].values())
        c = set().union(*after["errors"].values())
        comparison[name] = {"fixed": sorted(b - c), "introduced": sorted(c - b),
                            "parent_bad": len(b), "child_bad": len(c)}
    result = {"parent_sha": pa, "child_sha": ch, "parent_rows": old, "child_rows": new, "comparison": comparison}
    a.output.write_text(json.dumps(result, indent=2) + "\n")
    if (pa, ch) == (ORIGINAL_PROJECTED, REVERSED_PROJECTED) and "w35-00" in comparison:
        row = comparison["w35-00"]
        assert (row["parent_bad"],row["child_bad"],len(row["fixed"]),len(row["introduced"])) == (2,3,2,3)
    print(json.dumps(comparison))


if __name__ == "__main__":
    main()
