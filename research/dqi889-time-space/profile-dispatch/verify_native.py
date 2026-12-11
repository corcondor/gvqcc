"""Paired Native KickMix replay for #682 and the selector candidates."""

import argparse
import hashlib
import json
from pathlib import Path
import random
from importlib.metadata import version

import kickmix as km
import numpy as np
import weighted888 as ref
from forney import mul, powf


REGULAR = list(range(16, -1, -1))
PANEL_SEED = 202612110909
HMR_SEEDS = (37, 217)
PUB = 49140
POINTS = [1]
for _ in range(4094):
    POINTS.append(mul(POINTS[-1], 2))
LOG = {point: i for i, point in enumerate(POINTS)}
SUBGROUP = POINTS[::117]


def fixed_inputs(fixture):
    packed = np.fromfile(fixture, dtype="<u8")
    shifts = np.arange(64, dtype=np.uint64)
    unpack = lambda x: ((x[:, None] >> shifts) & 1).astype(bool)
    data, public = unpack(packed[:840]), unpack(packed[888:888 + PUB])
    for lane in range(64):
        p = ref.words(data[:420, lane]) + [1]
        n = ref.words(data[420:, lane])
        nw = [mul(n[-1], p[0])] + [n[j - 1] ^ mul(n[-1], p[j]) for j in range(1, 35)]
        data[420:, lane] = ref.bits(ref.series(p, nw)[:35])
    return data, public, unpack(packed[-1:])[0], [REGULAR] * 64


def polynomial(roots):
    p = [1]
    for x in roots:
        p = ref.product(p, [x, 1])
    return p


def record(data, public, phase, profiles, lane, p, roots, amps, mask):
    sy = [0] * 35
    for x, e in zip(roots, amps):
        v = e
        for j in range(35):
            v = mul(v, x)
            sy[j] ^= v
    data[:, lane] = ref.bits(p[:-1] + sy)
    public[:, lane] = ref.bits(mask)
    phase[lane] = sum((mask[LOG[x]] & e).bit_count() for x, e in zip(roots, amps)) % 2
    profiles.append(ref.profiles(p))


def arrays():
    return np.zeros((840, 64), bool), np.zeros((PUB, 64), bool), np.zeros(64, bool), []


def broad_inputs(rng, panel):
    data, public, phase, profiles = arrays()
    pads = [x for x in range(1, 4096) if ref.trace(x)][:17]
    for lane in range(64):
        wt = (panel * 64 + lane) % 36
        roots = rng.sample(POINTS, wt)
        if panel == 0 and lane == 0:
            roots, wt = SUBGROUP, 35
        amps = [rng.randrange(1, 4096) for _ in roots]
        p = polynomial(roots)
        if (35 - wt) % 2:
            p = ref.product(p, [0, 1])
        for k in pads[:(35 - wt) // 2]:
            p = ref.product(p, [k, 1, 1])
        mask = [rng.randrange(4096) for _ in POINTS]
        record(data, public, phase, profiles, lane, p, roots, amps, mask)
    return data, public, phase, profiles


def roots_for_profile(rng, wanted):
    for _ in range(10000):
        if wanted == [0]:
            u, t = rng.choice(POINTS), rng.randrange(4096)
            roots = [mul(u, r) ^ t for r in SUBGROUP]
        else:
            a, b, c, d = (rng.randrange(4096) for _ in range(4))
            if mul(a, d) == mul(b, c):
                continue
            pairs = [(b ^ mul(d, r), a ^ mul(c, r)) for r in SUBGROUP]
            if any(x == 0 or y == 0 for x, y in pairs):
                continue
            roots = [mul(x, powf(y, 4094)) for x, y in pairs]
        if len(set(roots)) == 35 and all(roots):
            p = polynomial(roots)
            if ref.profiles(p) == wanted:
                return p, roots
    raise RuntimeError(f"Could not construct split locator with profile {wanted}")


def structured_inputs(leaf_case, sources):
    rng = random.Random(68230335)
    data, public, phase, profiles = arrays()
    weights = list(range(36)) + [rng.randrange(36) for _ in range(28)]
    for lane, wt in enumerate(weights):
        if lane < 36:
            wanted = [0] if leaf_case else [16, 2, 0]
        else:
            wanted = [0] if (lane + (not leaf_case)) % 2 == 0 else [16, 2, 0]
        source_p, source_roots = sources[wanted != [0]]
        u = rng.choice(POINTS)
        roots = [mul(u, x) for x in source_roots]
        p = [mul(v, powf(u, 35 - j)) for j, v in enumerate(source_p)]
        support = rng.sample(roots, wt)
        amps = [rng.randrange(1, 4096) for _ in support]
        mask = [rng.randrange(4096) for _ in POINTS]
        if lane % 11 == 0:
            mask = [0] * 4095
        elif lane % 11 == 1:
            mask = [4095] * 4095
        elif lane % 11 == 2 and support:
            mask = [0] * 4095
            mask[LOG[support[0]]] = 1 << (lane % 12)
        record(data, public, phase, profiles, lane, p, support, amps, mask)
        assert profiles[-1] == wanted
    return data, public, phase, profiles


def test(case, circuit, selector, name, panel, seed):
    data, public, phase, profiles = case
    q = np.zeros((circuit.num_qubits, 64), dtype=bool)
    q[:840] = data
    b = np.zeros((circuit.num_bits, 64), dtype=bool)
    if not selector:
        b[:PUB] = public
    qs = km.array([km.q(i) for i in range(circuit.num_qubits)])
    bs = km.array([km.b(i) for i in range(circuit.num_bits)])
    staged = q.copy()
    if selector:
        q[888] = [p == [0] for p in profiles]
        q[875] = [p == [16, 2, 0] for p in profiles]
        phase = np.zeros(64, dtype=bool)

    sim = km.Simulator(batch_size=64, seed=seed, counting_operations=True)
    sim.use_same_registers_as(circuit)
    sim.write_across_shots(qs, staged)
    sim.write_across_shots(bs, b)
    sim.do(circuit)
    out = sim.read_across_shots(qs)
    mout = sim.read_across_shots(bs)
    flip = sim.read_phase_flipped_across_shots()
    re = np.any(out[:840] != q[:840], axis=0)
    sk = np.any(out[840:] != q[840:], axis=0)
    pe = flip != phase
    mk = np.zeros(64, bool) if selector else np.any(mout[:PUB] != b[:PUB], axis=0)
    ids = []
    for lane in range(64):
        raw = np.concatenate((data[:, lane], public[:, lane]))
        ids.append(hashlib.sha256(np.packbits(raw).tobytes()).hexdigest())
    err = re | sk | pe | mk
    row = dict(candidate=name, panel=panel, seed=seed, shots=64,
               restore=int(re.sum()), work_or_selector=int(sk.sum()), phase=int(pe.sum()),
               mask=int(mk.sum()), union=int(err.sum()),
               supported_errors=sum(bool(e) and p in (REGULAR, [0], [16, 2, 0])
                                    for e, p in zip(err, profiles)),
               mean_paid=int(sim.operation_statistics().num_toffoli_like) / 64)
    shots = [
        dict(input_sha256=ids[lane], lane=lane, profile=profiles[lane],
             expected_phase=bool(phase[lane]), actual_phase=bool(flip[lane]),
             restore_error=bool(re[lane]), work_or_selector_error=bool(sk[lane]),
             mask_error=bool(mk[lane]))
        for lane in range(64)
    ]
    return row, shots


def fixtures(fixture):
    rng = random.Random(PANEL_SEED)
    structured_rng = random.Random(20261212)
    profiles = [roots_for_profile(structured_rng, p) for p in ([0], [16, 2, 0])]
    return {
        "fixed": fixed_inputs(fixture),
        "broad_0": broad_inputs(rng, 0),
        "broad_1": broad_inputs(rng, 1),
        "leaf_all_weights": structured_inputs(True, profiles),
        "gap_all_weights": structured_inputs(False, profiles),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate")
    parser.add_argument("kmb", type=Path)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--selector", action="store_true")
    parser.add_argument("--panel", action="append")
    args = parser.parse_args()
    cases = fixtures(args.fixture)
    with args.kmb.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    circuit = km.Circuit.from_file(str(args.kmb))
    with args.output.open("w", encoding="utf-8") as out:
        out.write(json.dumps(dict(kmb_sha256=sha, qubits=circuit.num_qubits,
                                  bits=circuit.num_bits, kickmix=version("kickmix"))) + "\n")
        for panel, case in cases.items():
            if args.panel and panel not in args.panel:
                continue
            for seed in HMR_SEEDS:
                row, shots = test(case, circuit, args.selector, args.candidate, panel, seed)
                print(json.dumps(row), flush=True)
                out.write(json.dumps(dict(row=row, shot=shots)) + "\n")
                out.flush()
