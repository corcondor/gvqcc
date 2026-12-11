"""Check the #303 raw Padé interface and isolate a one-bit phase witness."""

import argparse
import hashlib
import json
from pathlib import Path

import balanced_pade_reference as pade
import kickmix as km
import numpy as np
from verify_native import LOG, POINTS, PUB, fixtures, ref, test


def evaluate(coefs, x):
    value = 0
    for coef in reversed(coefs):
        value = pade.mul(value, x) ^ coef
    return value


def expand(p, retained):
    syndromes = retained.copy()
    for k in range(35, 70):
        next_word = 0
        for j in range(1, 36):
            next_word ^= pade.mul(p[35-j], syndromes[k-j])
        syndromes.append(next_word)
    return syndromes


def rational_oracle(p, retained):
    raw = expand(p, retained)
    num, den, history = pade.extract(raw)
    assert pade.trim(pade.pmul(den, raw)[:len(raw)]) == num
    assert den[0] == 1 and len(num) < len(den)
    assert sum(v + 1 for v, _, _ in history) == len(den) - 1
    # Prove the reference's monic locator is a divisor of the supplied padded P.
    divisor = den[::-1]
    remainder = p.copy()
    for top in range(35, len(divisor) - 2, -1):
        factor = remainder[top]
        for j, coefficient in enumerate(reversed(divisor)):
            remainder[top - j] ^= pade.mul(factor, coefficient)
    assert not any(remainder)
    return raw, num, den


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kmb", type=Path)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("receipt", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    cases = fixtures(args.fixture)
    weights = set()
    for data, _, _, _ in cases.values():
        for lane in range(64):
            p = ref.words(data[:420, lane]) + [1]
            retained = ref.words(data[420:, lane])
            _, _, den = rational_oracle(p, retained)
            weights.add(len(den) - 1)
    assert weights == set(range(36))
    reports = [json.loads(line) for line in args.receipt.read_text().splitlines()]
    with args.kmb.open("rb") as stream:
        assert hashlib.file_digest(stream, "sha256").hexdigest() == reports[0]["kmb_sha256"]
    broad = next(row for row in reports[1:] if row["row"]["panel"].startswith("broad") and row["row"]["phase"])
    panel = broad["row"]["panel"]
    lane = next(s["lane"] for s in broad["shot"] if s["actual_phase"] != s["expected_phase"])
    data, _, _, profiles = cases[panel]
    p = ref.words(data[:420, lane]) + [1]
    retained = ref.words(data[420:, lane])
    locator_roots = [x for x in POINTS if not evaluate(p, x)]
    raw, num, den = rational_oracle(p, retained)
    derivative = [den[j] if j % 2 else 0 for j in range(1, len(den))]
    amplitudes = {}
    for x in locator_roots:
        root = pade.inv(x)
        if evaluate(den, root) == 0:
            amplitudes[x] = pade.mul(evaluate(num, root), pade.inv(evaluate(derivative, root)))
    assert len(amplitudes) == len(den) - 1
    assert pade.moments(list(amplitudes), list(amplitudes.values())) == raw
    probes = [(x, b) for x in locator_roots for b in range(12)]
    circuit = km.Circuit.from_file(str(args.kmb))
    q = np.repeat(data[:, lane:lane + 1], 64, axis=1)
    for first in range(0, len(probes), 64):
        subset = probes[first:first+64]
        public = np.zeros((PUB, 64), bool)
        phase = np.zeros(64, bool)
        for j, (x, b) in enumerate(subset):
            public[LOG[x] * 12 + b, j] = True
            phase[j] = amplitudes.get(x, 0) >> b & 1
        case = (q, public, phase, [profiles[lane]] * 64)
        results = [test(case, circuit, False, "dispatch", "one_mask_bit", seed)[1] for seed in (37, 217)]
        for j, (x, b) in enumerate(subset):
            shot37, shot217 = [r[j] for r in results]
            assert shot37 == shot217
            if shot37["actual_phase"] != shot37["expected_phase"]:
                result = dict(kmb_sha256=reports[0]["kmb_sha256"],
                              raw_pade_cpu_cases=320, raw_pade_weights=sorted(weights),
                              source_panel=panel, source_lane=lane, profile=profiles[lane],
                              locator=p, retained_moments=retained, derived_raw_syndromes=raw,
                              support=amplitudes, mask_bit=dict(x=x, point_index=LOG[x], bit=b),
                              hmr_seeds=[37, 217], witness=shot37)
                args.output.write_text(json.dumps(result, indent=2) + "\n")
                print(json.dumps({key: result[key] for key in
                                  ("source_panel", "source_lane", "mask_bit", "witness")}), flush=True)
                break
        else:
            continue
        break
    else:
        raise AssertionError("Expected a one-bit phase counterexample on the remaining profile")
